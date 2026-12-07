"""Masked full-native-band broad sine/cosine fitting, with per-row amplitudes."""
import numpy as np
from fastfish.baseline.sinusoid import fit_broad_sinusoid
from fastfish.rfi.detection import C, fit_linear_anchors, frequency_mask
from fastfish.baseline.windows import normalize_windows

def fit_global_broad(data,freq_ghz,scales,rest,intervals,fit_bin=128,protect=250.,extra_exclusions=()):
    a=np.asarray(data,dtype=float);f=np.asarray(freq_ghz);scales=np.asarray(scales)
    velocity=(1-f[None,:]*scales[:,None]/rest)*C
    excluded=frequency_mask(f,intervals)|np.any(abs(velocity)<=protect,axis=0)
    for lo,hi in extra_exclusions:excluded|=np.any((velocity>=lo)&(velocity<=hi),axis=0)
    # A shared period per short chunk reduces nonlinear-search cost. Each
    # spectrum retains independent constant, cosine and sine amplitudes.
    _,_,report,_=fit_broad_sinusoid(a.mean(axis=0),f,excluded=excluded,fit_bin=fit_bin,grid_size=61)
    phase=2*np.pi*(f-f.mean())*1000/report['period_MHz']
    basis=np.column_stack([np.ones(len(f)),np.cos(phase),np.sin(phase)])
    n=len(f)//fit_bin;stop=n*fit_bin;design=basis[:stop].reshape(n,fit_bin,3).mean(axis=1)
    yy=a[:,:stop].reshape(len(a),n,fit_bin).mean(axis=2)
    allowed=(~excluded[:stop]).reshape(n,fit_bin).all(axis=1)
    good=np.broadcast_to(allowed,yy.shape)&np.isfinite(yy)
    w=good.astype(float)
    for _ in range(8):
        matrix=np.einsum('rn,ni,nj->rij',w,design,design)
        target=np.einsum('rn,rn,ni->ri',w,yy,design)
        coeff=np.linalg.solve(matrix,target[...,None])[...,0]
        residual=yy-coeff@design.T
        sigma=np.array([max(.05,1.4826*np.median(abs(z[g]-np.median(z[g])))) for z,g in zip(residual,good)])
        w=good/np.sqrt(1+(residual/sigma[:,None])**2)
    model=coeff@basis.T
    report.update(period_policy='One nonlinear period per <=32-spectrum chunk; independent constant/cosine/sine per native spectrum.',
        protected_policy='Union of per-spectrum +/-'+str(protect)+' km/s and all identified RFI; complete native fit bins only.',
        median_per_spectrum_anchor_RMS_K=float(np.median([np.sqrt(np.mean(z[g]**2)) for z,g in zip(residual,good)])))
    return model,coeff,report


def local_linear_correction(coefficients, velocity, limit):
    """Apply a fitted local correction only within its closed LSRK window."""
    coefficients=np.asarray(coefficients)
    velocity=np.asarray(velocity)
    correction=coefficients[:,0,None]+coefficients[:,1,None]*velocity/limit
    return np.where(np.abs(velocity)<=limit,correction,0.)


def fit_baseline(average, f, scales, intervals, cfg, sensitivity=False, compact=False):
    extra=normalize_windows(cfg.get('baseline_exclusions_kms',[]))
    protect=float(cfg['protect_kms']);limit=float(cfg['local_fit_kms'])
    if not 0<=protect<limit:
        raise ValueError('Local fit half-width must exceed the protected half-width')
    velocity=(1-f[None,:]*scales[:,None]/cfg['rest_freq_ghz'])*C
    if cfg.get('baseline',True):
        broad,gcoeff,report=fit_global_broad(average,f,scales,cfg['rest_freq_ghz'],intervals,protect=protect,extra_exclusions=extra)
        coeff,info=fit_linear_anchors(average-broad,f,scales,cfg['rest_freq_ghz'],intervals,fit_limit=limit,protect=protect,extra_exclusions=extra)
        local=None if compact else local_linear_correction(coeff,velocity,limit)
        alt=None
        if sensitivity:
            alt_limit=float(cfg['alternative_fit_kms'])
            alt,_=fit_linear_anchors(average-broad,f,scales,cfg['rest_freq_ghz'],intervals,fit_limit=alt_limit,protect=protect,extra_exclusions=extra)
    else:
        broad=np.zeros_like(average);local=np.zeros_like(average)
        coeff=np.zeros((len(average),2));gcoeff=np.zeros((len(average),3));alt=coeff.copy() if sensitivity else None
        report=dict(baseline=False,period_MHz=1.);info={}
    return dict(broad=None if compact else broad,local=local,residual=None if compact else average-broad-local,
                global_coeff=gcoeff,local_coeff=coeff,alternative_coeff=alt,report=report,info=info,local_fit_kms=limit)


def local_polarization_mean(coefficients, velocity, limit):
    return sum(local_linear_correction(coefficients[:,p,:],velocity,limit) for p in range(2))/2


def fit_polarization_baselines(pol,f,scales,intervals,cfg,sensitivity=False,compact=False):
    """Fit each auto-polarization independently, then average corrected spectra."""
    if pol.ndim!=3 or pol.shape[2]!=2:
        raise ValueError('Expected calibrated AA/BB with shape (time, frequency, 2)')
    fits=[fit_baseline(pol[:,:,p],f,scales,intervals,cfg,sensitivity,compact=compact) for p in range(2)]
    result={key:np.stack([fit[key] for fit in fits],axis=2) for key in (() if compact else ('broad','local','residual'))}
    result={**{key:values.mean(axis=2) for key,values in result.items()},
            **{key+'_pol':values for key,values in result.items()}}
    for key in ('global_coeff','local_coeff','alternative_coeff'):
        result[key]=np.stack([fit[key] for fit in fits],axis=1) if fits[0][key] is not None else None
    result.update(report=dict(baseline=bool(cfg.get('baseline',True)),baseline_mode='per_polarization',
        polarizations={label:fit['report'] for label,fit in zip(('AA','BB'),fits)},
        at_search_boundary=any(fit['report'].get('at_search_boundary',False) for fit in fits)),
        info={label:fit['info'] for label,fit in zip(('AA','BB'),fits)},local_fit_kms=float(cfg['local_fit_kms']))
    return result


def reconstruct_polarization_baselines(pol,f,scales,global_coeff,local_coeff,periods,cfg,alternative_coeff=None):
    """Reconstruct compact AA/BB fits in bounded memory; return their corrected mean."""
    if global_coeff.shape!=(len(pol),2,3) or local_coeff.shape!=(len(pol),2,2) or np.shape(periods)!=(2,):
        raise ValueError('Baseline records must contain independent AA/BB coefficients and periods')
    velocity=(1-f[None,:]*scales[:,None]/cfg['rest_freq_ghz'])*C
    residual=np.zeros(pol.shape[:2]);delta=np.zeros_like(residual)
    for p in range(2):
        phase=2*np.pi*(f-f.mean())*1000/periods[p]
        gc=global_coeff[:,p,:]
        broad=gc[:,0,None]+gc[:,1,None]*np.cos(phase)+gc[:,2,None]*np.sin(phase)
        local=local_linear_correction(local_coeff[:,p,:],velocity,cfg['local_fit_kms'])
        residual+=(pol[:,:,p]-broad-local)/2
        if alternative_coeff is not None:
            delta+=(local-local_linear_correction(alternative_coeff[:,p,:],velocity,cfg['alternative_fit_kms']))/2
    return residual,delta
