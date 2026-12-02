"""Float64 CUDA gain fits, native gain application and ordered baseline fits."""
import numpy as np
from .runtime import session


def log_gain(ratio,coverage,allowed,x,degree,clip_sigma,cfg):
    # Shape (time, channel), one polarization. Preserve four clipping iterations.
    with session(cfg,ratio.nbytes*40) as (t,d):
        y=t.as_tensor(np.array(ratio,copy=True),dtype=t.float64,device=d)
        xx=t.as_tensor(x,dtype=t.float64,device=d)
        good=t.as_tensor(np.asarray(allowed)[None,:]&np.isfinite(ratio)&(ratio>0)&(coverage>=1-1e-9),device=d)
        initial=good.sum(1)
        if (initial<degree+3).any().item():raise ValueError('Insufficient positive calibration anchors')
        y=t.log(t.where(good,y,t.ones_like(y)));basis=t.stack([xx**i for i in range(degree+1)],dim=1)
        active=t.ones(len(y),dtype=t.bool,device=d);coeff=t.zeros((len(y),degree+1),dtype=t.float64,device=d)
        for iteration in range(4):
            a=basis[None,:,:]*good[:,:,None]
            scale=t.linalg.vector_norm(a,dim=1);a=a/scale[:,None,:]
            updated=t.linalg.lstsq(a,(y*good)[:,:,None],driver='gels').solution[:,:,0]/scale
            coeff=t.where(active[:,None],updated,coeff)
            rr=y-t.einsum('nk,rk->rn',basis,coeff)
            masked=t.where(good,rr,t.nan)
            centre=t.nanquantile(masked,.5,dim=1)
            scatter=1.4826*t.nanquantile(t.abs(masked-centre[:,None]),.5,dim=1)
            if iteration==3:break
            keep=good&(t.abs(rr-centre[:,None])<=clip_sigma*scatter[:,None])
            change=(keep!=good).any(1)&(keep.sum(1)>=degree+3)&(scatter>=1e-12)&active
            good=t.where(change[:,None],keep,good);active=change
            if not active.any().item():break
        if ((t.where(good,xx[None,:],t.inf).min(1).values>=0)|(t.where(good,xx[None,:],-t.inf).max(1).values<=0)).any().item():raise ValueError('Calibration anchors must span the science band centre')
        return coeff.cpu().numpy(),int((initial-good.sum(1)).sum().item())


def calibrated(raw,f,coefficients,edges,cfg):
    with session(cfg,raw.nbytes*8) as (t,d):
        x=t.as_tensor((f-(f[0]+f[-1])/2)/((f[-1]-f[0])/2),dtype=t.float64,device=d)
        c=t.as_tensor(np.ascontiguousarray(coefficients),dtype=t.float64,device=d)
        log=t.zeros((len(raw),len(f),2),dtype=t.float64,device=d)
        for i in range(c.shape[2]-1,-1,-1):log=log*x[None,:,None]+c[:,:,i][:,None,:]
        values=t.as_tensor(np.ascontiguousarray(raw),dtype=t.float64,device=d)/t.exp(log)
        supported=t.as_tensor((f>=edges[0])&(f<=edges[1]),device=d)
        values[:,~supported,:]=t.nan
        return values.cpu().numpy()


def basis(t,f,v,spec,period,normalization):
    if spec['function']=='polynomial':
        x=(v-normalization[0])/normalization[1];terms=[t.ones_like(x)]
        if spec['degree']:terms.append(x)
        for _ in range(2,spec['degree']+1):terms.append(2*x*terms[-1]-terms[-2])
        return t.stack(terms,dim=-1)
    phase=2*np.pi*(f-f.mean())*1000/period
    return t.stack([t.ones_like(f),t.cos(phase),t.sin(phase)],dim=1)[None,:,:].expand(len(v),-1,-1)


def model(t,f,v,record,p,rows):
    c=t.as_tensor(np.asarray(record['coefficients'][p])[rows].copy(),dtype=t.float64,device=f.device)
    b=basis(t,f,v,record['spec'],record['period_MHz'][p],record['normalization_kms'])
    values=t.einsum('rnk,rk->rn',b,c);window=record['spec']['range_kms']
    if window is not None:values=t.where((v>=window[0])&(v<=window[1]),values,0.)
    return values


def reconstruct(pol,f,scales,cfg,records,rows=slice(None),return_components=False):
    degree=max([r['spec'].get('degree',2) for r in records]+[2])
    with session(cfg,pol.nbytes*(degree+8)) as (t,d):
        ff=t.as_tensor(f,dtype=t.float64,device=d);ss=t.as_tensor(scales,dtype=t.float64,device=d)
        v=(1-ff[None,:]*ss[:,None]/cfg['rest_freq_ghz'])*299792.458
        residual=t.as_tensor(np.array(pol,copy=True),dtype=t.float64,device=d);models=[]
        for record in records:
            m=t.stack([model(t,ff,v,record,p,rows) for p in range(2)],dim=2);residual-=m
            if return_components:models.append(m.cpu().numpy())
        return residual.cpu().numpy(),models


def fit_components(pol,f,scales,intervals,cfg):
    from fastfish.baseline.components import normalize_components,default_components
    from fastfish.rfi.detection import frequency_mask
    from fastfish.baseline.sinusoid import fit_broad_sinusoid
    specs=normalize_components(cfg.get('baseline_components',default_components(cfg))) if cfg.get('baseline',True) else []
    degree=max([s.get('degree',2) for s in specs]+[2])
    # Native bases dominate memory; retain at most one polarization's basis.
    with session(cfg,pol.nbytes*(degree+12)) as (t,d):
        ff=t.as_tensor(f,dtype=t.float64,device=d);ss=t.as_tensor(scales,dtype=t.float64,device=d)
        v=(1-ff[None,:]*ss[:,None]/cfg['rest_freq_ghz'])*299792.458
        residual=t.as_tensor(np.array(pol,copy=True),dtype=t.float64,device=d)
        binning=int(cfg.get('baseline_fit_bin',128));n=len(f)//binning;stop=n*binning
        if n<1:raise ValueError('Not enough native channels for baseline anchors')
        rfi=t.as_tensor(frequency_mask(f[:stop],intervals).reshape(n,binning).any(1),device=d)
        records=[];reports=[]
        for ci,spec in enumerate(specs):
            window=spec['range_kms'];low,high=(v.min().item(),v.max().item()) if window is None else window
            normalization=[(low+high)/2,(high-low)/2]
            if normalization[1]<=0:raise ValueError('Empty baseline range')
            allowed=(v[:,:stop].abs()>cfg['protect_kms'])&~rfi.repeat_interleave(binning)[None,:]
            if window is not None:allowed&=(v[:,:stop]>=low)&(v[:,:stop]<=high)
            for lo,hi in cfg.get('baseline_exclusions_kms',[]):allowed&=~((v[:,:stop]>=lo)&(v[:,:stop]<=hi))
            whole=allowed.reshape(len(v),n,binning).all(2)
            record=dict(spec=spec,normalization_kms=normalization,period_MHz=[],coefficients=[]);details=[]
            for p in range(2):
                period=spec.get('period_MHz');search={}
                if spec['function']=='sincos' and period is None:
                    excluded=np.ones(len(f),bool);excluded[:stop]=~np.repeat(whole.all(0).cpu().numpy(),binning)
                    _,_,search,_=fit_broad_sinusoid(residual[:,:,p].mean(0).cpu().numpy(),f,excluded=excluded,fit_bin=binning,grid_size=61,period_range_mhz=spec.get('period_range_MHz'))
                    period=search['period_MHz']
                if spec['function']=='sincos' and period<4*binning*abs(np.median(np.diff(f)))*1000:raise ValueError('Sine/cosine period is undersampled by the fitting anchors')
                b=basis(t,ff,v,spec,period,normalization);k=b.shape[-1];design=b[:,:stop].reshape(len(v),n,binning,k).mean(2)
                anchors=residual[:,:stop,p].reshape(len(v),n,binning).mean(2);good=whole&t.isfinite(anchors)
                required=max(8,3*k)
                if (good.sum(1)<required).any().item():raise ValueError('Component %d: need at least %d clean anchors per spectrum'%(ci+1,required))
                vv=v[:,:stop].reshape(len(v),n,binning).mean(2)
                if low < -cfg['protect_kms'] and high > cfg['protect_kms']:
                    if ((good&(vv < -cfg['protect_kms'])).sum(1)<8).any().item() or ((good&(vv>cfg['protect_kms'])).sum(1)<8).any().item():raise ValueError('Component %d: need eight clean anchors on each side of protected H I'%(ci+1))
                target=t.where(good,anchors,0.);w=good.to(t.float64)
                for _ in range(8):
                    matrix=t.einsum('rn,rni,rnj->rij',w,design,design);rhs=t.einsum('rn,rn,rni->ri',w,target,design)
                    if not t.isfinite(matrix).all().item() or (t.linalg.cond(matrix)>1e12).any().item():raise ValueError('Component %d fit is ill-conditioned; lower the degree or revise its range'%(ci+1))
                    coeff=t.linalg.solve(matrix,rhs[:,:,None])[:,:,0];rr=target-t.einsum('rnk,rk->rn',design,coeff)
                    masked=t.where(good,rr,t.nan);centre=t.nanquantile(masked,.5,dim=1)
                    scatter=(1.4826*t.nanquantile((masked-centre[:,None]).abs(),.5,dim=1)).clamp_min(.05)
                    w=good/t.sqrt(1+(rr/scatter[:,None])**2)
                record['coefficients'].append(coeff.cpu().numpy().tolist());record['period_MHz'].append(None if period is None else float(period))
                rms=t.sqrt((rr.square()*good).sum(1)/good.sum(1))
                details.append(dict(polarization=['AA','BB'][p],minimum_anchors=int(good.sum(1).min().item()),median_anchor_RMS_K=float(t.quantile(rms,.5).item()),period_search=search if search else None))
                del b,design
            for p in range(2):residual[:,:,p]-=model(t,ff,v,record,p,slice(None))
            records.append(record);reports.append(dict(component=ci+1,spec=spec,polarizations=details))
        return records,dict(baseline=bool(cfg.get('baseline',True)),baseline_mode='ordered_components',components=reports,at_search_boundary=any(p['period_search'] and p['period_search'].get('at_search_boundary',False) for r in reports for p in r['polarizations']))
