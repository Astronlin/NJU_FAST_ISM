"""Read-only, bounded preview engine shared by interactive and batch stages."""
from pathlib import Path
from collections import OrderedDict
import hashlib
import json
import sys
import numpy as np
from scipy.spatial import cKDTree
from fastfish.acceleration.gridding import xyz
from fastfish.calibration.reference import check_reference_file, reference_smoothing_rows
from fastfish.calibration.extracted import cal_subtraction_enabled, mean_cal_spectrum, read_reference, temperature_interpolator
from fastfish.io.fits_stream import fixed_table
# Retain these imports for callers of the former preview helpers.
from fastfish.calibration.gain import calibrate, reconstruct_calibrated
from fastfish.calibration.direct import gain_settings, gain_model
from fastfish.processing.spectral import output_grid, resample
from fastfish.rfi.detection import C
from fastfish.baseline.broad import (
    fit_baseline, fit_polarization_baselines, local_linear_correction,
    local_polarization_mean, reconstruct_polarization_baselines,
)
from fastfish.baseline.components import fit_components,reconstruct_components
from fastfish.baseline.windows import normalize_windows
from fastfish.rfi.catalog import load_catalog, profile_priors, catalog_fingerprint, catalog_path


def _bytes(value):
    if isinstance(value,np.ndarray):return value.nbytes+128
    if isinstance(value,dict):return sys.getsizeof(value)+sum(_bytes(k)+_bytes(v) for k,v in value.items())
    if isinstance(value,(list,tuple)):return sys.getsizeof(value)+sum(_bytes(v) for v in value)
    return sys.getsizeof(value)


class PreviewDataset:
    """Reads inputs/selection only. Never configures a run or writes a product."""
    def __init__(self, config_path, selection_path, memory_mib=512):
        self.config_path=Path(config_path).resolve();self.selection_path=Path(selection_path).resolve()
        self.cfg=json.loads(self.config_path.read_text());self.cfg.setdefault('n_t_apply',self.cfg.get('n_t',10));self.cfg.setdefault('n_t_cal',10);self.selection=json.loads(self.selection_path.read_text())
        catalog=load_catalog(self.cfg.get('rfi_catalog','packaged'),self.config_path.parent)
        self.cfg['rfi_catalog']=str(catalog_path(self.cfg.get('rfi_catalog','packaged'),self.config_path.parent))
        self.catalog_sha256=catalog_fingerprint(self.cfg.get('rfi_catalog','packaged'),self.config_path.parent)
        self.priors=profile_priors(catalog,self.cfg['rfi_profile'],self.cfg['scans']) if self.cfg.get('rfi_profile') else {scan:[] for scan in self.cfg['scans']}
        self.files=[];coordinates=[];self.offsets=[0]
        for item in self.selection['items']:
            check_reference_file(item)
            reference = {'reference': item['reference']}
            if 'reference_file_stat' in item:
                reference['reference_file_stat'] = item['reference_file_stat']
            for ctx in item['files']:
                with np.load(ctx['coordinates']) as p:c={k:p[k].copy() for k in p.files}
                self.files.append(dict(ctx,scan=item['scan'],beam=item['beam'],coords=c,**reference))
                coordinates.append(c);self.offsets.append(self.offsets[-1]+len(c['ids']))
        self.offsets=np.asarray(self.offsets)
        self.ra=np.concatenate([c['ra'] for c in coordinates]);self.dec=np.concatenate([c['dec'] for c in coordinates])
        self.groups=np.concatenate([np.full(len(x['coords']['ids']),self.cfg['scans'].index(x['scan']),dtype='uint8') for x in self.files])
        self.tree=cKDTree(xyz(self.ra,self.dec))
        self.cache=OrderedDict();self.cache_bytes=0;self.memory_limit=int(memory_mib*1024**2)
        self.input_signature=hashlib.sha256(self.config_path.read_bytes()+self.selection_path.read_bytes()).hexdigest()

    def address(self,index):
        file_id=int(np.searchsorted(self.offsets,index,side='right')-1)
        local=int(index-self.offsets[file_id]);size=self.cfg['chunk_rows']
        return file_id,local//size,local%size

    def closest(self, ra, dec):
        return int(self.tree.query(xyz([ra], [dec])[0])[1])

    def centre_index(self):
        from astropy.wcs import WCS
        header = self.selection.get('header') or self.cfg.get('header')
        if header is None:
            return 0
        wcs = WCS(header).celestial
        center = wcs.pixel_to_world(*(wcs.wcs.crpix - 1)).icrs
        return self.closest(center.ra.deg, center.dec.deg)

    def rectangle(self,x0,x1,y0,y1):
        return np.flatnonzero((self.ra>=min(x0,x1))&(self.ra<=max(x0,x1))&(self.dec>=min(y0,y1))&(self.dec<=max(y0,y1)))

    def polygon(self,vertices):
        points=np.asarray(vertices,dtype=float)
        if points.ndim!=2 or points.shape[1]!=2 or len(points)<3 or not np.isfinite(points).all():
            raise ValueError('Polygon requires at least three finite RA/Dec vertices')
        ids=self.rectangle(points[:,0].min(),points[:,0].max(),points[:,1].min(),points[:,1].max())
        x=self.ra[ids];y=self.dec[ids];inside=np.zeros(len(ids),dtype=bool);edge=inside.copy()
        for (x0,y0),(x1,y1) in zip(points,np.roll(points,-1,axis=0)):
            dx=x1-x0;dy=y1-y0
            if dx==0 and dy==0:continue
            cross=(x-x0)*dy-(y-y0)*dx
            edge|=(np.abs(cross)<=1e-12*max(1,abs(dx),abs(dy)))&(x>=min(x0,x1))&(x<=max(x0,x1))&(y>=min(y0,y1))&(y<=max(y0,y1))
            if dy!=0:inside^=((y0>y)!=(y1>y))&(x<x0+(y-y0)*dx/dy)
        return ids[inside|edge]

    def _cached(self,key,compute):
        if key in self.cache:
            value=self.cache.pop(key);self.cache[key]=value;return value
        value=compute();size=_bytes(value)
        # An uncachable large result must not evict reusable small entries.
        if size>self.memory_limit:return value
        while self.cache and self.cache_bytes+size>self.memory_limit:
            _,old=self.cache.popitem(last=False);self.cache_bytes-=_bytes(old)
        if size<=self.memory_limit:self.cache[key]=value;self.cache_bytes+=size
        return value

    def reference(self,file_id,chunk_id,params=None):
        effective = dict(self.cfg, **(params or {}))
        remove_cal=cal_subtraction_enabled(effective)
        n_t_cal, n_t = reference_smoothing_rows(effective)
        limit=self.cfg.get('reference_context_max_rows')
        if limit is not None and max(n_t,n_t_cal)>int(limit):
            raise ValueError('Insufficient extracted CAL context: maximum smoothing window is %d timestamps'%int(limit))
        ctx=self.files[file_id];size=self.cfg['chunk_rows'];sl=slice(chunk_id*size,(chunk_id+1)*size)
        t=ctx['coords']['mjd'][sl];f=self.frequency(file_id)
        return self._cached(('reference',file_id,chunk_id,n_t,n_t_cal,remove_cal,*gain_settings(effective), gain_model(effective)),
                            lambda:read_reference(ctx,float(t.min()),float(t.max()),f,effective))

    def frequency(self,file_id):
        e=self.files[file_id]['entry'];key=('frequency',e['freq_first_ghz'],e['channels'],e['native_df_hz'])
        return self._cached(key,lambda:e['freq_first_ghz']+np.arange(e['channels'])*e['native_df_hz']/1e9)

    def raw(self,file_id,chunk_id):
        """SCI counts are independent of the two reference smoothing controls."""
        def compute():
            ctx=self.files[file_id];size=self.cfg['chunk_rows'];sl=slice(chunk_id*size,(chunk_id+1)*size)
            with fixed_table(ctx['entry']['path'],random_access=True) as (tab,_):
                return tab['DATA'][ctx['coords']['ids'][sl],:,:2].astype(float)
        return self._cached(('raw',file_id,chunk_id),compute)

    def reference_display(self,file_id,chunk_id,params):
        """Diagnostic band summaries; filtering still acts on each channel."""
        effective = dict(self.cfg, **params)
        key = ('reference_display', file_id, chunk_id, *reference_smoothing_rows(effective),
               cal_subtraction_enabled(effective), *gain_settings(effective), gain_model(effective))
        def compute():
            pack=self.reference(file_id,chunk_id,params)
            return dict(reference_time=pack['mjd'],reference_raw=np.nanmedian(pack['raw'],axis=2),reference_smooth=np.nanmedian(pack['smoothed'],axis=2))
        return self._cached(key,compute)

    def scales(self,file_id):
        """Exact per-spectrum Doppler factors, deferred until science processing."""
        c=self.files[file_id]['coords']
        if 'frequency_scale' in c:return c['frequency_scale']
        def compute():
            from fastfish.pointing.doppler import frequency_scales
            from fastfish.pointing.time_tables import initialize_earth_orientation
            initialize_earth_orientation()
            return frequency_scales(c['mjd'],c['ra'],c['dec'],mode='spectrum')
        return self._cached(('frequency_scales',file_id),compute)

    def calibrated(self,file_id,chunk_id,params=None):
        effective=dict(self.cfg,**(params or {}));gpu=bool(effective.get('gpu',False))
        remove_cal=cal_subtraction_enabled(effective)
        n_t_cal, n_t = reference_smoothing_rows(effective)
        def compute():
            ctx=self.files[file_id];size=self.cfg['chunk_rows'];sl=slice(chunk_id*size,(chunk_id+1)*size)
            f=self.frequency(file_id);c=ctx['coords'];pack=self.reference(file_id,chunk_id,effective)
            ref=temperature_interpolator(pack)(c['mjd'][sl])
            raw=self.raw(file_id,chunk_id)
            scales=self.scales(file_id)[sl]
            result=calibrate(raw,f,ref,pack['frequency_ghz'],scales,self.priors[ctx['scan']],effective,
                             mean_cal_K=mean_cal_spectrum(pack,f), diagnostics=True)
            result.update(raw_pol=raw,frequency_ghz=f,scales=scales,mjd=c['mjd'][sl])
            return result
        # The H I protection width also affects the RFI search feeding the gain.
        # A changed width needs a fresh calibration, not just a new baseline.
        gain_inputs = (float(effective.get('protect_kms', 250.)),
                       int(effective.get('gain_degree', 3)), float(effective['rest_freq_ghz']))
        return self._cached(('calibrated',file_id,chunk_id,n_t,n_t_cal,gpu,remove_cal,
                             *gain_settings(effective), gain_model(effective), *gain_inputs),compute)

    def baseline_key(self, file_id, chunk_id, params):
        effective = dict(self.cfg, **params)
        exclusions = normalize_windows(effective.get('baseline_exclusions_kms', []))
        return (
            'baseline', file_id, chunk_id, *reference_smoothing_rows(effective),
            bool(effective.get('gpu', False)), cal_subtraction_enabled(effective), *gain_settings(effective), gain_model(effective),
            bool(params['baseline']), float(params['protect_kms']), float(params['local_fit_kms']),
            tuple(map(tuple, exclusions)), json.dumps(params.get('baseline_components'), sort_keys=True),
        )

    def baseline(self,file_id,chunk_id,params,rows=None,cal=None):
        key=self.baseline_key(file_id,chunk_id,params)
        cal=self.calibrated(file_id,chunk_id,params) if cal is None else cal
        if params.get('baseline_components') is not None:
            cfg=dict(self.cfg,**params)
            def component_compute():
                records,report=fit_components(cal['pol'],cal['frequency_ghz'],cal['scales'],cal['intervals'],cfg)
                return dict(component_records=records,report=report)
            compact=self._cached(key,component_compute);rows=slice(None) if rows is None else rows
            pol=cal['pol'][rows];residual,models=reconstruct_components(pol,cal['frequency_ghz'],cal['scales'][rows],cfg,compact['component_records'],rows,return_components=True)
            first=models[0] if models else np.zeros_like(pol);remaining=sum(models[1:],np.zeros_like(pol))
            return dict(report=compact['report'],component_records=compact['component_records'],component_models=models,
                broad_pol=first,local_pol=remaining,residual_pol=residual,broad=first.mean(axis=2),local=remaining.mean(axis=2),residual=residual.mean(axis=2))
        def compute():
            fitted=fit_polarization_baselines(cal['pol'],cal['frequency_ghz'],cal['scales'],cal['intervals'],dict(self.cfg,**params))
            # Retain coefficients/support diagnostics, not six native model cubes.
            return {k:fitted[k] for k in ('global_coeff','local_coeff','alternative_coeff','report','info','local_fit_kms')}
        compact=self._cached(key,compute)
        rows=slice(None) if rows is None else rows
        pol=cal['pol'][rows];f=cal['frequency_ghz'];scales=cal['scales'][rows]
        velocity=(1-f[None,:]*scales[:,None]/self.cfg['rest_freq_ghz'])*C
        gc=compact['global_coeff'][rows];lc=compact['local_coeff'][rows]
        broad=[];local=[]
        for p,label in enumerate(('AA','BB')):
            period=compact['report']['polarizations'][label]['period_MHz'];phase=2*np.pi*(f-f.mean())*1000/period
            broad.append(gc[:,p,0,None]+gc[:,p,1,None]*np.cos(phase)+gc[:,p,2,None]*np.sin(phase))
            local.append(local_linear_correction(lc[:,p,:],velocity,compact['local_fit_kms']))
        broad=np.stack(broad,axis=2);local=np.stack(local,axis=2);residual=pol-broad-local
        return dict(compact,global_coeff=gc,local_coeff=lc,broad_pol=broad,local_pol=local,residual_pol=residual,broad=broad.mean(axis=2),local=local.mean(axis=2),residual=residual.mean(axis=2))

    def point(self,index,params,selected_only=False):
        file_id,chunk_id,row=self.address(index);cal=self.calibrated(file_id,chunk_id,params)
        count=len(cal['mjd']);chunk_row=row
        result=self.baseline(file_id,chunk_id,params,slice(row,row+1) if selected_only else None,cal=cal)
        if selected_only:
            cal=dict(cal,**{key:cal[key][row:row+1] for key in ('raw_pol','pol','average','scales','mjd')});row=0
        return dict(index=int(index),file_id=file_id,chunk_id=chunk_id,row=row,chunk_row=chunk_row,chunk_size=count,fit_key=self.baseline_key(file_id,chunk_id,params),cal=cal,fit=result,baseline_exclusions_kms=normalize_windows(params.get('baseline_exclusions_kms',[])),reference=self.reference(file_id,chunk_id,params))

    def region_spectrum(self,indices,params,max_spectra=128,cancel=None,progress=None):
        ids=np.asarray(indices,dtype=int)
        if not len(ids):raise ValueError('Select a region containing spectra')
        total=len(ids)
        preferred=None
        if max_spectra and total>max_spectra:
            files=np.searchsorted(self.offsets,ids,side='right')-1
            chunks=(ids-self.offsets[files])//self.cfg['chunk_rows']
            keys=files.astype('int64')*1000000+chunks
            unique=np.unique(keys);maximum=max(1,int(np.ceil(max_spectra/self.cfg['chunk_rows'])))
            chosen=unique[np.unique(np.linspace(0,len(unique)-1,min(maximum,len(unique))).astype(int))].tolist()
            for key in reversed(self.cache):
                if key[0]=='calibrated':
                    candidate=key[1]*1000000+key[2]
                    if candidate in unique:
                        preferred=(key[1],key[2]);chosen=[candidate]+[x for x in chosen if x!=candidate][:maximum-1];break
            ids=ids[np.isin(keys,chosen)]
        jobs={}
        for index in ids:
            fi,ch,row=self.address(int(index));jobs.setdefault((fi,ch),[]).append(row)
        if preferred in jobs:jobs={preferred:jobs[preferred],**{k:v for k,v in jobs.items() if k!=preferred}}
        cfg=dict(self.cfg,**params);q=output_grid(cfg);summed=np.zeros(len(q));marked=np.zeros(len(q));count=0
        for (fi,ch),rows in jobs.items():
            if cancel is not None and cancel():return None
            cal=self.calibrated(fi,ch,params);fit=self.baseline(fi,ch,params,rows=rows,cal=cal)
            values,fraction=resample(fit['residual'],cal['frequency_ghz'],cal['scales'][rows],cal['intervals'],cfg,q)
            summed+=values.sum(axis=0);marked+=fraction.sum(axis=0);count+=len(rows)
            if progress is not None:
                progress(dict(velocity=(1-q/cfg['rest_freq_ghz'])*C,mean=summed/count,rfi_fraction=marked/count,used=count,total=total,target=len(ids)))
        return dict(velocity=(1-q/cfg['rest_freq_ghz'])*C,mean=summed/count,rfi_fraction=marked/count,used=count,total=total)
