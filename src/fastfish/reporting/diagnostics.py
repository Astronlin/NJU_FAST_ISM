"""Saved-product diagnostics: no calibration or baseline fitting is performed."""
import argparse
from contextlib import ExitStack
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import textwrap
import sys

import numpy as np


def read_json(path):
    return json.loads(Path(path).read_text())


def representative_indices(dataset, count):
    """Matched M02/M18 where available; uniformly spaced scans, middle file/row."""
    scans = sorted({item['scan'] for item in dataset.files})
    pairs = []
    for scan in scans:
        feeds = sorted({item['beam'] for item in dataset.files if item['scan'] == scan})
        for feed in ([f for f in ('M02', 'M18') if f in feeds] or feeds[:1]):
            files = [i for i, item in enumerate(dataset.files) if item['scan'] == scan and item['beam'] == feed]
            file_id = files[len(files)//2]
            pairs.append(int(dataset.offsets[file_id] + len(dataset.files[file_id]['coords']['ids'])//2))
    # Preserve matched feed pairs by sampling scans before applying the hard cap.
    selected_scans = [scans[i] for i in np.unique(np.linspace(0, len(scans)-1, max(1, count//2)).astype(int))]
    selected = [i for i in pairs if dataset.files[dataset.address(i)[0]]['scan'] in selected_scans]
    return selected[:count]


def text_page(title, lines, plt):
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(.08,.94,title,fontsize=15,weight='bold',va='top')
    wrapped = []
    for line in lines:
        wrapped.extend(textwrap.wrap(str(line), width=100, break_long_words=True) or [''])
    # Long provenance records are kept in the manifest, rather than clipped here.
    if len(wrapped)>55:
        wrapped=wrapped[:54]+['Full records: diagnostic_manifest.json']
    fig.text(.08,.89,'\n'.join(wrapped),fontsize=9,va='top',linespacing=1.5)
    return fig


def resolve_stage_root(root, stage, dataset, params):
    """Use a saved source receipt only when today's inputs/settings still match."""
    from fastfish.processing.stages import stage_path, fingerprint
    current=stage_path(root,stage,dataset,params)
    if (current/'summary.json').is_file():
        return current
    candidates=[]
    for path in (Path(root)/'stages'/stage).glob('*/recipe.json'):
        recipe=read_json(path)
        source=recipe.get('source_sha256')
        if not source or not (path.parent/'summary.json').is_file():
            continue
        expected=stage_path(root,stage,dataset,params,source_sha256=source)
        summary=read_json(path.parent/'summary.json')
        if expected==path.parent and summary.get('fingerprint')==fingerprint(stage,dataset,params,source_sha256=source):
            candidates.append(path.parent)
    if len(candidates)>1:
        raise ValueError('Multiple compatible saved '+stage+' stages; select --'+stage+'-root explicitly')
    return candidates[0] if candidates else current


def export_report(session, output, samples=8, stage_roots=None):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    import scienceplots
    from pypdf import PdfReader, PdfWriter
    from astropy.io import fits
    from fastfish.processing.preview import PreviewDataset
    from fastfish.processing.stages import stage_path
    try:
        from fastfish.calibration.gain import reconstruct_calibrated
    except ModuleNotFoundError as error:
        if error.name != 'fastfish.calibration.gain': raise
        from fastfish.processing.preview import reconstruct_calibrated
    from fastfish.calibration.extracted import cal_index, extracted_band, diode_reference
    from fastfish.calibration import extracted
    if hasattr(extracted, 'temperature_interpolator'):
        temperature_interpolator=extracted.temperature_interpolator
    else:
        from scipy.interpolate import interp1d
        def temperature_interpolator(reference):
            return interp1d(reference['mjd'],reference['smoothed'],axis=0,bounds_error=True)
    try:
        from fastfish.baseline.broad import local_linear_correction
    except ImportError:
        from fastfish.processing.preview import local_linear_correction
    from fastfish.baseline.components import reconstruct_components
    from fastfish.baseline.standing_wave import evaluate_wave
    from fastfish.processing.spectral import channel_edges, overlap_rebin
    from fastfish.processing.preview import output_grid

    state = read_json(session)
    root = Path(state['root'])
    output = Path(output).resolve()
    if output.exists() and any(output.iterdir()):
        raise ValueError('Choose a new empty diagnostic output directory')
    if not 1 <= samples <= 52:
        raise ValueError('samples must be from 1 to 52')
    ds = PreviewDataset(state['config'], state['selection'], memory_mib=64)
    cfg = dict(ds.cfg, **state['params'])
    # Reconstruction only; do not allocate CUDA or alter saved fits.
    cfg['gpu'] = False
    stages = {}
    for stage in ('reference','calibration','baseline','resample','cube'):
        params = dict(state['params'])
        if stage == 'cube' and state.get('cube_cell_arcmin') is not None:
            params['cube_cell_arcmin'] = state['cube_cell_arcmin']
        stages[stage] = Path((stage_roots or {}).get(stage) or resolve_stage_root(root, stage, ds, params))
    output.mkdir(parents=True, exist_ok=True)
    manifest = dict(format='fish-diagnostics-v1', created_utc=datetime.now(timezone.utc).isoformat(),
                    session=str(Path(session).resolve()), settings=cfg, stage_roots={k:str(v) for k,v in stages.items()},
                    report_source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    explicit_stage_roots=bool(stage_roots),
                    fitting_performed=False, sampling='uniform scans; matched M02/M18 when available; middle file and row',
                    samples=[], sections=[], errors=[], limitations=[], inputs={})
    for path in (Path(state['config']),Path(state['selection'])):
        manifest['inputs'][str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
    def receipt(path):
        path=Path(path)
        st=path.stat()
        manifest['inputs'][str(path)]=dict(bytes=st.st_size,mtime_ns=st.st_mtime_ns)
    def section(name, figures):
        path=output/(name+'.pdf')
        with PdfPages(path) as pdf:
            for number, fig in enumerate(figures,1):
                fig.text(.98,.012,f'{name} | {number}',ha='right',fontsize=7)
                pdf.savefig(fig)
                plt.close(fig)
        manifest['sections'].append(dict(file=path.name,pages=len(PdfReader(path).pages)))
    def missing(stage,error):
        manifest['errors'].append(dict(stage=stage,error=str(error)))
        return text_page(stage+' - unavailable', [str(error),'No substitute fit or scientific rerun was performed.'],plt)

    with plt.style.context(['science','nature']), ExitStack() as pdf_stack:
        plt.rcParams.update({'text.usetex':False,'font.size':10,'axes.labelsize':10,'legend.fontsize':8,'savefig.bbox':None,'savefig.dpi':150})
        summaries = {}
        for stage,folder in stages.items():
            path=folder/'summary.json'
            summaries[stage]=read_json(path) if path.is_file() else {'state':'summary unavailable'}
            if path.is_file(): receipt(path)
        overview=['Saved-product diagnostic report', '',f'Selected spectra: {len(ds.ra):,}',
                  f'Scans: {len(ds.cfg["scans"])}; SCI files: {len(ds.files)}',
                  f'Representative spectra requested: {samples}',
                  'AA and BB are inspected separately. Spectra are shown as channel-centered steps.',
                  'Stored models are evaluated; calibration/baseline fits are not rerun.',
                  'Model evaluation uses the report environment; source records are retained in the manifest.',
                  'Sampled spectra do not establish uniform quality of the full survey.',
                  'Numerical gridding checks do not establish baseline truth or absolute calibration.','']
        for stage,summary in summaries.items():
            fields=[]
            for key,label in (('scan_beams','scan/feed groups'),('groups','groups'),('spectra','spectra'),('rows','rows'),('excluded_rows','excluded rows')):
                if key in summary: fields.append(f'{summary[key]:,} {label}')
            if 'seconds' in summary: fields.append(f"{summary['seconds']:.1f} s")
            if 'shape' in summary: fields.append('shape '+str(summary['shape']))
            overview += [stage+': '+('; '.join(fields) or 'summary unavailable')]
        section('00_run_overview',[text_page('FISH processing diagnostics',overview,plt)])
        fig,ax=plt.subplots(figsize=(8.27,6))
        stride=max(1,int(np.ceil(len(ds.ra)/50000)))
        for group,scan in enumerate(ds.cfg['scans']):
            take=np.flatnonzero(ds.groups[::stride]==group)*stride
            ax.scatter(ds.ra[take],ds.dec[take],s=1,rasterized=True,label=scan)
        ax.set(xlabel='RA (deg)',ylabel='Dec (deg)',title=f'Footprint: {len(ds.ra):,} selected spectra; stride {stride}')
        ax.invert_xaxis();ax.legend(loc='center left',bbox_to_anchor=(1,.5),markerscale=3,fontsize=6);fig.tight_layout()
        section('01_pointing',[fig])
        class SavedPages:
            # Write each page immediately; large runs do not retain native
            # spectral artists from every selected spectrum in memory.
            def __init__(self, name):
                self.name=name
                self.path=output/(name+'.pdf')
                self.pdf=PdfPages(self.path)
                pdf_stack.callback(self.close)
                self.count=0
            def append(self, fig):
                self.count+=1
                fig.text(.98,.012,f'{self.name} | {self.count}',ha='right',fontsize=7)
                self.pdf.savefig(fig)
                plt.close(fig)
            def close(self):
                if self.pdf is not None:
                    pdf=self.pdf
                    self.pdf=None
                    pdf.close()
            def finish(self):
                self.close()
                manifest['sections'].append(dict(file=self.path.name,pages=len(PdfReader(self.path).pages)))
        figures={key:SavedPages(key) for key in ('02_cal_reference','03_applied_gain','04_baseline','05_spectral_table')}
        for index in representative_indices(ds,samples):
            fi,ch,row=ds.address(index);ctx=ds.files[fi];local=ch*cfg['chunk_rows']+row
            stem=Path(ctx['entry']['path']).stem
            receipt(ctx['entry']['path']);receipt(ctx['coordinates'])
            label=f'{ctx["scan"]} / {ctx["beam"]} / {stem} / raw row {int(ctx["coords"]["ids"][local])}'
            manifest['samples'].append(dict(index=index,scan=ctx['scan'],beam=ctx['beam'],file=ctx['entry']['path'],selected_row=local,raw_row=int(ctx['coords']['ids'][local])))
            print('DIAGNOSTIC',label,flush=True)
            folders={k:v/ctx['scan']/ctx['beam'] for k,v in stages.items()}
            f=ds.frequency(fi);scale=ds.scales(fi)[local:local+1]
            velocity=(1-f*scale[0]/cfg['rest_freq_ghz'])*299792.458
            ref=None;pol=None;residual=None;base=None;masks=[]
            try:
                path=folders['reference']/'temperature_reference.npz';receipt(path)
                with np.load(path) as record: ref={k:record[k] for k in record.files}
                t=ctx['coords']['mjd'][local]
                ir=int(np.argmin(abs(ref['mjd']-t)))
                fig,axes=plt.subplots(2,2,figsize=(8.27,9))
                for p in range(2):
                    axes[0,p].plot(ref['mjd'],np.nanmedian(ref['smoothed'][:,p],axis=1),lw=.8)
                    axes[0,p].axvline(t,color='red',lw=.8)
                    axes[0,p].set(xlabel='UTC MJD',ylabel='Band median reference (K)',title=('AA','BB')[p])
                    if 'raw' in ref:
                        axes[1,p].step(ref['frequency_ghz']*1000,ref['raw'][ir,p],where='mid',label='Before reference time smoothing',lw=.8)
                    else:
                        axes[1,p].text(.02,.98,'Pre-smoothing reference was not saved',transform=axes[1,p].transAxes,va='top',fontsize=8)
                        note='Pre-smoothing reference arrays were not persisted; applied references are plotted, with separate acquisition CAL comparisons where available.'
                        if note not in manifest['limitations']: manifest['limitations'].append(note)
                    axes[1,p].step(ref['frequency_ghz']*1000,ref['smoothed'][ir,p],where='mid',label='Saved reference',lw=.8)
                    axes[1,p].set(xlabel='Topocentric frequency (MHz)',ylabel='Reference temperature (K)')
                    axes[1,p].legend()
                fig.suptitle(label,fontsize=9,wrap=True);fig.tight_layout(rect=(0,.02,1,.94));figures['02_cal_reference'].append(fig)
                # Acquisition-level comparison, using one actual CAL file nearest the SCI time.
                if cfg.get('extracted_cal_root') and cfg.get('tcal_path') and cfg.get('gain_method', 'sci_tsys_gain_transfer') == 'sci_tsys_gain_transfer' and not cfg.get('tsys_root'):
                    entries=cal_index(cfg['extracted_cal_root'],ctx['scan'],ctx['beam'])
                    name=min(entries,key=lambda pair:abs(pair[0]-t))[1]
                    tt,on,off,cf=extracted_band(name,float(f[0]),float(f[-1]));receipt(name)
                    delta=np.median(on.astype(float)-off.astype(float),axis=0)*1.2
                    tf,tc=diode_reference(cfg['tcal_path'],ctx['beam']);receipt(cfg['tcal_path'])
                    tc=np.array([np.interp(cf,tf,values) for values in tc])
                    fig,axes=plt.subplots(2,2,figsize=(8.27,9))
                    for p in range(2):
                        axes[0,p].step(cf*1000,delta[p]/np.median(delta[p]),where='mid',label='File-median ON-OFF x 1.2 (no frequency smoothing)')
                        axes[0,p].step(cf*1000,tc[p]/np.median(tc[p]),where='mid',label='Tcal (pipeline 16-channel smoothing)')
                        axes[0,p].set(title=('AA','BB')[p],ylabel='Median-normalized shape',xlabel='Topocentric frequency (MHz)');axes[0,p].legend(fontsize=7)
                        axes[1,p].step(cf*1000,np.median(off[:,p],axis=0),where='mid')
                        axes[1,p].set(xlabel='Topocentric frequency (MHz)',ylabel='CAL OFF counts')
                    fig.suptitle(label+'\nAcquisition diagnostic: nearest CAL file; shape normalization removes absolute scale.',fontsize=9,wrap=True)
                    fig.tight_layout(rect=(0,.02,1,.93));figures['02_cal_reference'].append(fig)
            except (ValueError,KeyError,OSError) as error: figures['02_cal_reference'].append(missing(label+' reference',error))
            try:
                path=folders['calibration']/(stem+'_calibration.npz');receipt(path)
                with np.load(path) as record: saved={k:record[k] for k in record.files}
                raw=ds.raw(fi,ch)[row:row+1]
                method=str(saved.get('gain_method','sci_tsys_gain_transfer'))
                if ref is None: raise ValueError('Saved temperature reference unavailable')
                model_cfg=dict(cfg,gain_method=method,cal_gain_model=str(saved.get('cal_gain_model','interpolate')))
                if 'frequency_scale' in saved:
                    scale=saved['frequency_scale'][local:local+1]
                    velocity=(1-f*scale[0]/cfg['rest_freq_ghz'])*299792.458
                mean_cal=saved.get('mean_cal_K')
                cal_options={'mean_cal_K':mean_cal} if mean_cal is not None else {}
                pol=reconstruct_calibrated(raw,f,saved['coefficients'][local:local+1],saved['reference_edges_ghz'],model_cfg,**cal_options)
                gain=1/reconstruct_calibrated(np.ones_like(raw),f,saved['coefficients'][local:local+1],saved['reference_edges_ghz'],model_cfg)
                fig,axes=plt.subplots(2,2,figsize=(8.27,9))
                cf=ref['frequency_ghz'];edges=channel_edges(cf);se=channel_edges(f)
                contained=(edges[:-1]>=se[0])&(edges[1:]<=se[-1]);cf=cf[contained]
                coarse,_=overlap_rebin(raw,f,cf,axis=1)
                reference=temperature_interpolator(ref)(ctx['coords']['mjd'][local:local+1])[:,:,contained]
                candidate=reference[0].T if method == 'cal_onoff_direct' else coarse[0]/reference[0].T
                masks=read_json(folders['calibration']/(stem+'_intervals.json'))[ch]['intervals']
                excluded=[((1-700/299792.458)*cfg['rest_freq_ghz'],(1+700/299792.458)*cfg['rest_freq_ghz'])]+[(a/1000,b/1000) for a,b in masks]
                if method == 'cal_onoff_direct' and model_cfg['cal_gain_model'] == 'interpolate': excluded=[]
                ce=channel_edges(cf);allowed=np.ones(len(cf),bool)
                for lo,hi in excluded: allowed &= ~((ce[:-1]<=hi)&(ce[1:]>=lo))
                for p in range(2):
                    axes[0,p].plot(f*1000,gain[0,:,p],color='red',label='Applied gain from saved coefficients')
                    axes[0,p].plot(cf[allowed]*1000,candidate[allowed,p],'.',ms=3,label='Eligible candidate (clipping membership not saved)')
                    axes[0,p].plot(cf[~allowed]*1000,candidate[~allowed,p],'x',ms=3,color='gray',label='HI/RFI excluded')
                    axes[0,p].set(title=('AA','BB')[p],xlabel='Topocentric frequency (MHz)',ylabel='Gain (counts/K)');axes[0,p].legend(fontsize=7)
                    fitted=np.interp(cf,f,gain[0,:,p]);difference=100*(candidate[:,p]/fitted-1)
                    axes[1,p].plot(cf[allowed]*1000,difference[allowed],'.',ms=3)
                    axes[1,p].axhline(0,color='gray',lw=.7);axes[1,p].set(xlabel='Topocentric frequency (MHz)',ylabel='Eligible candidate / applied - 1 (%)')
                fig.suptitle(label+'\n'+method+' / '+model_cfg['cal_gain_model']+'; original final sigma-clipping membership is unavailable.',fontsize=9,wrap=True)
                fig.tight_layout(rect=(0,.02,1,.93));figures['03_applied_gain'].append(fig)
            except (ValueError,KeyError,OSError,TypeError) as error: figures['03_applied_gain'].append(missing(label+' gain',error))
            try:
                if pol is None: raise ValueError('Saved calibration unavailable')
                path=folders['baseline']/(stem+'_baseline.npz');receipt(path)
                with np.load(path) as record: base={k:record[k] for k in record.files}
                fig,axes=plt.subplots(2,2,figsize=(8.27,9))
                if 'component_records_json' in base:
                    records=json.loads(str(base['component_records_json'][ch]))
                    corrected,_=reconstruct_components(pol,f,scale,cfg,records,rows=slice(row,row+1))
                else:
                    corrected=pol.copy()
                    for p in range(2):
                        gc=base['global_coeff'][local,p];phase=2*np.pi*(f-f.mean())*1000/base['period_MHz'][ch,p]
                        broad=gc[0]+gc[1]*np.cos(phase)+gc[2]*np.sin(phase)
                        loc=local_linear_correction(base['local_coeff'][local:local+1,p],velocity[None],cfg['local_fit_kms'])[0]
                        corrected[0,:,p]-=broad+loc
                        if 'wave_coeff' in base:
                            corrected[0,:,p]-=evaluate_wave(base['wave_coeff'][local:local+1,p],base['wave_period_MHz'][ch,p],f,velocity[None],cfg['local_fit_kms'])[0]
                residual=corrected.mean(axis=2)
                quality=bool(base.get('row_valid',np.ones(len(ctx['coords']['ids']),bool))[local])
                mask_path=folders['baseline']/(stem+'_intervals.json')
                baseline_intervals=read_json(mask_path)[ch]['intervals'] if mask_path.is_file() else masks
                anchor=(np.abs(velocity)>cfg['protect_kms']) & (np.abs(velocity)<cfg['local_fit_kms'])
                for lo,hi in baseline_intervals:
                    anchor &= ~((f*1000>=lo)&(f*1000<=hi))
                metrics=[]
                for p in range(2):
                    values=corrected[0,anchor,p]
                    scatter=float(np.sqrt(np.nanmean((values-np.nanmedian(values))**2)))
                    left=corrected[0,anchor & (velocity<0),p];right=corrected[0,anchor & (velocity>0),p]
                    wing_difference=float(np.nanmean(left)-np.nanmean(right))
                    metrics.append(dict(polarization=('AA','BB')[p],anchor_RMS_K=scatter,blue_minus_red_anchor_mean_K=wing_difference))
                    axes[0,p].step(velocity,pol[0,:,p],where='mid',lw=.7,label='Calibrated')
                    axes[0,p].plot(velocity,pol[0,:,p]-corrected[0,:,p],lw=1,label='Total saved baseline / ripple')
                    axes[0,p].set(title=('AA','BB')[p],xlabel='LSRK velocity (km/s)',ylabel='Temperature (K)');axes[0,p].legend()
                    axes[1,p].step(velocity,corrected[0,:,p],where='mid',lw=.5,color='gray',alpha=.18,rasterized=True,label='Native channels')
                    display_bin=128
                    stop=len(f)//display_bin*display_bin
                    display_velocity=velocity[:stop].reshape(-1,display_bin).mean(axis=1)
                    display_temperature=corrected[0,:stop,p].reshape(-1,display_bin).mean(axis=1)
                    display_anchor=anchor[:stop].reshape(-1,display_bin).all(axis=1)
                    display_values=display_temperature[display_anchor]
                    display_center=float(np.nanmedian(display_values))
                    display_rms=float(np.sqrt(np.nanmean((display_values-display_center)**2)))
                    metrics[-1].update(display_bin_channels=display_bin,display_anchor_RMS_K=display_rms)
                    axes[1,p].step(display_velocity,display_temperature,where='mid',lw=.9,color='red',label='128-channel means (display only)')
                    if np.isfinite(display_rms) and display_rms>0:
                        axes[1,p].set_ylim(display_center-5*display_rms,display_center+5*display_rms)
                    axes[1,p].legend(fontsize=7,loc='upper right')
                    axes[1,p].set(xlim=(-1500,1500),xlabel='LSRK velocity (km/s)',ylabel='Baseline-subtracted (K)')
                    axes[1,p].axvspan(-cfg['protect_kms'],cfg['protect_kms'],color='gray',alpha=.15)
                    axes[1,p].set_title(f'Native RMS {scatter:.3g} K; 128-ch RMS {display_rms:.3g} K\nBlue-red {wing_difference:.3g} K; HI/native peaks may clip',fontsize=8)
                    for lo,hi in baseline_intervals:
                        bounds=(1-np.array([lo,hi])/1000*scale[0]/cfg['rest_freq_ghz'])*299792.458
                        axes[1,p].axvspan(min(bounds),max(bounds),color='red',alpha=.12)
                manifest['samples'][-1]['baseline_metrics']=metrics
                fig.suptitle(label+f'\nAccepted for gridding: {quality}. Gray: protected HI. No baseline refit.',fontsize=9,wrap=True)
                fig.tight_layout(rect=(0,.02,1,.93));figures['04_baseline'].append(fig)
            except (ValueError,KeyError,OSError,TypeError) as error: figures['04_baseline'].append(missing(label+' baseline',error))
            try:
                path=folders['resample']/(stem+'_data.npy');receipt(path)
                coords_path=folders['resample']/(stem+'_coordinates.npz')
                if coords_path.is_file():
                    with np.load(coords_path) as coordinates: ids=coordinates['ids'];positions=np.flatnonzero(ids==ctx['coords']['ids'][local])
                    if not len(positions): raise ValueError('Selected row was excluded from saved table; no replacement sampled')
                    table_row=int(positions[0])
                else: table_row=local
                table=np.load(path,mmap_mode='r')[table_row]
                q=output_grid(cfg);v=(1-q/cfg['rest_freq_ghz'])*299792.458
                fig,ax=plt.subplots(figsize=(8.27,6))
                if residual is not None: ax.step(velocity,residual[0],where='mid',lw=.6,alpha=.6,label='Reconstructed native (AA+BB)/2')
                ax.step(v,table,where='mid',lw=.9,label='Saved spectral table')
                ax.set(xlim=(v.min(),v.max()),xlabel='LSRK velocity (km/s)',ylabel='Temperature (K)',title='Resampled spectrum')
                ax.legend();fig.suptitle(label,fontsize=9,wrap=True);fig.tight_layout(rect=(0,.02,1,.94));figures['05_spectral_table'].append(fig)
            except (ValueError,KeyError,OSError,TypeError) as error: figures['05_spectral_table'].append(missing(label+' table',error))
        for pages in figures.values(): pages.finish()
        cube=stages['cube'];pages=[]
        lines=['Saved validation records:']
        for name in ('validation.json','exact_validation.json'):
            path=cube/name
            if path.is_file(): receipt(path);lines+=[name,json.dumps(read_json(path),indent=2)]
            else: lines += [name+': unavailable / not performed']
        lines+=['','Arithmetic checks are not a certification of baseline or absolute calibration.']
        pages.append(text_page('Cube validation',lines,plt))
        products=sorted(cube.glob('*_cube.fits'))
        if len(products)==1:
            path=products[0];receipt(path)
            with fits.open(path,memmap=True) as hdus:
                array=hdus[0].data;header=hdus[0].header
                channels=[0,len(array)//2,len(array)-1]
                fig,axes=plt.subplots(2,2,figsize=(8.27,9))
                for ax,channel in zip(axes.flat,channels):
                    plane=np.array(array[channel])
                    freq=header['CRVAL3']+(channel+1-header['CRPIX3'])*header['CDELT3']
                    v=(1-freq/header['RESTFRQ'])*299792.458
                    im=ax.imshow(plane,origin='lower',aspect='auto');fig.colorbar(im,ax=ax,label='K')
                    ax.set(title=f'Channel {channel}; v={v:.2f} km/s',xlabel='Pixel x',ylabel='Pixel y')
                width=min(32,len(array)//2)
                wing=[]
                for band in (array[:width],array[-width:]):
                    valid=np.isfinite(band);count=valid.sum(axis=0)
                    wing.append(np.divide(np.nansum(band,axis=0),count,out=np.full(count.shape,np.nan),where=count>0))
                im=axes[1,1].imshow(wing[0]-wing[1],origin='lower',aspect='auto',cmap='RdBu_r')
                fig.colorbar(im,ax=axes[1,1],label='K')
                axes[1,1].set(title=f'First minus last {width} channels',xlabel='Pixel x',ylabel='Pixel y')
                fig.suptitle('Saved cube: channel maps and edge-band difference\nEdge bands may contain sky signal; this is not a noise estimate.',fontsize=10)
                fig.tight_layout(rect=(0,.02,1,.93));pages.append(fig)
        else:
            pages.append(missing('Science cube','Expected exactly one *_cube.fits in the selected stage directory'))
        for filename in ('coverage.fits','rfi_contribution_fraction.fits','baseline_sensitivity_missing_fraction.fits'):
            path=cube/filename
            if not path.exists(): pages.append(missing(filename,'Saved product unavailable'));continue
            receipt(path)
            with fits.open(path,memmap=True) as hdus:
                array=hdus[0].data
                plane=array[len(array)//2] if array.ndim==3 else array
                stride=max(1,int(np.ceil(max(plane.shape)/1024)))
                image=np.array(plane[::stride,::stride])
            fig,ax=plt.subplots(figsize=(8.27,6));im=ax.imshow(image,origin='lower',aspect='auto');fig.colorbar(im,ax=ax,label=filename)
            ax.set(title=filename+' (middle channel if 3D)',xlabel=f'Pixel x / {stride}',ylabel=f'Pixel y / {stride}');fig.tight_layout();pages.append(fig)
        section('06_cube_quality',pages)
        section('07_report_scope',[text_page('Report scope and missing diagnostics',[
            f'Representative spectra: {len(manifest["samples"])} of {len(ds.ra):,}.',
            f'Unavailable diagnostic items: {len(manifest["errors"])}.',
            'Separate PDFs preserve processing order; combined report contains the same pages.',
            'No all-spectrum baseline-truth, flux-scale, or RFI-free claim is made.',
            'Full provenance and missing-item messages: diagnostic_manifest.json',
            *manifest['limitations'],
            *[entry['stage']+': '+entry['error'] for entry in manifest['errors']]],plt)])
    # Keep a small physical border without scaling fonts or scientific axes.
    for item in manifest['sections']:
        target=output/item['file']
        bordered=target.with_suffix('.bordered.pdf')
        add_pdf_margin(target,bordered)
        bordered.replace(target)
    manifest['page_margin_pt']=12
    writer=PdfWriter()
    for item in manifest['sections']:
        writer.append(str(output/item['file']))
    with (output/'diagnostic_report.pdf').open('wb') as file: writer.write(file)
    manifest['report_pages']=len(PdfReader(output/'diagnostic_report.pdf').pages)
    (output/'diagnostic_manifest.json').write_text(json.dumps(manifest,indent=2,default=str)+'\n')
    print('REPORT',output/'diagnostic_report.pdf',manifest['report_pages'],'pages',len(manifest['errors']),'unavailable items',flush=True)
    return manifest


def add_pdf_margin(source, output, points=12):
    """Preserve native-scale vector content while making page-edge labels safe."""
    from pypdf import PdfReader, PdfWriter, Transformation
    from pypdf.generic import RectangleObject
    output=Path(output)
    if output.exists(): raise ValueError('Margin output already exists')
    writer=PdfWriter()
    for page in PdfReader(source).pages:
        width,height=float(page.mediabox.width),float(page.mediabox.height)
        bounds=RectangleObject([-points,-points,width+points,height+points])
        page.mediabox=bounds
        page.cropbox=RectangleObject(bounds)
        target=writer.add_blank_page(width=width+2*points,height=height+2*points)
        target.merge_transformed_page(page,Transformation().translate(points,points))
    with output.open('wb') as stream: writer.write(stream)


def merge_pdfs(paths, output):
    """Compose existing PDFs in explicit order, without reading observation data."""
    from pypdf import PdfReader, PdfWriter
    output=Path(output).resolve()
    if output.exists():
        raise ValueError('Merged output already exists; choose a new file')
    writer=PdfWriter()
    receipt=[]
    for value in paths:
        path=Path(value).resolve()
        pages=len(PdfReader(path).pages)
        if not pages: raise ValueError('Empty diagnostic PDF: '+str(path))
        receipt.append(dict(file=str(path),pages=pages,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        writer.append(str(path))
    if not receipt: raise ValueError('Choose at least one PDF')
    with output.open('wb') as stream: writer.write(stream)
    return dict(output=str(output),pages=len(PdfReader(output).pages),sources=receipt)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    if sys.argv[1:2] == ['merge']:
        parser.add_argument('command', choices=['merge'])
        parser.add_argument('output')
        parser.add_argument('inputs', nargs='+')
        args=parser.parse_args()
        print(json.dumps(merge_pdfs(args.inputs,args.output),indent=2))
        return
    parser.add_argument('session')
    parser.add_argument('--output',required=True)
    parser.add_argument('--samples',type=int,default=8)
    for stage in ('reference','calibration','baseline','resample','cube'):
        parser.add_argument('--'+stage+'-root')
    args=parser.parse_args()
    stages={stage:getattr(args,stage+'_root') for stage in ('reference','calibration','baseline','resample','cube') if getattr(args,stage+'_root')}
    export_report(args.session,args.output,args.samples,stages)

if __name__=='__main__': main()
