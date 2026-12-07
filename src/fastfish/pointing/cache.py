"""Validated, immutable coordinate products shared across project sessions."""
from fastfish._paths import PACKAGE_ROOT
from pathlib import Path
import hashlib,json,os,tempfile


def digest(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()


def context(project,sheets):
    import astropy,numpy,erfa
    paths={'xyz2celestial.py': 'pointing/coordinates.py', 'project_input.py': 'io/project_input.py', 'telemetry_fast.py': 'pointing/telemetry.py', 'fits_stream.py': 'io/fits_stream.py', 'time_tables.py': 'pointing/time_tables.py', 'iers_b.fits': 'data/iers_b.fits'}
    sources={name:digest(PACKAGE_ROOT/path) for name,path in paths.items()}
    leap=Path.home()/'.astropy/Leap_Second.dat'
    return dict(schema=1,project=str(Path(project).resolve()),code=sources,
        versions=dict(astropy=astropy.__version__,numpy=numpy.__version__,erfa=erfa.__version__),
        leap_seconds_sha256=digest(leap) if leap.is_file() else None,
        telemetry={scan:dict(path=str(Path(p).resolve()),sha256=digest(p)) for scan,p in sheets.items()})


def candidate(project,scan,beam,entry,common,*,full_cabin=None):
    path=Path(entry['path']).resolve();stat=path.stat()
    signature=dict(schema=common['schema'],project=common['project'],code=common['code'],versions=common['versions'],leap_seconds_sha256=common['leap_seconds_sha256'],telemetry=common['telemetry'][scan],scan=scan,beam=beam,
        science=dict(path=str(path),size=stat.st_size,mtime_ns=stat.st_mtime_ns,ctime_ns=stat.st_ctime_ns,metadata=dict(entry,path=str(path))))
    if full_cabin is not None:
        signature['full_cabin'] = full_cabin
    key=hashlib.sha256(json.dumps(signature,sort_keys=True).encode()).hexdigest()
    folder=Path(project)/'fish_runs'/'cache'/'coordinates'/key[:2]
    return dict(path=str(folder/(key+'.npz')),manifest=str(folder/(key+'.json')),signature=signature)


def lookup(cache):
    from fastfish.pointing.coordinates import CABIN_POSE, SPHERICAL_LEGACY, SPHERICAL_POSE

    try:
        path = Path(cache['path'])
        record = json.loads(Path(cache['manifest']).read_text())
        if record['signature'] != cache['signature'] or digest(path) != record['sha256']:
            return None
        rows = cache['signature']['science']['metadata']['rows']
        kept, excluded = record['kept'], record['excluded']
        model = record['pointing_model']
        if not isinstance(kept, int) or not 0 <= kept <= rows or excluded != rows-kept:
            return None
        full_cabin = cache['signature'].get('full_cabin')
        allowed = {None: (CABIN_POSE, SPHERICAL_LEGACY), True: (CABIN_POSE,),
                   False: (SPHERICAL_POSE, SPHERICAL_LEGACY)}
        if model not in allowed[full_cabin]:
            return None
        return dict(coordinates=str(path), kept=kept, excluded=excluded,
                    pointing_model=model, cached=True, peak_rss_kib=0)
    except (OSError, ValueError, KeyError):
        return None


def publish(cache,source,kept,excluded,pointing_model):
    import shutil
    path=Path(cache['path']);path.parent.mkdir(parents=True,exist_ok=True)
    fd,temp=tempfile.mkstemp(prefix='.coordinates-',dir=str(path.parent));os.close(fd)
    try:
        shutil.copyfile(source,temp);checksum=digest(temp);os.replace(temp,str(path))
    finally:
        if os.path.exists(temp):os.unlink(temp)
    manifest=dict(signature=cache['signature'],sha256=checksum,kept=kept,excluded=excluded,pointing_model=pointing_model)
    fd,temp=tempfile.mkstemp(prefix='.manifest-',dir=str(path.parent))
    try:
        with os.fdopen(fd,'w') as f:json.dump(manifest,f,sort_keys=True)
        os.replace(temp,cache['manifest'])
    finally:
        if os.path.exists(temp):os.unlink(temp)
