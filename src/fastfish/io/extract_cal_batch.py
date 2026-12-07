"""Extract OFF/ON from raw PSRFITS using the CRAFTS high-cadence timing convention."""
import argparse
from datetime import datetime, timezone, timedelta
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

from astropy.io import fits


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    pending = path.with_name(path.name + '.tmp')
    pending.write_text(json.dumps(value, indent=2, ensure_ascii=False) + '\n')
    pending.replace(path)


def scan_names(project):
    """Identify scans from the upstream SCI and telemetry, not extracted CAL."""
    project = Path(project)
    names = {p.name for p in (project / 'org_spec').glob('*') if p.is_dir()}
    for p in (project / 'feed_info').glob('*.xlsx'):
        names.add(re.sub(r'_\d{4}_\d{2}_\d{2}.*$', '', p.stem))
    return sorted(names)


def discover(inputs):
    found = set()
    visited = set()
    for value in inputs:
        source = Path(value).expanduser().resolve()
        if not source.exists():
            raise ValueError('Input does not exist: ' + str(source))
        if source.is_file():
            found.add(source)
            continue
        for folder, dirs, files in os.walk(str(source), followlinks=True):
            real = Path(folder).resolve()
            if real in visited:
                dirs[:] = []
                continue
            visited.add(real)
            dirs[:] = sorted(d for d in dirs if d not in ('org_cal', 'fish_runs', '.git') and not d.startswith('.'))
            for name in files:
                if name.lower().endswith('.fits') and not name.startswith('._'):
                    found.add((Path(folder) / name).resolve())
    return sorted(found)


def identify(path, project, scans, override=None):
    path = Path(path)
    with fits.open(str(path), memmap=True, lazy_load_hdus=True) as h:
        if len(h) < 2:
            return None
        primary, table = h[0].header, h[1]
        keys = ('STT_IMJD', 'STT_SMJD', 'STT_OFFS')
        if not all(k in primary for k in keys) or not all(k in table.header for k in ('TBIN', 'NSBLK')):
            return None
        if not isinstance(table, fits.BinTableHDU) or 'DATA' not in table.columns.names:
            return None
        if path.suffix.lower() != '.fits':
            raise ValueError('Expected an uncompressed .fits PSRFITS input: ' + str(path))
        beam = re.search(r'-(M\d{2})_', path.stem)
        if not beam or not 1 <= int(beam.group(1)[1:]) <= 19:
            raise ValueError('Cannot identify M01..M19 from raw filename: ' + path.name)
        if override:
            scan = override
        else:
            candidates = [s for s in scans if path.stem.startswith((s + '_', s + '-')) or s in path.parts]
            if len(candidates) != 1:
                raise ValueError('Cannot uniquely match SCI/telemetry scan for ' + path.name + '; select this scan with --scan NAME')
            scan = candidates[0]
        if scan in ('.', '..') or Path(scan).name != scan or '/' in scan or '\\' in scan:
            raise ValueError('Invalid scan name')
        dimensions = [int(x) for x in re.findall(r'\d+', table.columns['DATA'].dim or '')]
        if len(dimensions) != 4 or dimensions[0] != 1 or dimensions[2] not in (2, 4) or dimensions[3] != int(table.header['NSBLK']):
            raise ValueError('PSRFITS DATA layout is incompatible with the high-cadence extractor: ' + path.name)
        rows = int(table.header['NAXIS2'])
        if rows < 1 or float(table.header['TBIN']) <= 0:
            raise ValueError('Invalid subintegration count or duration: ' + path.name)
        # The legacy implementation's ceil/padding branch is reliable for these
        # observed layouts only. Reject a 4k+2-row tail rather than silently
        # changing OFF/ON grouping or its numerical implementation.
        if rows % 4 == 2:
            raise ValueError('Legacy CRAFTS grouping needs review for this 4k+2-subintegration tail: ' + path.name)
        required = {'DAT_OFFS', 'DAT_SCL', 'DAT_WTS', 'DAT_FREQ'}
        if not required.issubset(table.columns.names):
            raise ValueError('Missing PSRFITS calibration metadata columns: ' + path.name)
        start = datetime(1858, 11, 17, tzinfo=timezone.utc) + timedelta(days=int(primary['STT_IMJD']), seconds=float(primary['STT_SMJD']) + float(primary['STT_OFFS']))
        name = path.stem + '_' + start.strftime('%y%m%d_%H%M%S') + '_cal.fits'
        target = Path(project) / 'org_cal' / scan / beam.group(1) / name
        info = path.stat()
        return dict(source=str(path), scan=scan, beam=beam.group(1), output=str(target),
                    source_bytes=info.st_size, source_mtime_ns=info.st_mtime_ns,
                    expected_rows=(rows + 1) // 2, polarizations=dimensions[2], channels=dimensions[1])


def plan(inputs, project, scan=None, beams=None):
    project = Path(project).expanduser().resolve()
    scans = scan_names(project)
    records = []
    ignored = 0
    for path in discover(inputs):
        record = identify(path, project, scans, scan)
        if record is None:
            ignored += 1
        elif not beams or record['beam'] in beams:
            records.append(record)
    if not records:
        raise ValueError('No matching raw PSRFITS found for the high-cadence extractor')
    destinations = [r['output'] for r in records]
    if len(set(destinations)) != len(destinations):
        raise ValueError('Multiple raw files would produce the same CAL path')
    return dict(project=str(project), files=records, ignored_non_PSR_FITS=ignored,
                cal_backend='psrfits', cal_timing='crafts_high_cadence')


def extract_batch(planning):
    from fastfish.io import extract_crafts_cal
    state = Path(planning['project']) / 'fish_runs' / 'cal_extract'
    state.mkdir(parents=True, exist_ok=True)
    implementation = digest(Path(extract_crafts_cal.__file__))
    summary = dict(planning, completed=0, reused=0, state='running')
    with (state / '.batch.lock').open('a+') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError('CAL extraction is already running in this project')
        write_json(state / 'manifest.json', summary)
        try:
            for record in planning['files']:
                source = Path(record['source'])
                now = source.stat()
                if (now.st_size, now.st_mtime_ns) != (record['source_bytes'], record['source_mtime_ns']):
                    raise ValueError('Input changed after planning: ' + str(source))
                identity = dict(record, extractor_sha256=implementation)
                key = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
                receipt = state / 'receipts' / (key + '.json')
                target = Path(record['output'])
                if target.exists():
                    saved = json.loads(receipt.read_text()) if receipt.exists() else {}
                    if saved.get('input') == identity and saved.get('output_sha256') == digest(target):
                        summary['reused'] += 1
                        print('REUSED', target, flush=True)
                        continue
                    raise ValueError('Existing output has no matching verified receipt: ' + str(target))
                log = state / 'logs' / (key + '.log')
                log.parent.mkdir(exist_ok=True)
                with tempfile.TemporaryDirectory(prefix='raw-', dir=str(state)) as temporary:
                    work = Path(temporary)
                    (work / 'HighCAL').mkdir()
                    with log.open('wb') as output:
                        result = subprocess.run([sys.executable, '-m', 'fastfish.io.extract_crafts_cal', str(source)], cwd=str(work), stdout=output, stderr=subprocess.STDOUT)
                    if result.returncode:
                        raise RuntimeError('Single-file extraction failed; inspect ' + str(log))
                    now = source.stat()
                    if (now.st_size, now.st_mtime_ns) != (record['source_bytes'], record['source_mtime_ns']):
                        raise ValueError('Input changed during extraction: ' + str(source))
                    products = list((work / 'HighCAL').glob('*.fits'))
                    if len(products) != 1 or products[0].name != target.name:
                        raise ValueError('Unexpected CAL output; inspect ' + str(log))
                    with fits.open(str(products[0]), memmap=True) as h:
                        expected = (record['expected_rows'], 2, record['polarizations'], record['channels'])
                        if len(h) != 3 or h[2].data['CAL'].shape != expected or len(h[2].data['MJD']) != expected[0]:
                            raise ValueError('Extracted CAL shape differs from planned metadata')
                    target.parent.mkdir(parents=True, exist_ok=True)
                    # Exclusive creation also works when org_cal is a different
                    # filesystem or an exFAT SSD without hard-link support.
                    created = False
                    try:
                        with target.open('xb') as output, products[0].open('rb') as data:
                            created = True
                            shutil.copyfileobj(data, output, 1024 * 1024)
                    except BaseException:
                        if created:
                            target.unlink()
                        raise
                write_json(receipt, dict(input=identity, output_sha256=digest(target), log=str(log)))
                summary['completed'] += 1
                write_json(state / 'manifest.json', summary)
                print('EXTRACTED', target, flush=True)
            summary['state'] = 'complete'
            write_json(state / 'manifest.json', summary)
        except BaseException as error:
            summary.update(state='failed', error=str(error))
            write_json(state / 'manifest.json', summary)
            raise
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog='Check CAL on/off timing and sample phase in the observation record. '
               'The scan pattern does not select a CAL extraction method.',
    )
    parser.add_argument('inputs', nargs='+', help='Raw PSRFITS directories or files')
    parser.add_argument('--project', required=True, help='Project containing org_spec and/or feed_info; org_cal is generated')
    parser.add_argument('--scan', help='Explicit scan name for these inputs')
    parser.add_argument('--beam', action='append', help='Select a feed, e.g. --beam M01; repeat for more feeds')
    parser.add_argument('--dry-run', action='store_true', help='List inputs and destinations without extracting or creating directories')
    args = parser.parse_args(argv)
    try:
        if args.beam and any(not re.fullmatch(r'M(?:0[1-9]|1[0-9])', value) for value in args.beam):
            raise ValueError('Beam must be M01..M19')
        planning = plan(args.inputs, args.project, args.scan, args.beam)
        print('CAL input: pulsar backend PSRFITS. Assumed timing: CRAFTS high cadence.')
        print('RAW PSRFITS:', len(planning['files']), '; non-PSR FITS ignored:', planning['ignored_non_PSR_FITS'])
        for record in planning['files']:
            print(record['source'], '->', record['output'])
        if not args.dry_run:
            summary = extract_batch(planning)
            print('Complete:', summary['completed'], 'extracted;', summary['reused'], 'verified existing')
        return 0
    except (ValueError, OSError, RuntimeError) as error:
        print('Error:', error, file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
