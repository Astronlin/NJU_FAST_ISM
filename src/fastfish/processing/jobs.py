"""Publish, inspect and stop stage jobs for the shell and viewers."""
import fcntl
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

from fastfish.processing.pipeline import dump, read, source_hash
from fastfish.processing.settings import STAGE_DEPENDENCIES
from fastfish.processing.stages import cube_table_path, stage_path


STAGE_WORKER = 'fastfish.processing.stages'
STAGE_COMMANDS = {
    'reference': 'tsyscal run',
    'calibration': 'applycal run',
    'baseline': 'baseline run',
    'resample': 'table run',
    'cube': 'xy_map run',
}


def owned_process(pid, module, identity):
    """Check the command and recipe before acting on a persisted PID."""
    try:
        path = Path('/proc') / str(int(pid)) / 'cmdline'
        if path.is_file():
            command = path.read_bytes().replace(bytes(1), b' ').decode(errors='replace')
        elif sys.platform != 'linux':
            command = subprocess.check_output(
                ['/bin/ps', '-p', str(int(pid)), '-o', 'args='], text=True, timeout=5
            )
        else:
            return False
    except (OSError, ValueError, TypeError, subprocess.SubprocessError):
        return False
    return module in command and str(identity) in command


def active_job(root):
    path = Path(root) / 'active_job.json'
    return read(path) if path.is_file() else None


def job_running(root, job, process=None):
    if process is not None and process.pid == job['pid']:
        return process.poll() is None
    return owned_process(job['pid'], STAGE_WORKER, Path(root) / 'jobs')


def job_output(root, job, dataset):
    if job.get('output'):
        return Path(job['output'])
    recipe = read(job['recipe'])
    return stage_path(root, job['stage'], dataset, recipe['params'])


def stage_complete(root, folder, require_current_status=False):
    """Match completion to the requested output and require requested validation."""
    folder = Path(folder)
    if not (folder / 'summary.json').is_file():
        return False
    status_path = Path(root) / 'status.json'
    status = read(status_path) if status_path.is_file() else {}
    current = status.get('output') == str(folder)
    if (current and status.get('state') != 'complete') or (require_current_status and not current):
        return False
    recipe_path = folder / 'recipe.json'
    recipe = read(recipe_path) if recipe_path.is_file() else {}
    if recipe.get('validate', False):
        validation = folder / 'validation.json'
        return validation.is_file() and read(validation).get('passed') is True
    return True


def job_snapshot(root, job, folder, process=None):
    """Read status for the supplied job, without loading spectral data."""
    folder = Path(folder)
    running = job_running(root, job, process)
    result = dict(stage=job['stage'], running=running, log=job['log'], path=str(folder))
    status_path = Path(root) / 'status.json'
    status = read(status_path) if status_path.is_file() else {}
    if status.get('output') == str(folder):
        for key in ('state', 'phase', 'completed', 'total', 'error'):
            if key in status:
                result[key] = status[key]
    progress = folder / 'grid_progress.json'
    if running and result.get('phase') == 'scan gridding' and progress.is_file():
        grid = read(progress)
        result.update(completed=grid['completed_blocks'], total=grid['total_blocks'])
    if not running:
        result['complete'] = stage_complete(root, folder, require_current_status=True)
        validation = folder / 'validation.json'
        if result['complete'] and job['stage'] == 'cube' and validation.is_file():
            result['validation'] = read(validation)
    return result


def launch_stage(root, stage, dataset, params, *, validate=False, teaching=False, before_start=None, previous_process=None):
    """Freeze one recipe and launch its worker under the run directory lock."""
    if stage not in STAGE_COMMANDS:
        raise ValueError('Unknown processing stage: ' + stage)
    if dataset.cfg.get('preview_only'):
        raise ValueError('This compact teaching session supports previews only. Use a full observation project for batch reduction.')
    root = Path(root)
    dependency = STAGE_DEPENDENCIES.get(stage)
    if stage == 'cube':
        if dataset.cfg.get('omit_gridding') and not teaching:
            raise ValueError('Gridding is disabled in this observation configuration.')
        cube_table_path(root, dataset, params)
    elif dependency and not stage_complete(root, stage_path(root, dependency, dataset, params)):
        raise ValueError('Complete ' + STAGE_COMMANDS[dependency] + ' first with these settings')

    root.mkdir(parents=True, exist_ok=True)
    with (root / '.launch.lock').open('a+') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        previous = active_job(root)
        if previous and job_running(root, previous, previous_process):
            raise ValueError('A job is already running; use status or wait')
        if before_start is not None:
            before_start()

        jobs = root / 'jobs'
        jobs.mkdir(exist_ok=True)
        key = str(time.time_ns())
        recipe, log = jobs / (key + '.json'), jobs / (key + '.log')
        source = source_hash()
        folder = stage_path(root, stage, dataset, params, source_sha256=source)
        dump(recipe, dict(
            config=str(dataset.config_path), selection=str(dataset.selection_path),
            root=str(root), stage=stage, params=params, source_sha256=source,
            catalog_sha256=dataset.catalog_sha256, validate=validate, teaching_example=teaching,
        ))
        dump(root / 'status.json', dict(stage=stage, state='queued', output=str(folder)))
        try:
            with log.open('ab') as stream:
                process = subprocess.Popen(
                    [sys.executable, '-m', STAGE_WORKER, '--recipe', str(recipe)],
                    stdout=stream, stderr=subprocess.STDOUT, start_new_session=True,
                    env=dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1'),
                )
        except OSError as exc:
            dump(root / 'status.json', dict(stage=stage, state='failed', output=str(folder), error=str(exc)))
            raise
        job = dict(pid=process.pid, stage=stage, recipe=str(recipe), log=str(log), output=str(folder))
        dump(root / 'active_job.json', job)
        return job, process


def stop_stage(root, process=None):
    job = active_job(root)
    if job is None or not job_running(root, job, process):
        return False
    try:
        os.killpg(job['pid'], signal.SIGTERM)
    except ProcessLookupError:
        return False
    return True
