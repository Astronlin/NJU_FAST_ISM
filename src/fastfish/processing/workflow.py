"""Structured viewer requests backed by the same commands as the FISH shell."""
import contextlib
import hashlib
import io
import json
from pathlib import Path
import shlex

from fastfish.commands.shell import owned_process, stage_complete, validate_params
from fastfish.processing.pipeline import read
from fastfish.processing.session import is_teaching_example, read_session, write_session
from fastfish.processing.stages import TEACHING_CUBE_NAME, stage_path


STAGE_COMMANDS = {
    'reference': 'tsyscal run',
    'calibration': 'applycal run',
    'baseline': 'baseline run',
    'resample': 'table run',
    'cube': 'xy_map run',
}

STAGE_PARAMS = {
    'reference': ('n_t_cal', 'n_t_apply', 'gpu'),
    'calibration': ('n_t_cal', 'n_t_apply', 'gpu'),
    'baseline': ('baseline', 'baseline_components', 'protect_kms',
                 'baseline_exclusions_kms', 'gpu'),
    'resample': ('spectral_mode', 'n_b', 'n_g', 'native_fwhm_chan', 'velocity_range_kms', 'gpu'),
    'cube': ('gpu',),
}


def setting_command(key, value):
    return 'set ' + key + ' ' + json.dumps(value, ensure_ascii=False)


def stage_command(stage, cell=None, validate=True):
    command = STAGE_COMMANDS[stage]
    if stage == 'cube':
        if validate:
            command += ' --validate'
        if cell is not None:
            command += ' --cell-arcmin ' + str(cell)
    return command


def invoke(shell, command):
    shell.onecmd(command)
    if shell.last_error:
        raise ValueError(shell.last_error)


def job_info(shell):
    state = shell._state()
    root = Path(state['root'])
    active_path, status_path = root/'active_job.json', root/'status.json'
    active = read(active_path) if active_path.is_file() else {}
    if not active:
        return {}
    running = owned_process(active['pid'], 'fastfish.native_stages', root/'jobs')
    status = read(status_path) if status_path.is_file() else {}
    if active.get('output'):
        folder = Path(active['output'])
    else:
        recipe = read(active['recipe'])
        folder = stage_path(root, active['stage'], shell._data(), recipe['params'])
    result = {'stage': active['stage'], 'running': running, 'log': active['log'], 'path': str(folder)}
    if status.get('output') == str(folder):
        result.update({key: status[key] for key in ('phase', 'completed', 'total', 'error') if key in status})
    if running and result.get('phase') == 'scan gridding':
        progress = folder / 'grid_progress.json'
        if progress.is_file():
            values = read(progress)
            result.update(completed=values['completed_blocks'], total=values['total_blocks'])
    if not running:
        result['complete'] = stage_complete(root, folder, require_current_status=True)
        if result['complete'] and active['stage'] == 'cube':
            validation = folder / 'validation.json'
            if validation.is_file():
                result['validation'] = read(validation)
        if result['complete'] and active['stage'] == 'resample':
            manifest = root/'table_manifest.json'
            if not manifest.is_file() or read(manifest).get('stage') != str(folder):
                shell._finish_table()
    return result


def cube_image(shell, channel):
    """Read a bounded display slice of the current completed cube on the data host."""
    import math
    import numpy as np
    from astropy.io import fits

    state = shell._state()
    cfg = shell._cfg()
    teaching = is_teaching_example(state)
    if state.get('pointing_pending') or (cfg.get('omit_gridding') and not teaching):
        raise ValueError('Prepare a session with gridding enabled before previewing a cube')
    params = dict(state['params'], cube_cell_arcmin=state.get('cube_cell_arcmin'))
    root = Path(state['root'])
    folder = stage_path(root, 'cube', shell._data(), params)
    active = job_info(shell)
    if (active.get('running') and active.get('path') == str(folder)) or not stage_complete(root, folder):
        raise ValueError('Complete the current cube before opening its channel maps')
    name = TEACHING_CUBE_NAME if teaching else cfg['name']
    product = folder/(name+'_cube.fits')
    with fits.open(product, memmap=True) as hdus:
        cube = hdus[0]
        count, ny, nx = cube.data.shape
        if not 0 <= channel < count:
            raise ValueError(f'Channel must be from 0 to {count - 1}')
        step = max(1, math.ceil(max(ny, nx) / 512))
        data = np.array(cube.data[channel, ::step, ::step], dtype=np.float32)
        h = cube.header
        freq = h['CRVAL3'] + (channel + 1 - h['CRPIX3']) * h['CDELT3']
        velocity = (1 - freq / h['RESTFRQ']) * 299792.458
    return {'channel': channel, 'channels': count, 'velocity_kms': velocity,
            'stride': step, 'shape': [ny, nx], 'path': str(product)}, {'cube_channel': data}


def extract_cal(request):
    from fastfish.io.extract_cal_batch import plan, extract_batch
    import re
    beams = request.get('beams') or None
    if beams and any(not re.fullmatch(r'M(?:0[1-9]|1[0-9])', beam) for beam in beams):
        raise ValueError('Beam must be M01 through M19')
    planned = plan(request['inputs'], request['project'], request.get('scan') or None, beams)
    result = {'files': len(planned['files']), 'ignored': planned['ignored_non_PSR_FITS'],
              'examples': [f"{row['source']} → {row['output']}" for row in planned['files'][:12]]}
    if not request.get('dry_run', True):
        result.update(extract_batch(planned))
    return result


def settings_token(state, cfg):
    # Selecting a spectrum changes the revision, while leaving processing settings intact.
    controls = {key: state.get(key) for key in ('config', 'selection', 'root', 'params',
                                                'pointing_pending', 'cube_cell_arcmin')}
    payload = json.dumps([controls, cfg], sort_keys=True).encode()
    return hashlib.sha256(payload).hexdigest()


def workflow_request(path, request, shell):
    """Execute only supported actions; the displayed command text is never evaluated."""
    action = request['op'][len('workflow_'):]
    shell.path = Path(path).expanduser().resolve() if path else None
    arrays = {}
    extra = {}
    output = io.StringIO()
    with contextlib.redirect_stdout(output):
        if action == 'new_project':
            # Quoted args go through the FISH parser, with no operating-system shell.
            invoke(shell, 'project ' + shlex.quote(request['project']))
            invoke(shell, 'file in ' + ' '.join(shlex.quote(value) for value in request['inputs'])
                   + ' --run-root ' + shlex.quote(request['root']))
        elif action == 'open':
            invoke(shell, 'restore ' + shlex.quote(request['path']))
        elif action == 'example':
            invoke(shell, 'example ' + shlex.quote(request['root']))
        elif action == 'extract':
            extra['extraction'] = extract_cal(request)
        elif action in ('pointing', 'run', 'apply', 'catalog'):
            state = shell._state()
            cfg = read(state['config'])
            if request.get('settings_token') != settings_token(state, cfg):
                raise ValueError('Settings changed in another window. Refresh before making changes.')
            if action == 'pointing':
                for key, value in request['settings'].items():
                    if key not in shell.PROJECT_SETUP_KEYS:
                        raise ValueError('Unknown project option: ' + key)
                    shell._set_project_option(key, value)
                invoke(shell, 'go where')
            elif action == 'catalog':
                from fastfish.processing.session import load_session_catalog
                load_session_catalog(shell.path, request['path'], request.get('profile'), state['revision'])
            else:
                stage = request['stage']
                changes = request['settings']
                if set(changes) - set(STAGE_PARAMS[stage]):
                    raise ValueError('Unexpected parameter for the selected stage')
                if changes:
                    params = validate_params(cfg, dict(state['params'], **changes))
                    if params.get('gpu', False):
                        from fastfish.acceleration.runtime import info
                        info(dict(cfg, **params))
                    write_session(shell.path, {'params': params}, state['revision'])
                if action == 'run':
                    invoke(shell, stage_command(stage, request.get('cell'), request.get('validate', True)))
        elif action == 'cube_image':
            extra['cube'], arrays = cube_image(shell, int(request['channel']))
        elif action != 'status':
            raise ValueError('Unknown workflow request: ' + action)

    if shell.path is None:
        return None, {'message': output.getvalue().strip()[-12000:], **extra}, arrays
    state = read_session(shell.path)
    cfg = shell._cfg()
    options = {key: cfg.get(key) for key in shell.PROJECT_SETUP_KEYS}
    options['pointing_workers'] = cfg.get('pointing_workers', 2)
    data = {'path': str(shell.path), 'root': state['root'], 'settings_token': settings_token(state, cfg),
            'pointing_pending': state.get('pointing_pending', False),
            'project_settings': options, 'params': validate_params(cfg, state['params']),
            'omit_gridding': cfg.get('omit_gridding', False) and not is_teaching_example(state),
            'teaching_example': is_teaching_example(state),
            'preview_only': cfg.get('preview_only', False),
            'cube_cell_arcmin': state.get('cube_cell_arcmin'),
            'catalog': cfg.get('rfi_catalog', 'packaged'), 'catalog_profile': cfg.get('rfi_profile'),
            'message': output.getvalue().strip()[-12000:], **extra}
    if not data['pointing_pending']:
        data['job'] = job_info(shell)
    return shell.path, data, arrays
