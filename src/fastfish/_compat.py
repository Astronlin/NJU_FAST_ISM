"""Single-file compatibility shim for former flat fastfish module names.

New code should import from the organized subpackages directly (for example,
`fastfish.baseline.components`). Installing this meta-path finder keeps both
`import fastfish.<old>` and `python -m fastfish.<old>` working without
maintaining dozens of individual alias files.
"""
from importlib import import_module
from importlib.abc import Loader, MetaPathFinder
from importlib.machinery import ModuleSpec
import sys

ALIASES = {
    'FISH_diagnostics': 'fastfish.diagnostics.calibration',
    'FISH_utils': 'fastfish.calibration.interpolation',
    'Tsys_cal': 'fastfish.calibration.tsys',
    'baseline_components': 'fastfish.baseline.components',
    'baseline_windows': 'fastfish.baseline.windows',
    'baseline_workspace': 'fastfish.viewer.baseline_workspace',
    'broad_sinusoid': 'fastfish.baseline.sinusoid',
    'coordinate_cache': 'fastfish.pointing.cache',
    'correction': 'fastfish.processing.correction',
    'doppler': 'fastfish.pointing.doppler',
    'extract_crafts_cal': 'fastfish.io.extract_crafts_cal',
    'extracted_reference': 'fastfish.calibration.extracted',
    'file_input': 'fastfish.io.file_input',
    'fits_stream': 'fastfish.io.fits_stream',
    'footprint_display': 'fastfish.viewer.footprint',
    'global_broad': 'fastfish.baseline.broad',
    'interactive_app': 'fastfish.viewer.web_app',
    'interactive_core': 'fastfish.processing.preview',
    'memory_scheduler': 'fastfish.processing.scheduler',
    'native_stages': 'fastfish.processing.stages',
    'pipeline': 'fastfish.processing.pipeline',
    'plot_cal': 'fastfish.diagnostics.plot_cal',
    'prepare_trial': 'fastfish.commands.prepare_trial',
    'project_input': 'fastfish.io.project_input',
    'qt_viewer': 'fastfish.viewer.qt_viewer',
    'read_crafts_cal': 'fastfish.io.read_crafts_cal',
    'read_crafts_spec': 'fastfish.io.read_crafts_spec',
    'reference': 'fastfish.calibration.reference',
    'rfi_baseline': 'fastfish.rfi.detection',
    'rfi_catalog': 'fastfish.rfi.catalog',
    'selfcheck': 'fastfish.diagnostics.selfcheck',
    'session_state': 'fastfish.processing.session',
    'shell': 'fastfish.commands.shell',
    'sky_image': 'fastfish.viewer.sky_image',
    'spectral_processing': 'fastfish.processing.spectral',
    'standing_wave': 'fastfish.baseline.standing_wave',
    'telemetry_fast': 'fastfish.pointing.telemetry',
    'time_tables': 'fastfish.pointing.time_tables',
    'viewer_keys': 'fastfish.viewer.keyboard',
    'viewer_worker': 'fastfish.viewer.worker',
    'xyz2celestial': 'fastfish.pointing.coordinates',
}


class _AliasLoader(Loader):
    def __init__(self, target):
        self.target = target

    def create_module(self, spec):
        module = import_module(self.target)
        sys.modules[spec.name] = module
        return module

    def exec_module(self, module):
        return None

    def get_code(self, fullname):
        src = f'import runpy\nrunpy.run_module({self.target!r}, run_name="__main__", alter_sys=True)\n'
        return compile(src, f'<fastfish._compat:{fullname}>', 'exec')


class _AliasFinder(MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        prefix = 'fastfish.'
        if not fullname.startswith(prefix):
            return None
        short = fullname[len(prefix):]
        if '.' in short or short not in ALIASES:
            return None
        return ModuleSpec(fullname, _AliasLoader(ALIASES[short]))


_FINDER = _AliasFinder()


def install_compat_aliases():
    if _FINDER not in sys.meta_path:
        sys.meta_path.append(_FINDER)
