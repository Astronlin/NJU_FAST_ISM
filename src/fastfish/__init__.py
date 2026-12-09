"""FAST Pulsar+Spectral calibration and imaging, step by step."""
__version__ = "0.2.0"

# Resolve former flat imports and python -m commands through a single shim.
# Functional modules import the organized subpackages directly.
from ._compat import install_compat_aliases
install_compat_aliases()

# Runs before any pipeline submodule can convert UTC/TAI timestamps.
from .pointing.time_tables import initialize_leap_seconds
initialize_leap_seconds()
