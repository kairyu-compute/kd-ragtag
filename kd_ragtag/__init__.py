"""Kairyu-DNA kd-ragtag (SetterScaf): ARM64 & RAM-aware derivative of RagTag v2.1.1."""

from ._version import __codename__, __upstream_commit__, __upstream_version__, __version__
from .utilities.rust_bridge import backend_info

__all__ = [
    "__version__",
    "__codename__",
    "__upstream_version__",
    "__upstream_commit__",
    "backend_info",
]
