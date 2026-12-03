"""Bridge to optional kd_ragtag._rust_core PyO3 abi3 extension with Python fallback."""

from __future__ import annotations

import os
from typing import Any

try:
    from kd_ragtag import _rust_core  # type: ignore[attr-defined]
except ImportError:
    _rust_core = None


def force_python_enabled() -> bool:
    return os.environ.get("KD_RAGTAG_FORCE_PYTHON", "") == "1"


def rust_active() -> bool:
    return _rust_core is not None and not force_python_enabled()


def get_core() -> Any:
    return _rust_core if rust_active() else None


def backend_info() -> dict[str, Any]:
    available = _rust_core is not None
    forced_py = force_python_enabled()
    active = "rust" if (available and not forced_py) else "python"
    info: dict[str, Any] = {
        "active": active,
        "rust_available": available,
        "force_python": forced_py,
        "libhts_linked": False,
        "abi3": False,
    }
    if available:
        try:
            ci = _rust_core.core_info()
            info["abi3"] = bool(ci.get("abi3", True))
            info["libhts_linked"] = bool(ci.get("libhts_linked", False))
            info["core_version"] = str(ci.get("version", ""))
        except Exception:
            pass
    return info
