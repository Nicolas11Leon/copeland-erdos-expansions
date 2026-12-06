"""Optional arithmetic backend discovery (gmpy2 / stdlib)."""

from __future__ import annotations

from typing import Any

gmpy2: Any
HAS_GMPY2: bool
try:
    import gmpy2 as _gmpy2_mod

    gmpy2 = _gmpy2_mod
    HAS_GMPY2 = True
except ImportError:  # pragma: no cover - optional dependency
    gmpy2 = None
    HAS_GMPY2 = False

__all__ = ["HAS_GMPY2", "gmpy2"]
