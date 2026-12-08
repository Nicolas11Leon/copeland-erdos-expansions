"""Optional arithmetic backend discovery (gmpy2 / stdlib)."""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager
import sys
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


@contextmanager
def force_stdlib() -> Iterator[None]:
    """Temporarily disable gmpy2 backend to force pure-Python stdlib execution."""
    global gmpy2, HAS_GMPY2
    saved_gmpy2 = gmpy2
    saved_has_gmpy2 = HAS_GMPY2
    exp_mod = sys.modules.get("ceexp.expansions")
    has_exp_attr = exp_mod is not None and hasattr(exp_mod, "gmpy2")
    saved_exp_gmpy2: Any = getattr(exp_mod, "gmpy2", None)
    try:
        gmpy2 = None
        HAS_GMPY2 = False
        if exp_mod is not None and has_exp_attr:
            setattr(exp_mod, "gmpy2", None)
        yield
    finally:
        gmpy2 = saved_gmpy2
        HAS_GMPY2 = saved_has_gmpy2
        if exp_mod is not None and has_exp_attr:
            setattr(exp_mod, "gmpy2", saved_exp_gmpy2)
        else:
            exp_mod_after = sys.modules.get("ceexp.expansions")
            if exp_mod_after is not None and hasattr(exp_mod_after, "gmpy2"):
                setattr(exp_mod_after, "gmpy2", saved_gmpy2)


__all__ = ["HAS_GMPY2", "force_stdlib", "gmpy2"]
