"""Optional backend discovery and selection: ``rust``, ``gmpy2`` and ``stdlib``.

``ceexp`` always works in pure Python (``stdlib``), and that code is the reference
implementation. Two optional accelerators are used when installed:

* ``gmpy2`` (``pip install "ceexp[fast]"``) speeds up big-integer arithmetic;
* ``ceexp-core`` (``rust/ceexp_py``) runs the ported kernels in Rust.

Every backend returns bit-for-bit identical results, so the choice only changes
speed. The process default comes from the ``CEEXP_BACKEND`` environment variable
(``auto``, ``rust``, ``gmpy2`` or ``stdlib``; default ``auto``), read once at import.
``force_backend`` overrides it for one block of code:

* the choice between Rust kernels and Python code is stored in a ``ContextVar``,
  so it is local to the thread or asyncio task that makes it;
* ``force_backend("stdlib")`` and ``force_stdlib()`` also disable ``gmpy2`` by
  replacing module globals, as ``force_stdlib()`` always has. That part is not
  thread-safe: restrict it to single-threaded tests and benchmarks.

``auto`` uses the Rust kernels when ``ceexp-core`` is installed and ``gmpy2`` when it
is installed; ``rust`` and ``gmpy2`` additionally require their accelerator. Asking
for an unavailable backend raises (``ImportError`` from ``CEEXP_BACKEND`` at import
time, ``RuntimeError`` from ``force_backend``), so a parity run can never fall back
to Python unnoticed. A missing, broken or incompatible ``ceexp-core`` never breaks
``auto``: ``ceexp`` simply runs without it (see ``RUST_UNAVAILABLE_REASON``).
"""

from __future__ import annotations

import os
import sys
from collections.abc import Iterator
from contextlib import contextmanager
from contextvars import ContextVar
from typing import Any

BACKENDS: tuple[str, ...] = ("auto", "rust", "gmpy2", "stdlib")
NATIVE_CONTRACT = 12  # version of the Python-Rust contract in docs/native/contract.md
_NATIVE_ALLOWED = frozenset({"auto", "rust"})

gmpy2: Any
HAS_GMPY2: bool
try:
    import gmpy2 as _gmpy2_mod

    gmpy2 = _gmpy2_mod
    HAS_GMPY2 = True
except ImportError:  # pragma: no cover - optional dependency
    gmpy2 = None
    HAS_GMPY2 = False
_GMPY2_INSTALLED = HAS_GMPY2

# The ceexp_core module, when installed and compatible. Functions that run once per term
# test it before they call call_native(): without ceexp-core that call returns None, and
# its cost made the pure-Python loops of rad, power residues and base conversion up to a
# third slower than in v2.5.0 (#264).
_NATIVE: Any = None
HAS_RUST = False
RUST_UNAVAILABLE_REASON: str | None = None
try:
    import ceexp_core as _ceexp_core
except ImportError as exc:
    RUST_UNAVAILABLE_REASON = f"ceexp-core is not installed ({exc})"
except Exception as exc:  # pragma: no cover - a broken binary must not break ceexp
    RUST_UNAVAILABLE_REASON = f"ceexp-core failed to load: {exc!r}"
else:
    _contract = getattr(_ceexp_core, "CONTRACT_VERSION", None)
    if _contract == NATIVE_CONTRACT:
        _NATIVE = _ceexp_core
        HAS_RUST = True
    else:
        RUST_UNAVAILABLE_REASON = (
            f"ceexp-core implements contract {_contract!r}, but this ceexp needs {NATIVE_CONTRACT}"
        )


def _missing(name: str) -> str | None:
    """Why backend ``name`` cannot be used right now, or None when it can."""
    if name == "rust" and _NATIVE is None:
        return RUST_UNAVAILABLE_REASON or "ceexp-core is not available"
    if name == "gmpy2" and gmpy2 is None:
        if not _GMPY2_INSTALLED:
            return "gmpy2 is not installed"
        return "gmpy2 is disabled (CEEXP_BACKEND=stdlib or force_stdlib())"
    return None


def _initial_backend() -> str:
    global gmpy2, HAS_GMPY2
    name = os.environ.get("CEEXP_BACKEND", "").strip().lower() or "auto"
    if name not in BACKENDS:
        raise ImportError(f"CEEXP_BACKEND must be one of {', '.join(BACKENDS)}; got {name!r}")
    reason = _missing(name)
    if reason is not None:
        raise ImportError(f"CEEXP_BACKEND={name} cannot be honoured: {reason}")
    if name == "stdlib":
        gmpy2 = None
        HAS_GMPY2 = False
    return name


_REQUESTED: ContextVar[str] = ContextVar("ceexp_backend", default=_initial_backend())


def native() -> Any:
    """The ``ceexp_core`` module when the current context may use it, else None."""
    module = _NATIVE
    if module is not None and _REQUESTED.get() in _NATIVE_ALLOWED:
        return module
    return None


# Exceptions after which a caller of call_native() runs its Python code instead.
NATIVE_ERRORS = (ArithmeticError, MemoryError, TypeError, ValueError)

# Largest integer that a native kernel takes as an unsigned 64-bit argument.
U64_MAX = (1 << 64) - 1


def is_u64(value: object) -> bool:
    """Whether ``value`` is an ``int`` (not a ``bool``) in ``[0, 2**64 - 1]``."""
    return type(value) is int and 0 <= value <= U64_MAX


def call_native(name: str, *args: object) -> Any:
    """Result of the native kernel ``name`` on ``args``, or None.

    None means that the current context does not use the Rust kernels, or that the
    kernel raised. The caller then runs its Python code, which returns the same value
    or raises the Python exception, with its message.
    """
    module = native()
    kernel = None if module is None else getattr(module, name, None)
    if kernel is None:
        return None
    try:
        return kernel(*args)
    except NATIVE_ERRORS:
        return None


def current_backend() -> str:
    """The backend requested in the current context: auto, rust, gmpy2 or stdlib."""
    return _REQUESTED.get()


def available_backends() -> tuple[str, ...]:
    """The backends installed in this process, fastest first; ``stdlib`` is always last."""
    names = ["rust"] if _NATIVE is not None else []
    if _GMPY2_INSTALLED:
        names.append("gmpy2")
    names.append("stdlib")
    return tuple(names)


@contextmanager
def _gmpy2_disabled() -> Iterator[None]:
    """Replace the gmpy2 globals with None for the block (process-wide, not thread-safe)."""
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


@contextmanager
def force_backend(name: str) -> Iterator[None]:
    """Run the block on backend ``name`` (auto, rust, gmpy2 or stdlib).

    ``rust`` uses the Rust kernels where they exist and the best remaining backend
    elsewhere; ``gmpy2`` turns the Rust kernels off; ``stdlib`` turns both
    accelerators off. Raises ``ValueError`` for an unknown name and ``RuntimeError``
    when the requested accelerator is not available.
    """
    if name not in BACKENDS:
        raise ValueError(f"backend must be one of {', '.join(BACKENDS)}; got {name!r}")
    reason = _missing(name)
    if reason is not None:
        raise RuntimeError(f"backend {name!r} is not available: {reason}")
    token = _REQUESTED.set(name)
    try:
        if name == "stdlib":
            with _gmpy2_disabled():
                yield
        else:
            yield
    finally:
        _REQUESTED.reset(token)


@contextmanager
def force_stdlib() -> Iterator[None]:
    """Run the block on the pure-Python reference (Rust kernels and gmpy2 disabled)."""
    with force_backend("stdlib"):
        yield


__all__ = [
    "BACKENDS",
    "HAS_GMPY2",
    "HAS_RUST",
    "NATIVE_CONTRACT",
    "NATIVE_ERRORS",
    "RUST_UNAVAILABLE_REASON",
    "available_backends",
    "call_native",
    "current_backend",
    "force_backend",
    "force_stdlib",
    "gmpy2",
    "native",
]
