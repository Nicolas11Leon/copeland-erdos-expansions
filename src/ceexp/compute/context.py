"""Thread-safe precision and rounding context for NLPReal computations."""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
from typing import Literal

__all__ = [
    "PrecisionContext",
    "RoundingMode",
    "get_precision",
    "precision",
]

RoundingMode = Literal["truncate", "nearest", "floor", "ceil"]
_VALID_ROUNDINGS: frozenset[str] = frozenset({"truncate", "nearest", "floor", "ceil"})


@dataclass(frozen=True, slots=True)
class PrecisionContext:
    """Default display/comparison precision and rounding policy for ``NLPReal``."""

    digits: int = 30
    max_digits: int = 5_000
    rounding: RoundingMode = "truncate"

    def __post_init__(self) -> None:
        if self.digits < 0:
            raise ValueError("digits must be non-negative")
        if self.max_digits < 1:
            raise ValueError("max_digits must be >= 1")
        if self.rounding not in _VALID_ROUNDINGS:
            raise ValueError(
                f"invalid rounding mode {self.rounding!r}; "
                "expected one of 'truncate', 'nearest', 'floor', 'ceil'"
            )


_CURRENT_CTX: ContextVar[PrecisionContext] = ContextVar(
    "ceexp_compute_precision_ctx",
    default=PrecisionContext(),
)


def get_precision() -> PrecisionContext:
    """Return the active ``PrecisionContext`` for the current thread/task."""
    return _CURRENT_CTX.get()


@contextmanager
def precision(
    *,
    digits: int | None = None,
    max_digits: int | None = None,
    rounding: RoundingMode | None = None,
) -> Iterator[PrecisionContext]:
    """Temporarily override ``NLPReal`` precision and rounding settings.

    Example::

        with precision(digits=100, rounding="nearest", max_digits=20_000):
            print(pi + sqrt(2))
            assert zeta(2).agrees_to(pi**2 / 6)
    """
    cur = _CURRENT_CTX.get()
    nxt = PrecisionContext(
        digits=cur.digits if digits is None else digits,
        max_digits=cur.max_digits if max_digits is None else max_digits,
        rounding=cur.rounding if rounding is None else rounding,
    )
    token = _CURRENT_CTX.set(nxt)
    try:
        yield nxt
    finally:
        _CURRENT_CTX.reset(token)
