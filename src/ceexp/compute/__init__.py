"""ceexp.compute — Nested Lazy Precision Real (NLPReal) computation engine."""

from __future__ import annotations

from ceexp.compute.context import (
    PrecisionContext,
    RoundingMode,
    get_precision,
    precision,
)
from ceexp.compute.decimal_predict import (
    DecimalPrediction,
    cylinder_from_cf,
    cylinder_from_engel,
    cylinder_from_luroth,
    cylinder_from_pierce,
    predict_decimal_from_cf,
    predict_decimal_from_engel,
    predict_decimal_from_luroth,
    predict_decimal_from_pierce,
    predict_decimal_from_rational_interval,
)
from ceexp.compute.interval_ops import BinInterval
from ceexp.compute.real import (
    NLPReal,
    PrecisionLimitError,
    atan,
    cos,
    e,
    exp,
    ln,
    ln2,
    log,
    nth_root,
    pi,
    sin,
    sqrt,
    tan,
    zeta,
)

__all__ = [
    "BinInterval",
    "DecimalPrediction",
    "NLPReal",
    "PrecisionContext",
    "PrecisionLimitError",
    "RoundingMode",
    "atan",
    "cos",
    "cylinder_from_cf",
    "cylinder_from_engel",
    "cylinder_from_luroth",
    "cylinder_from_pierce",
    "e",
    "exp",
    "get_precision",
    "ln",
    "ln2",
    "log",
    "nth_root",
    "pi",
    "precision",
    "predict_decimal_from_cf",
    "predict_decimal_from_engel",
    "predict_decimal_from_luroth",
    "predict_decimal_from_pierce",
    "predict_decimal_from_rational_interval",
    "sin",
    "sqrt",
    "tan",
    "zeta",
]
