"""ceexp.compute — Nested Lazy Precision Real (NLPReal) computation engine."""

from __future__ import annotations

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
    e,
    exp,
    ln2,
    nth_root,
    pi,
    sqrt,
    zeta,
)

__all__ = [
    "BinInterval",
    "DecimalPrediction",
    "NLPReal",
    "PrecisionLimitError",
    "cylinder_from_cf",
    "cylinder_from_engel",
    "cylinder_from_luroth",
    "cylinder_from_pierce",
    "e",
    "exp",
    "ln2",
    "nth_root",
    "pi",
    "predict_decimal_from_cf",
    "predict_decimal_from_engel",
    "predict_decimal_from_luroth",
    "predict_decimal_from_pierce",
    "predict_decimal_from_rational_interval",
    "sqrt",
    "zeta",
]
