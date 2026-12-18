"""Compatibility shim: canonical implementation lives in ``ceexp.experimental.rootchains``."""
from __future__ import annotations

# Interval-certified root remainder & carry chains, Model A & B (Leonian carry chains / Cadenas Leonianas).
from .experimental.rootchains import (
    FibonacciTripleResidual,
    QuadraticUnitExpansions,
    RootChainResult,
    certified_root_chain,
    fibonacci_triple_residual,
    lucas_sequence,
    nth_root_chain,
    quad_rational_interval,
    quadratic_unit_expansions,
)

__all__ = [
    "FibonacciTripleResidual",
    "QuadraticUnitExpansions",
    "RootChainResult",
    "certified_root_chain",
    "fibonacci_triple_residual",
    "lucas_sequence",
    "nth_root_chain",
    "quad_rational_interval",
    "quadratic_unit_expansions",
]
