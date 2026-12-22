"""Experimental research primitives for modular residue operators and root chains, and
exact rationals in compact batches.

These modules house research-stage operators (Papers 6–8), and the compact batch of exact
rationals of 4.2.0 (``ScaledRationalBatch``, #445), outside the stable core ``ceexp``
certification API.
"""
from __future__ import annotations

from .batch import ScaledRationalBatch
from .modular_residues import (
    DiscriminantBridgeResult,
    bivariate_residue,
    certify_legendre_constant,
    discriminant_bridge,
    fractional_linear_residue,
    fractional_modular_residue,
    half_modular_residue,
    hypercube_corner_rank,
    inverse_modular_residue,
    is_full_product_lattice,
    iterated_inverse_residue,
    kth_power_modular_residue,
    legendre_bitstream,
    matrix_residue_gl2,
    modular_residue_operator,
    partial_modular_residue,
    power_residue,
)
from .rootchains import (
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
    "DiscriminantBridgeResult",
    "FibonacciTripleResidual",
    "QuadraticUnitExpansions",
    "RootChainResult",
    "ScaledRationalBatch",
    "bivariate_residue",
    "certified_root_chain",
    "certify_legendre_constant",
    "discriminant_bridge",
    "fibonacci_triple_residual",
    "fractional_linear_residue",
    "fractional_modular_residue",
    "half_modular_residue",
    "hypercube_corner_rank",
    "inverse_modular_residue",
    "is_full_product_lattice",
    "iterated_inverse_residue",
    "kth_power_modular_residue",
    "legendre_bitstream",
    "lucas_sequence",
    "matrix_residue_gl2",
    "modular_residue_operator",
    "nth_root_chain",
    "partial_modular_residue",
    "power_residue",
    "quad_rational_interval",
    "quadratic_unit_expansions",
]
