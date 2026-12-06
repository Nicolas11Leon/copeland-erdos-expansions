"""Compatibility shim: canonical implementation lives in ``ceexp.experimental.modular_residues``."""
from __future__ import annotations

from .experimental.modular_residues import (
    DiscriminantBridgeResult,
    bivariate_residue as bivariate_nicolian,
    certify_legendre_constant,
    discriminant_bridge,
    fractional_linear_residue as fractional_linear_nicolian,
    fractional_modular_residue as fractional_nicolian,
    half_modular_residue as half_nicolian,
    hypercube_corner_rank,
    inverse_modular_residue as inverse_nicolian,
    is_full_product_lattice,
    iterated_inverse_residue as iterated_inverse_nicolian,
    kth_power_modular_residue as kth_power_nicolian,
    legendre_bitstream,
    matrix_residue_gl2 as matrix_nicolian_gl2,
    modular_residue_operator as nicolian,
    partial_modular_residue as partial_nicolian,
    power_residue as power_nicolian,
)

__all__ = [
    "DiscriminantBridgeResult",
    "bivariate_nicolian",
    "certify_legendre_constant",
    "discriminant_bridge",
    "fractional_linear_nicolian",
    "fractional_nicolian",
    "half_nicolian",
    "hypercube_corner_rank",
    "inverse_nicolian",
    "is_full_product_lattice",
    "iterated_inverse_nicolian",
    "kth_power_nicolian",
    "legendre_bitstream",
    "matrix_nicolian_gl2",
    "nicolian",
    "partial_nicolian",
    "power_nicolian",
]
