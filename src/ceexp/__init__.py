"""ceexp: expansions, block-wise unit-fraction series and residues of the Copeland-Erdos constant."""
import importlib
from typing import Any
import warnings

from .certificate import (
    CertificateVerification,
    ExpansionCertificate,
    certify_batch,
    certify_decimal_maps,
    certify_expansion,
    certify_rational_interval,
    verify_certificate,
)
from .constant import (
    champernowne_digits,
    concatenation_digits,
    copeland_erdos_digits,
    cumulative_digit_counts,
    digits_in_base,
    first_primes,
    int_from_base_digits,
    int_from_digits,
    int_to_digits,
    primes_up_to,
)
from .expansions import (
    certified,
    certified_base_interval,
    certified_interval,
    continued_fraction,
    detect_constant_runs,
    detect_periodic_echoes,
    engel,
    greedy_egyptian,
    luroth,
    pierce,
)
from .experimental import modular_residues as _modular_residues
from .experimental.modular_residues import (
    DiscriminantBridgeResult,
    certify_legendre_constant,
    discriminant_bridge,
    hypercube_corner_rank,
    is_full_product_lattice,
    legendre_bitstream,
)
from .laurent import (
    FormalStep,
    LaurentBranch,
    eval_poly,
    formal_engel_tree,
    formal_luroth_tree,
    formal_pierce_tree,
    formal_rational_tree,
    trace_formal_branch,
)
from .residue import (
    legendre,
    multiplicative_order,
    residues,
    rounding_identity_holds,
    ten_is_square_mod,
)
from .rootchains import (
    FibonacciTripleResidual,
    QuadraticUnitExpansions,
    RootChainResult,
    certified_root_chain,
    fibonacci_triple_residual,
    quad_rational_interval,
    quadratic_unit_expansions,
)
from .series import (
    BLOCK_RULES,
    CARRY_MODES,
    blocks,
    blockwise_series,
    nico_leon_series,
    prime_blockwise_series,
)

__version__ = "1.6.0.dev0"

__all__ = [
    "BLOCK_RULES",
    "CARRY_MODES",
    "CertificateVerification",
    "DiscriminantBridgeResult",
    "ExpansionCertificate",
    "FibonacciTripleResidual",
    "FormalStep",
    "LaurentBranch",
    "QuadraticUnitExpansions",
    "RootChainResult",
    "__version__",
    "blocks",
    "blockwise_series",
    "certified",
    "certified_base_interval",
    "certified_interval",
    "certified_root_chain",
    "certify_batch",
    "certify_decimal_maps",
    "certify_expansion",
    "certify_legendre_constant",
    "certify_rational_interval",
    "champernowne_digits",
    "concatenation_digits",
    "continued_fraction",
    "copeland_erdos_digits",
    "cumulative_digit_counts",
    "detect_constant_runs",
    "detect_periodic_echoes",
    "digits_in_base",
    "discriminant_bridge",
    "engel",
    "eval_poly",
    "fibonacci_triple_residual",
    "first_primes",
    "formal_engel_tree",
    "formal_luroth_tree",
    "formal_pierce_tree",
    "formal_rational_tree",
    "greedy_egyptian",
    "hypercube_corner_rank",
    "int_from_base_digits",
    "int_from_digits",
    "int_to_digits",
    "is_full_product_lattice",
    "legendre",
    "legendre_bitstream",
    "luroth",
    "multiplicative_order",
    "nico_leon_series",
    "pierce",
    "prime_blockwise_series",
    "primes_up_to",
    "quad_rational_interval",
    "quadratic_unit_expansions",
    "residues",
    "rounding_identity_holds",
    "ten_is_square_mod",
    "trace_formal_branch",
    "verify_certificate",
]

_DEPRECATED_NICOLIAN_ALIASES: dict[str, str] = {
    "bivariate_nicolian": "bivariate_residue",
    "fractional_linear_nicolian": "fractional_linear_residue",
    "fractional_nicolian": "fractional_modular_residue",
    "half_nicolian": "half_modular_residue",
    "inverse_nicolian": "inverse_modular_residue",
    "iterated_inverse_nicolian": "iterated_inverse_residue",
    "kth_power_nicolian": "kth_power_modular_residue",
    "matrix_nicolian_gl2": "matrix_residue_gl2",
    "partial_nicolian": "partial_modular_residue",
    "power_nicolian": "power_residue",
}


def __getattr__(name: str) -> Any:
    if name == "nicolian":
        return importlib.import_module(".nicolian", __name__)
    target_name = _DEPRECATED_NICOLIAN_ALIASES.get(name)
    if target_name is not None:
        warnings.warn(
            f"ceexp.{name} is deprecated since v1.6 and will be removed in v2.0; "
            f"use ceexp.experimental.modular_residues.{target_name} instead.",
            DeprecationWarning,
            stacklevel=2,
        )
        return getattr(_modular_residues, target_name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
