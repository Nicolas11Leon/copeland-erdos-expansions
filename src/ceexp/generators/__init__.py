"""ceexp.generators — High-throughput lazy exact sequence & pattern generators."""

from __future__ import annotations

from ceexp.generators.composite import (
    MultiplicativeRecord,
    divisor_count_from_exponents,
    iter_coprime_hcns,
    iter_hcns,
    iter_multiplicative_records,
    iter_tau_r_records,
    tau_r_from_exponents,
)
from ceexp.generators.irrationals import (
    iter_cf_e,
    iter_cf_phi,
    iter_cf_quadratic,
    iter_sqrt_digits,
)
from ceexp.generators.patterns import (
    iter_factorials,
    iter_filtered,
    iter_geometric,
    iter_kbonacci,
    iter_linear_recurrence,
    iter_mapped,
    iter_pattern,
    iter_polynomial,
    iter_powers,
    take,
)
from ceexp.generators.primes import (
    iter_k_almost_primes,
    iter_primes,
    iter_primorials,
    iter_semiprimes,
)
from ceexp.generators.rings import (
    PrimePurityCertificate,
    certify_prime_purity_thresholds,
    decimal_cross_level_uncovered,
    decimal_level_irreducibles,
    decimal_super_unit_irreducibles,
    hereditary_irreducible_tree,
    iter_z_inv_b_primes,
    iter_z_inv_b_semiprimes,
    super_unit_wall,
)

__all__ = [
    "MultiplicativeRecord",
    "PrimePurityCertificate",
    "certify_prime_purity_thresholds",
    "decimal_cross_level_uncovered",
    "decimal_level_irreducibles",
    "decimal_super_unit_irreducibles",
    "divisor_count_from_exponents",
    "hereditary_irreducible_tree",
    "iter_cf_e",
    "iter_cf_phi",
    "iter_cf_quadratic",
    "iter_coprime_hcns",
    "iter_factorials",
    "iter_filtered",
    "iter_geometric",
    "iter_hcns",
    "iter_k_almost_primes",
    "iter_kbonacci",
    "iter_linear_recurrence",
    "iter_mapped",
    "iter_multiplicative_records",
    "iter_pattern",
    "iter_polynomial",
    "iter_powers",
    "iter_primes",
    "iter_primorials",
    "iter_semiprimes",
    "iter_sqrt_digits",
    "iter_tau_r_records",
    "iter_z_inv_b_primes",
    "iter_z_inv_b_semiprimes",
    "super_unit_wall",
    "take",
    "tau_r_from_exponents",
]
