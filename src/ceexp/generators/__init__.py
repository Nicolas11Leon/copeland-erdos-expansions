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

__all__ = [
    "MultiplicativeRecord",
    "divisor_count_from_exponents",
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
    "iter_tau_r_records",
    "take",
    "tau_r_from_exponents",
]
