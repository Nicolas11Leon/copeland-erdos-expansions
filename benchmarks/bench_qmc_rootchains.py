"""Spike benchmark: deterministic QMC with certified root remainder-and-carry chains (b = 1, Paper 9).

Compares quasi-Monte Carlo integration error on the d-dimensional Sobol-Genz product test
integrand g_d(x) = prod_{j=1}^d (|4 x_j - 2| + j) / (1 + j) (exact integral = 1) across
dimensions d in {2, 4, 8, 16, 32} and sample counts N in {1024, 4096, 16384}:

1. Certified root remainder-and-carry chains with b = 1 (Paper 9):
   x_{k, j} = {k * sqrt(p_j)} generated via exact integer square roots (`ceexp.first_primes`).
2. Halton low-discrepancy sequence in prime bases p_1, ..., p_d.
3. Pseudo-random Monte Carlo (PRNG, RMSE over 5 independent seeds).
"""

from __future__ import annotations

import math
import random

import ceexp


def _genz_product(point: list[float]) -> float:
    prod = 1.0
    for j, x in enumerate(point, start=1):
        prod *= (abs(4.0 * x - 2.0) + j) / (1.0 + j)
    return prod


def _halton_val(index: int, base: int) -> float:
    f = 1.0
    r = 0.0
    i = index
    while i > 0:
        f /= base
        r += f * (i % base)
        i //= base
    return r


def _root_chain_qmc_error(dim: int, n: int, primes: list[int]) -> float:
    # Exact quantized root remainder-and-carry coordinates (b = 1, Paper 9):
    # b_{k, p} = isqrt(k^2 * p * Q^2) mod Q with Q = 2^53 (exact integer oracle for
    # floor(Q * {k * sqrt(p)}); integrand evaluation itself is empirical float64).
    scale = 1 << 53
    scale_sq = scale * scale
    inv_scale = 1.0 / scale
    ps = primes[:dim]
    total = 0.0
    for k in range(1, n + 1):
        k2_q2 = k * k * scale_sq
        pt = [(math.isqrt(k2_q2 * p) % scale) * inv_scale for p in ps]
        total += _genz_product(pt)
    return abs(total / n - 1.0)


def _root_chain_qmc_exact_rational_error(dim: int, n: int, primes: list[int], scale: int = 1 << 53) -> float:
    """Exact integer-oracle error |I_tilde_N - 1| for quantized coordinates u_{k,j} = isqrt(k^2 p_j Q^2) mod Q.

    Evaluates the Genz product numerator purely in exact integers:
        I_tilde_N = (sum_{k=1}^N prod_{j=1}^d (|4 u_{k,j} - 2Q| + j Q)) / (N * Q^d * (d+1)!)
    """
    from fractions import Fraction

    scale_sq = scale * scale
    two_q = 2 * scale
    ps = primes[:dim]
    num_sum = 0
    for k in range(1, n + 1):
        k2_q2 = k * k * scale_sq
        prod = 1
        for j, p in enumerate(ps, start=1):
            u = math.isqrt(k2_q2 * p) % scale
            prod *= abs(4 * u - two_q) + j * scale
        num_sum += prod
    den = n * (scale**dim) * math.factorial(dim + 1)
    return float(abs(Fraction(num_sum, den) - 1))


def _halton_qmc_error(dim: int, n: int, primes: list[int]) -> float:
    total = 0.0
    for k in range(1, n + 1):
        pt = [_halton_val(k, primes[j]) for j in range(dim)]
        total += _genz_product(pt)
    return abs(total / n - 1.0)


def _mc_rmse(dim: int, n: int, trials: int = 5) -> float:
    sq_errs = []
    for seed in range(trials):
        rng = random.Random(20261219 + 997 * dim + 31 * seed)
        total = 0.0
        for _ in range(n):
            pt = [rng.random() for _ in range(dim)]
            total += _genz_product(pt)
        err = total / n - 1.0
        sq_errs.append(err * err)
    return math.sqrt(sum(sq_errs) / trials)


def main() -> None:
    primes = ceexp.first_primes(32)
    print("| Dim d | Samples N | Root-chain QMC (b=1) | Halton QMC | Monte Carlo (5-seed RMSE) |")
    print("| ---: | ---: | ---: | ---: | ---: |")
    for d in (2, 4, 8, 16, 32):
        for n in (1024, 4096, 16384):
            e_rc = _root_chain_qmc_error(d, n, primes)
            e_ha = _halton_qmc_error(d, n, primes)
            e_mc = _mc_rmse(d, n)
            print(f"| {d:>5} | {n:>9} | {e_rc:>20.3e} | {e_ha:>10.3e} | {e_mc:>25.3e} |")


if __name__ == "__main__":
    main()
