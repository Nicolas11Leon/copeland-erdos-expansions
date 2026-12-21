"""Spike benchmark: deterministic QMC with the classical Kronecker sequence evaluated via
certified root remainder-and-carry chains (b = 1, Paper 9).

Compares quasi-Monte Carlo integration error on the d-dimensional Sobol-Genz product test
integrand g_d(x) = prod_{j=1}^d (|4 x_j - 2| + j) / (1 + j) (exact integral = 1) across
dimensions d in {2, 4, 8, 16, 32} and sample counts N in {1024, 4096, 16384}:

1. Classical Kronecker sequence x_{k, j} = {k * sqrt(p_j)} (Weyl equidistribution with
   Q-linear independence by Besicovitch's theorem), quantized via Paper 9's certified root
   remainder-and-carry chains with b = 1 (`isqrt(k^2 * p_j * Q^2) mod Q` on `ceexp.first_primes`),
   requiring integers >= 2 with distinct squarefree cores > 1 (rejecting squares like [4, 9]
   and dependent pairs like [2, 8]).
2. Halton low-discrepancy sequence in pairwise-coprime integer bases >= 2 (rejecting correlated
   non-coprime bases like [2, 4], which exhibit an exact 1/24 asymptotic bias on g_2).
3. Pseudo-random Monte Carlo (PRNG, RMSE over 5 independent seeds).

Use ``--verify`` to cross-check empirical ``math.fsum`` quadrature against the exact
``Fraction`` oracle on quantized coordinates via exact rational difference
``abs(Fraction.from_float(e_rc) - exact_q) <= Fraction(1, 10**15)``
(observed maximum across the 15-point grid: 6.319e-17).
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from fractions import Fraction
import math
import random

import ceexp

VERIFY_TOLERANCE = Fraction(1, 10**15)


def _validate_positive_int(val: int, name: str) -> int:
    if type(val) is not int or val <= 0:
        raise ValueError(f"{name} must be a positive exact int, got {val!r}")
    return val


def _squarefree_part(n: int) -> int:
    """Return the exact squarefree core of integer ``n >= 1`` (1 iff ``n`` is a perfect square)."""
    rem = n
    core = 1
    d = 2
    while d * d <= rem:
        odd = False
        while rem % d == 0:
            rem //= d
            odd = not odd
        if odd:
            core *= d
        d += 1 if d == 2 else 2
    if rem > 1:
        core *= rem
    return core


def _validate_root_chain_inputs(dim: int, n: int, primes: Sequence[int], scale: int = 1) -> None:
    _validate_positive_int(dim, "dim")
    _validate_positive_int(n, "n")
    _validate_positive_int(scale, "scale")
    if len(primes) < dim:
        raise ValueError(f"need at least dim={dim} radicands, got {len(primes)}")
    selected = primes[:dim]
    seen_cores: set[int] = set()
    for idx, b in enumerate(selected):
        if type(b) is not int or b < 2:
            raise ValueError(f"primes[{idx}] must be an exact int >= 2, got {b!r}")
        core = _squarefree_part(b)
        if core == 1:
            raise ValueError(f"primes[{idx}]={b!r} is a perfect square (degenerate root chain)")
        if core in seen_cores:
            raise ValueError(
                f"duplicate squarefree core {core} in primes[:{dim}] (radicand {b!r})"
            )
        seen_cores.add(core)


def _validate_halton_inputs(dim: int, n: int, bases: Sequence[int]) -> None:
    _validate_positive_int(dim, "dim")
    _validate_positive_int(n, "n")
    if len(bases) < dim:
        raise ValueError(f"need at least dim={dim} bases, got {len(bases)}")
    selected = bases[:dim]
    for idx, b in enumerate(selected):
        if type(b) is not int or b < 2:
            raise ValueError(f"bases[{idx}] must be an exact int >= 2, got {b!r}")
    for i in range(dim):
        for j in range(i + 1, dim):
            if math.gcd(selected[i], selected[j]) != 1:
                raise ValueError(
                    f"Halton bases must be pairwise coprime, got gcd({selected[i]}, {selected[j]}) > 1"
                )


def _genz_product(point: Sequence[float]) -> float:
    prod = 1.0
    for j, x in enumerate(point, start=1):
        prod *= (abs(4.0 * x - 2.0) + j) / (1.0 + j)
    return prod


def _halton_val(index: int, base: int) -> float:
    if type(index) is not int or index < 0:
        raise ValueError(f"index must be a non-negative exact int, got {index!r}")
    if type(base) is not int or base < 2:
        raise ValueError(f"base must be an exact int >= 2, got {base!r}")
    f = 1.0
    r = 0.0
    i = index
    while i > 0:
        f /= base
        r += f * (i % base)
        i //= base
    return r


def _root_chain_qmc_error(dim: int, n: int, primes: Sequence[int], scale: int = 1 << 53) -> float:
    # Classical Kronecker sequence {k * sqrt(p_j)} quantized via exact integer root
    # remainder-and-carry chains (b = 1, Paper 9):
    # u_{k, p} = isqrt(k^2 * p * Q^2) mod Q with Q = 2^53 (exact integer oracle for
    # floor(Q * {k * sqrt(p)})); integrand evaluation uses float64 with exact `math.fsum`
    # accumulation to suppress sequential summation drift.
    _validate_root_chain_inputs(dim, n, primes, scale)
    scale_sq = scale * scale
    inv_scale = 1.0 / scale
    ps = primes[:dim]
    vals = []
    for k in range(1, n + 1):
        k2_q2 = k * k * scale_sq
        pt = [(math.isqrt(k2_q2 * p) % scale) * inv_scale for p in ps]
        vals.append(_genz_product(pt))
    return abs(math.fsum(vals) / n - 1.0)


def _root_chain_qmc_exact_rational_error(
    dim: int,
    n: int,
    primes: Sequence[int],
    scale: int = 1 << 53,
) -> Fraction:
    """Exact ``Fraction`` error |I_tilde_N - 1| for quantized coordinates u_{k,j} = isqrt(k^2 p_j Q^2) mod Q.

    Evaluates the Genz product numerator purely in exact integers:
        I_tilde_N = (sum_{k=1}^N prod_{j=1}^d (|4 u_{k,j} - 2Q| + j Q)) / (N * Q^d * (d+1)!)
    Returns an exact ``Fraction`` (callers convert to ``float`` only for table formatting).
    """
    _validate_root_chain_inputs(dim, n, primes, scale)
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
    return abs(Fraction(num_sum, den) - 1)


def _halton_qmc_error(dim: int, n: int, primes: Sequence[int]) -> float:
    _validate_halton_inputs(dim, n, primes)
    vals = []
    for k in range(1, n + 1):
        pt = [_halton_val(k, primes[j]) for j in range(dim)]
        vals.append(_genz_product(pt))
    return abs(math.fsum(vals) / n - 1.0)


def _mc_rmse(dim: int, n: int, trials: int = 5) -> float:
    _validate_positive_int(dim, "dim")
    _validate_positive_int(n, "n")
    _validate_positive_int(trials, "trials")
    sq_errs = []
    for seed in range(trials):
        rng = random.Random(20261219 + 997 * dim + 31 * seed)
        vals = [_genz_product([rng.random() for _ in range(dim)]) for _ in range(n)]
        err = math.fsum(vals) / n - 1.0
        sq_errs.append(err * err)
    return math.sqrt(math.fsum(sq_errs) / trials)


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Kronecker-sequence (root-chain b=1) QMC spike benchmark (B4.3, #361)"
    )
    parser.add_argument(
        "--verify",
        action="store_true",
        help="Verify float64 math.fsum output against exact Fraction oracle across the full grid.",
    )
    args = parser.parse_args(argv)

    primes = ceexp.first_primes(32)
    if args.verify:
        print(
            "| Dim d | Samples N | Exact Fraction (rounded) | float64 math.fsum | Exact abs diff |"
        )
        print("| ---: | ---: | ---: | ---: | ---: |")
        max_diff = Fraction(0)
        for d in (2, 4, 8, 16, 32):
            for n in (1024, 4096, 16384):
                exact_q = _root_chain_qmc_exact_rational_error(d, n, primes)
                e_rc = _root_chain_qmc_error(d, n, primes)
                diff_q = abs(Fraction.from_float(e_rc) - exact_q)
                if diff_q > max_diff:
                    max_diff = diff_q
                if diff_q > VERIFY_TOLERANCE:
                    raise SystemExit(
                        f"VERIFY FAILED at d={d}, N={n}: abs diff = {float(diff_q):.3e} > {float(VERIFY_TOLERANCE):.3e}"
                    )
                print(
                    f"| {d:>5} | {n:>9} | {float(exact_q):>24.8e} | {e_rc:>17.8e} | {float(diff_q):>14.3e} |"
                )
        print(
            f"\nVerified 15/15 grid points (tolerance {float(VERIFY_TOLERANCE):.1e}): "
            f"max exact abs diff = {float(max_diff):.3e}"
        )
        return

    print(
        "| Dim d | Samples N | Kronecker QMC (root-chain b=1) | Halton QMC | Monte Carlo (5-seed RMSE) |"
    )
    print("| ---: | ---: | ---: | ---: | ---: |")
    for d in (2, 4, 8, 16, 32):
        for n in (1024, 4096, 16384):
            e_rc = _root_chain_qmc_error(d, n, primes)
            e_ha = _halton_qmc_error(d, n, primes)
            e_mc = _mc_rmse(d, n, trials=5)
            print(f"| {d:>5} | {n:>9} | {e_rc:>30.3e} | {e_ha:>10.3e} | {e_mc:>25.3e} |")


if __name__ == "__main__":
    main()
