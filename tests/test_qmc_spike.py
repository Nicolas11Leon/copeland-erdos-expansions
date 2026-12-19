"""Unit tests for the B4.3 QMC root-chain spike harness (`benchmarks/bench_qmc_rootchains.py`)."""

from __future__ import annotations

from fractions import Fraction
import math
from pathlib import Path
import sys
import unittest

import ceexp

BENCH_DIR = Path(__file__).resolve().parents[1] / "benchmarks"
if not (BENCH_DIR / "bench_qmc_rootchains.py").exists():
    raise unittest.SkipTest("benchmarks/bench_qmc_rootchains.py is not packaged in sdist")
if str(BENCH_DIR) not in sys.path:
    sys.path.insert(0, str(BENCH_DIR))

import bench_qmc_rootchains as qmc  # noqa: E402


def _independent_fraction_genz_error(dim: int, n: int, primes: list[int], scale: int) -> Fraction:
    """Independent reference computing each factor directly in ``Fraction`` without factorial shortcut."""
    total = Fraction(0)
    for k in range(1, n + 1):
        prod = Fraction(1)
        for j in range(1, dim + 1):
            p = primes[j - 1]
            u = math.isqrt(k * k * p * scale * scale) % scale
            x = Fraction(u, scale)
            prod *= (abs(4 * x - 2) + j) / Fraction(1 + j)
        total += prod
    return abs(total / n - 1)


class TestQmcRootChainsSpike(unittest.TestCase):
    def test_exact_rational_oracle_matches_independent_fraction_product(self) -> None:
        primes = ceexp.first_primes(16)
        for d in (1, 2, 4, 8):
            for n in (1, 8, 32):
                for scale in (64, 1 << 20, 1 << 53):
                    got = qmc._root_chain_qmc_exact_rational_error(d, n, primes, scale=scale)
                    self.assertIsInstance(got, Fraction)
                    expected = _independent_fraction_genz_error(d, n, primes, scale=scale)
                    self.assertEqual(got, expected)

    def test_fsum_matches_exact_fraction_within_1e16(self) -> None:
        primes = ceexp.first_primes(16)
        for d, n in ((2, 256), (4, 256), (8, 256), (16, 128)):
            exact_q = qmc._root_chain_qmc_exact_rational_error(d, n, primes)
            fsum_err = qmc._root_chain_qmc_error(d, n, primes)
            self.assertLessEqual(abs(float(exact_q) - fsum_err), 1e-16)

    def test_halton_and_mc_baselines_are_deterministic_and_exact(self) -> None:
        # Exact radical-inverse checks kill mutations in _halton_val.
        self.assertAlmostEqual(qmc._halton_val(1, 2), 0.5, places=15)
        self.assertAlmostEqual(qmc._halton_val(6, 2), 0.375, places=15)
        self.assertAlmostEqual(qmc._halton_val(5, 3), 7.0 / 9.0, places=15)

        primes = ceexp.first_primes(4)
        # Direct 1-point Halton check at d=2, N=1: x = (1/2, 1/3).
        # g_2(1/2, 1/3) = ((|2 - 2| + 1)/2) * ((|4/3 - 2| + 2)/3) = (1/2) * (8/9) = 4/9 -> |4/9 - 1| = 5/9.
        self.assertAlmostEqual(qmc._halton_qmc_error(2, 1, primes), 5.0 / 9.0, places=15)

        # Deterministic MC RMSE must be reproducible and sensitive to trial count.
        rmse_5 = qmc._mc_rmse(4, 64, trials=5)
        self.assertEqual(rmse_5, qmc._mc_rmse(4, 64, trials=5))
        self.assertNotEqual(rmse_5, qmc._mc_rmse(4, 64, trials=1))

    def test_input_validation_rejects_invalid_arguments(self) -> None:
        primes = ceexp.first_primes(4)
        for bad_val in (0, -1, True, False):
            with self.assertRaises(ValueError):
                qmc._root_chain_qmc_error(bad_val, 8, primes)
            with self.assertRaises(ValueError):
                qmc._root_chain_qmc_error(2, bad_val, primes)
            with self.assertRaises(ValueError):
                qmc._root_chain_qmc_exact_rational_error(2, 8, primes, scale=bad_val)
            with self.assertRaises(ValueError):
                qmc._mc_rmse(2, 8, trials=bad_val)
        with self.assertRaises(ValueError):
            qmc._root_chain_qmc_error(5, 8, primes)
        with self.assertRaises(ValueError):
            qmc._halton_qmc_error(5, 8, primes)


if __name__ == "__main__":
    unittest.main()
