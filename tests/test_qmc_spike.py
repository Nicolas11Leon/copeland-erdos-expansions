"""Unit tests for the B4.3 Kronecker-sequence (root-chain b=1) QMC spike harness (`benchmarks/bench_qmc_rootchains.py`)."""

from __future__ import annotations

from fractions import Fraction
import math
from pathlib import Path
import random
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


def _independent_mc_rmse(dim: int, n: int, trials: int) -> float:
    """Independent reference replicating all `trials` seeds explicitly."""
    sq_errs = []
    for seed in range(trials):
        rng = random.Random(20261219 + 997 * dim + 31 * seed)
        acc = 0.0
        vals = []
        for _ in range(n):
            prod = 1.0
            for j in range(1, dim + 1):
                x = rng.random()
                prod *= (abs(4.0 * x - 2.0) + j) / (1.0 + j)
            vals.append(prod)
        acc = math.fsum(vals) / n - 1.0
        sq_errs.append(acc * acc)
    return math.sqrt(math.fsum(sq_errs) / trials)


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
        tol = Fraction(1, 10**16)
        for d, n in ((2, 256), (4, 256), (8, 256), (16, 128)):
            exact_q = qmc._root_chain_qmc_exact_rational_error(d, n, primes)
            fsum_err = qmc._root_chain_qmc_error(d, n, primes)
            self.assertLessEqual(abs(Fraction.from_float(fsum_err) - exact_q), tol)

    def test_halton_and_mc_baselines_match_independent_oracles(self) -> None:
        # Exact radical-inverse checks kill mutations in _halton_val.
        self.assertAlmostEqual(qmc._halton_val(1, 2), 0.5, places=15)
        self.assertAlmostEqual(qmc._halton_val(6, 2), 0.375, places=15)
        self.assertAlmostEqual(qmc._halton_val(5, 3), 7.0 / 9.0, places=15)

        primes = ceexp.first_primes(4)
        # Direct 1-point Halton check at d=2, N=1: x = (1/2, 1/3).
        # g_2(1/2, 1/3) = ((|2 - 2| + 1)/2) * ((|4/3 - 2| + 2)/3) = (1/2) * (8/9) = 4/9 -> |4/9 - 1| = 5/9.
        self.assertAlmostEqual(qmc._halton_qmc_error(2, 1, primes), 5.0 / 9.0, places=15)

        # Independent 5-seed (both default and explicit) and 1-seed MC RMSE checks kill Q4.
        rmse_default = qmc._mc_rmse(4, 64)
        rmse_5 = qmc._mc_rmse(4, 64, trials=5)
        expected_5 = _independent_mc_rmse(4, 64, trials=5)
        self.assertEqual(rmse_default, rmse_5)
        self.assertAlmostEqual(rmse_5, expected_5, places=15)
        self.assertAlmostEqual(rmse_5, 0.05874035985465711, places=14)

        rmse_1 = qmc._mc_rmse(4, 64, trials=1)
        expected_1 = _independent_mc_rmse(4, 64, trials=1)
        self.assertAlmostEqual(rmse_1, expected_1, places=15)
        self.assertNotEqual(rmse_5, rmse_1)

    def test_input_validation_rejects_invalid_arguments_and_bases(self) -> None:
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

        # Base validation: base=1 would hang Halton forever if not rejected immediately.
        for bad_base in (0, 1, -2, False, True):
            with self.assertRaises(ValueError):
                qmc._halton_val(1, bad_base)
            with self.assertRaises(ValueError):
                qmc._halton_qmc_error(1, 4, [bad_base])
            with self.assertRaises(ValueError):
                qmc._root_chain_qmc_error(1, 4, [bad_base])
            with self.assertRaises(ValueError):
                qmc._root_chain_qmc_exact_rational_error(1, 4, [bad_base])

        # Duplicate bases and insufficient list length must be rejected.
        for bad_dim, bad_list in ((2, [2, 2]), (3, [2, 3, 2]), (2, [2])):
            with self.assertRaises(ValueError):
                qmc._halton_qmc_error(bad_dim, 4, bad_list)
            with self.assertRaises(ValueError):
                qmc._root_chain_qmc_error(bad_dim, 4, bad_list)
            with self.assertRaises(ValueError):
                qmc._root_chain_qmc_exact_rational_error(bad_dim, 4, bad_list)

        # Halton requires pairwise-coprime bases; correlated bases like [2, 4] or [6, 9] fail.
        for bad_dim, bad_bases in ((2, [2, 4]), (2, [6, 9]), (3, [4, 6, 9])):
            with self.assertRaises(ValueError):
                qmc._halton_qmc_error(bad_dim, 4, bad_bases)
        # Pairwise-coprime composite bases [4, 9] remain valid for Halton.
        self.assertGreaterEqual(qmc._halton_qmc_error(2, 16, [4, 9]), 0.0)

        # Classical Kronecker sequences {k * sqrt(p_j)} require radicands >= 2 with distinct
        # squarefree cores > 1 (Besicovitch's theorem) for Q-linear independence and equidistribution.
        for bad_dim, bad_rads in (
            (1, [4]),
            (2, [4, 9]),
            (2, [2, 9]),
            (2, [2, 8]),
            (2, [3, 12]),
            (3, [2, 3, 18]),
        ):
            with self.assertRaises(ValueError):
                qmc._root_chain_qmc_error(bad_dim, 8, bad_rads)
            with self.assertRaises(ValueError):
                qmc._root_chain_qmc_exact_rational_error(bad_dim, 8, bad_rads)
        # Distinct squarefree cores > 1 (e.g. [6, 10]) are valid and match the exact oracle.
        self.assertEqual(
            qmc._root_chain_qmc_exact_rational_error(2, 16, [6, 10], scale=1 << 20),
            _independent_fraction_genz_error(2, 16, [6, 10], scale=1 << 20),
        )

    def test_degenerate_negative_controls_exact_bias_identities(self) -> None:
        # Correlated Halton bases (2, 4) have exact dyadic coordinates phi_2(k), phi_4(k).
        # On g_2(x, y) = ((|4x-2|+1)/2) * ((|4y-2|+2)/3), for every N = 4^m (m >= 1):
        #   (1/N) * sum_{k=1}^N g_2(phi_2(k), phi_4(k)) - 1 = 1/24 - 11/(6 N^2) + 1/(3 N^3).
        for n in (4, 16, 64, 256):
            total = Fraction(0)
            for k in range(1, n + 1):
                x = Fraction.from_float(qmc._halton_val(k, 2))
                y = Fraction.from_float(qmc._halton_val(k, 4))
                total += ((abs(4 * x - 2) + 1) / Fraction(2)) * (
                    (abs(4 * y - 2) + 2) / Fraction(3)
                )
            signed_bias = total / n - 1
            expected = Fraction(1, 24) - Fraction(11, 6 * n * n) + Fraction(1, 3 * n * n * n)
            self.assertEqual(signed_bias, expected)
            if n == 4:
                self.assertEqual(signed_bias, Fraction(-13, 192))

        # Perfect-square radicands [4, 9] collapse every coordinate to 0, giving constant error 1.
        self.assertEqual(
            _independent_fraction_genz_error(2, 16, [4, 9], scale=1 << 20),
            Fraction(1),
        )

    def test_spike_report_markdown_tables_have_well_formed_columns(self) -> None:
        report = BENCH_DIR / "results" / "spike_certified_integration_x86_64.md"
        self.assertTrue(report.exists(), f"missing report: {report}")
        tables: list[list[list[str]]] = []
        current: list[list[str]] = []
        for raw in report.read_text(encoding="utf-8").splitlines():
            line = raw.strip()
            if line.startswith("|") and line.endswith("|"):
                cells = [c.strip() for c in line[1:-1].split("|")]
                current.append(cells)
            elif current:
                tables.append(current)
                current = []
        if current:
            tables.append(current)

        # Expect 5 tables. Phase 1: 1D tanh-sinh (7 cols, 12 data rows), tails (4 cols, 2 rows)
        # and QMC grid (6 cols, 15 data rows). Phase 2 (section 3): quadrature against mpmath,
        # Arb and SciPy (5 cols, 4 rows) and lowest-error counts on the Genz grid (8 cols, 6 rows).
        self.assertEqual(len(tables), 5)
        expected_shapes = [(7, 12), (4, 2), (6, 15), (5, 4), (8, 6)]
        for idx, (tbl, (exp_cols, exp_rows)) in enumerate(zip(tables, expected_shapes, strict=True)):
            self.assertEqual(len(tbl) - 2, exp_rows, f"table {idx} data row count mismatch")
            for row_idx, row in enumerate(tbl):
                self.assertEqual(
                    len(row),
                    exp_cols,
                    f"table {idx} row {row_idx} has {len(row)} columns (expected {exp_cols}): {row}",
                )


if __name__ == "__main__":
    unittest.main()
