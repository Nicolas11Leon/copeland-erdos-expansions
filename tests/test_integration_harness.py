"""Unit tests for the Phase 2 harness of the integration spike (`benchmarks/bench_integration_harness.py`, B4.3).

The exact integrals of the six Genz families are checked against an independent tensor
Gauss-Legendre rule, split where the integrand has a kink or a jump, and the corner peak
against inclusion-exclusion. These tests need mpmath; the vectorized integrands, numpy.
"""

from __future__ import annotations

import itertools
import math
from pathlib import Path
import random
import sys
import unittest

BENCH_DIR = Path(__file__).resolve().parents[1] / "benchmarks"
if not (BENCH_DIR / "bench_integration_harness.py").exists():
    raise unittest.SkipTest("benchmarks/bench_integration_harness.py is not packaged in sdist")
if str(BENCH_DIR) not in sys.path:
    sys.path.insert(0, str(BENCH_DIR))

import bench_integration_harness as harness  # noqa: E402

try:
    import mpmath
except ImportError:  # pragma: no cover - depends on the environment
    mpmath = None

try:
    import numpy
except ImportError:  # pragma: no cover - depends on the environment
    numpy = None


def _legendre(n: int, x: float) -> tuple[float, float]:
    """``P_n(x)`` and ``P_n'(x)`` by the three-term recurrence."""
    p0, p1 = 1.0, x
    for k in range(2, n + 1):
        p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
    return p1, n * (x * p1 - p0) / (x * x - 1.0)


def _gauss_legendre(n: int) -> tuple[list[float], list[float]]:
    """Nodes and weights of the ``n``-point Gauss-Legendre rule on [0, 1]."""
    nodes, weights = [], []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p, dp = _legendre(n, x)
            step = p / dp
            x -= step
            if abs(step) < 1e-15:
                break
        _, dp = _legendre(n, x)
        nodes.append(0.5 * (1.0 + x))
        weights.append(1.0 / ((1.0 - x * x) * dp * dp))
    return nodes, weights


def _tensor_integral(family: str, a: list[float], u: list[float], n: int) -> float:
    """The integral by a tensor Gauss-Legendre rule, each axis split at ``u_j``."""
    gl_x, gl_w = _gauss_legendre(n)
    axes = []
    for uj in u:
        xs, ws = [], []
        for lo, hi in ((0.0, uj), (uj, 1.0)):
            for x, w in zip(gl_x, gl_w):
                xs.append(lo + (hi - lo) * x)
                ws.append((hi - lo) * w)
        axes.append((xs, ws))
    terms = []
    for idx in itertools.product(*(range(len(axis[0])) for axis in axes)):
        point = [axes[j][0][i] for j, i in enumerate(idx)]
        weight = math.prod(axes[j][1][i] for j, i in enumerate(idx))
        terms.append(weight * harness.genz_value(family, point, a, u))
    return math.fsum(terms)


class TestParameters(unittest.TestCase):
    def test_parameters_are_deterministic_and_normalized(self) -> None:
        for family in harness.FAMILIES:
            for dim in (2, 5, 32):
                a, u = harness.genz_parameters(family, dim)
                self.assertEqual((a, u), harness.genz_parameters(family, dim))
                self.assertEqual(len(a), dim)
                self.assertEqual(len(u), dim)
                self.assertTrue(all(x > 0 for x in a))
                self.assertTrue(all(0.0 <= x < 1.0 for x in u))
                self.assertAlmostEqual(math.fsum(a), harness.DIFFICULTY[family], places=12)
                self.assertNotEqual(a, harness.genz_parameters(family, dim, seed=1)[0])

    def test_oscillatory_phase_is_a_multiple_of_two_pi(self) -> None:
        for dim in (2, 3, 16, 32):
            a, u = harness.genz_parameters("oscillatory", dim)
            phase = 2 * math.pi * u[0] + math.fsum(a) / 2
            self.assertAlmostEqual(math.cos(phase), 1.0, places=12)

    def test_rejects_bad_arguments(self) -> None:
        with self.assertRaises(ValueError):
            harness.genz_parameters("peak", 4)
        for dim in (1, 0, True, 2.0):
            with self.assertRaises(ValueError):
                harness.genz_parameters("gaussian", dim)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            harness.genz_value("peak", [0.5, 0.5], [1.0, 1.0], [0.5, 0.5])

    def test_relative_rmse(self) -> None:
        self.assertEqual(harness.relative_rmse([3.0, 1.0], 2.0), 0.5)
        self.assertEqual(harness.relative_rmse([-1.0], -2.0), 0.5)
        with self.assertRaises(ValueError):
            harness.relative_rmse([], 1.0)
        with self.assertRaises(ValueError):
            harness.relative_rmse([1.0], 0.0)


@unittest.skipIf(mpmath is None, "mpmath is not installed")
class TestExactIntegrals(unittest.TestCase):
    def test_exact_integrals_match_a_tensor_gauss_legendre_rule(self) -> None:
        for family in harness.FAMILIES:
            for dim, n in ((2, 40), (3, 16)):
                a, u = harness.genz_parameters(family, dim)
                exact = harness.genz_exact(family, a, u)
                rule = _tensor_integral(family, a, u, n)
                self.assertLess(abs(exact - rule) / abs(exact), 1e-9, (family, dim, exact, rule))

    def test_corner_peak_matches_inclusion_exclusion(self) -> None:
        # int (1 + a.x)^-(d+1) dx = (1 / (d! prod a)) sum_v (-1)^|v| / (1 + a.v), v in {0, 1}^d
        ctx = mpmath.MPContext()
        ctx.dps = 60
        for dim in range(2, 9):
            a, u = harness.genz_parameters("corner_peak", dim)
            av = [ctx.mpf(x) for x in a]
            total = ctx.fsum(
                (-1) ** sum(v) / (1 + ctx.fsum(ai for ai, vi in zip(av, v) if vi))
                for v in itertools.product((0, 1), repeat=dim)
            )
            reference = total / (ctx.factorial(dim) * ctx.fprod(av))
            exact = harness.genz_exact("corner_peak", a, u)
            self.assertLess(abs(exact - float(reference)) / float(reference), 1e-13, dim)

    def test_oscillatory_integral_equals_its_amplitude(self) -> None:
        for dim in (2, 8, 32):
            a, u = harness.genz_parameters("oscillatory", dim)
            amplitude = math.prod(abs(2 * math.sin(ai / 2) / ai) for ai in a)
            exact = harness.genz_exact("oscillatory", a, u)
            self.assertLess(abs(exact - amplitude) / amplitude, 1e-12, dim)


class TestKroneckerPoints(unittest.TestCase):
    def test_root_chains_give_the_quantized_fractional_parts(self) -> None:
        radicands = [2, 3, 5, 7, 11]
        cols = harness.kronecker_rootchain(5, 300, radicands)
        self.assertEqual(len(cols), 5)
        scale = 1 << harness.Q_BITS
        for p, col in zip(radicands, cols):
            self.assertEqual(len(col), 300)
            for k, x in enumerate(col, start=1):
                self.assertTrue(0.0 <= x < 1.0)
                # floor(Q {k sqrt(p)}) = floor(Q k sqrt(p)) - Q floor(k sqrt(p)), without the modulo.
                expected = math.isqrt(p * (k * scale) ** 2) - math.isqrt(p * k * k) * scale
                self.assertEqual(x, expected / scale)
                approx = (k * math.sqrt(p)) % 1.0
                gap = abs(approx - x)
                self.assertLess(min(gap, 1.0 - gap), 1e-12)
        coarse = harness.kronecker_rootchain(2, 4, radicands, q_bits=4)
        self.assertEqual(coarse[0], [(math.isqrt(2 * 256 * k * k) % 16) / 16 for k in range(1, 5)])

    def test_rejects_bad_arguments(self) -> None:
        for q_bits in (0, 54, True, 8.0):
            with self.assertRaises(ValueError):
                harness.kronecker_rootchain(2, 4, [2, 3], q_bits=q_bits)  # type: ignore[arg-type]
        for radicands in ([4, 3], [2, 8], [2]):
            with self.assertRaises(ValueError):
                harness.kronecker_rootchain(2, 4, radicands)


@unittest.skipIf(numpy is None, "numpy is not installed")
class TestVectorizedValues(unittest.TestCase):
    def test_vectorized_values_match_the_scalar_ones(self) -> None:
        rng = random.Random(7)
        for family in harness.FAMILIES:
            for dim in (2, 7):
                a, u = harness.genz_parameters(family, dim)
                points = [[rng.random() for _ in range(dim)] for _ in range(200)]
                # Points on both sides of the jumps of the discontinuous family.
                points += [[u[0] - 1e-3, u[1] - 1e-3] + [0.5] * (dim - 2), [u[0] + 1e-3] + [0.5] * (dim - 1)]
                values = harness.genz_values(family, numpy.array(points), a, u)
                for point, value in zip(points, values.tolist()):
                    scalar = harness.genz_value(family, point, a, u)
                    self.assertLessEqual(abs(value - scalar), 1e-12 * max(abs(scalar), 1e-300), (family, dim))


class TestGridReport(unittest.TestCase):
    def test_grid_report_has_one_table_per_family_over_the_full_grid(self) -> None:
        report = BENCH_DIR / "results" / "spike_integration_genz_grid_x86_64.md"
        self.assertTrue(report.exists(), f"missing report: {report}")
        lines = report.read_text(encoding="utf-8").splitlines()
        headings = [line for line in lines if line.startswith("## ")]
        expected = [f"## {f.replace('_', ' ')} (||a||_1 = {harness.DIFFICULTY[f]})" for f in harness.FAMILIES]
        self.assertEqual(headings, expected + ["## Time to generate the point sets"])

        tables: list[list[list[str]]] = []
        current: list[list[str]] = []
        for line in lines + [""]:
            if line.startswith("|") and line.endswith("|"):
                current.append([c.strip() for c in line[1:-1].split("|")])
            elif current:
                tables.append(current)
                current = []
        self.assertEqual(len(tables), len(harness.FAMILIES) + 1)

        grid = [(d, f"2^{m}") for d in harness.DIMENSIONS for m in harness.LOG2_SIZES]
        for table in tables[:-1]:
            header, _, *rows = table
            self.assertEqual(header, ["d", "N", *harness.METHODS])
            self.assertEqual([(int(row[0]), row[1]) for row in rows], grid)
            for row in rows:
                self.assertEqual(len(row), len(header), row)
                errors = [float(cell.strip("*")) for cell in row[2:]]
                bold = [i for i, cell in enumerate(row[2:]) if cell.startswith("**")]
                # The lowest error of each row, and only it, is in bold.
                self.assertEqual(len(bold), 1, row)
                self.assertEqual(errors[bold[0]], min(errors), row)

        header, _, *rows = tables[-1]
        self.assertEqual(header[:2], ["d", "N"])
        n = 1 << max(harness.LOG2_SIZES)
        self.assertEqual([(int(row[0]), int(row[1])) for row in rows], [(d, n) for d in harness.DIMENSIONS])
        self.assertTrue(all(len(row) == len(header) for row in rows))


if __name__ == "__main__":
    unittest.main()
