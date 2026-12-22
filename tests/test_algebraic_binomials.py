"""The closed-form bisection of irrational binomials and the term counts of
``certify_algebraic`` (#431), against the sign loop and the per-cell certificates of 4.1.0.

``_bisect_loop`` solves ``c_0 + c_n x^n`` with irrational real roots in closed form: one
integer n-th root gives the cell that the loop keeps after any number of steps. The loop of
``certify_algebraic`` counts the terms of each cell without building a certificate, and
certifies only the last cell. These tests run the sign loop and the per-cell certificates as
4.1.0 ran them, and require the same cells, steps, terms, errors and digests.
"""

from __future__ import annotations

import hashlib
import random
import unittest
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from fractions import Fraction
from typing import Any
from unittest import mock

from ceexp import _backend
from ceexp import algebraic as al
from ceexp import expansions as ex
from ceexp.certificate import certify_rational_interval

# Stopping rules of _bisect_loop: step limits (0 and negative stop at once), width targets
# (0 steps when already met), both, and the simplest-rational test off.
STOPS: tuple[dict[str, Any], ...] = (
    {"max_steps": 0},
    {"max_steps": 1},
    {"max_steps": 7},
    {"max_steps": 64},
    {"max_steps": 300},
    {"max_steps": -2},
    {"width_target": Fraction(1)},
    {"width_target": Fraction(1, 2**40)},
    {"width_target": Fraction(1, 2**333)},
    {"width_target": Fraction(5, 7 * 2**90)},
    {"width_target": Fraction(1, 3**60), "max_steps": 50},
    {"max_steps": 9, "check_simplest": False},
    {"width_target": Fraction(1, 2**75), "check_simplest": False},
)


def _binomial(n: int, c0: int, cn: int) -> al.IntPolynomial:
    return al.IntPolynomial([c0] + [0] * (n - 1) + [cn])


@contextmanager
def _sign_loop() -> Iterator[None]:
    """``_bisect_loop`` as 4.1.0 ran it: pure Python, one sign evaluation per step."""
    with _backend.force_stdlib(), mock.patch.object(al, "_binomial_bisect", lambda *args: None):
        yield


def _outcome(call: Callable[[], al.AlgebraicCertification]) -> tuple[Any, ...]:
    try:
        r = call()
    except (ValueError, IndexError) as exc:
        return ("error", type(exc).__name__, str(exc))
    c = r.certificate
    return (r.lo, r.hi, r.bisection_steps, r.exact_rational, r.terms, c.terms_sha256, c.interval_sha256)


@contextmanager
def _active_backend() -> Iterator[None]:
    """The backend the suite runs on, unchanged."""
    yield


@contextmanager
def _per_cell_certificates() -> Iterator[None]:
    """The loop of ``certify_algebraic`` counting each cell by its certificate, as 4.1.0 did."""
    with mock.patch.object(al, "_NestedCFTerms", _CertifiedCells), mock.patch.object(
        al, "_rational_interval_terms", _certified_terms
    ):
        yield


class _CertifiedCells:
    """Stands for ``_NestedCFTerms``: counts each cell by its certificate, as 4.1.0 did."""

    def __init__(self, max_terms: int | None) -> None:
        self.max_terms = max_terms

    def extend(self, lo_n: int, hi_n: int, den: int) -> int:
        cert = certify_rational_interval(
            "continued_fraction", Fraction(lo_n, den), Fraction(hi_n, den), max_terms=self.max_terms
        )
        return len(cert.terms)


def _certified_terms(
    algo: str, lo: Fraction, hi: Fraction, *, max_terms: int | None = None, guard: int | None = None
) -> list[int]:
    """Stands for ``_rational_interval_terms``: the terms of the full certificate."""
    return list(certify_rational_interval(algo, lo, hi, max_terms=max_terms, guard=guard).terms)


class TestBinomialBisection(unittest.TestCase):
    def test_closed_form_gives_the_cell_of_the_sign_loop(self) -> None:
        rng = random.Random(431)
        closed = by_loop = 0
        for _ in range(160):
            n = rng.choice((2, 2, 3, 3, 4, 5, 6, 7, 9))
            big = rng.random() < 0.15
            c0 = rng.choice((-1, 1)) * (rng.randrange(1, 10**30) if big else rng.randrange(1, 60))
            cn = rng.choice((-1, 1)) * (rng.randrange(1, 10**20) if big else rng.randrange(1, 12))
            if rng.random() < 0.2:  # rational roots: the loop keeps them
                a, b = rng.randrange(1, 9), rng.randrange(1, 6)
                c0, cn = -(a**n) * rng.choice((1, -1) if n % 2 else (1,)), b**n
            p_sf = _binomial(n, c0, cn).square_free_part()
            bound = Fraction(p_sf.cauchy_bound())
            starts = [(-bound, bound), (Fraction(-1, 2), bound)]  # across zero, both roots or one
            for lo, hi in al.isolate_roots(p_sf, -bound, bound):
                if lo < hi:
                    starts.append((lo, hi))
                    with _sign_loop():
                        a_lo, a_hi, _ = al._bisect_loop(p_sf, lo, hi, max_steps=rng.randrange(1, 30))
                    if a_lo < a_hi:
                        starts.append((a_lo, a_hi))
            for lo, hi in starts:
                kw = rng.choice(STOPS)
                with _sign_loop():
                    want = al._bisect_loop(p_sf, lo, hi, **kw)
                with _backend.force_stdlib():
                    self.assertEqual(al._bisect_loop(p_sf, lo, hi, **kw), want, (p_sf.coeffs, lo, hi, kw))
                # The active backend: gmpy2 for the integer root, or the kernel of ceexp-core.
                self.assertEqual(al._bisect_loop(p_sf, lo, hi, **kw), want, (p_sf.coeffs, lo, hi, kw))
                if al._binomial_bisect(p_sf, lo, hi, kw.get("width_target"), kw.get("max_steps")) is None:
                    by_loop += 1
                else:
                    closed += 1
        self.assertGreater(closed, 250)
        self.assertGreater(by_loop, 100)

    def test_only_binomials_with_irrational_real_roots_qualify(self) -> None:
        self.assertEqual(al._binomial_root((-2, 0, 0, 1)), (3, 2, 1))
        self.assertEqual(al._binomial_root((12, 0, 0, -6)), (3, 2, 1))  # content and signs
        self.assertEqual(al._binomial_root((-4, 0, 0, 0, 1)), (4, 4, 1))  # roots +-sqrt 2
        for coeffs in (
            (-8, 0, 0, 1),  # root 2
            (-27, 0, 0, 8),  # root 3/2
            (-16, 0, 0, 0, 1),  # roots +-2
            (2, 0, 1),  # no real root
            (-2, 1, 1),  # not a binomial
            (0, -2, 0, 1),  # root 0
            (-2, 1),  # degree 1
        ):
            self.assertIsNone(al._binomial_root(coeffs), coeffs)

    def test_rational_binomials_keep_their_exact_roots(self) -> None:
        for coeffs, root in (
            ([-8, 0, 0, 1], Fraction(2)),
            ([-27, 0, 0, 8], Fraction(3, 2)),
            ([-16, 0, 0, 0, 1], Fraction(2)),
            ([-9, 0, 4], Fraction(3, 2)),
        ):
            for lo, hi in ((Fraction(1), Fraction(5, 2)), (Fraction(5, 4), Fraction(7, 3))):
                got = _outcome(lambda: al.certify_algebraic(coeffs, lo, hi, target_terms=5))
                with _sign_loop():
                    want = _outcome(lambda: al.certify_algebraic(coeffs, lo, hi, target_terms=5))
                self.assertEqual(got, want)
                self.assertEqual(got[:2], (root, root))
                self.assertTrue(got[3])

    def test_counts_give_the_cells_of_per_cell_certificates(self) -> None:
        # Continued fractions take the incremental counter and the other expansions their
        # terms without a certificate; both must stop the loop on the cell where per-cell
        # certificates stopped it, or raise the same error. Engel, Pierce, Luroth and greedy
        # Egyptian terms need far more bits each than continued-fraction terms, so they are
        # asked for fewer.
        cf_kws: tuple[dict[str, Any], ...] = (
            {"target_terms": 1},
            {"target_terms": 9},
            {"target_terms": 120},
            {"target_terms": 40, "max_terms": 15, "max_bisection_steps": 300},
            {"target_terms": 150, "max_bisection_steps": 60},
            {"target_terms": 30, "guard": 40},
            {"target_terms": 30, "guard": 0},
            {"precision_bits": 90, "target_terms": 20},
        )
        other_kws: tuple[dict[str, Any], ...] = (
            {"target_terms": 1},
            {"target_terms": 5},
            {"target_terms": 8, "max_terms": 3, "max_bisection_steps": 200},  # never reaches 8 terms
            {"target_terms": 8, "max_bisection_steps": 12},
            {"target_terms": 4, "guard": 0},
            {"precision_bits": 40, "target_terms": 3},
        )
        roots: tuple[tuple[list[int], Any, Any], ...] = (
            ([-2, 0, 0, 1], None, None),  # 2^(1/3)
            ([-1, 0, 0, 3], None, None),  # 3^(-1/3), below 1 as Pierce and Luroth require
            ([-7, 0, 0, 0, 0, 2], None, None),  # (7/2)^(1/5)
            ([-3, 0, 1], Fraction(1), Fraction(2)),  # sqrt 3
            ([-3, 0, 1], Fraction(-2), Fraction(-1)),  # -sqrt 3
            ([-1, 0, 2], Fraction(0), Fraction(1)),  # 1/sqrt 2
            ([-1, -1, 0, 1], None, None),  # plastic number: the sign loop
            ([-1, 1, 1], Fraction(0), Fraction(1)),  # (sqrt 5 - 1)/2: the sign loop
            ([-2, 0, 1, 0, 1], Fraction(0), Fraction(3)),  # the rational root 1
        )
        cases: list[tuple[list[int], Any, Any, dict[str, Any]]] = []
        for poly, lo, hi in roots:
            for algo in ("continued_fraction", "engel", "pierce", "luroth", "greedy_egyptian"):
                for kw in cf_kws if algo == "continued_fraction" else other_kws:
                    cases.append((poly, lo, hi, {"expansion": algo, **kw}))
        cases.append(([-2, 0, 0, 1], Fraction(-1), Fraction(5, 2), {"target_terms": 200}))
        cases.append(([-3, 0, 1], Fraction(1, 3), Fraction(7, 3), {"target_terms": 200, "verify_unique": False}))
        # Without gmpy2 and ceexp-core, forcing stdlib changes nothing.
        modes = (False,) if _backend.gmpy2 is None and _backend.native() is None else (False, True)
        for poly, lo, hi, kw in cases:
            for forced in modes:
                with _backend.force_stdlib() if forced else _active_backend():
                    got = _outcome(lambda: al.certify_algebraic(poly, lo, hi, **kw))
                    with _per_cell_certificates():
                        want = _outcome(lambda: al.certify_algebraic(poly, lo, hi, **kw))
                self.assertEqual(got, want, (poly, lo, hi, kw, forced))

    def test_nested_cf_counts_equal_the_single_pass_reference(self) -> None:
        rng = random.Random(4310)
        checked = 0
        for trial in range(260):
            max_terms = rng.choice((None, None, None, 0, 1, 6, 40))
            den = rng.randrange(1, 10 ** rng.randrange(1, 30))
            if trial % 4 == 0:
                # An endpoint at a convergent: its expansion ends on a shared term.
                terms = [rng.randrange(0, 5)] + [rng.randrange(1, 9) for _ in range(rng.randrange(1, 12))]
                value = Fraction(terms[-1])
                for t in reversed(terms[:-1]):
                    value = t + 1 / value
                den = value.denominator * rng.randrange(1, 50)
                lo_n = value.numerator * (den // value.denominator)
            else:
                lo_n = rng.randrange(0, 20 * den)
            hi_n = lo_n + rng.randrange(0, den)
            counter = ex._NestedCFTerms(max_terms)
            for _ in range(rng.randrange(1, 7)):
                want = len(ex._cf_single_pass_reference(lo_n, den, hi_n, den, max_terms))
                self.assertEqual(counter.extend(lo_n, hi_n, den), want, (lo_n, hi_n, den, max_terms))
                checked += 1
                # A cell inside: a finer denominator, and endpoints kept or moved inward.
                k = rng.choice((1, 3, 17, 64))
                factor = rng.choice((1, 1, 3, 10))
                den, lo_n, hi_n = (den << k) * factor, (lo_n << k) * factor, (hi_n << k) * factor
                width = hi_n - lo_n
                a = rng.choice((0, rng.randrange(0, width + 1)))
                b = rng.choice((width, rng.randrange(a, width + 1)))
                lo_n, hi_n = lo_n + a, lo_n + b
        self.assertGreater(checked, 700)

    def test_cube_root_of_two_to_3000_terms_as_4_1_0(self) -> None:
        # The algebraic workload of benchmarks/bench_release.py. The digests are those of
        # 4.1.0, the same on stdlib, gmpy2 and rust.
        for forced in (False, True):
            with _backend.force_stdlib() if forced else _active_backend():
                r = al.certify_algebraic([-2, 0, 0, 1], target_terms=3_000)
            ends = f"{r.lo.numerator}/{r.lo.denominator} {r.hi.numerator}/{r.hi.denominator}"
            self.assertEqual((r.bisection_steps, len(r.terms)), (10_134, 3_000))
            self.assertEqual(
                hashlib.sha256(ends.encode()).hexdigest(),
                "e35fa5f88885e4e56de50345e243cdf0ed5a21eae974d33a86ce537a556222e8",
            )
            self.assertEqual(
                r.certificate.terms_sha256,
                "2012dfc923d39b15963bc5b05fae699e862174d98c8eeced9add5d11e73c006c",
            )
            self.assertEqual(
                r.certificate.interval_sha256,
                "4c5f51008a22b2a35aa68989a8061310209faadd571fc63dc8d9bf5bcca3de73",
            )


if __name__ == "__main__":
    unittest.main()
