"""Differential tests: the contract-6 kernels of ``ceexp-core`` against the Python reference.

Contract version 6 adds Rust twins of the primality test, prime factors, multiplicative
orders, Legendre symbols and prime-concatenation residues of ``ceexp.residue``, of the
root carry chains and quadratic-unit expansions of ``ceexp.experimental.rootchains``, of
the Laurent-series coefficient loops of ``ceexp.laurent`` and of the polynomial
arithmetic, Sturm sequences, root isolation and bisection of ``ceexp.algebraic``. These
tests call the native functions directly and compare each with its Python twin run under
``force_stdlib()``: the same value for every argument inside the native domain, and an
exception that ``ceexp`` catches (``ValueError``, ``ZeroDivisionError``) for every
argument outside it (``ceexp`` then runs its Python code; see
``tests/test_native_dispatch.py``). The module is skipped when ``ceexp-core`` is not
installed.
"""

from __future__ import annotations

import random
import unittest
from collections.abc import Callable, Iterator
from fractions import Fraction
from typing import Any

from ceexp import _backend
from ceexp import algebraic as al
from ceexp import laurent as la
from ceexp import residue as rs
from ceexp.constant import first_primes
from ceexp.experimental import rootchains as rc

try:
    from hypothesis import given, settings, strategies as st

    HAS_HYPOTHESIS = True
except ImportError:  # pragma: no cover - optional dev dependency
    HAS_HYPOTHESIS = False

KERNELS = (
    "is_probable_prime",
    "prime_factors",
    "multiplicative_order",
    "legendre_symbol",
    "concatenation_residues",
    "root_chain",
    "quad_unit_map",
    "series_inverse",
    "series_product",
    "rational_series",
    "poly_pseudo_rem",
    "poly_exact_div",
    "poly_gcd",
    "poly_square_free_part",
    "sturm_sequence",
    "sturm_variations",
    "isolate_roots",
    "simplest_rational_between",
    "root_bisect",
)
REFUSED = (ValueError, ZeroDivisionError)
QUAD_MODES = ("continued_fraction", "engel", "pierce", "luroth", "greedy_egyptian")
# Strong pseudoprimes to several bases, Carmichael numbers, and primes near 2^64.
SPECIAL_INTEGERS = (
    0, 1, 2, 3, 4, 37, 41, 561, 2_047, 41_041, 825_265, 1_373_653, 25_326_001,
    3_215_031_751, 2_152_302_898_747, 3_474_749_660_383, 341_550_071_728_321,
    3_825_123_056_546_413_051, 2**61 - 1, 2**64 - 59, 2**64 - 1, 2**64, 2**64 + 13,
    2**89 - 1, 2**107 - 1, 2**127 - 1, (2**61 - 1) * (2**31 - 1), (2**64 + 13) ** 2,
)


def _outcome(fn: Callable[..., Any], *args: Any, **kwargs: Any) -> tuple[Any, ...]:
    """``("ok", value)`` or ``("error", exception type)``."""
    try:
        return ("ok", fn(*args, **kwargs))
    except Exception as exc:  # the exception type is what is compared
        return ("error", type(exc))


def _pair(x: Fraction) -> tuple[int, int]:
    return (x.numerator, x.denominator)


def _pairs(xs: list[Fraction]) -> list[tuple[int, int]]:
    return [_pair(x) for x in xs]


def _fractions(pairs: list[tuple[int, int]]) -> list[Fraction]:
    return [Fraction(n, d) for n, d in pairs]


def _random_series(rng: random.Random, length: int, zeros: bool = False) -> list[Fraction]:
    out = []
    for _ in range(length):
        if zeros and rng.random() < 0.3:
            out.append(Fraction(0))
        else:
            out.append(Fraction(rng.randrange(-40, 41), rng.choice((1, 1, 2, 3, 4, 7, 10, 12))))
    return out


def _random_poly(rng: random.Random, degree: int, bits: int) -> al.IntPolynomial:
    coeffs = [rng.getrandbits(bits) - (1 << (bits - 1)) for _ in range(degree)]
    lead = rng.getrandbits(bits) | 1
    return al.IntPolynomial(coeffs + [lead if rng.random() < 0.5 else -lead])


def _polys(rng: random.Random) -> Iterator[al.IntPolynomial]:
    """Products of linear and quadratic factors (rational and repeated roots) and dense
    random polynomials."""
    for _ in range(40):
        p = al.IntPolynomial([rng.choice((1, -1, 2, 3))])
        for _ in range(rng.randrange(1, 6)):
            if rng.random() < 0.6:
                p = p * al.IntPolynomial([rng.randrange(-9, 10), rng.randrange(1, 6)])
            else:
                p = p * al.IntPolynomial([rng.randrange(-9, 10), rng.randrange(-4, 5), 1])
        if rng.random() < 0.3:
            p = p * p
        yield p
    for degree, bits in ((1, 8), (2, 8), (3, 40), (6, 8), (9, 70), (14, 20)):
        yield _random_poly(rng, degree, bits)


@unittest.skipUnless(_backend.HAS_RUST, "ceexp-core is not installed")
class TestNativeContract6(unittest.TestCase):
    native: Any

    @classmethod
    def setUpClass(cls) -> None:
        with _backend.force_backend("rust"):
            cls.native = _backend.native()

    def reference(self, fn: Callable[..., Any], *args: Any, **kwargs: Any) -> tuple[Any, ...]:
        with _backend.force_stdlib():
            return _outcome(fn, *args, **kwargs)

    def assert_refused(self, kernel: str, *args: Any) -> None:
        with self.assertRaises(REFUSED, msg=f"{kernel}{args!r}"):
            getattr(self.native, kernel)(*args)

    # -- contract ------------------------------------------------------------------

    def test_contract_lists_every_function(self) -> None:
        self.assertEqual(self.native.CONTRACT_VERSION, _backend.NATIVE_CONTRACT)
        self.assertGreaterEqual(_backend.NATIVE_CONTRACT, 6)
        for name in KERNELS:
            self.assertTrue(callable(getattr(self.native, name)), name)

    # -- residue -------------------------------------------------------------------

    def test_primality_and_prime_factors(self) -> None:
        rng = random.Random(64)
        numbers = list(SPECIAL_INTEGERS)
        numbers += [rng.randrange(0, 10**6) for _ in range(300)]
        numbers += [rng.getrandbits(64) for _ in range(300)]
        numbers += [rng.getrandbits(rng.choice((65, 80, 128, 300))) | 1 for _ in range(300)]
        for n in numbers:
            self.assertEqual(self.native.is_probable_prime(n), self.reference(rs._is_prime_mr, n)[1], n)
        # Pollard's rho splits the composites above the trial-division bound, below and
        # above 2^64; the factor sets are unique, so they must match.
        factor_cases = [m for m in numbers if 0 < m < 2**90][:250]
        factor_cases += [(2**31 - 1) * (2**61 - 1), (2**61 - 1) * 3**5 * 1_000_003, 10_007 * 10_009 * 99_991]
        for n in factor_cases:
            got = self.native.prime_factors(n)
            self.assertEqual(got, sorted(self.reference(rs._prime_factors, n)[1]), n)
            self.assertTrue(all(type(f) is int for f in got))
        self.assertIs(self.native.is_probable_prime(-7), False)
        self.assert_refused("prime_factors", 0)
        self.assert_refused("prime_factors", -12)

    def test_orders_and_legendre_symbols(self) -> None:
        rng = random.Random(7)
        primes = first_primes(400)[1:] + [2**61 - 1, 2**64 + 13, 2**89 - 1]
        for p in primes:
            for a in (2, 3, 10, -1, -5, rng.randrange(-10**12, 10**12), p + 2, 3 * p):
                order = self.reference(rs.multiplicative_order, a, p)
                if order[0] == "ok":
                    self.assertEqual(self.native.multiplicative_order(a, p), order[1], (a, p))
                else:
                    self.assert_refused("multiplicative_order", a, p)
                self.assertEqual(self.native.legendre_symbol(a, p), self.reference(rs.legendre, a, p)[1], (a, p))
        for p in (0, 1, 2, 4, 9, 15, 561, -7):
            self.assertEqual(self.reference(rs.legendre, 3, p)[0], "error")
            self.assert_refused("legendre_symbol", 3, p)
        for p in (0, 1, 4, 561, -7):
            self.assertEqual(self.reference(rs.multiplicative_order, 3, p)[0], "error")
            self.assert_refused("multiplicative_order", 3, p)
        self.assert_refused("multiplicative_order", 14, 7)

    def test_concatenation_residues(self) -> None:
        for n_terms, base in ((0, 10), (1, 10), (500, 10), (3000, 2), (800, 3), (800, 16), (300, 1_000_003)):
            primes, counts, residues = self.reference(rs.residues, n_terms, base)[1]
            self.assertEqual(self.native.concatenation_residues(primes, base), (counts, residues), (n_terms, base))
        self.assert_refused("concatenation_residues", [2, 3], 1)
        self.assert_refused("concatenation_residues", [0], 10)

    # -- rootchains ----------------------------------------------------------------

    def check_chain(self, values: list[int], base: int, model: str, guard: int, m: int) -> None:
        expected = self.reference(rc.certified_root_chain, values, base, model=model, guard_bits=guard, root_order=m)
        if expected[0] == "error":
            self.assert_refused("root_chain", values, base, model, guard, m)
            return
        carries, remainders = self.native.root_chain(values, base, model, guard, m)
        self.assertEqual(tuple(carries), expected[1].carries, (base, model, guard, m))
        self.assertEqual(tuple(remainders), expected[1].remainders, (base, model, guard, m))
        self.assertTrue(all(type(c) is int for c in carries))

    def test_root_chains(self) -> None:
        rng = random.Random(9)
        primes = first_primes(600)
        for base, m in ((2, 2), (2, 3), (3, 2), (10, 2), (10, 3), (16, 5), (1_000, 2)):
            self.check_chain(primes, base, "B", 96, m)
        for m in (2, 3, 7):
            self.check_chain(primes, 1, "A", 96, m)
            self.check_chain(primes, 1, "A", 300, m)
        squares = [k * k for k in range(60)] + [k**3 for k in range(40)]
        for model, base in (("A", 1), ("B", 2), ("B", 7)):
            self.check_chain(squares, base, model, 16, 2)
            self.check_chain(squares, base, model, 16, 3)
        for _ in range(40):
            values = [rng.getrandbits(rng.choice((4, 40, 200))) for _ in range(rng.randrange(1, 80))]
            self.check_chain(values, rng.randrange(2, 70), "B", rng.randrange(16, 160), rng.randrange(2, 6))
        for args in (
            ([], 2, "B", 96, 2),
            ([-1, 2], 2, "B", 96, 2),
            ([2, 3], 2, "B", 15, 2),
            ([2, 3], 2, "B", 96, 1),
            ([2, 3], 2, "A", 96, 2),
            ([2, 3], 1, "B", 96, 2),
            ([2, 3], 2, "C", 96, 2),
        ):
            self.assert_refused("root_chain", *args)

    def test_quadratic_unit_maps(self) -> None:
        for c_trace in (3, 4, 5, 6, 7, 11, 100, 2**70 + 3):
            d = c_trace * c_trace - 4
            for mode in QUAD_MODES:
                for steps in (1, 2, 7):
                    expected = self.reference(rc._run_quad_map, mode, c_trace, -1, 2, d, steps)
                    self.assertEqual(("ok", tuple(self.native.quad_unit_map(mode, c_trace, -1, 2, d, steps))), expected, (c_trace, mode, steps))
        # Other quadratic irrationals (a + b sqrt(d)) / c in (0, 1).
        for a, b, c, d in ((1, 1, 3, 2), (-1, 1, 1, 2), (5, -1, 4, 3), (-2, 1, 1, 7), (4, -1, 3, 5)):
            for mode in QUAD_MODES:
                expected = self.reference(rc._run_quad_map, mode, a, b, c, d, 6)
                got = _outcome(self.native.quad_unit_map, mode, a, b, c, d, 6)
                if expected[0] == "ok":
                    self.assertEqual(got, ("ok", list(expected[1])), (a, b, c, d, mode))
                else:
                    self.assertIn(got[1], REFUSED, (a, b, c, d, mode))
        self.assert_refused("quad_unit_map", "sylvester", 3, -1, 2, 5, 3)

    # -- laurent -------------------------------------------------------------------

    def test_series_kernels(self) -> None:
        rng = random.Random(15)
        for _ in range(150):
            c = _random_series(rng, rng.randrange(1, 30), zeros=True)
            max_len = rng.randrange(-2, 45)
            expected = self.reference(la._ls_inv, 4, c, max_len)
            if expected[0] == "ok":
                self.assertEqual((-4, _fractions(self.native.series_inverse(_pairs(c), max_len))), expected[1])
            else:
                self.assert_refused("series_inverse", _pairs(c), max_len)
            c1 = _random_series(rng, rng.randrange(0, 30), zeros=True)
            c2 = _random_series(rng, rng.randrange(0, 30), zeros=True)
            lead, tail = self.native.series_product(_pairs(c1), _pairs(c2), max_len)
            got = (2 - 3 + lead, _fractions(tail)) if tail else None
            self.assertEqual(got, self.reference(la._ls_mul, 2, c1, -3, c2, max_len)[1])
            num = [Fraction(0)] + _random_series(rng, rng.randrange(0, 8), zeros=True)
            den = [Fraction(rng.choice((1, -2, 3, 5)), rng.choice((1, 7)))] + _random_series(rng, rng.randrange(0, 8))
            n_terms = rng.randrange(-1, 40)
            expected = self.reference(la._rational_series_coeffs, num, den, n_terms)
            self.assertEqual(("ok", _fractions(self.native.rational_series(_pairs(num), _pairs(den), n_terms))), expected)
        self.assert_refused("series_inverse", [], 3)
        self.assert_refused("series_inverse", [(0, 1), (1, 1)], 3)
        self.assert_refused("rational_series", [(1, 1)], [(1, 1)], 3)
        self.assert_refused("rational_series", [(0, 1)], [(0, 1)], 3)
        self.assert_refused("rational_series", [], [(1, 1)], 3)

    # -- algebraic -----------------------------------------------------------------

    def test_polynomial_arithmetic(self) -> None:
        rng = random.Random(21)
        polys = list(_polys(rng))
        for _ in range(120):
            a, b = rng.choice(polys), rng.choice(polys)
            for preserve in (True, False):
                expected = self.reference(a.pseudo_rem, b, preserve_sign=preserve)
                self.assertEqual(tuple(self.native.poly_pseudo_rem(a.coeffs, b.coeffs, preserve)), expected[1].coeffs)
            self.assertEqual(tuple(self.native.poly_gcd(a.coeffs, b.coeffs)), self.reference(a.gcd, b)[1].coeffs)
            product = a * b
            self.assertEqual(tuple(self.native.poly_exact_div(product.coeffs, b.coeffs)), a.coeffs)
            expected = self.reference(a.exact_div, b)
            if expected[0] == "ok":
                self.assertEqual(tuple(self.native.poly_exact_div(a.coeffs, b.coeffs)), expected[1].coeffs)
            else:
                self.assert_refused("poly_exact_div", a.coeffs, b.coeffs)
            self.assertEqual(
                tuple(self.native.poly_square_free_part(product.coeffs)),
                self.reference(product.square_free_part)[1].coeffs,
            )
        self.assert_refused("poly_pseudo_rem", (1, 2), (), True)
        self.assert_refused("poly_exact_div", (1, 2), ())
        self.assert_refused("poly_exact_div", (1, 2, 3), (5, 1))
        self.assert_refused("poly_gcd", (1, 0), (1,))  # a trailing zero

    def test_sturm_sequences_and_isolation(self) -> None:
        rng = random.Random(33)
        for p in _polys(rng):
            for square_free in (True, False):
                expected = self.reference(al.sturm_sequence, p, square_free=square_free)[1]
                self.assertEqual([tuple(s) for s in self.native.sturm_sequence(p.coeffs, square_free)], [s.coeffs for s in expected])
            seq = self.reference(al.sturm_sequence, p)[1]
            for x in (Fraction(0), Fraction(rng.randrange(-30, 31), rng.randrange(1, 9)), Fraction(10**30 + 1, 3)):
                self.assertEqual(
                    self.native.sturm_variations([s.coeffs for s in seq], _pair(x)),
                    self.reference(al.sturm_variations_at, seq, x)[1],
                )
            p_sf = p.square_free_part()
            if p_sf.degree < 2:
                continue
            bound = Fraction(p_sf.cauchy_bound())
            for lo, hi in ((-bound, bound), (Fraction(-3), Fraction(3)), (Fraction(1, 2), Fraction(1, 2)), (Fraction(0), Fraction(5, 3))):
                expected = self.reference(al.isolate_roots, p_sf, lo, hi)[1]
                got = self.native.isolate_roots(p_sf.coeffs, _pair(lo), _pair(hi))
                self.assertEqual(tuple((Fraction(*u), Fraction(*v)) for u, v in got), expected, (p_sf.coeffs, lo, hi))
        self.assert_refused("sturm_sequence", (), True)
        self.assert_refused("isolate_roots", (-2, 0, 1), (1, 1), (0, 1))

    def test_bisection_and_simplest_rationals(self) -> None:
        rng = random.Random(45)
        cases = 0
        for p in _polys(rng):
            p_sf = p.square_free_part()
            if p_sf.degree < 1:
                continue
            bound = p_sf.cauchy_bound()
            for lo, hi in self.reference(al.isolate_roots, p_sf, -bound, bound)[1]:
                if lo == hi:
                    continue
                for width, steps, simplest in (
                    (Fraction(1, 2**200), None, True),
                    (None, 9, True),
                    (Fraction(1, 2**60), 40, False),
                    (None, 1, True),
                    (Fraction(1, 3**50), None, False),
                    (None, -2, True),
                ):
                    expected = self.reference(
                        al._bisect_loop, p_sf, lo, hi, width_target=width, max_steps=steps, check_simplest=simplest
                    )[1]
                    lo_out, hi_out, n_steps = self.native.root_bisect(
                        p_sf.coeffs, _pair(lo), _pair(hi), None if width is None else _pair(width), steps, simplest
                    )
                    self.assertEqual((Fraction(*lo_out), Fraction(*hi_out), n_steps), expected, (p_sf.coeffs, lo, hi))
                    cases += 1
        self.assertGreater(cases, 100)
        for _ in range(2000):
            lo = Fraction(rng.randrange(-10**8, 10**8), rng.randrange(1, 10**5))
            hi = lo + Fraction(rng.randrange(1, 10**4), rng.randrange(1, 10**9))
            got = Fraction(*self.native.simplest_rational_between(_pair(lo), _pair(hi)))
            self.assertEqual(got, self.reference(al._simplest_rational_between, lo, hi)[1], (lo, hi))
        self.assert_refused("simplest_rational_between", (1, 2), (1, 2))
        self.assert_refused("root_bisect", (-2, 0, 1), (1, 1), (2, 1), None, None, True)

    if HAS_HYPOTHESIS:

        @settings(max_examples=150, deadline=None)
        @given(
            st.lists(st.integers(-50, 50), min_size=1, max_size=9),
            st.lists(st.integers(-50, 50), min_size=1, max_size=6),
            st.booleans(),
        )
        def test_polynomial_property(self, a_raw: list[int], b_raw: list[int], preserve: bool) -> None:
            a, b = al.IntPolynomial(a_raw), al.IntPolynomial(b_raw)
            if b.is_zero:
                return
            expected = self.reference(a.pseudo_rem, b, preserve_sign=preserve)[1]
            self.assertEqual(tuple(self.native.poly_pseudo_rem(a.coeffs, b.coeffs, preserve)), expected.coeffs)
            if not a.is_zero:
                seq = self.reference(al.sturm_sequence, a)[1]
                self.assertEqual([tuple(s) for s in self.native.sturm_sequence(a.coeffs, True)], [s.coeffs for s in seq])

        @settings(max_examples=150, deadline=None)
        @given(
            st.lists(st.fractions(min_value=-20, max_value=20, max_denominator=30), min_size=1, max_size=14),
            st.lists(st.fractions(min_value=-20, max_value=20, max_denominator=30), min_size=0, max_size=14),
            st.integers(-3, 30),
        )
        def test_series_property(self, c1: list[Fraction], c2: list[Fraction], max_len: int) -> None:
            lead, tail = self.native.series_product(_pairs(c1), _pairs(c2), max_len)
            got = (lead, _fractions(tail)) if tail else None
            self.assertEqual(got, self.reference(la._ls_mul, 0, c1, 0, c2, max_len)[1])
            if c1[0] != 0:
                self.assertEqual((0, _fractions(self.native.series_inverse(_pairs(c1), max_len))), self.reference(la._ls_inv, 0, c1, max_len)[1])

        @settings(max_examples=200, deadline=None)
        @given(st.integers(min_value=0, max_value=2**130))
        def test_primality_property(self, n: int) -> None:
            self.assertEqual(self.native.is_probable_prime(n), self.reference(rs._is_prime_mr, n)[1])


if __name__ == "__main__":
    unittest.main()
