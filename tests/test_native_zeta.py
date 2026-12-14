"""Differential tests: the contract-7 kernels of ``ceexp-core`` against the Python reference.

Contract version 7 adds Rust twins of the Riemann zeta enclosures of ``ceexp.zeta``: one
Euler--Maclaurin attempt, the direct path for moderately large ``s``, the Bernoulli
numbers and the outward-rounded powers ``n^e``, together with a test hook for the decimal
operations they repeat (``decimal_operation``). These tests call the native functions
directly and compare each with its Python twin run under ``force_stdlib()``: the same
decimal, coefficient and exponent alike, for every argument inside the native domain, and
an exception that ``ceexp`` catches for every argument outside it (``ceexp`` then runs its
Python code; see ``tests/test_native_dispatch.py``). The module is skipped when
``ceexp-core`` is not installed.
"""

from __future__ import annotations

import math
import random
import unittest
from decimal import (
    MAX_EMAX,
    MIN_EMIN,
    ROUND_CEILING,
    ROUND_FLOOR,
    ROUND_HALF_EVEN,
    Context,
    Decimal,
)
from fractions import Fraction
from typing import Any

from ceexp import _backend
from ceexp import zeta as zt

try:
    from hypothesis import given, settings, strategies as st

    HAS_HYPOTHESIS = True
except ImportError:  # pragma: no cover - optional dev dependency
    HAS_HYPOTHESIS = False

KERNELS = (
    "zeta_bernoulli_even",
    "zeta_clear_cache",
    "zeta_power_endpoints",
    "zeta_direct_path",
    "zeta_euler_maclaurin",
    "decimal_operation",
)
REFUSED = (ArithmeticError, MemoryError, TypeError, ValueError)
ROUNDINGS = (ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN)

# Arguments of the Euler--Maclaurin attempts: both sides of the pole, near it, and the
# exponents whose powers take the exact, integer-root and exp/ln paths.
EM_ARGUMENTS = (
    Fraction(2),
    Fraction(3),
    Fraction(3, 2),
    Fraction(1, 2),
    Fraction(2, 3),
    Fraction(5, 7),
    Fraction(7, 25),
    Fraction(-1, 3),
    Fraction(-7, 2),
    Fraction(-15, 2),
    1 + Fraction(1, 10**6),
)


def _text(d: Decimal) -> str:
    """``d`` as the kernels write it: ``[-]<coefficient>E<exponent>``."""
    sign, digits, exponent = d.as_tuple()
    assert isinstance(exponent, int)
    return f"{'-' if sign else ''}{''.join(map(str, digits))}E{exponent}"


def _context(prec: int, rounding: str) -> Context:
    return Context(prec=prec, rounding=rounding, Emin=MIN_EMIN, Emax=MAX_EMAX)


def _random_decimal(rng: random.Random) -> Decimal:
    """Both signs, zeros with any exponent, coefficients of 1 to 60 digits."""
    sign = rng.randrange(2)
    if rng.random() < 0.1:
        return Decimal((sign, (0,), rng.randrange(-40, 41)))
    length = rng.choice((1, 1, 2, 3, 7, 19, 20, 38, 60))
    digits = [rng.randrange(1, 10)] + [rng.randrange(10) for _ in range(length - 1)]
    if rng.random() < 0.2:
        digits[1:] = [rng.choice((0, 9))] * (length - 1)  # carries and exact cancellations
    return Decimal((sign, tuple(digits), rng.randrange(-80, 81)))


def _python_direct(s: Fraction, digits: int, n_dir: int, prec: int) -> zt.DecimalInterval | None:
    """The direct path of ``decimal_zeta_interval`` for ``s > 1``, as Python runs it."""
    ctx_lo, ctx_hi = zt._contexts(prec)
    eps_stop = Decimal((0, (1,), -(digits + 14)))
    eps_req = Decimal((0, (1,), -digits))
    tot = zt._direct_zeta_sum(s, n_dir, prec, ctx_lo, ctx_hi)
    lo, hi = zt._int_pow_rational_endpoints(n_dir, -s, prec, ctx_lo, ctx_hi)
    tail = zt.DecimalInterval(lo, hi, prec) * (Fraction(1) + Fraction(n_dir) / (s - 1))
    if tail.hi > eps_stop:
        return None
    res = tot + zt.DecimalInterval(Decimal(0), tail.hi, prec)
    return res if res.width() <= eps_req else None


def _endpoints(iv: zt.DecimalInterval) -> tuple[str, str]:
    return _text(iv.lo), _text(iv.hi)


@unittest.skipUnless(_backend.HAS_RUST, "ceexp-core is not installed")
class TestNativeContract7(unittest.TestCase):
    native: Any

    @classmethod
    def setUpClass(cls) -> None:
        with _backend.force_backend("rust"):
            cls.native = _backend.native()

    def assert_refused(self, kernel: str, *args: Any) -> None:
        with self.assertRaises(REFUSED, msg=f"{kernel}{args!r}"):
            getattr(self.native, kernel)(*args)

    # -- contract ------------------------------------------------------------------

    def test_contract_lists_every_function(self) -> None:
        self.assertEqual(self.native.CONTRACT_VERSION, _backend.NATIVE_CONTRACT)
        self.assertGreaterEqual(_backend.NATIVE_CONTRACT, 7)
        for name in KERNELS:
            self.assertTrue(callable(getattr(self.native, name)), name)

    # -- decimal arithmetic ----------------------------------------------------------

    def test_decimal_arithmetic_matches_libmpdec(self) -> None:
        rng = random.Random(7)
        binary = ("add", "subtract", "multiply", "divide", "compare")
        for _ in range(4_000):
            a, b = _random_decimal(rng), _random_decimal(rng)
            prec = rng.choice((1, 2, 3, 9, 19, 28, 60, 200))
            rounding = rng.choice(ROUNDINGS)
            ctx = _context(prec, rounding)
            for op in binary:
                if op == "divide" and b.is_zero():
                    self.assert_refused("decimal_operation", op, _text(a), _text(b), prec, rounding)
                    continue
                expected = _text(getattr(ctx, op)(a, b))
                got = self.native.decimal_operation(op, _text(a), _text(b), prec, rounding)
                self.assertEqual(got, expected, f"{op}({a!r}, {b!r}) at {prec} {rounding}")
            self.assertEqual(self.native.decimal_operation("plus", _text(a), "", prec, rounding), _text(ctx.plus(a)))
            shift = rng.randrange(-90, 91)
            self.assertEqual(
                self.native.decimal_operation("scaleb", _text(a), f"{shift}E0", prec, rounding),
                _text(ctx.scaleb(a, Decimal(shift))),
                f"scaleb({a!r}, {shift}) at {prec} {rounding}",
            )
            for op in ("next_minus", "next_plus"):
                if a.is_zero():
                    # 0's neighbours lie at the bottom of the exponent range, outside the kernels.
                    self.assert_refused("decimal_operation", op, _text(a), "", prec, rounding)
                    continue
                expected = _text(getattr(ctx, op)(a))
                self.assertEqual(self.native.decimal_operation(op, _text(a), "", prec, rounding), expected)

    def test_ln_and_exp_are_correctly_rounded_as_in_libmpdec(self) -> None:
        rng = random.Random(11)
        integers = [2, 3, 7, 10, 100, 2**61 - 1, 10**30, 10**30 + 1]
        integers += [rng.randrange(2, 10 ** rng.randrange(1, 60)) for _ in range(150)]
        for n in integers:
            prec = rng.choice((1, 2, 5, 17, 40, 120, 400))
            for rounding in ROUNDINGS:  # ln and exp always round half-even, as in Python
                expected = _text(_context(prec, rounding).ln(Decimal(n)))
                self.assertEqual(self.native.decimal_operation("ln", f"{n}E0", "", prec, rounding), expected, (n, prec))
        arguments = [Decimal(0), Decimal("-0"), Decimal("1E-60"), Decimal("-1E-60"), Decimal(1), Decimal(-1)]
        arguments += [Decimal("12345.6789"), Decimal("-9999.5"), Decimal("0.5"), Decimal("-230.2585092994045684")]
        arguments += [_random_decimal(rng).scaleb(-rng.randrange(0, 70)) for _ in range(150)]
        for x in arguments:
            if x.adjusted() > 4:
                continue
            prec = rng.choice((1, 3, 10, 28, 75, 160))
            expected = _text(_context(prec, ROUND_HALF_EVEN).exp(x))
            self.assertEqual(self.native.decimal_operation("exp", _text(x), "", prec, ROUND_HALF_EVEN), expected, (x, prec))

    def test_refused_decimal_arguments(self) -> None:
        self.assert_refused("decimal_operation", "ln", "1E0", "", 10, ROUND_FLOOR)
        self.assert_refused("decimal_operation", "ln", "-5E0", "", 10, ROUND_FLOOR)
        self.assert_refused("decimal_operation", "ln", "25E-1", "", 10, ROUND_FLOOR)
        self.assert_refused("decimal_operation", "exp", "1E16", "", 10, ROUND_HALF_EVEN)
        self.assert_refused("decimal_operation", "add", "1E0", "12", 10, ROUND_FLOOR)
        self.assert_refused("decimal_operation", "add", "1.5", "1E0", 10, ROUND_FLOOR)
        self.assert_refused("decimal_operation", "add", "1E0", "1E0", 10, "ROUND_UP")
        self.assert_refused("decimal_operation", "add", "1E0", "1E0", 0, ROUND_FLOOR)
        self.assert_refused("decimal_operation", "sqrt", "4E0", "", 10, ROUND_FLOOR)
        self.assert_refused("decimal_operation", "scaleb", "4E0", "15E-1", 10, ROUND_FLOOR)

    # -- powers, Bernoulli numbers ------------------------------------------------------

    def test_power_endpoints_match_python(self) -> None:
        exponents = [Fraction(p) for p in (1, 2, 5, 40, 300, -1, -2, -7, -64, -301, -10_001)]
        exponents += [Fraction(p, 2) for p in (1, -1, 3, -3, 5, -7, 41, -41, 10_001, -10_003)]
        exponents += [Fraction(p, q) for p, q in ((1, 3), (-2, 3), (5, 7), (-5, 7), (11, 24), (-11, 24))]
        exponents += [Fraction(p, q) for p, q in ((1, 25), (-2, 31), (1_000_001, 1_000_000), (-5, 10**6 + 1))]
        exponents += [Fraction(-3, 10**30 + 7), Fraction(-123_457, 1_000), Fraction(-(10**40) - 1, 3)]
        with _backend.force_stdlib():
            for n in (1, 2, 3, 5, 10, 97, 1_000, 2**61 - 1, 10**30 + 3):
                for exp in exponents:
                    for prec in (1, 2, 9, 30, 120) + ((700,) if n <= 10 else ()):
                        lo, hi = zt._int_pow_rational_endpoints(n, exp, prec, *zt._contexts(prec))
                        got = self.native.zeta_power_endpoints(n, (exp.numerator, exp.denominator), prec)
                        self.assertEqual(got, (_text(lo), _text(hi)), f"{n}^({exp}) at {prec}")
        self.assert_refused("zeta_power_endpoints", 0, (1, 2), 10)
        self.assert_refused("zeta_power_endpoints", 2, (0, 1), 10)
        self.assert_refused("zeta_power_endpoints", 2, (1, 2), 0)

    def test_bernoulli_numbers_match_python(self) -> None:
        with _backend.force_stdlib():
            table = list(zt._ensure_bernoulli_even(200))
        # From an empty table, in increasing and decreasing order, and past the end.
        self.native.zeta_clear_cache()
        for k in (90, 30, 0, 1, 200, 120):
            num, den = self.native.zeta_bernoulli_even(k)
            self.assertEqual(Fraction(num, den), table[k], k)
            self.assertEqual(math.gcd(num, den), 1, k)
            self.assertGreater(den, 0, k)
        for k in range(len(table)):
            self.assertEqual(Fraction(*self.native.zeta_bernoulli_even(k)), table[k], k)

    # -- Euler--Maclaurin attempts and the direct path ------------------------------

    def test_euler_maclaurin_attempts_match_python(self) -> None:
        cases = [
            (s, digits, n_cut, m_limit, prec)
            for s in EM_ARGUMENTS
            for digits in (5, 20, 60)
            for n_cut, m_limit in ((1, 3), (2, 5), (3, 2), (10, 10), (20, 64), (40, 200))
            for prec in (digits + 24, digits + 40)
        ]
        # Too few working digits: the remainder is small enough, the enclosure too wide.
        cases += [(Fraction(2), 20, 40, 200, 18), (Fraction(1, 2), 30, 40, 200, 25)]
        statuses: set[int] = set()
        for s, digits, n_cut, m_limit, prec in cases:
            args = (s, digits, n_cut, m_limit, prec)
            with _backend.force_stdlib():
                expected = zt._euler_maclaurin_zeta_once(*args, strict_user_params=False)
            status, first, second = self.native.zeta_euler_maclaurin(
                (s.numerator, s.denominator), digits, n_cut, m_limit, prec
            )
            statuses.add(status)
            if status == zt._EM_ENCLOSURE:
                self.assertIsNotNone(expected, args)
                assert expected is not None
                self.assertEqual((first, second), _endpoints(expected), args)
                continue
            self.assertIsNone(expected, args)
            # The status and the reported value give Python's own error.
            with _backend.force_stdlib(), self.assertRaises(ValueError) as caught:
                zt._euler_maclaurin_zeta_once(*args, strict_user_params=True)
            value = Decimal(first) if first else None
            message = str(zt._em_failure(status, value, s, digits, n_cut, m_limit))
            self.assertEqual(message, str(caught.exception), args)
        self.assertEqual(statuses, {0, 1, 2, 3, 4})
        self.assert_refused("zeta_euler_maclaurin", (1, 1), 10, 10, 10, 40)
        self.assert_refused("zeta_euler_maclaurin", (2, 1), 10, 0, 10, 40)
        self.assert_refused("zeta_euler_maclaurin", (2, 1), 10, 10, 10, 0)

    def test_direct_path_matches_python(self) -> None:
        found = set()
        for s in (Fraction(3, 2), Fraction(5), Fraction(21), Fraction(40), Fraction(81, 2), Fraction(100, 3), Fraction(61)):
            for digits in (5, 20, 50):
                for n_dir in (1, 3, 5, 17, 64):
                    prec = digits + 24
                    with _backend.force_stdlib():
                        expected = _python_direct(s, digits, n_dir, prec)
                    ok, lo, hi = self.native.zeta_direct_path((s.numerator, s.denominator), digits, n_dir, prec)
                    found.add(ok)
                    if expected is None:
                        self.assertEqual((ok, lo, hi), (False, "", ""), (s, digits, n_dir))
                    else:
                        self.assertEqual((ok, (lo, hi)), (True, _endpoints(expected)), (s, digits, n_dir))
        self.assertEqual(found, {False, True})
        self.assert_refused("zeta_direct_path", (1, 1), 10, 5, 40)
        self.assert_refused("zeta_direct_path", (1, 2), 10, 5, 40)
        self.assert_refused("zeta_direct_path", (3, 1), 10, 0, 40)

    if HAS_HYPOTHESIS:

        @settings(max_examples=60, deadline=None)
        @given(
            st.fractions(min_value=-24, max_value=60, max_denominator=12).filter(lambda s: s != 1),
            st.integers(min_value=1, max_value=60),
        )
        def test_zeta_property(self, s: Fraction, digits: int) -> None:
            outcomes = []
            for backend in ("stdlib", "rust"):
                ctx = _backend.force_stdlib() if backend == "stdlib" else _backend.force_backend("rust")
                with ctx:
                    try:
                        iv = zt.decimal_zeta_interval(s, digits)
                        outcomes.append(("ok", _endpoints(iv), iv.prec))
                    except ValueError as exc:
                        outcomes.append(("error", str(exc), 0))
            self.assertEqual(outcomes[0], outcomes[1], (s, digits))


if __name__ == "__main__":
    unittest.main()
