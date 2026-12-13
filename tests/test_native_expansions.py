"""Differential tests: the expansion kernels of ``ceexp-core`` against the Python reference.

Contract version 5 adds Rust twins of the certified expansions of ``ceexp.expansions``
(``certify_rec`` for Engel, Pierce and Lüroth, ``certify_rec_cf`` for continued
fractions, ``certify_greedy_interval`` for greedy Egyptian fractions) and of the two
loops of ``ceexp.oppenheim`` (``oppenheim_expansion``, ``oppenheim_interval_certifier``).
These tests call the native functions directly and compare each with its Python twin run
under ``force_stdlib()``: the same terms, as exact ``int``, for every argument inside the
native domain, and a ``ValueError`` for every argument outside it (``ceexp`` then runs its
Python code; see ``tests/test_native_dispatch.py``). The module is skipped when
``ceexp-core`` is not installed.

Engel and Pierce round the endpoints outward on the way, so their kernels must take the
same steps as Python; Lüroth and continued fractions never round the exact endpoints and
return the longest prefix shared by the interval, which the word-batch oracles of
``tests/test_word_batch_kernels.py`` check independently.
"""

from __future__ import annotations

import math
import random
import unittest
from collections.abc import Callable, Iterator
from fractions import Fraction
from typing import Any

import ceexp
from ceexp import _backend
from ceexp import expansions as ex
from ceexp import oppenheim as op
from ceexp.constant import int_from_digits

try:
    from hypothesis import given, settings, strategies as st

    HAS_HYPOTHESIS = True
except ImportError:  # pragma: no cover - optional dev dependency
    HAS_HYPOTHESIS = False

KERNELS = (
    "certify_rec",
    "certify_rec_cf",
    "certify_greedy_interval",
    "oppenheim_expansion",
    "oppenheim_interval_certifier",
)
FACTORS: dict[str, Callable[[int], int]] = {
    "1": op._const_one,
    "a": op._identity,
    "a-1": op._minus_one,
    "a+1": op._plus_one,
}
CAPS = (None, 0, 1, 3, 40)


def _outcome(fn: Callable[..., Any], *args: Any, **kwargs: Any) -> tuple[Any, ...]:
    """``("ok", value)`` or ``("error", exception type)``."""
    try:
        return ("ok", fn(*args, **kwargs))
    except Exception as exc:  # the exception type is what is compared
        return ("error", type(exc))


def _brief(value: Any) -> str:
    if isinstance(value, int) and not isinstance(value, bool) and value.bit_length() > 256:
        return f"<int of {value.bit_length()} bits>"
    if isinstance(value, (tuple, list)):
        if len(value) > 12:
            return f"<{len(value)} items: {_brief(list(value[:4]))}...>"
        return "(" + ", ".join(_brief(v) for v in value) + ")"
    return repr(value)


def _scheme(h: str, g: str, unit_term: int) -> op.OppenheimScheme:
    return op.OppenheimScheme(name=f"h={h},g={g}", h=FACTORS[h], g=FACTORS[g], unit_term=unit_term)


def _interval_state(lo: Fraction, hi: Fraction) -> tuple[int, int, int]:
    """``(lo_v, hi_v, den_v)`` as ``oppenheim_interval_certifier`` builds them."""
    den = math.lcm(lo.denominator, hi.denominator)
    return lo.numerator * (den // lo.denominator), hi.numerator * (den // hi.denominator), den


def _digit_intervals(rng: random.Random) -> Iterator[tuple[int, int, int]]:
    """``(lo, hi, d)`` with ``0 < lo < hi <= d``: digit intervals, edges and wide ones."""
    for n in (1, 2, 5, 13, 40, 120, 400, 1500):
        d = 10**n
        lo = rng.randrange(1, d)
        yield lo, lo + 1, d
        b = rng.choice((2, 3, 7, 16))
        d = b ** max(1, (n * 10) // (3 * max(1, b.bit_length() - 1)))
        lo = rng.randrange(1, d)
        yield lo, lo + 1, d
    for n in (30, 300):
        d = 10**n
        yield d - 1, d, d  # hi = 1
        yield d // 2, d // 2 + 1, d  # lo = 1/2
        yield d - 10 ** (n // 2), d - 10 ** (n // 2) + 1, d  # long runs of Lüroth 2s
        yield 10 ** (n // 2), 10 ** (n // 2) + 1, d  # a huge first term
        for k in (2, 3, 7):
            e = d // k
            yield e - 1, e, k * e  # hi on the edge 1/k
            yield e, e + 1, k * e  # lo on the edge 1/k
    for _ in range(16):
        bits = rng.choice((8, 64, 300, 2000, 6000))
        d = rng.getrandbits(bits) | 1 | (1 << (bits - 1))
        lo = rng.randrange(1, d - 1)
        hi = min(d, lo + rng.randrange(1, 1 + max(1, d >> rng.randrange(1, bits))))
        yield lo, hi, d


@unittest.skipUnless(_backend.HAS_RUST, "ceexp-core is not installed")
class TestNativeExpansions(unittest.TestCase):
    native: Any

    @classmethod
    def setUpClass(cls) -> None:
        with _backend.force_backend("rust"):
            cls.native = _backend.native()

    def assert_same(self, kernel: str, reference: Callable[..., Any], *args: Any) -> None:
        """Native ``kernel`` on ``args`` against the Python twin ``reference``."""
        with _backend.force_stdlib():
            expected = _outcome(reference, *args)
        got = _outcome(getattr(self.native, kernel), *args)
        if got != expected:
            self.fail(f"{kernel}{_brief(args)}: native {_brief(got)}, reference {_brief(expected)}")
        if got[0] == "ok":
            self.assertTrue(all(type(t) is int for t in got[1]), kernel)

    def check_rec(self, mode: str, lo: int, hi: int, d: int, cap: int | None, base_bits: int) -> None:
        with _backend.force_stdlib():
            expected = ex._certify_rec(mode, lo, hi, d, cap, base_bits)
        got = self.native.certify_rec(mode, lo, hi, d, cap, base_bits)
        if got != expected:
            self.fail(f"{mode}{_brief((lo, hi, d, cap, base_bits))}: {_brief(got)} != {_brief(expected)}")
        self.assertTrue(all(type(t) is int for t in got))

    def check_cf(self, lo_n: int, lo_d: int, hi_n: int, hi_d: int, cap: int | None, base_bits: int | None) -> None:
        self.assert_same(
            "certify_rec_cf", ex._certify_rec_cf, lo_n, lo_d, hi_n, hi_d, cap, base_bits
        )

    def check_point(self, x: Fraction, cap: int | None, h: str, g: str, unit_term: int) -> None:
        with _backend.force_stdlib():
            expected = _outcome(op.oppenheim_expansion, x, _scheme(h, g, unit_term), cap)
        got = _outcome(self.native.oppenheim_expansion, x.numerator, x.denominator, cap, h, g, unit_term)
        if got != expected:
            self.fail(f"point {x} {h} {g} {unit_term} {cap}: {_brief(got)} != {_brief(expected)}")

    def check_interval(self, lo: Fraction, hi: Fraction, cap: int | None, h: str, g: str, unit_term: int) -> None:
        lo_v, hi_v, den = _interval_state(lo, hi)
        with _backend.force_stdlib():
            expected = _outcome(op.oppenheim_interval_certifier, lo, hi, cap, scheme=_scheme(h, g, unit_term))
        got = _outcome(self.native.oppenheim_interval_certifier, lo_v, hi_v, den, cap, h, g, unit_term)
        if got != expected:
            self.fail(
                f"interval {_brief((lo_v, hi_v, den))} {h} {g} {unit_term} {cap}: "
                f"{_brief(got)} != {_brief(expected)}"
            )

    # -- contract ------------------------------------------------------------------

    def test_contract_lists_every_function(self) -> None:
        self.assertEqual(self.native.CONTRACT_VERSION, _backend.NATIVE_CONTRACT)
        self.assertGreaterEqual(_backend.NATIVE_CONTRACT, 5)
        for name in KERNELS:
            self.assertTrue(callable(getattr(self.native, name)), name)

    # -- certify_rec, certify_rec_cf, certify_greedy_interval ------------------------

    def test_affine_and_cf_kernels_on_digit_intervals(self) -> None:
        rng = random.Random(20261212)
        checks = 0
        for lo, hi, d in _digit_intervals(rng):
            for cap in (None, rng.randrange(0, 4), rng.randrange(5, 150)):
                for base_bits in (4096, 256, 64):
                    for mode in ("engel", "luroth"):
                        self.check_rec(mode, lo, hi, d, cap, base_bits)
                    if hi < d:
                        self.check_rec("pierce", lo, hi, d, cap, base_bits)
                    self.check_cf(lo, d, hi, d, cap, None if base_bits == 4096 else base_bits)
                    checks += 1
        self.assertGreater(checks, 150)

    def test_greedy_on_points_and_intervals(self) -> None:
        # A point's denominators square at every step, so points get few terms (Python
        # caps them at 64 when max_terms is None, far beyond what fits in memory).
        rng = random.Random(7)
        for lo, hi, d in _digit_intervals(rng):
            for cap in (None, 0, 2, 9):
                self.assert_same("certify_greedy_interval", ex._certify_greedy_interval, lo, hi, d, cap)
            for cap in (0, 2, 9):
                self.assert_same("certify_greedy_interval", ex._certify_greedy_interval, lo, lo, d, cap)
        for args in [(4, 4, 13, None), (5, 5, 121, None), (1, 1, 1, None), (3, 2, 7, None), (0, 1, 7, 5)]:
            self.assert_same("certify_greedy_interval", ex._certify_greedy_interval, *args)

    def test_terms_at_sixty_thousand_digits(self) -> None:
        lo = int_from_digits(ceexp.copeland_erdos_digits(60_000))
        d = 10**60_000
        for mode in ("engel", "pierce", "luroth"):
            self.check_rec(mode, lo, lo + 1, d, None, 4096)
        self.check_cf(lo, d, lo + 1, d, None, None)
        self.check_cf(lo, d, lo + 1, d, 40, None)
        self.assert_same("certify_greedy_interval", ex._certify_greedy_interval, lo, lo + 1, d, None)

    def test_rational_intervals_with_different_denominators(self) -> None:
        rng = random.Random(11)
        for _ in range(60):
            bits = rng.choice((16, 200, 1500))
            lo_d = rng.getrandbits(bits) | 1
            lo_n = rng.randrange(0, 5 * lo_d)
            lo = Fraction(lo_n, lo_d)
            hi = lo + Fraction(1, rng.choice((2, 1 << 40, 1 << (bits // 2))))
            for cap in (None, 7):
                self.check_cf(lo.numerator, lo.denominator, hi.numerator, hi.denominator, cap, None)
                self.check_cf(lo.numerator, lo.denominator, lo.numerator, lo.denominator, cap, None)

    def test_arguments_outside_the_native_domain_are_refused(self) -> None:
        n = self.native
        refused: list[Callable[[], Any]] = [
            lambda: n.certify_rec_cf(-3, 10, 4, 10, None, None),  # Python may differ here
            lambda: n.certify_rec_cf(-30, 10, -29, 10, None, None),
            lambda: n.certify_rec_cf(4, 10, 3, 10, None, None),  # lo > hi
            lambda: n.certify_rec("luroth", 3, 11, 10, None, 4096),  # beyond 1
            lambda: n.certify_rec("pierce", 3, 10, 10, None, 4096),  # reaches 1
            lambda: n.certify_rec("engel", 3, 4, 10, None, 63),  # recursion cutoff
            lambda: n.certify_rec_cf(3, 10, 4, 10, None, 8),
            lambda: n.certify_rec("engel", 3, 4, 0, None, 4096),  # denominator
            lambda: n.certify_rec("engel", 3, 4, -10, None, 4096),
            lambda: n.certify_rec("lehmer", 3, 4, 10, None, 4096),  # unknown expansion
            lambda: n.oppenheim_expansion(3, 2, None, "1", "1", 1),  # x > 1
            lambda: n.oppenheim_expansion(0, 2, None, "1", "1", 1),
            lambda: n.oppenheim_expansion(1, 2, None, "1", "b", 1),  # unknown factor
            lambda: n.oppenheim_expansion(1, 2, None, "1", "1", 3),  # unit term
            lambda: n.oppenheim_interval_certifier(1, 3, 2, None, "1", "1", 1),  # hi > 1
            lambda: n.oppenheim_interval_certifier(2, 2, 5, None, "1", "1", 1),  # a point
        ]
        for call in refused:
            with self.assertRaises(ValueError):
                call()
        with self.assertRaises(OverflowError):
            n.certify_rec("engel", 3, 4, 10, -1, 4096)
        with self.assertRaises(TypeError):
            n.certify_rec("engel", 3.0, 4, 10, None, 4096)
        if _backend.gmpy2 is not None:
            with self.assertRaises(TypeError):
                n.certify_rec("engel", _backend.gmpy2.mpz(3), 4, 10, None, 4096)

    def test_domain_edges_inside_the_native_domain(self) -> None:
        # Empty and degenerate intervals, x > 1 for Engel, and zero numerators for CF.
        for mode in ("engel", "luroth"):
            for lo, hi, d in [(0, 1, 10), (3, 3, 10), (4, 3, 10), (-2, 3, 10), (9, 10, 10)]:
                self.check_rec(mode, lo, hi, d, None, 4096)
        self.check_rec("engel", 25, 26, 10, None, 4096)
        self.check_rec("pierce", 0, 1, 10, None, 4096)
        for args in [(0, 1, 1, 3), (0, 5, 0, 7), (5, 0, 7, 3), (5, 3, 7, 0), (7, 3, 7, 3), (1, 1, 2, 1)]:
            self.check_cf(*args, None, None)

    # -- Oppenheim ---------------------------------------------------------------

    def test_oppenheim_points_for_every_factor_pair(self) -> None:
        # Without max_terms only small denominators: a rational orbit under a Lüroth-like
        # map is periodic, with a period that can be as long as the denominator. When g
        # is not 1 the denominators grow at every step (doubly exponentially for
        # Sylvester), so those orbits get few terms.
        rng = random.Random(5)
        small = [Fraction(1), Fraction(1, 2), Fraction(2, 5), Fraction(3, 7), Fraction(99, 100)]
        large = [Fraction(rng.randrange(1, 10**k), 10**k) for k in (3, 20, 200) for _ in range(3)]
        for h in FACTORS:
            for g in FACTORS:
                caps = (1, 6, 30) if g == "1" else (1, 6, 11)
                for unit_term in (1, 2):
                    for x in small + large:
                        for cap in caps:
                            self.check_point(x, cap, h, g, unit_term)
                    if g == "1":
                        for x in small:
                            self.check_point(x, None, h, g, unit_term)

    def test_oppenheim_intervals_for_every_factor_pair(self) -> None:
        rng = random.Random(6)
        pairs = [(Fraction(1, 3), Fraction(1, 2)), (Fraction(1, 2), Fraction(1)), (Fraction(99, 100), Fraction(1))]
        for n in (5, 40, 300, 1500):
            lo_n = rng.randrange(1, 10**n - 1)
            pairs.append((Fraction(lo_n, 10**n), Fraction(lo_n + 1, 10**n)))
            pairs.append((Fraction(10**n - 3, 10**n), Fraction(1)))
            pairs.append((Fraction(lo_n, 10**n), Fraction(lo_n + 1, 3 * 10**n + 7)))
        for h in FACTORS:
            for g in FACTORS:
                for unit_term in (1, 2):
                    for a, b in pairs:
                        lo, hi = min(a, b), max(a, b)
                        if lo == hi:
                            continue
                        for cap in (None, 2, 25):
                            self.check_interval(lo, hi, cap, h, g, unit_term)

    def test_oppenheim_presets_at_large_sizes(self) -> None:
        lo = Fraction(int_from_digits(ceexp.copeland_erdos_digits(6000)), 10**6000)
        hi = lo + Fraction(1, 10**6000)
        for scheme in (op.ENGEL, op.LUROTH, op.SYLVESTER, op.CANTOR_PRODUCT):
            h = next(code for code, fn in FACTORS.items() if fn is scheme.h)
            g = next(code for code, fn in FACTORS.items() if fn is scheme.g)
            self.check_interval(lo, hi, None, h, g, scheme.unit_term)
            self.check_point(lo, 300 if g == "1" else 12, h, g, scheme.unit_term)

    def test_oppenheim_errors_match_python(self) -> None:
        # Invalid ratios raise ValueError on both sides; so does a periodic orbit.
        self.check_point(Fraction(2, 7), None, "a+1", "1", 1)
        self.check_point(Fraction(2, 7), None, "a", "1", 2)
        self.check_point(Fraction(2, 5), None, "a-1", "1", 2)  # Lüroth: 2/5 is periodic
        self.check_point(Fraction(1), None, "a-1", "1", 2)
        self.check_interval(Fraction(21, 100), Fraction(22, 100), None, "a+1", "1", 1)

    # -- properties ----------------------------------------------------------------

    if HAS_HYPOTHESIS:

        @settings(max_examples=150, deadline=None)
        @given(data=st.data())
        def test_interval_kernels_property(self, data: Any) -> None:
            bits = data.draw(st.sampled_from([4, 40, 63, 64, 65, 130, 600, 3000]))
            d = data.draw(st.integers(1 << (bits - 1), (1 << bits) - 1))
            lo = data.draw(st.integers(1, d - 1))
            width = data.draw(st.one_of(st.integers(1, 3), st.integers(1, max(1, d >> data.draw(st.integers(1, bits))))))
            hi = min(d, lo + width)
            cap = data.draw(st.one_of(st.none(), st.integers(0, 60)))
            base_bits = data.draw(st.sampled_from([64, 100, 256, 4096]))
            self.check_rec("engel", lo, hi, d, cap, base_bits)
            self.check_rec("luroth", lo, hi, d, cap, base_bits)
            if hi < d:
                self.check_rec("pierce", lo, hi, d, cap, base_bits)
            self.check_cf(lo, d, hi, d, cap, base_bits if base_bits != 4096 else None)
            self.assert_same("certify_greedy_interval", ex._certify_greedy_interval, lo, hi, d, cap)

        @settings(max_examples=150, deadline=None)
        @given(data=st.data())
        def test_oppenheim_property(self, data: Any) -> None:
            h = data.draw(st.sampled_from(sorted(FACTORS)))
            g = data.draw(st.sampled_from(sorted(FACTORS)))
            unit_term = data.draw(st.sampled_from([1, 2]))
            den = data.draw(st.integers(2, 1 << data.draw(st.sampled_from([8, 70, 400]))))
            lo_n = data.draw(st.integers(1, den - 1))
            hi_n = data.draw(st.integers(lo_n + 1, den))
            cap = data.draw(st.integers(0, 40 if g == "1" else 10))
            self.check_point(Fraction(lo_n, den), cap, h, g, unit_term)
            self.check_interval(Fraction(lo_n, den), Fraction(hi_n, den), cap, h, g, unit_term)


if __name__ == "__main__":
    unittest.main()
