"""Independent pure-Python rational-endpoint oracle for Pierce, Engel, and Luroth."""

import ast
import inspect
import itertools
import unittest
from collections.abc import Iterable, Iterator
from fractions import Fraction
from math import isqrt

from ceexp import certify_rational_interval


# --- Pure-Python independent oracle (Fraction/int only; no ceexp calls) ---
def _oracle_step(mode: str, x: Fraction) -> tuple[int, Fraction]:
    if mode == "pierce":
        d = x.denominator // x.numerator
        return d, 1 - d * x
    if mode == "engel":
        d = (x.denominator + x.numerator - 1) // x.numerator
        return d, d * x - 1
    if mode == "luroth":
        d = 2 if x == 1 else (x.denominator + x.numerator - 1) // x.numerator
        return d, (d - 1) * (d * x - 1)
    raise ValueError(f"unsupported mode: {mode!r}")


def oracle_certify_interval(
    mode: str,
    lo: Fraction,
    hi: Fraction,
    max_terms: int | None = None,
) -> tuple[int, ...]:
    """Exact pure-Fraction endpoint oracle for Pierce, Engel, and Luroth on [lo, hi]."""
    if max_terms == 0 or lo <= 0 or hi < lo:
        return ()
    if mode == "pierce" and hi >= 1:
        return ()
    if mode == "luroth" and hi > 1:
        return ()
    out: list[int] = []
    x_lo, x_hi = lo, hi
    while x_lo > 0 and x_hi > 0 and (max_terms is None or len(out) < max_terms):
        d_lo, nx_lo = _oracle_step(mode, x_lo)
        d_hi, nx_hi = _oracle_step(mode, x_hi)
        if d_lo != d_hi:
            break
        out.append(d_lo)
        x_lo, x_hi = nx_lo, nx_hi
    return tuple(out)


# --- Independent pure-Python sequence/interval constructors ---
def _digits_base(n: int, base: int) -> list[int]:
    if n == 0:
        return [0]
    out: list[int] = []
    while n > 0:
        n, rem = divmod(n, base)
        out.append(rem)
    out.reverse()
    return out


def _concat_interval(seq: Iterable[int], base: int, num_digits: int) -> tuple[Fraction, Fraction]:
    digs: list[int] = []
    for val in seq:
        digs.extend(_digits_base(val, base))
        if len(digs) >= num_digits:
            break
    digs = digs[:num_digits]
    num = 0
    for d in digs:
        num = num * base + d
    den = base**num_digits
    return Fraction(num, den), Fraction(num + 1, den)


def _iter_primes() -> Iterator[int]:
    yield 2
    n = 3
    while True:
        if all(n % p != 0 for p in range(3, isqrt(n) + 1, 2)):
            yield n
        n += 2


def _iter_chebyshev_k3() -> Iterator[int]:
    a, b = 1, 3
    yield a
    yield b
    while True:
        a, b = b, 3 * b - a
        yield b


class TestIndependentOracle(unittest.TestCase):
    def _assert_oracle_matches_ceexp(
        self,
        mode: str,
        lo: Fraction,
        hi: Fraction,
        max_terms: int | None = None,
    ) -> tuple[int, ...]:
        expected = oracle_certify_interval(mode, lo, hi, max_terms=max_terms)
        actual = certify_rational_interval(mode, lo, hi, max_terms=max_terms).terms
        self.assertEqual(
            actual,
            expected,
            f"Discrepancy for {mode} on [{lo}, {hi}] (max_terms={max_terms})",
        )
        return expected

    def test_oracle_has_zero_ceexp_dependencies(self) -> None:
        source = inspect.getsource(_oracle_step) + "\n" + inspect.getsource(oracle_certify_interval)
        tree = ast.parse(source)
        names = {node.id for node in ast.walk(tree) if isinstance(node, ast.Name)}
        forbidden = {"ceexp", "certify_rational_interval", "expansions", "certificate"}
        self.assertEqual(names & forbidden, set())

    def test_oracle_matches_ceexp_across_rational_grid_and_boundaries(self) -> None:
        boundary_cases = [
            (Fraction(0, 1), Fraction(1, 2)),
            (Fraction(1, 4), Fraction(1, 3)),
            (Fraction(1, 4), Fraction(97, 300)),
            (Fraction(13, 50), Fraction(1, 3)),
            (Fraction(3, 4), Fraction(1, 1)),
            (Fraction(7, 8), Fraction(1, 1)),
            (Fraction(1, 3), Fraction(1, 3)),
            (Fraction(3, 2), Fraction(5, 3)),
        ]
        for mode in ("pierce", "engel", "luroth"):
            for lo, hi in boundary_cases:
                self._assert_oracle_matches_ceexp(mode, lo, hi, max_terms=12)

        # Deterministic grid of rational intervals with varying widths and denominators.
        for den in (7, 13, 29, 64, 125):
            for num in range(1, den):
                lo = Fraction(num, den)
                for span in (1, 2, 5):
                    hi = Fraction(num, den) + Fraction(1, span * den * 3)
                    for mode in ("pierce", "engel", "luroth"):
                        self._assert_oracle_matches_ceexp(mode, lo, hi, max_terms=10)
                        if mode != "luroth":
                            self._assert_oracle_matches_ceexp(mode, lo, hi, max_terms=None)

    def test_luroth_keeps_last_digit_near_one_third(self) -> None:
        for bits in (4095, 4097):
            den = (1 << bits) + 5
            lo = Fraction(den // 3 - 1, den)
            hi = Fraction(den // 3, den)
            terms = self._assert_oracle_matches_ceexp("luroth", lo, hi, max_terms=None)
            self.assertEqual(terms, (4,) + (2,) * (bits - 4))

    def test_thm_pierce_cb_oracle(self) -> None:
        # thm:pierce-cb for b in {8, 10, 12, 16}
        for b in (8, 10, 12, 16):
            lo, hi = _concat_interval(itertools.count(1), b, num_digits=40)
            terms = self._assert_oracle_matches_ceexp("pierce", lo, hi, max_terms=6)
            self.assertEqual(terms[:3], (b - 2, b * (b - 2), (b - 1) ** 2), f"b={b}")
            q3_scaled = b * (b - 2) ** 2 * (b - 1) ** 2
            delta_lo = Fraction(b, (b - 1) ** 2) - hi
            delta_hi = Fraction(b, (b - 1) ** 2) - lo
            b4_lo = int(1 / (q3_scaled * delta_hi))
            b4_hi = int(1 / (q3_scaled * delta_lo))
            self.assertEqual(b4_lo, b4_hi, f"insufficient digits for b_4(C_{b})")
            self.assertEqual(terms[3], b4_lo, f"b_4 mismatch for C_{b}")

    def test_thm_pierce_ce_oracle(self) -> None:
        # thm:pierce-ce & prop:pierce-ce-comp for b in {6, 10, 15, 21, 27, 75, 81}
        for b in (6, 10, 15, 21, 27, 75, 81):
            lo, hi = _concat_interval(_iter_primes(), b, num_digits=30)
            terms = self._assert_oracle_matches_ceexp("pierce", lo, hi, max_terms=6)
            if b == 6:
                self.assertEqual(terms[:4], (2, 8, 19, 97))
            elif b == 10:
                self.assertEqual(terms[:4], (4, 17, 35, 133))
            else:
                # Odd b >= 15 with b == 3 (mod 6): b_3 = floor(6b(b+1)/(b-3))
                expected_b3 = (6 * b * (b + 1)) // (b - 3)
                self.assertEqual(
                    terms[:3],
                    ((b - 3) // 2, (2 * b) // 3 - 1, expected_b3),
                    f"CE_{b} prefix mismatch",
                )
                if b == 75:
                    self.assertEqual(terms[2], 6 * b + 25)
                elif b == 81:
                    self.assertEqual(terms[2], 6 * b + 24)

    def test_prop_pierce_geom_sharp_and_cor_engel_geom_sharp_oracle(self) -> None:
        # prop:pierce-geom-sharp & cor:engel-geom-sharp for c in {3, 4, 5}
        for c in (3, 4, 5):
            seq = [c**j for j in range(60)]
            for b, at_threshold in ((c * c - c - 2, False), (c * c - c - 1, True)):
                lo, hi = _concat_interval(seq, b, num_digits=30)
                p_terms = self._assert_oracle_matches_ceexp("pierce", lo, hi, max_terms=6)
                e_terms = self._assert_oracle_matches_ceexp("engel", lo, hi, max_terms=6)
                if at_threshold:
                    self.assertEqual(p_terms[0], b - c, f"pierce sharp fail at c={c}, b={b}")
                    self.assertEqual(e_terms[0], b - c + 1, f"engel sharp fail at c={c}, b={b}")
                else:
                    self.assertNotEqual(p_terms[0], b - c, f"pierce pre-threshold at c={c}, b={b}")
                    self.assertNotEqual(e_terms[0], b - c + 1, f"engel pre-threshold at c={c}, b={b}")

    def test_prop_pierce_cheb_sharp_oracle(self) -> None:
        # prop:pierce-cheb-sharp for k = 3 at b in {976, 977}
        k = 3
        for b, at_threshold in ((976, False), (977, True)):
            lo, hi = _concat_interval(_iter_chebyshev_k3(), b, num_digits=16)
            terms = self._assert_oracle_matches_ceexp("pierce", lo, hi, max_terms=6)
            expected = (b - k, b * b - k * b, b * b - k * b + 1)
            if at_threshold:
                self.assertEqual(terms[:3], expected)
            else:
                self.assertNotEqual(terms[:3], expected)


if __name__ == "__main__":
    unittest.main()
