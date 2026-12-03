"""Unit tests for ceexp.laurent (formal Q((t)) branching engine for Pierce, Engel, and Luroth)."""

from fractions import Fraction
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import ceexp  # noqa: E402


class TestLaurentEngine(unittest.TestCase):
    def test_pierce_and_engel_champernowne_termination(self) -> None:
        # Exact rational generating function F_C(t) = t / (1 - t)^2
        p_branches = ceexp.formal_rational_tree([0, 1], [1, -2, 1], "pierce", steps=3)
        self.assertEqual(len(p_branches), 1)
        br = p_branches[0]
        self.assertTrue(br.terminated)
        self.assertEqual(br.termination_step, 2)
        self.assertEqual(br.evaluate(10), [8, 81])
        self.assertEqual(br.evaluate(16), [14, 225])

        e_branches = ceexp.formal_rational_tree([0, 1], [1, -2, 1], "engel", steps=3)
        self.assertEqual(len(e_branches), 1)
        ebr = e_branches[0]
        self.assertTrue(ebr.terminated)
        self.assertEqual(ebr.termination_step, 2)
        self.assertEqual(ebr.evaluate(10), [9, 9])
        self.assertEqual(ebr.evaluate(16), [15, 15])

    def test_truncated_prefix_indeterminate_boundary_raises(self) -> None:
        # Truncated prefix [1, 0, 0, 0] has vanishing remainder up to precision:
        # must raise ValueError unless exact=True (exact polynomial F(t) = t).
        with self.assertRaises(ValueError):
            ceexp.formal_pierce_tree([1, 0, 0, 0], 1)
        # Extending the prefix resolves the denominator to b - 1 without ambiguity.
        ext = ceexp.formal_pierce_tree([1, 0, 0, 0, 1, 0, 0, 0], 1)
        self.assertEqual(ext[0].evaluate(10), [9])
        self.assertFalse(ext[0].terminated)
        # Specifying exact=True certifies F(t) = t -> q_1 = b, terminated=True.
        ex = ceexp.formal_pierce_tree([1, 0, 0, 0], 1, exact=True)
        self.assertEqual(ex[0].evaluate(10), [10])
        self.assertTrue(ex[0].terminated)

        # Exact degree-12 polynomial P(t) = t + 2t^2 + ... + 12t^12 must match
        # formal_rational_tree([0, *P], [1], ...) in Pierce, Engel, and Luroth,
        # and trailing zeros must not alter the result.
        p12 = list(range(1, 13))
        p12_padded = p12 + [0, 0, 0, 0]
        for kind, fn in (
            ("pierce", ceexp.formal_pierce_tree),
            ("engel", ceexp.formal_engel_tree),
            ("luroth", ceexp.formal_luroth_tree),
        ):
            rat = ceexp.formal_rational_tree([0, *p12], [1], kind, steps=3)
            ex_p12 = fn(p12, steps=3, exact=True)
            ex_pad = fn(p12_padded, steps=3, exact=True)
            self.assertEqual(ex_p12, rat)
            self.assertEqual(ex_pad, rat)
        self.assertEqual(ceexp.formal_pierce_tree(p12, steps=3, exact=True)[0].evaluate(100), [98, 9800, 9801])
        self.assertFalse(ceexp.formal_pierce_tree(p12, steps=3, exact=True)[0].terminated)
        self.assertEqual(ceexp.formal_engel_tree(p12, steps=3, exact=True)[0].evaluate(100), [99, 100, 100])
        self.assertFalse(ceexp.formal_engel_tree(p12, steps=3, exact=True)[0].terminated)

    def test_luroth_champernowne_order_zero_collapse(self) -> None:
        champ = list(range(1, 25))
        l_branches = ceexp.formal_luroth_tree(champ, steps=6)
        self.assertEqual(len(l_branches), 1)
        br = l_branches[0]
        self.assertFalse(br.terminated)
        self.assertEqual(br.degrees, (1, 0, 0, 0, 0, 0))
        self.assertEqual(br.evaluate(100), [99, 2, 2, 2, 2, 2])
        digs = ceexp.champernowne_digits(40, 100)
        got = ceexp.certified_base_interval(ceexp.luroth, digs, base=100)[:6]
        self.assertEqual(got, br.evaluate(100))

    def test_ce_b_pierce_engel_luroth_trees_match_certified_base_interval(self) -> None:
        primes = ceexp.first_primes(40)
        p_tree = ceexp.formal_pierce_tree(primes, steps=4)
        e_tree = ceexp.formal_engel_tree(primes, steps=4)
        l_tree = ceexp.formal_luroth_tree(primes, steps=6)

        self.assertEqual(len(p_tree), 90)
        self.assertEqual(len(e_tree), 109)
        self.assertEqual(len(l_tree), 2)

        for b in range(1500, 1530):
            digs = ceexp.concatenation_digits(18, b)
            # Pierce (skip b ≡ 31 mod 42 whose threshold is ~14,101)
            if b % 42 != 31:
                p_match = [br for br in p_tree if b % br.modulus == br.residue]
                self.assertEqual(len(p_match), 1)
                self.assertEqual(
                    ceexp.certified_base_interval(ceexp.pierce, digs, base=b)[:4],
                    p_match[0].evaluate(b),
                )
            # Engel
            e_match = [br for br in e_tree if b % br.modulus == br.residue]
            self.assertEqual(len(e_match), 1)
            self.assertEqual(
                ceexp.certified_base_interval(ceexp.engel, digs, base=b)[:4],
                e_match[0].evaluate(b),
            )
            # Luroth
            l_match = [br for br in l_tree if b % br.modulus == br.residue]
            self.assertEqual(len(l_match), 1)
            self.assertEqual(
                ceexp.certified_base_interval(ceexp.luroth, digs, base=b)[:6],
                l_match[0].evaluate(b),
            )

    def test_trace_formal_branch_deep_ce_b_and_k3_fibonacci_branch_split(self) -> None:
        primes = ceexp.first_primes(45)
        steps = ceexp.trace_formal_branch(primes, "pierce", steps=8, residue=0)
        self.assertEqual(len(steps), 8)
        self.assertEqual([s.degree for s in steps], [1, 1, 1, 2, 2, 2, 2, 2])
        self.assertEqual(steps[2].gamma, Fraction(0))
        self.assertEqual(steps[5].leading_coeff, Fraction(9, 13))
        self.assertEqual(steps[6].leading_coeff, Fraction(507, 560))

        # k=3 metallic-mean (F(t) = t / (1 - 3t - t^2)) exhibits per-branch split:
        # 3 ∤ b terminates at step 4, while 3 | b continues past step 4.
        tree = ceexp.formal_rational_tree([0, 1], [1, -3, -1], "pierce", steps=4)
        term_by_res3 = {br.residue % 3: br.terminated for br in tree}
        self.assertFalse(term_by_res3[0])
        self.assertTrue(term_by_res3[1])
        self.assertTrue(term_by_res3[2])

    def test_validation_and_error_paths(self) -> None:
        with self.assertRaises(ValueError):
            ceexp.formal_pierce_tree([], steps=1)
        with self.assertRaises(ValueError):
            ceexp.formal_pierce_tree([0, 1, 2], steps=1)
        with self.assertRaises(ValueError):
            ceexp.formal_pierce_tree([1, 2, 3], steps=0)
        with self.assertRaises(ValueError):
            ceexp.formal_pierce_tree([1, 2, 3], steps=1, max_branches=0)
        with self.assertRaises(ValueError):
            ceexp.formal_pierce_tree([2, 3], steps=3)
        with self.assertRaises(ValueError):
            ceexp.formal_pierce_tree(ceexp.first_primes(35), steps=4, max_branches=5)
        with self.assertRaises(ValueError):
            ceexp.trace_formal_branch([2, 3, 5], "unknown", steps=1)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            ceexp.trace_formal_branch([2, 3, 5], "pierce", steps=0)

        br = ceexp.formal_pierce_tree(ceexp.first_primes(20), steps=1)[0]
        with self.assertRaises(ValueError):
            br.evaluate(br.residue + 1)

    def test_huge_period_aborts_immediately_without_hanging(self) -> None:
        # Regression for _poly_period_in_class OOM/hang before max_branches check:
        # CE_b at steps=5 (default max_branches=4096) must raise ValueError quickly
        # without allocating huge period tables, and affine-shifted sparse sequences
        # with canceling moduli resolve cleanly in milliseconds.
        with self.assertRaises(ValueError):
            ceexp.formal_pierce_tree(ceexp.first_primes(50), steps=5)
        seq_zeros = [1, 0, 0, 2, 0, 3, 0, 0, 4, 0, 5, 0, 6, 0, 7, 0, 8, 0, 9, 0, 10, 0, 11, 0, 12]
        branches_zeros = ceexp.formal_pierce_tree(seq_zeros, steps=4)
        self.assertEqual(len(branches_zeros), 9)
        # Also verify the 82-branch b ≡ 1 (mod 6) decomposition of b_4(CE_b)
        p4 = ceexp.formal_pierce_tree(ceexp.first_primes(45), steps=4)
        b1_mod6 = [br for br in p4 if br.residue % 6 == 1]
        self.assertEqual(len(b1_mod6), 82)
        self.assertEqual(sorted({br.modulus for br in b1_mod6}), [42, 336, 462, 546, 966, 1050])


if __name__ == "__main__":
    unittest.main()
