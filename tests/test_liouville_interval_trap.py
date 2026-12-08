"""Regression test for directed interval construction on the Liouville constant.

Audit finding reproduced here:
Let L = sum_{k=1}^infty 10^{-k!} be Liouville's constant and let
    S = sum_{k=1}^6 10^{-k!}  (720 decimal digits)
be its 6th partial sum. Because every omitted tail term is strictly positive
(10^{-7!} = 10^{-5040} > 0 and sum_{k>=7} 10^{-k!} < 10^{-5039}), we have
    S < S + 10^{-5040} < L < S + 10^{-5039}.

Consequences for `ceexp.certify_rational_interval`:
1. A directed tail-bounded interval [S, S + 10^{-5039}] rigorously encloses L,
   passes `verify_certificate(..., strict_maximal=True)`, and certifies an
   exact prefix of L (cross-checked against [S + 10^{-5040}, S + 2*10^{-5040}]).
2. A naive interval ending at S (such as [S - 10^{-5041}, S] or degenerate [S, S],
   which excludes L since L > S) still passes `verify_certificate` relative to
   the supplied bounds [lo, hi], yet certifies a wrong/divergent prefix for L
   (e.g., Luroth emits term[5721] == 3 instead of 2, and continued-fraction /
   rational endpoints terminate or diverge at the boundary S).

This demonstrates why `ceexp.verify_certificate` validates the provided rational
interval and why callers must supply directed outward enclosures.
"""
from __future__ import annotations

from fractions import Fraction
import math
import unittest

import ceexp
from ceexp import _backend


def _liouville_partial_sum_6() -> Fraction:
    """Return exact rational S = sum_{k=1}^6 10^{-k!} (denominator 10^720)."""
    den_exp = math.factorial(6)  # 720
    num = sum(10 ** (den_exp - math.factorial(k)) for k in range(1, 7))
    return Fraction(num, 10**den_exp)


class TestLiouvilleIntervalTrap(unittest.TestCase):
    def test_rigorous_tail_interval_certifies_liouville_prefix(self) -> None:
        s_6 = _liouville_partial_sum_6()
        # True enclosure of L since sum_{k>=7} 10^{-k!} in (10^{-5040}, 10^{-5039})
        lo_rig = s_6
        hi_rig = s_6 + Fraction(1, 10**5039)
        # Tighter true enclosure of L (using k=7 exact term 10^{-5040})
        lo_true = s_6 + Fraction(1, 10**5040)
        hi_true = s_6 + Fraction(2, 10**5040)

        self.assertLess(lo_rig, lo_true)
        self.assertLess(hi_true, hi_rig)

        for algo in ("continued_fraction", "engel", "pierce", "luroth", "greedy_egyptian"):
            cert_rig = ceexp.certify_rational_interval(algo, lo_rig, hi_rig)
            ver_rig = ceexp.verify_certificate(cert_rig, strict_maximal=True)
            self.assertTrue(ver_rig.ok, f"Rigorous interval failed for {algo}: {ver_rig}")
            self.assertEqual(ver_rig.status, "OK")

            cert_true = ceexp.certify_rational_interval(algo, lo_true, hi_true)
            ver_true = ceexp.verify_certificate(cert_true, strict_maximal=True)
            self.assertTrue(ver_true.ok)

            # Every certified term on [S, S + 10^-5039] must match L's true prefix
            self.assertGreaterEqual(len(cert_true.terms), len(cert_rig.terms))
            self.assertEqual(
                cert_rig.terms,
                cert_true.terms[: len(cert_rig.terms)],
                f"Prefix mismatch on rigorous Liouville interval for {algo}",
            )

    def test_naive_interval_ending_at_S_excludes_liouville_and_diverges(self) -> None:
        s_6 = _liouville_partial_sum_6()
        # Tight true enclosure of L = S + 10^{-5040} + 10^{-40320} + ...
        lo_true = s_6 + Fraction(1, 10**5040)
        hi_true = s_6 + Fraction(2, 10**5040)

        # Ill-constructed interval ending at S (excludes L strictly since S < L)
        lo_bad = s_6 - Fraction(1, 10**5041)
        hi_bad = s_6
        self.assertLess(hi_bad, lo_true)  # L is strictly outside [lo_bad, hi_bad]

        # 1. Luroth: [S - 10^-5041, S] passes verify_certificate for its own interval,
        #    yet certifies 5,722 terms with term[5721] == 3 whereas L has 2!
        cert_rig_lur = ceexp.certify_rational_interval("luroth", s_6, s_6 + Fraction(1, 10**5039))
        cert_true_lur = ceexp.certify_rational_interval("luroth", lo_true, hi_true)
        cert_bad_lur = ceexp.certify_rational_interval("luroth", lo_bad, hi_bad)

        ver_bad_lur = ceexp.verify_certificate(cert_bad_lur, strict_maximal=True)
        self.assertTrue(ver_bad_lur.ok)
        self.assertEqual(ver_bad_lur.status, "OK")
        self.assertEqual(len(cert_rig_lur.terms), 5_720)
        self.assertEqual(len(cert_bad_lur.terms), 5_722)
        self.assertNotEqual(
            cert_bad_lur.terms,
            cert_true_lur.terms[: len(cert_bad_lur.terms)],
        )
        self.assertEqual(cert_bad_lur.terms[5_721], 3)
        self.assertEqual(cert_true_lur.terms[5_721], 2)

        # 2. Continued fraction: rigorous [S, S + 10^-5039] stops cleanly at 63 terms
        #    (all matching L), while naive [S - 10^-5041, S] truncates at 62 and a
        #    point certificate [S, S] terminates as a rational (63 terms vs 127 for the
        #    7th-term Liouville enclosure [S + 10^-5040, S + 10^-5040 + 10^-40319]).
        hi_true_cf = lo_true + Fraction(1, 10**40319)
        cert_rig_cf = ceexp.certify_rational_interval("continued_fraction", s_6, s_6 + Fraction(1, 10**5039))
        cert_true_cf = ceexp.certify_rational_interval("continued_fraction", lo_true, hi_true_cf)
        cert_bad_cf = ceexp.certify_rational_interval("continued_fraction", lo_bad, hi_bad)
        cert_point_cf = ceexp.certify_rational_interval("continued_fraction", s_6, s_6)

        self.assertTrue(ceexp.verify_certificate(cert_bad_cf, strict_maximal=True).ok)
        self.assertTrue(ceexp.verify_certificate(cert_point_cf, strict_maximal=True).ok)
        self.assertEqual(len(cert_rig_cf.terms), 63)
        self.assertEqual(len(cert_bad_cf.terms), 62)
        self.assertEqual(len(cert_point_cf.terms), 63)
        self.assertEqual(len(cert_true_cf.terms), 127)
        self.assertEqual(cert_rig_cf.terms, cert_true_cf.terms[:63])

    def test_liouville_dual_backend_parity(self) -> None:
        s_6 = _liouville_partial_sum_6()
        lo_rig = s_6
        hi_rig = s_6 + Fraction(1, 10**5039)
        for algo in ("continued_fraction", "engel", "pierce", "luroth", "greedy_egyptian"):
            cert_default = ceexp.certify_rational_interval(algo, lo_rig, hi_rig)
            with _backend.force_stdlib():
                cert_stdlib = ceexp.certify_rational_interval(algo, lo_rig, hi_rig)
            self.assertEqual(cert_default.terms, cert_stdlib.terms)
            self.assertEqual(cert_default.terms_sha256, cert_stdlib.terms_sha256)
            self.assertEqual(cert_default.interval_sha256, cert_stdlib.interval_sha256)


if __name__ == "__main__":
    unittest.main()
