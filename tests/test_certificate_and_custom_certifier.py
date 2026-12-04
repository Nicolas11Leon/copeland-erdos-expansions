"""Tests for custom-expander interval certification safeguards and ExpansionCertificate."""
from __future__ import annotations

import functools
import json
import math
import unittest
import warnings
from dataclasses import replace
from fractions import Fraction
from unittest import mock

import ceexp
import ceexp.expansions as _exp
from ceexp import (
    ExpansionCertificate,
    certified_base_interval,
    certified_interval,
    certify_expansion,
    continued_fraction,
    copeland_erdos_digits,
    engel,
    greedy_egyptian,
    luroth,
    pierce,
    verify_certificate,
)
from ceexp.certificate import _compute_terms_sha256


def _non_monotone_counterexample(n: int, d: int, max_terms: int | None = None) -> list[int]:
    """Auditor counterexample: first term ceil(1 / (x - 1/4)^2) for x != 1/4."""
    if max_terms == 0:
        return []
    x = Fraction(n, d)
    delta = x - Fraction(1, 4)
    if delta == 0:
        return []
    inv_sq = Fraction(1, 1) / (delta * delta)
    return [math.ceil(inv_sq)]


def _exact_counterexample_certifier(
    lo: Fraction, hi: Fraction, max_terms: int | None = None
) -> list[int]:
    """Exact interval certifier for f(x) = ceil(1 / (x - 1/4)^2)."""
    if max_terms == 0:
        return []
    pole = Fraction(1, 4)
    if lo <= pole <= hi:
        # Pole lies inside [lo, hi], so 1/(x - 1/4)^2 is unbounded above: no common first term.
        return []
    # Outside the pole, (x - 1/4)^2 is strictly monotone on [lo, hi].
    d_lo = (lo - pole) ** 2
    d_hi = (hi - pole) ** 2
    t_lo = math.ceil(Fraction(1, 1) / d_lo)
    t_hi = math.ceil(Fraction(1, 1) / d_hi)
    if t_lo == t_hi:
        return [t_lo]
    return []


class TestCustomExpanderSafeguard(unittest.TestCase):
    def test_auditor_counterexample_warns_and_certifier_rejects_false_prefix(self) -> None:
        # Sanity check the counterexample values:
        # Both endpoints 0.2 and 0.3 yield 400, while interior 9/40 yields 1600.
        self.assertEqual(_non_monotone_counterexample(2, 10), [400])
        self.assertEqual(_non_monotone_counterexample(3, 10), [400])
        self.assertEqual(_non_monotone_counterexample(9, 40), [1600])

        # Default calls emit UserWarning (never silently claiming universal certification)
        # while preserving backward-compatible endpoint return values.
        with self.assertWarns(UserWarning) as cm1:
            got_dec = certified_interval(_non_monotone_counterexample, "2")
        self.assertEqual(got_dec, [400])
        self.assertIn("interval_certifier", str(cm1.warning))
        self.assertIn("assume_interval_cylinders=True", str(cm1.warning))

        with self.assertWarns(UserWarning) as cm2:
            got_base = certified_base_interval(_non_monotone_counterexample, [2], base=10)
        self.assertEqual(got_base, [400])
        self.assertIn("interval_certifier", str(cm2.warning))

        # Explicit assume_interval_cylinders=True suppresses the warning.
        with warnings.catch_warnings(record=True) as rec:
            warnings.simplefilter("always")
            self.assertEqual(
                certified_interval(
                    _non_monotone_counterexample, "2", assume_interval_cylinders=True
                ),
                [400],
            )
            self.assertEqual(
                certified_base_interval(
                    _non_monotone_counterexample, [2], base=10, assume_interval_cylinders=True
                ),
                [400],
            )
        self.assertEqual(rec, [])

        # Exact interval_certifier rejects the false [400] prefix on [0.2, 0.3].
        with warnings.catch_warnings(record=True) as rec_cert:
            warnings.simplefilter("always")
            self.assertEqual(
                certified_interval(
                    None, "2", interval_certifier=_exact_counterexample_certifier
                ),
                [],
            )
            self.assertEqual(
                certified_base_interval(
                    None, [2], base=10, interval_certifier=_exact_counterexample_certifier
                ),
                [],
            )
            # On [0.1000, 0.1001], pole 1/4 is outside and ceil(1/(x - 1/4)^2) == 45 everywhere.
            self.assertEqual(
                certified_interval(
                    None, "1000", interval_certifier=_exact_counterexample_certifier
                ),
                [45],
            )
            self.assertEqual(
                certified_base_interval(
                    None, [1, 0, 0, 0], base=10, interval_certifier=_exact_counterexample_certifier
                ),
                [45],
            )
        self.assertEqual(rec_cert, [])

    def test_builtin_maps_never_warn_and_argument_validation(self) -> None:
        digits = copeland_erdos_digits(80)
        base_digits = [int(c) for c in digits[:40]]
        with warnings.catch_warnings(record=True) as rec:
            warnings.simplefilter("always")
            for fn in (engel, pierce, luroth, continued_fraction, greedy_egyptian):
                certified_interval(fn, digits)
                certified_interval(functools.partial(fn, max_terms=4), digits)
                certified_base_interval(fn, base_digits, base=10)
            # Non-default guard on built-in map also satisfies interval-cylinder property.
            certified_interval(engel, digits, guard=20)
        self.assertEqual(rec, [])

        # Both expansion and interval_certifier -> ValueError
        with self.assertRaises(ValueError):
            certified_interval(engel, "2357", interval_certifier=_exact_counterexample_certifier)
        with self.assertRaises(ValueError):
            certified_base_interval(
                engel, [2, 3, 5, 7], base=10, interval_certifier=_exact_counterexample_certifier
            )

        # Neither expansion nor interval_certifier -> ValueError
        with self.assertRaises(ValueError):
            certified_interval(None, "2357")
        with self.assertRaises(ValueError):
            certified_base_interval(None, [2, 3, 5, 7], base=10)

        # Unexpected kwargs with interval_certifier -> TypeError
        with self.assertRaises(TypeError):
            certified_interval(
                None, "1000", interval_certifier=_exact_counterexample_certifier, guard=10
            )
        with self.assertRaises(TypeError):
            certified_base_interval(
                None, [1, 0, 0, 0], interval_certifier=_exact_counterexample_certifier, guard=10
            )

        # Empty / max_terms=0 with interval_certifier -> []
        self.assertEqual(
            certified_interval(None, "", interval_certifier=_exact_counterexample_certifier), []
        )
        self.assertEqual(
            certified_interval(
                None, "1000", interval_certifier=_exact_counterexample_certifier, max_terms=0
            ),
            [],
        )
        self.assertEqual(
            certified_base_interval(
                None, [], base=10, interval_certifier=_exact_counterexample_certifier
            ),
            [],
        )


class TestExpansionCertificate(unittest.TestCase):
    def test_valid_certificates_all_five_builtins_and_json_roundtrip(self) -> None:
        digits = copeland_erdos_digits(120)
        for name, fn in (
            ("engel", engel),
            ("pierce", pierce),
            ("luroth", luroth),
            ("continued_fraction", continued_fraction),
            ("greedy_egyptian", greedy_egyptian),
        ):
            cert_by_name = certify_expansion(name, digits)
            cert_by_fn = certify_expansion(fn, digits)
            self.assertEqual(cert_by_name, cert_by_fn)
            self.assertEqual(cert_by_name.algorithm, name)
            self.assertEqual(cert_by_name.base, 10)
            self.assertEqual(cert_by_name.digits, digits)
            self.assertIsNone(cert_by_name.base_digits)
            self.assertEqual(cert_by_name.ceexp_version, ceexp.__version__)
            self.assertIn(cert_by_name.engine, ("stdlib", "gmpy2"))
            self.assertGreater(len(cert_by_name.terms), 0)

            res = verify_certificate(cert_by_name)
            self.assertTrue(res)
            self.assertTrue(res.ok)
            self.assertEqual(res.status, "OK")

            # JSON & dict round-trip
            raw_json = cert_by_name.to_json(indent=2)
            restored = ExpansionCertificate.from_json(raw_json)
            self.assertEqual(restored, cert_by_name)
            self.assertTrue(verify_certificate(restored))
            self.assertEqual(
                ExpansionCertificate.from_dict(cert_by_name.to_dict()), cert_by_name
            )

        # Aliases "cf" and "greedy" normalize to canonical algorithm names
        self.assertEqual(certify_expansion("cf", digits).algorithm, "continued_fraction")
        self.assertEqual(certify_expansion("greedy", digits).algorithm, "greedy_egyptian")

    def test_tampering_detection(self) -> None:
        digits = copeland_erdos_digits(120)
        cert = certify_expansion("engel", digits, max_terms=6)
        self.assertTrue(verify_certificate(cert))

        # 1. Tampered term without updating hash -> HASH_MISMATCH
        bad_terms = (cert.terms[0] + 1, *cert.terms[1:])
        tampered_term = replace(cert, terms=bad_terms)
        res1 = verify_certificate(tampered_term)
        self.assertFalse(res1)
        self.assertEqual(res1.status, "HASH_MISMATCH")

        # 2. Tampered term WITH recomputed terms_sha256 -> TERMS_MISMATCH
        forged_term = replace(
            cert, terms=bad_terms, terms_sha256=_compute_terms_sha256(bad_terms)
        )
        res2 = verify_certificate(forged_term)
        self.assertFalse(res2)
        self.assertEqual(res2.status, "TERMS_MISMATCH")
        # With recompute=False, hashes alone would pass
        self.assertTrue(verify_certificate(forged_term, recompute=False))

        # 3. Tampered interval_sha256 -> HASH_MISMATCH
        bad_ihash = replace(cert, interval_sha256="0" * 64)
        res3 = verify_certificate(bad_ihash)
        self.assertFalse(res3)
        self.assertEqual(res3.status, "HASH_MISMATCH")

        # 4. Tampered digits inconsistent with interval endpoints -> INTERVAL_MISMATCH
        bad_digits = replace(cert, digits="1" + digits[1:])
        res4 = verify_certificate(bad_digits)
        self.assertFalse(res4)
        self.assertEqual(res4.status, "INTERVAL_MISMATCH")

    def test_empty_prefix_boundary_inputs_and_max_terms(self) -> None:
        # Empty digits
        c_empty = certify_expansion("engel", "")
        self.assertEqual(c_empty.terms, ())
        self.assertEqual(c_empty.interval, (Fraction(0, 1), Fraction(1, 1)))
        self.assertTrue(verify_certificate(c_empty))

        # All-zero digits (empty prefix for engel/pierce/luroth)
        c_zero = certify_expansion("engel", "0000")
        self.assertEqual(c_zero.terms, ())
        self.assertTrue(verify_certificate(c_zero))

        # Pierce near 1 (hi == d -> empty prefix)
        c_pierce_hi = certify_expansion("pierce", "9999")
        self.assertEqual(c_pierce_hi.terms, ())
        self.assertTrue(verify_certificate(c_pierce_hi))

        # Luroth near 1 (closed I_2 = [1/2, 1] -> run of 2s)
        c_luroth_hi = certify_expansion("luroth", "99")
        self.assertEqual(c_luroth_hi.terms, (2, 2, 2, 2, 2, 2))
        self.assertTrue(verify_certificate(c_luroth_hi))

        # max_terms=0 and positive max_terms
        digits = copeland_erdos_digits(100)
        c_cap0 = certify_expansion("luroth", digits, max_terms=0)
        self.assertEqual(c_cap0.terms, ())
        self.assertTrue(verify_certificate(c_cap0))

        c_cap5 = certify_expansion("luroth", digits, max_terms=5)
        self.assertEqual(len(c_cap5.terms), 5)
        self.assertTrue(verify_certificate(c_cap5))

        # Non-base-10 native base_digits certificate
        c_bin = certify_expansion("luroth", [1, 1, 1, 0, 1, 0, 1], base=2)
        self.assertIsNone(c_bin.digits)
        self.assertEqual(c_bin.base, 2)
        self.assertTrue(verify_certificate(c_bin))
        self.assertEqual(ExpansionCertificate.from_json(c_bin.to_json()), c_bin)

        # Rational-only certificate (digits=None, base_digits=None)
        c_rat = replace(c_cap5, digits=None)
        self.assertTrue(verify_certificate(c_rat))

    def test_custom_interval_certifier_certificate(self) -> None:
        cert = certify_expansion(
            None,
            "1000",
            interval_certifier=_exact_counterexample_certifier,
            algorithm="inv_sq_pole",
        )
        self.assertEqual(cert.terms, (45,))
        self.assertEqual(cert.algorithm, "inv_sq_pole")

        # Without providing interval_certifier, verify_certificate reports UNSUPPORTED_ALGORITHM
        res_unknown = verify_certificate(cert)
        self.assertFalse(res_unknown)
        self.assertEqual(res_unknown.status, "UNSUPPORTED_ALGORITHM")

        # With the exact interval_certifier supplied, verification succeeds
        res_ok = verify_certificate(cert, interval_certifier=_exact_counterexample_certifier)
        self.assertTrue(res_ok)
        self.assertEqual(res_ok.status, "OK")

    def test_stdlib_vs_gmpy2_hash_parity_all_five_builtins(self) -> None:
        digits = copeland_erdos_digits(300)
        real_gmpy2 = _exp.gmpy2
        for algo in ("engel", "pierce", "luroth", "continued_fraction", "greedy_egyptian"):
            with mock.patch.object(_exp, "gmpy2", None):
                cert_std = certify_expansion(algo, digits)
            self.assertEqual(cert_std.engine, "stdlib")
            self.assertTrue(verify_certificate(cert_std))

            if real_gmpy2 is not None:
                cert_gmp = certify_expansion(algo, digits)
                self.assertEqual(cert_gmp.engine, "gmpy2")
                self.assertEqual(cert_gmp.terms, cert_std.terms, algo)
                self.assertEqual(cert_gmp.terms_sha256, cert_std.terms_sha256, algo)
                self.assertEqual(cert_gmp.interval_sha256, cert_std.interval_sha256, algo)
                # Cross-engine verification: verify stdlib cert under gmpy2 and vice versa
                self.assertTrue(verify_certificate(cert_std))
                with mock.patch.object(_exp, "gmpy2", None):
                    self.assertTrue(verify_certificate(cert_gmp))

    def test_huge_greedy_terms_json_roundtrip(self) -> None:
        # At 20,000 digits, greedy_egyptian produces denominators > 4300 digits.
        digits = copeland_erdos_digits(20_000)
        cert = certify_expansion("greedy_egyptian", digits)
        self.assertTrue(any(t.bit_length() > 14_300 for t in cert.terms))
        payload = cert.to_json()
        parsed = json.loads(payload)
        self.assertIsInstance(parsed["terms"][0], str)
        restored = ExpansionCertificate.from_json(payload)
        self.assertEqual(restored, cert)
        self.assertTrue(verify_certificate(restored))


if __name__ == "__main__":
    unittest.main()
