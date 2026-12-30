"""Tests for custom-expander interval certification safeguards and ExpansionCertificate."""
from __future__ import annotations

import functools
import hashlib
import inspect
import json
import math
import os
import subprocess
import sys
import unittest
import warnings
from dataclasses import replace
from fractions import Fraction
from pathlib import Path
from unittest import mock

import ceexp
import ceexp._backend as _backend
from ceexp import (
    ExpansionCertificate,
    certified_base_interval,
    certified_interval,
    certify_expansion,
    certify_rational_interval,
    continued_fraction,
    copeland_erdos_digits,
    engel,
    greedy_egyptian,
    luroth,
    pierce,
    verify_certificate,
)
from ceexp.certificate import _compute_interval_sha256, _compute_terms_sha256, _OnesThenTerms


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
        real_gmpy2 = _backend.gmpy2
        for algo in ("engel", "pierce", "luroth", "continued_fraction", "greedy_egyptian"):
            with mock.patch.object(_backend, "gmpy2", None):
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
                with mock.patch.object(_backend, "gmpy2", None):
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

    def test_partial_max_terms_fidelity_and_conflict_detection(self) -> None:
        digits = copeland_erdos_digits(120)

        for fn, cap, expected_algo in (
            (engel, 2, "engel"),
            (pierce, 3, "pierce"),
        ):
            p_fn = functools.partial(fn, max_terms=cap)
            cert = certify_expansion(p_fn, digits)
            self.assertEqual(cert.algorithm, expected_algo)
            self.assertEqual(cert.max_terms, cap)
            self.assertEqual(len(cert.terms), cap)
            self.assertEqual(cert.guarantee_level, "builtin_interval_cylinder")

            restored = ExpansionCertificate.from_json(cert.to_json())
            self.assertEqual(restored, cert)
            res = verify_certificate(restored)
            self.assertTrue(res.ok, f"{expected_algo}: {res.detail}")
            self.assertEqual(res.status, "OK")

        # Nested functools.partial and matching explicit max_terms succeed
        nested = functools.partial(functools.partial(engel, guard=40), max_terms=2)
        cert_nested = certify_expansion(nested, digits, max_terms=2)
        self.assertEqual(cert_nested.max_terms, 2)
        self.assertEqual(len(cert_nested.terms), 2)
        self.assertTrue(verify_certificate(ExpansionCertificate.from_json(cert_nested.to_json())))

        # Conflicting explicit max_terms must raise ValueError
        with self.assertRaises(ValueError):
            certify_expansion(functools.partial(engel, max_terms=2), digits, max_terms=5)
        with self.assertRaises(ValueError):
            certify_expansion(functools.partial(pierce, max_terms=None), digits, max_terms=3)

        # Partial on a custom expander preserves max_terms and guarantee_level
        p_custom = functools.partial(_non_monotone_counterexample, max_terms=1)
        cert_custom = certify_expansion(p_custom, "1000", assume_interval_cylinders=True)
        self.assertEqual(cert_custom.max_terms, 1)
        self.assertEqual(cert_custom.guarantee_level, "user_assumed_interval_cylinders")
        restored_custom = ExpansionCertificate.from_json(cert_custom.to_json())
        self.assertTrue(
            verify_certificate(
                restored_custom,
                expansion=_non_monotone_counterexample,
                assume_interval_cylinders=True,
            )
        )

    def test_guarantee_level_modes_validation_and_tampering(self) -> None:
        digits = copeland_erdos_digits(80)

        cert_builtin = certify_expansion("engel", digits, max_terms=3)
        self.assertEqual(cert_builtin.guarantee_level, "builtin_interval_cylinder")

        cert_custom_ic = certify_expansion(
            None,
            "1000",
            interval_certifier=_exact_counterexample_certifier,
            algorithm="engel",  # even if algorithm name collides with a built-in
        )
        self.assertEqual(cert_custom_ic.guarantee_level, "custom_interval_certifier")
        # verify_certificate must NOT fall back to built-in engel when guarantee_level != builtin
        res_ic = verify_certificate(cert_custom_ic)
        self.assertFalse(res_ic)
        self.assertEqual(res_ic.status, "UNSUPPORTED_ALGORITHM")
        self.assertTrue(
            verify_certificate(cert_custom_ic, interval_certifier=_exact_counterexample_certifier)
        )

        with self.assertWarns(UserWarning):
            cert_assumed_warn = certify_expansion(_non_monotone_counterexample, "1000")
        self.assertEqual(cert_assumed_warn.guarantee_level, "user_assumed_interval_cylinders")

        cert_assumed = certify_expansion(
            _non_monotone_counterexample,
            "1000",
            assume_interval_cylinders=True,
            algorithm="pierce",
        )
        self.assertEqual(cert_assumed.guarantee_level, "user_assumed_interval_cylinders")
        res_assumed = verify_certificate(cert_assumed)
        self.assertFalse(res_assumed)
        self.assertEqual(res_assumed.status, "UNSUPPORTED_ALGORITHM")
        self.assertTrue(
            verify_certificate(
                cert_assumed,
                expansion=_non_monotone_counterexample,
                assume_interval_cylinders=True,
            )
        )

        # Tampering with guarantee_level triggers HASH_MISMATCH
        tampered_gl = replace(cert_assumed, guarantee_level="builtin_interval_cylinder")
        self.assertEqual(verify_certificate(tampered_gl).status, "HASH_MISMATCH")

        # Invalid guarantee_level fails INTERVAL_MISMATCH and from_dict validation
        bad_gl_hash = _compute_interval_sha256(
            cert_builtin.algorithm,
            cert_builtin.base,
            cert_builtin.lo_num,
            cert_builtin.hi_num,
            cert_builtin.den,
            cert_builtin.max_terms,
            "bogus_level",
        )
        bad_gl_cert = replace(
            cert_builtin, guarantee_level="bogus_level", interval_sha256=bad_gl_hash
        )
        self.assertEqual(verify_certificate(bad_gl_cert).status, "INTERVAL_MISMATCH")

        d_invalid = cert_builtin.to_dict()
        d_invalid["guarantee_level"] = "bogus_level"
        with self.assertRaises(ValueError):
            ExpansionCertificate.from_dict(d_invalid)

        # Backward-compatible graceful default when older dict lacks guarantee_level
        d_legacy = cert_builtin.to_dict()
        del d_legacy["guarantee_level"]
        restored_legacy = ExpansionCertificate.from_dict(d_legacy)
        self.assertEqual(restored_legacy.guarantee_level, "builtin_interval_cylinder")
        self.assertEqual(restored_legacy.schema_version, 2)

        d_legacy_custom = dict(d_legacy, algorithm="custom_legacy")
        self.assertEqual(
            ExpansionCertificate.from_dict(d_legacy_custom).guarantee_level,
            "custom_interval_certifier",
        )

    def test_certify_rational_interval_portable_verification(self) -> None:
        # Keep lo, hi strictly inside (0, 1): around 0.674613...
        base_lo = Fraction(674613235377328, 10**15)
        base_hi = Fraction(674613235377329, 10**15)
        for algo in ("engel", "pierce", "luroth", "continued_fraction"):
            cert = certify_rational_interval(algo, base_lo, base_hi)
            self.assertEqual(cert.guarantee_level, "builtin_interval_cylinder")
            self.assertIsNone(cert.digits)
            self.assertIsNone(cert.base_digits)
            self.assertEqual(cert.interval, (base_lo, base_hi))
            self.assertGreater(len(cert.terms), 0)
            restored = ExpansionCertificate.from_json(cert.to_json())
            self.assertEqual(restored, cert)
            self.assertTrue(verify_certificate(restored).ok)

        # partial(engel, max_terms=2) and partial(pierce, max_terms=3) over rational interval
        c_pe = certify_rational_interval(functools.partial(engel, max_terms=2), base_lo, base_hi)
        self.assertEqual(c_pe.max_terms, 2)
        self.assertEqual(len(c_pe.terms), 2)
        self.assertTrue(verify_certificate(ExpansionCertificate.from_json(c_pe.to_json())).ok)

        c_pp = certify_rational_interval(functools.partial(pierce, max_terms=3), base_lo, base_hi)
        self.assertEqual(c_pp.max_terms, 3)
        self.assertEqual(len(c_pp.terms), 3)
        self.assertTrue(verify_certificate(ExpansionCertificate.from_json(c_pp.to_json())).ok)

        # Exact point rational intervals (lo == hi)
        c_pt_cf = certify_rational_interval("continued_fraction", Fraction(22, 7), Fraction(22, 7))
        self.assertEqual(c_pt_cf.terms, (3, 7))
        self.assertTrue(verify_certificate(ExpansionCertificate.from_json(c_pt_cf.to_json())).ok)

        c_pt_p = certify_rational_interval("pierce", Fraction(1, 2), Fraction(1, 2))
        self.assertEqual(c_pt_p.terms, (2,))
        self.assertTrue(verify_certificate(c_pt_p).ok)

        c_pt_l = certify_rational_interval("luroth", Fraction(2, 5), Fraction(2, 5), max_terms=4)
        self.assertEqual(c_pt_l.terms, (3, 3, 3, 3))
        self.assertTrue(verify_certificate(c_pt_l).ok)

        with self.assertRaises(ValueError):
            certify_rational_interval("luroth", Fraction(2, 5), Fraction(2, 5))

        # Custom interval_certifier on exact rational interval
        c_ic = certify_rational_interval(
            None,
            Fraction(1, 10),
            Fraction(1001, 10000),
            interval_certifier=_exact_counterexample_certifier,
            algorithm="inv_sq_pole",
        )
        self.assertEqual(c_ic.terms, (45,))
        self.assertEqual(c_ic.guarantee_level, "custom_interval_certifier")
        self.assertTrue(
            verify_certificate(c_ic, interval_certifier=_exact_counterexample_certifier).ok
        )

        # Input validation
        with self.assertRaises(TypeError):
            certify_rational_interval("continued_fraction", 0.5, 0.6)  # type: ignore[arg-type]
        with self.assertRaises(TypeError):
            certify_rational_interval("continued_fraction", Fraction(1, 2), 0.6)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            certify_rational_interval("continued_fraction", Fraction(-1, 2), Fraction(1, 2))
        with self.assertRaises(ValueError):
            certify_rational_interval("continued_fraction", Fraction(2, 3), Fraction(1, 3))

        # Additional rational boundary, greedy_egyptian, custom, and guard branches
        self.assertEqual(
            certify_rational_interval("engel", Fraction(0, 1), Fraction(1, 2), max_terms=0).terms,
            (),
        )
        self.assertEqual(
            certify_rational_interval("engel", Fraction(0, 1), Fraction(1, 2)).terms, ()
        )
        self.assertEqual(
            certify_rational_interval("pierce", Fraction(1, 2), Fraction(1, 1)).terms, ()
        )
        self.assertEqual(
            certify_rational_interval("luroth", Fraction(1, 2), Fraction(3, 2)).terms, ()
        )
        c_l1 = certify_rational_interval("luroth", Fraction(1, 1), Fraction(1, 1), max_terms=3)
        self.assertEqual(c_l1.terms, (2, 2, 2))
        self.assertTrue(verify_certificate(c_l1).ok)

        c_g0 = certify_rational_interval("greedy_egyptian", Fraction(0, 1), Fraction(1, 2))
        self.assertEqual(c_g0.terms, ())
        c_gpt = certify_rational_interval("greedy_egyptian", Fraction(3, 7), Fraction(3, 7))
        self.assertEqual(c_gpt.terms, (3, 11, 231))
        self.assertTrue(verify_certificate(c_gpt).ok)
        wide_lo = Fraction(674613235377328 * 10**35, 10**50)
        wide_hi = Fraction(674613235377328 * 10**35 + 1, 10**50)
        c_gint = certify_rational_interval("greedy_egyptian", wide_lo, wide_hi, max_terms=2)
        self.assertEqual(len(c_gint.terms), 2)
        self.assertTrue(verify_certificate(c_gint).ok)
        self.assertTrue(verify_certificate(c_gint, expansion=greedy_egyptian).ok)

        c_ic0 = certify_rational_interval(
            None,
            Fraction(1, 10),
            Fraction(1001, 10000),
            max_terms=0,
            interval_certifier=_exact_counterexample_certifier,
        )
        self.assertEqual(c_ic0.terms, ())
        self.assertTrue(
            verify_certificate(c_ic0, interval_certifier=_exact_counterexample_certifier).ok
        )

        # Partial built-in with non-default guard=10 over rational interval
        c_guard = certify_rational_interval(
            functools.partial(engel, guard=10), wide_lo, wide_hi, max_terms=2
        )
        self.assertEqual(len(c_guard.terms), 2)
        self.assertTrue(verify_certificate(c_guard).ok)

        # Custom expander over rational interval (warning + assume_interval_cylinders=True)
        with self.assertWarns(UserWarning):
            c_cust_r = certify_rational_interval(
                _non_monotone_counterexample, Fraction(1, 10), Fraction(1001, 10000), max_terms=1
            )
        self.assertEqual(c_cust_r.terms, (45,))
        self.assertEqual(c_cust_r.guarantee_level, "user_assumed_interval_cylinders")
        self.assertTrue(
            verify_certificate(
                c_cust_r, expansion=_non_monotone_counterexample, assume_interval_cylinders=True
            ).ok
        )

        # Positional-arg partial is treated as user_assumed_interval_cylinders
        def _pos_fn(prefix: int, n: int, d: int, max_terms: int | None = None) -> list[int]:
            return [prefix] if max_terms != 0 else []

        c_pos = certify_expansion(
            functools.partial(_pos_fn, 7), "1000", assume_interval_cylinders=True
        )
        self.assertEqual(c_pos.terms, (7,))
        self.assertEqual(c_pos.guarantee_level, "user_assumed_interval_cylinders")

    def test_from_dict_and_verify_validation_branches(self) -> None:
        digits = copeland_erdos_digits(80)
        cert = certify_expansion("engel", digits, max_terms=3)
        base_d = cert.to_dict()

        # _resolve_expander & certify_expansion validation errors
        with self.assertRaises(ValueError):
            certify_expansion("engel", digits, interval_certifier=_exact_counterexample_certifier)
        with self.assertRaises(ValueError):
            certify_expansion(None, digits)
        with self.assertRaises(ValueError):
            certify_expansion("no_such_algo", digits)
        with self.assertRaises(ValueError):
            certify_expansion(functools.partial(engel, max_terms=True), digits)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            certify_expansion("engel", digits, base=1)
        with self.assertRaises(ValueError):
            certify_expansion("engel", "01", base=2)

        # Empty base_digits in certify_expansion and verify_certificate
        c_empty_bd = certify_expansion("luroth", [], base=2)
        self.assertEqual(c_empty_bd.terms, ())
        self.assertTrue(verify_certificate(c_empty_bd).ok)

        # base_digits verified via interval_certifier and custom expansion
        c_bd_ic = certify_expansion(
            None, [1, 0, 0, 0], base=10, interval_certifier=_exact_counterexample_certifier
        )
        self.assertTrue(
            verify_certificate(c_bd_ic, interval_certifier=_exact_counterexample_certifier).ok
        )
        c_bd_exp = certify_expansion(
            _non_monotone_counterexample, [1, 0, 0, 0], base=10, assume_interval_cylinders=True
        )
        self.assertTrue(
            verify_certificate(
                c_bd_exp,
                expansion=_non_monotone_counterexample,
                assume_interval_cylinders=True,
            ).ok
        )

        # ExpansionCertificate.from_dict / from_json structural validation
        with self.assertRaises(ValueError):
            ExpansionCertificate.from_json("[]")
        bad_missing = dict(base_d)
        del bad_missing["engine"]
        with self.assertRaises(ValueError):
            ExpansionCertificate.from_dict(bad_missing)
        for overrides in (
            {"schema_version": 0},
            {"schema_version": 3},
            {"schema_version": True},
            {"schema_version": "2"},
            {"algorithm": ""},
            {"base": 1},
            {"base": True},
            {"digits": 123},
            {"base_digits": [True]},
            {"base_digits": "123"},
            {"max_terms": True},
            {"guard": -1},
            {"guard": True},
            {"guard": "45"},
            {"terms": "not_a_seq"},
            {"terms": [True]},
            {"terms": ["-"]},
            {"terms": [3.5]},
            {"engine": 123},
        ):
            mutated = dict(base_d, **overrides)
            with self.assertRaises(ValueError, msg=str(overrides)):
                ExpansionCertificate.from_dict(mutated)

        # Negative string term parses cleanly via _parse_int_term
        d_neg = dict(base_d, terms=["-7", "12"])
        self.assertEqual(ExpansionCertificate.from_dict(d_neg).terms, (-7, 12))

        # verify_certificate error & mismatch branches
        with self.assertRaises(ValueError):
            verify_certificate(
                cert, expansion=engel, interval_certifier=_exact_counterexample_certifier
            )
        for bad_cert in (
            replace(cert, base=1),
            replace(cert, lo_num=""),
            replace(cert, lo_num="0" + cert.lo_num),
            replace(cert, den="0"),
            replace(cert, max_terms=-1),
            replace(cert, guard=-1),
            replace(cert, schema_version=3),
            replace(cert, schema_version=True),
            replace(c_empty_bd, digits="0"),
            replace(c_bd_ic, base_digits=(10,)),
            replace(c_bd_ic, base_digits=(1, 0)),
        ):
            res = verify_certificate(bad_cert)
            self.assertFalse(res.ok)
            self.assertEqual(res.status, "INTERVAL_MISMATCH")

        # Built-in guarantee_level with non-builtin algorithm name -> UNSUPPORTED_ALGORITHM
        bad_algo_hash = _compute_interval_sha256(
            "not_builtin",
            cert.base,
            cert.lo_num,
            cert.hi_num,
            cert.den,
            cert.max_terms,
            "builtin_interval_cylinder",
        )
        res_un = verify_certificate(
            replace(cert, algorithm="not_builtin", interval_sha256=bad_algo_hash)
        )
        self.assertEqual(res_un.status, "UNSUPPORTED_ALGORITHM")

    def test_partial_guard_fidelity_and_rational_interval_roundtrip(self) -> None:
        digits = copeland_erdos_digits(120)

        # 1. partial(engel, guard=40) round-trip
        c_e40 = certify_expansion(functools.partial(engel, guard=40), digits)
        self.assertEqual(c_e40.schema_version, 2)
        self.assertEqual(c_e40.guard, 40)
        self.assertEqual(c_e40.guarantee_level, "builtin_interval_cylinder")
        self.assertEqual(len(c_e40.terms), len(certified_interval(engel, digits)))
        r_e40 = ExpansionCertificate.from_json(c_e40.to_json())
        self.assertEqual(r_e40, c_e40)
        self.assertTrue(verify_certificate(r_e40).ok)

        # 2. partial(engel, guard=45) and explicit guard=45 round-trip (audit bug fix)
        c_e45 = certify_expansion(functools.partial(engel, guard=45), digits)
        c_e45_exp = certify_expansion("engel", digits, guard=45)
        self.assertEqual(c_e45, c_e45_exp)
        self.assertEqual(c_e45.guard, 45)
        self.assertEqual(c_e45.guarantee_level, "builtin_interval_cylinder")
        self.assertLess(len(c_e45.terms), len(c_e40.terms))
        r_e45 = ExpansionCertificate.from_json(c_e45.to_json())
        self.assertEqual(r_e45, c_e45)
        res_e45 = verify_certificate(r_e45)
        self.assertTrue(res_e45.ok, res_e45.detail)
        self.assertEqual(res_e45.status, "OK")
        self.assertTrue(verify_certificate(r_e45, expansion=engel).ok)

        # 3. partial(pierce, guard=45) round-trip
        c_p45 = certify_expansion(functools.partial(pierce, guard=45), digits)
        self.assertEqual(c_p45.guard, 45)
        self.assertEqual(c_p45.guarantee_level, "builtin_interval_cylinder")
        self.assertLess(len(c_p45.terms), len(certified_interval(pierce, digits)))
        r_p45 = ExpansionCertificate.from_json(c_p45.to_json())
        self.assertEqual(r_p45, c_p45)
        res_p45 = verify_certificate(r_p45)
        self.assertTrue(res_p45.ok, res_p45.detail)

        # 4. certify_rational_interval with guard=45 (both partial and explicit kwarg)
        lo_rat = Fraction(int(digits), 10 ** len(digits))
        hi_rat = Fraction(int(digits) + 1, 10 ** len(digits))
        c_rat45 = certify_rational_interval(
            functools.partial(engel, guard=45), lo_rat, hi_rat
        )
        c_rat45_exp = certify_rational_interval("engel", lo_rat, hi_rat, guard=45)
        self.assertEqual(c_rat45, c_rat45_exp)
        self.assertEqual(c_rat45.guard, 45)
        self.assertEqual(c_rat45.terms, c_e45.terms)
        r_rat45 = ExpansionCertificate.from_json(c_rat45.to_json())
        self.assertEqual(r_rat45, c_rat45)
        self.assertTrue(verify_certificate(r_rat45).ok)
        self.assertTrue(verify_certificate(r_rat45, expansion=engel).ok)

        c_rat_p45 = certify_rational_interval(
            functools.partial(pierce, guard=45), lo_rat, hi_rat
        )
        self.assertEqual(c_rat_p45.terms, c_p45.terms)
        self.assertTrue(verify_certificate(ExpansionCertificate.from_json(c_rat_p45.to_json())).ok)

        # 5. Native base_digits with guard=45 round-trip
        bin_digits = [1, 0, 1] * 80
        c_bd45 = certify_expansion(functools.partial(engel, guard=45), bin_digits, base=2)
        self.assertEqual(c_bd45.guard, 45)
        self.assertTrue(verify_certificate(ExpansionCertificate.from_json(c_bd45.to_json())).ok)

        # 6. Tampering with guard triggers HASH_MISMATCH
        tampered_guard = replace(c_e45, guard=10)
        self.assertEqual(verify_certificate(tampered_guard).status, "HASH_MISMATCH")

        # 7. Conflict & invalid guard detection
        self.assertEqual(
            certify_expansion(functools.partial(engel, guard=45), digits, guard=45).guard, 45
        )
        with self.assertRaises(ValueError):
            certify_expansion(functools.partial(engel, guard=40), digits, guard=45)
        with self.assertRaises(ValueError):
            certify_rational_interval(
                functools.partial(engel, guard=40), lo_rat, hi_rat, guard=45
            )
        with self.assertRaises(ValueError):
            certify_expansion("engel", digits, guard=-1)
        with self.assertRaises(ValueError):
            certify_expansion("engel", digits, guard=True)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            certify_expansion(functools.partial(engel, guard=-1), digits)
        with self.assertRaises(ValueError):
            certify_expansion(functools.partial(engel, guard=None), digits)
        with self.assertRaises(ValueError):
            certify_expansion(
                None, "1000", interval_certifier=_exact_counterexample_certifier, guard=45
            )

    def test_schema_version_v2_and_legacy_v1_diagnostic(self) -> None:
        digits = "235711131719"
        cert_v2 = certify_expansion("engel", digits)
        d_v2 = cert_v2.to_dict()
        self.assertEqual(cert_v2.schema_version, 2)
        self.assertEqual(d_v2["schema_version"], 2)
        self.assertTrue(verify_certificate(cert_v2).ok)

        # Exact legacy schema_version=1 JSON payload from QA commit b3cdb92
        # (pre-guarantee_level, pre-guard interval_sha256 format).
        lo_num = digits
        hi_num = "235711131720"
        den = "1" + "0" * len(digits)
        legacy_meta = json.dumps(
            {
                "algorithm": "engel",
                "base": 10,
                "den": den,
                "hi_num": hi_num,
                "lo_num": lo_num,
                "max_terms": None,
            },
            sort_keys=True,
            separators=(",", ":"),
        ).encode("utf-8")
        legacy_interval_sha = hashlib.sha256(b"ceexp:interval:v1:" + legacy_meta).hexdigest()
        legacy_v1_payload = json.dumps(
            {
                "schema_version": 1,
                "algorithm": "engel",
                "base": 10,
                "digits": digits,
                "base_digits": None,
                "lo_num": lo_num,
                "hi_num": hi_num,
                "den": den,
                "max_terms": None,
                "terms": list(cert_v2.terms),
                "terms_sha256": cert_v2.terms_sha256,
                "interval_sha256": legacy_interval_sha,
                "ceexp_version": "1.4.8",
                "engine": "stdlib",
            },
            sort_keys=True,
        )
        restored_v1 = ExpansionCertificate.from_json(legacy_v1_payload)
        self.assertEqual(restored_v1.schema_version, 1)
        res_v1 = verify_certificate(restored_v1)
        self.assertFalse(res_v1.ok)
        self.assertFalse(bool(res_v1))
        self.assertEqual(res_v1.status, "LEGACY_SCHEMA_V1")
        self.assertIn("schema_version=2", res_v1.detail)

        # Dicts omitting schema_version default to legacy schema_version=1
        legacy_dict_no_sv = json.loads(legacy_v1_payload)
        del legacy_dict_no_sv["schema_version"]
        restored_no_sv = ExpansionCertificate.from_dict(legacy_dict_no_sv)
        self.assertEqual(restored_no_sv.schema_version, 1)
        self.assertEqual(verify_certificate(restored_no_sv).status, "LEGACY_SCHEMA_V1")

    def test_builtin_algorithm_identity_conflict_rejected(self) -> None:
        for bad_algo in ("pierce", "mi_engel", "cf", ""):
            with self.assertRaises(ValueError):
                certify_expansion("engel", "2357", max_terms=2, algorithm=bad_algo)
            with self.assertRaises(ValueError):
                certify_expansion(engel, "2357", max_terms=2, algorithm=bad_algo)
            with self.assertRaises(ValueError):
                certify_expansion(
                    functools.partial(engel, max_terms=2), "2357", algorithm=bad_algo
                )
            with self.assertRaises(ValueError):
                certify_rational_interval(
                    "engel", Fraction(1, 4), Fraction(1, 3), max_terms=2, algorithm=bad_algo
                )
        with self.assertRaises(ValueError):
            certify_expansion("cf", "2357", max_terms=2, algorithm="cf")

        # Matching canonical identifier is allowed
        c_match = certify_expansion("engel", "2357", max_terms=2, algorithm="engel")
        self.assertEqual(c_match.algorithm, "engel")
        self.assertTrue(verify_certificate(c_match).ok)
        c_alias_match = certify_expansion("cf", "2357", max_terms=2, algorithm="continued_fraction")
        self.assertEqual(c_alias_match.algorithm, "continued_fraction")
        self.assertTrue(verify_certificate(c_alias_match).ok)

    def test_pierce_and_engel_domain_boundary_consistency_across_guards(self) -> None:
        for lo, hi in (
            (Fraction(1, 2), Fraction(1, 1)),
            (Fraction(0, 1), Fraction(1, 2)),
            (Fraction(1, 1), Fraction(1, 1)),
        ):
            for algo, fn in (("pierce", pierce), ("engel", engel)):
                if lo == hi == 1 and algo == "engel":
                    continue
                for g in (None, 0, 40, 45):
                    cert = certify_rational_interval(algo, lo, hi, guard=g)
                    self.assertEqual(cert.terms, (), (algo, lo, hi, g))
                    self.assertEqual(cert.guard, g)
                    res = verify_certificate(cert)
                    self.assertTrue(res.ok, f"{algo} [{lo},{hi}] guard={g}: {res.detail}")
                    res_fn = verify_certificate(cert, expansion=fn)
                    self.assertTrue(res_fn.ok, f"{algo} fn [{lo},{hi}] guard={g}: {res_fn.detail}")
                    restored = ExpansionCertificate.from_json(cert.to_json())
                    self.assertEqual(restored, cert)
                    self.assertTrue(verify_certificate(restored).ok)

        # Decimal & base boundary certification for pierce near 0 and 1 across guards
        for d_str in ("", "0000", "9999"):
            for g in (None, 0, 40, 45):
                c_dec = certify_expansion("pierce", d_str, guard=g)
                self.assertEqual(c_dec.terms, ())
                self.assertTrue(verify_certificate(c_dec).ok)
                self.assertTrue(verify_certificate(c_dec, expansion=pierce).ok)

    def test_streaming_terms_sha256_parity_against_naive_reference(self) -> None:
        from ceexp.constant import int_to_digits

        def naive_sha256(terms: list[int]) -> str:
            joined = ",".join(
                f"-{int_to_digits(-t)}" if t < 0 else int_to_digits(t) for t in terms
            )
            return hashlib.sha256(b"ceexp:terms:v1:" + joined.encode("ascii")).hexdigest()

        # Empty, single, chunk-boundary sizes (4095, 4096, 4097, 8192, 8193)
        for length in (0, 1, 2, 4095, 4096, 4097, 8192, 8193):
            seq = [(-i if i % 7 == 0 else i + 2) for i in range(length)]
            self.assertEqual(_compute_terms_sha256(seq), naive_sha256(seq), f"length={length}")

        # Huge terms (>4300 digits) across multiple chunks
        huge_a = 10**4500 + 123456789
        huge_b = -(10**4600 + 987654321)
        huge_seq = [3, huge_a] + [7] * 4095 + [huge_b, 11]
        self.assertEqual(_compute_terms_sha256(huge_seq), naive_sha256(huge_seq))

    def test_strict_base_digits_and_max_terms_bool_rejection(self) -> None:
        from ceexp.constant import int_from_base_digits

        # Non-int / bool digits in base_digits must raise TypeError (never silently truncated via int())
        for bad_digits in ([1.9, 2], [True, 2], [2, False], ["1", 2]):
            with self.assertRaises(TypeError, msg=repr(bad_digits)):
                certify_expansion("continued_fraction", bad_digits, base=10)  # type: ignore[arg-type]
            with self.assertRaises(TypeError, msg=repr(bad_digits)):
                certified_base_interval(continued_fraction, bad_digits, base=10)  # type: ignore[arg-type]
            with self.assertRaises(TypeError, msg=repr(bad_digits)):
                int_from_base_digits(bad_digits, 10)  # type: ignore[arg-type]

        # Out-of-range base_digits in from_dict and non-int base_digits in from_dict raise ValueError
        c_bd = certify_expansion("luroth", [1, 0, 1], base=2)
        d_bd = c_bd.to_dict()
        for bad_bd in ([1.9, 0], [True, 0], [2, 0], [-1, 0]):
            with self.assertRaises(ValueError, msg=repr(bad_bd)):
                ExpansionCertificate.from_dict(dict(d_bd, base_digits=bad_bd))

        # Tampered certificate with non-int/bool base_digits or bool max_terms fails INTERVAL_MISMATCH
        for tampered in (
            replace(c_bd, base_digits=(True, 0, 1)),  # type: ignore[arg-type]
            replace(c_bd, base_digits=(1.9, 0, 1)),  # type: ignore[arg-type]
            replace(c_bd, max_terms=True),  # type: ignore[arg-type]
            replace(c_bd, base=True),  # type: ignore[arg-type]
        ):
            res_t = verify_certificate(tampered)
            self.assertFalse(res_t.ok)
            self.assertEqual(res_t.status, "INTERVAL_MISMATCH")

        # Bool / non-int max_terms must raise TypeError uniformly across all entrypoints
        for bad_mt in (True, False, 1.5, "2"):
            with self.assertRaises(TypeError, msg=repr(bad_mt)):
                certify_expansion("engel", "2357", max_terms=bad_mt)  # type: ignore[arg-type]
            with self.assertRaises(TypeError, msg=repr(bad_mt)):
                certify_rational_interval(
                    "engel", Fraction(1, 4), Fraction(1, 3), max_terms=bad_mt  # type: ignore[arg-type]
                )
            with self.assertRaises(TypeError, msg=repr(bad_mt)):
                certified_interval(engel, "2357", max_terms=bad_mt)  # type: ignore[arg-type]
            with self.assertRaises(TypeError, msg=repr(bad_mt)):
                certified_interval(greedy_egyptian, "2357", max_terms=bad_mt)  # type: ignore[arg-type]
            with self.assertRaises(TypeError, msg=repr(bad_mt)):
                certified_base_interval(engel, [2, 3, 5, 7], base=10, max_terms=bad_mt)  # type: ignore[arg-type]
            with self.assertRaises(TypeError, msg=repr(bad_mt)):
                certified_base_interval(
                    greedy_egyptian, [2, 3, 5, 7], base=10, max_terms=bad_mt  # type: ignore[arg-type]
                )
            with self.assertRaises(TypeError, msg=repr(bad_mt)):
                engel(2, 10, max_terms=bad_mt)  # type: ignore[arg-type]
            with self.assertRaises(TypeError, msg=repr(bad_mt)):
                greedy_egyptian(2, 10, max_terms=bad_mt)  # type: ignore[arg-type]
        with self.assertRaises(TypeError):
            certified_interval(functools.partial(engel, max_terms=True), "2357")  # type: ignore[arg-type]
        with self.assertRaises(TypeError):
            certified_base_interval(functools.partial(engel, max_terms=True), [2, 3, 5, 7], base=10)  # type: ignore[arg-type]

    def test_greedy_egyptian_exact_interval_recurrence_and_oracle(self) -> None:
        from ceexp.expansions import common_prefix

        def exact_greedy_oracle(x: Fraction, cap: int | None = None) -> list[int]:
            out: list[int] = []
            cur = x
            while cur > 0 and (cap is None or len(out) < cap):
                a = (cur.denominator + cur.numerator - 1) // cur.numerator
                out.append(a)
                cur -= Fraction(1, a)
            return out

        # Audit case: [2/5, 41/100] has ceil(1/x) == 3 throughout, so prefix is (3,)
        cert = certify_rational_interval("greedy_egyptian", Fraction(2, 5), Fraction(41, 100))
        self.assertEqual(cert.terms, (3,))
        self.assertTrue(verify_certificate(cert).ok)
        self.assertTrue(verify_certificate(cert, expansion=greedy_egyptian).ok)
        self.assertTrue(verify_certificate(ExpansionCertificate.from_json(cert.to_json())).ok)

        # Decimal and base-b intervals via exact recurrence
        c_half = certify_expansion("greedy_egyptian", "5")
        self.assertEqual(c_half.terms, (2,))
        self.assertTrue(verify_certificate(c_half).ok)
        self.assertEqual(certified_interval(greedy_egyptian, "5"), [2])
        self.assertEqual(certified_base_interval(greedy_egyptian, [5], base=10), [2])

        # Prefix-doubling fast-path for greedy_egyptian with max_terms on >64 digits
        digits = copeland_erdos_digits(200)
        full_g = certified_interval(greedy_egyptian, digits)
        self.assertEqual(certified_interval(greedy_egyptian, digits, max_terms=2), full_g[:2])

        # Independent interior-point differential check across >=1,711 rational intervals
        intervals: list[tuple[Fraction, Fraction]] = [
            (Fraction(2, 5), Fraction(41, 100)),
            (Fraction(1, 3), Fraction(4, 10)),
            (Fraction(1, 3), Fraction(1, 2)),
            (Fraction(1, 2), Fraction(3, 5)),
            (Fraction(1, 1), Fraction(3, 2)),
            (Fraction(5, 2), Fraction(11, 4)),
        ]
        for q in range(3, 44):
            for p in range(1, q):
                lo = Fraction(p, q)
                for delta in (Fraction(1, 100), Fraction(1, 10_000)):
                    intervals.append((lo, lo + delta))
        self.assertGreaterEqual(len(intervals), 1711)

        for lo, hi in intervals:
            cert_i = certify_rational_interval("greedy_egyptian", lo, hi)
            expected_opt = common_prefix(exact_greedy_oracle(lo), exact_greedy_oracle(hi))
            self.assertEqual(list(cert_i.terms), expected_opt, (lo, hi))
            # Check soundness against interior sample points
            for k in range(1, 5):
                pt = lo + (hi - lo) * Fraction(k, 5)
                pt_terms = exact_greedy_oracle(pt, cap=len(cert_i.terms) + 1)
                self.assertEqual(pt_terms[: len(cert_i.terms)], list(cert_i.terms), (lo, hi, pt))
            self.assertTrue(verify_certificate(cert_i).ok, (lo, hi))
            self.assertTrue(verify_certificate(cert_i, expansion=greedy_egyptian).ok, (lo, hi))

    def test_historical_prefix_certificate_compatibility_and_strict_maximal(self) -> None:
        # Authentic 5-term greedy_egyptian schema_version=2 JSON emitted by commit 3259532
        # on 80 digits of the Copeland-Erdos constant (the current engine certifies 6 terms).
        historical_json = json.dumps(
            {
                "algorithm": "greedy_egyptian",
                "base": 10,
                "base_digits": None,
                "ceexp_version": "1.5.0.dev0",
                "den": "1" + "0" * 80,
                "digits": (
                    "2357111317192329313741434753596167717379"
                    "8389971011031071091131271311371391491511"
                ),
                "engine": "stdlib",
                "guarantee_level": "builtin_interval_cylinder",
                "guard": None,
                "hi_num": (
                    "2357111317192329313741434753596167717379"
                    "8389971011031071091131271311371391491512"
                ),
                "interval_sha256": (
                    "4a4bfe97e165695a5b62b031a8075a8901d6eda47f9eb8b66c7bee96590852de"
                ),
                "lo_num": (
                    "2357111317192329313741434753596167717379"
                    "8389971011031071091131271311371391491511"
                ),
                "max_terms": None,
                "schema_version": 2,
                "terms": [5, 29, 815, 725041, 857823500393],
                "terms_sha256": (
                    "d1a5d47a31000d36a956ed374a75e3c62b7cb97fe582d387b405bcc7289eb6e9"
                ),
            },
            sort_keys=True,
        )
        hist_cert = ExpansionCertificate.from_json(historical_json)
        self.assertEqual(hist_cert.schema_version, 2)
        self.assertEqual(len(hist_cert.terms), 5)

        # Default verification accepts archived strict prefix with OK_PREFIX_CERTIFIED
        res_compat = verify_certificate(hist_cert)
        self.assertTrue(res_compat.ok)
        self.assertTrue(bool(res_compat))
        self.assertEqual(res_compat.status, "OK_PREFIX_CERTIFIED")
        self.assertIn("5", res_compat.detail)
        self.assertIn("6", res_compat.detail)
        self.assertTrue(verify_certificate(hist_cert, expansion=greedy_egyptian).ok)

        # strict_maximal=True rejects non-maximal prefix cleanly with NON_MAXIMAL_PREFIX
        res_strict = verify_certificate(hist_cert, strict_maximal=True)
        self.assertFalse(res_strict.ok)
        self.assertFalse(bool(res_strict))
        self.assertEqual(res_strict.status, "NON_MAXIMAL_PREFIX")

        # recompute=False passes hash verification as OK
        res_norecomp = verify_certificate(hist_cert, recompute=False)
        self.assertTrue(res_norecomp.ok)
        self.assertEqual(res_norecomp.status, "OK")

        # Current maximal 6-term certificate verifies with OK even under strict_maximal=True
        assert hist_cert.digits is not None
        current_cert = certify_expansion("greedy_egyptian", hist_cert.digits)
        self.assertEqual(len(current_cert.terms), 6)
        self.assertEqual(current_cert.terms[:5], hist_cert.terms)
        res_cur = verify_certificate(current_cert, strict_maximal=True)
        self.assertTrue(res_cur.ok)
        self.assertEqual(res_cur.status, "OK")

        # Empty archived prefix () is also a valid prefix of the 6-term maximal prefix
        empty_prefix_cert = replace(
            hist_cert, terms=(), terms_sha256=_compute_terms_sha256(())
        )
        self.assertEqual(verify_certificate(empty_prefix_cert).status, "OK_PREFIX_CERTIFIED")
        self.assertEqual(
            verify_certificate(empty_prefix_cert, strict_maximal=True).status,
            "NON_MAXIMAL_PREFIX",
        )

        # Genuine tampering with recomputed hash still fails with TERMS_MISMATCH:
        # (a) altered term in shorter prefix
        wrong_term = hist_cert.terms[:-1] + (hist_cert.terms[-1] + 1,)
        forged_wrong = replace(
            hist_cert, terms=wrong_term, terms_sha256=_compute_terms_sha256(wrong_term)
        )
        self.assertEqual(verify_certificate(forged_wrong).status, "TERMS_MISMATCH")
        self.assertEqual(
            verify_certificate(forged_wrong, strict_maximal=True).status, "TERMS_MISMATCH"
        )

        # (b) extra uncertified 7th term appended with recomputed hash
        extra_terms = current_cert.terms + (999999999999,)
        forged_extra = replace(
            current_cert, terms=extra_terms, terms_sha256=_compute_terms_sha256(extra_terms)
        )
        self.assertEqual(verify_certificate(forged_extra).status, "TERMS_MISMATCH")
        self.assertEqual(
            verify_certificate(forged_extra, strict_maximal=True).status, "TERMS_MISMATCH"
        )

        # (c) modified term or interval hash without updating digest -> HASH_MISMATCH
        self.assertEqual(
            verify_certificate(replace(hist_cert, terms=hist_cert.terms[:4])).status,
            "HASH_MISMATCH",
        )

    def test_certified_base_interval_prefix_doubling_and_tail_validation(self) -> None:
        from ceexp import champernowne_digits

        # 200k-digit base-2 and base-16 3-term greedy_egyptian prefix-doubling parity
        for base in (2, 16):
            digits_200k = champernowne_digits(200_000, base=base)
            fast3 = certified_base_interval(greedy_egyptian, digits_200k, base=base, max_terms=3)
            full_g = certified_base_interval(greedy_egyptian, digits_200k, base=base)
            self.assertEqual(len(fast3), 3)
            self.assertEqual(fast3, full_g[:3])

            # Invalid / wrong-type tail digit at the very end must always be rejected
            bad_range = list(digits_200k)
            bad_range[-1] = base
            with self.assertRaises(ValueError):
                certified_base_interval(greedy_egyptian, bad_range, base=base, max_terms=3)

            bad_neg = list(digits_200k)
            bad_neg[-1] = -1
            with self.assertRaises(ValueError):
                certified_base_interval(greedy_egyptian, bad_neg, base=base, max_terms=3)

            bad_bool: list[int] = list(digits_200k)
            bad_bool[-1] = True
            with self.assertRaises(TypeError):
                certified_base_interval(greedy_egyptian, bad_bool, base=base, max_terms=3)

            bad_float: list[int] = list(digits_200k)
            bad_float[-1] = 1.5  # type: ignore[assignment]
            with self.assertRaises(TypeError):
                certified_base_interval(greedy_egyptian, bad_float, base=base, max_terms=3)

        # Parity across all five built-ins on base=2 and base=16 (including prefix-doubling
        # fallthrough when early prefixes certify fewer than max_terms)
        for base in (2, 16):
            sample = champernowne_digits(400, base=base)
            for fn in (engel, pierce, luroth, continued_fraction, greedy_egyptian):
                self.assertEqual(
                    certified_base_interval(fn, sample, base=base, max_terms=3),
                    certified_base_interval(fn, sample, base=base)[:3],
                    (base, fn.__name__),
                )
        leading_zeros = [0] * 120 + [1, 0, 1, 1]
        self.assertEqual(
            certified_base_interval(engel, leading_zeros, base=2, max_terms=2),
            certified_base_interval(engel, leading_zeros, base=2)[:2],
        )

    def test_user_assumed_prefix_detail_and_zero_copy_comparison(self) -> None:
        import tracemalloc

        def custom_v1(n: int, d: int, max_terms: int | None = None) -> list[int]:
            if max_terms == 0:
                return []
            x = Fraction(n, d)
            if x in (Fraction(1, 4), Fraction(3, 4)):
                return [1]
            return [0]

        def custom_v2(n: int, d: int, max_terms: int | None = None) -> list[int]:
            if max_terms == 0:
                return []
            x = Fraction(n, d)
            if x in (Fraction(1, 4), Fraction(3, 4)):
                return [1, 2][:max_terms]
            return [0]

        # Sanity check non-interval cylinder midpoint vs endpoints
        self.assertEqual(custom_v1(1, 4), [1])
        self.assertEqual(custom_v1(3, 4), [1])
        self.assertEqual(custom_v1(1, 2), [0])

        cert = certify_rational_interval(
            custom_v1,
            Fraction(1, 4),
            Fraction(3, 4),
            algorithm="non_interval_endpoints",
            assume_interval_cylinders=True,
        )
        self.assertEqual(cert.terms, (1,))
        self.assertEqual(cert.guarantee_level, "user_assumed_interval_cylinders")

        # Exact match -> OK (must also reflect user-assumed hypothesis, never overclaim)
        res_ok = verify_certificate(
            cert, expansion=custom_v1, assume_interval_cylinders=True
        )
        self.assertTrue(res_ok.ok)
        self.assertEqual(res_ok.status, "OK")
        self.assertIn("user-assumed interval-cylinder hypothesis", res_ok.detail)
        self.assertIn("not independently proved for custom expanders", res_ok.detail)
        self.assertNotIn("certified terms", res_ok.detail.lower())

        # Shorter archived prefix under user_assumed_interval_cylinders -> OK_PREFIX_CERTIFIED
        # MUST reflect user-assumed hypothesis and NOT claim unconditional certification.
        res_prefix = verify_certificate(
            cert, expansion=custom_v2, assume_interval_cylinders=True
        )
        self.assertTrue(res_prefix.ok)
        self.assertEqual(res_prefix.status, "OK_PREFIX_CERTIFIED")
        self.assertIn("user-assumed interval-cylinder hypothesis", res_prefix.detail)
        self.assertIn("not independently proved for custom expanders", res_prefix.detail)
        self.assertNotIn("mathematically certified", res_prefix.detail.lower())

        # strict_maximal=True -> NON_MAXIMAL_PREFIX (also without claiming certification)
        res_strict = verify_certificate(
            cert,
            expansion=custom_v2,
            assume_interval_cylinders=True,
            strict_maximal=True,
        )
        self.assertFalse(res_strict.ok)
        self.assertEqual(res_strict.status, "NON_MAXIMAL_PREFIX")
        self.assertNotIn("mathematically certified", res_strict.detail.lower())

        # Differing term and excess archived term -> TERMS_MISMATCH
        forged_diff = replace(cert, terms=(9,), terms_sha256=_compute_terms_sha256((9,)))
        res_diff = verify_certificate(
            forged_diff, expansion=custom_v2, assume_interval_cylinders=True
        )
        self.assertFalse(res_diff.ok)
        self.assertEqual(res_diff.status, "TERMS_MISMATCH")

        forged_long = replace(
            cert, terms=(1, 2, 3), terms_sha256=_compute_terms_sha256((1, 2, 3))
        )
        res_long = verify_certificate(
            forged_long, expansion=custom_v2, assume_interval_cylinders=True
        )
        self.assertFalse(res_long.ok)
        self.assertEqual(res_long.status, "TERMS_MISMATCH")

        # Built-in / custom_interval_certifier retains strong mathematical certification wording
        def ic_v1(lo: Fraction, hi: Fraction, max_terms: int | None = None) -> list[int]:
            return [1] if max_terms != 0 else []

        def ic_v2(lo: Fraction, hi: Fraction, max_terms: int | None = None) -> list[int]:
            return [1, 2][:max_terms]

        cert_ic = certify_rational_interval(
            None, Fraction(1, 4), Fraction(3, 4), interval_certifier=ic_v1, algorithm="ic_demo"
        )
        res_ic_prefix = verify_certificate(cert_ic, interval_certifier=ic_v2)
        self.assertTrue(res_ic_prefix.ok)
        self.assertEqual(res_ic_prefix.status, "OK_PREFIX_CERTIFIED")
        self.assertIn("mathematically certified", res_ic_prefix.detail)

        # Zero-copy sequence comparison check across OK, OK_PREFIX_CERTIFIED,
        # NON_MAXIMAL_PREFIX, and TERMS_MISMATCH on 200k-term sequences.
        # Peak memory stays O(1) (~280 KB from 4,096-term SHA-256 chunking),
        # avoiding >3.2 MB list copies/slices.
        n_large = 200_000
        large_list = [1] * n_large
        large_cert = replace(
            certify_rational_interval("engel", Fraction(1, 4), Fraction(3, 4)),
            terms=(1,) * n_large,
            terms_sha256=_compute_terms_sha256((1,) * n_large),
        )
        large_prefix_cert = replace(
            large_cert,
            terms=large_cert.terms[:-1],
            terms_sha256=_compute_terms_sha256(large_cert.terms[:-1]),
        )
        large_mismatch_terms = large_cert.terms[:-1] + (2,)
        large_mismatch_cert = replace(
            large_cert,
            terms=large_mismatch_terms,
            terms_sha256=_compute_terms_sha256(large_mismatch_terms),
        )

        # The verifier takes the recomputed terms of a rational interval as the count of their
        # leading ones and the rest (#535); here the rest is the whole list.
        with mock.patch(
            "ceexp.certificate._builtin_rational_interval_runs",
            return_value=_OnesThenTerms(0, large_list),
        ):
            tracemalloc.start()
            try:
                tracemalloc.reset_peak()
                r_ok = verify_certificate(large_cert)
                _, peak_ok = tracemalloc.get_traced_memory()
                tracemalloc.reset_peak()
                r_pfx = verify_certificate(large_prefix_cert)
                _, peak_pfx = tracemalloc.get_traced_memory()
                tracemalloc.reset_peak()
                r_nm = verify_certificate(large_prefix_cert, strict_maximal=True)
                _, peak_nm = tracemalloc.get_traced_memory()
                tracemalloc.reset_peak()
                r_mis = verify_certificate(large_mismatch_cert)
                _, peak_mis = tracemalloc.get_traced_memory()
            finally:
                tracemalloc.stop()

        self.assertEqual(r_ok.status, "OK")
        self.assertEqual(r_pfx.status, "OK_PREFIX_CERTIFIED")
        self.assertEqual(r_nm.status, "NON_MAXIMAL_PREFIX")
        self.assertEqual(r_mis.status, "TERMS_MISMATCH")
        for peak in (peak_ok, peak_pfx, peak_nm, peak_mis):
            self.assertLess(peak, 512 * 1024)

    def test_portable_json_int_max_str_digits_640_and_legacy_reader(self) -> None:
        # Threshold boundary: 600-digit term stays JSON int; 601-digit & 901-digit emit as str
        # regardless of emitter's int_max_str_digits setting.
        x_600 = Fraction(1, 10**599)
        c_600 = certify_rational_interval("greedy_egyptian", x_600, x_600, max_terms=1)
        self.assertIsInstance(json.loads(c_600.to_json())["terms"][0], int)

        x_601 = Fraction(1, 10**600)
        c_601 = certify_rational_interval("greedy_egyptian", x_601, x_601, max_terms=1)
        self.assertIsInstance(json.loads(c_601.to_json())["terms"][0], str)

        x_901 = Fraction(1, 10**900)
        cert_901 = certify_rational_interval("greedy_egyptian", x_901, x_901, max_terms=1)
        self.assertEqual(cert_901.terms, (10**900,))
        portable_json = cert_901.to_json()
        self.assertIsInstance(json.loads(portable_json)["terms"][0], str)

        # Legacy unquoted JSON payload where the 901-digit term is written as a bare JSON number
        legacy_raw_json = portable_json.replace(f'["{10**900}"]', f"[{10**900}]", 1)
        self.assertIn(f'"terms": [{10**900}]', legacy_raw_json)

        # Subprocess running python3 -X int_max_str_digits=640 (minimum CPython limit)
        probe = r"""
import json
import sys
from ceexp import ExpansionCertificate, verify_certificate

assert sys.get_int_max_str_digits() == 640
portable_json, legacy_raw_json, expected_sha = json.loads(sys.stdin.read())

# 1. New portable JSON emitted under default 4300 loads and verifies OK under 640
c_port = ExpansionCertificate.from_json(portable_json)
v_port = verify_certificate(c_port)
assert v_port.ok and v_port.status == "OK", v_port
assert c_port.terms_sha256 == expected_sha
assert sys.get_int_max_str_digits() == 640

# 2. Legacy raw-number JSON (>640 digits) ALSO loads and verifies OK without mutating limit
c_leg = ExpansionCertificate.from_json(legacy_raw_json)
v_leg = verify_certificate(c_leg)
assert v_leg.ok and v_leg.status == "OK", v_leg
assert c_leg == c_port
assert sys.get_int_max_str_digits() == 640

# 3. Malformed JSON, non-standard constants, floats, and invalid metadata types raise ValueError
compact_legacy = legacy_raw_json.replace('": ', '":')
huge_num = "1" + "0" * 900
bad_payloads = [
    '{"terms": [123',
    '{"terms": [' + huge_num,
    '{"terms": [NaN]}',
    '{"terms": [' + huge_num + ', NaN]}',
    '{"terms": [0' + huge_num + ']}',
    '{"terms": [1.5]}',
    '{"terms": [' + huge_num + '.5]}',
    compact_legacy.replace('"algorithm":"greedy_egyptian"', '"algorithm":' + huge_num),
    compact_legacy.replace('"digits":null', '"digits":' + huge_num),
    compact_legacy.replace('"lo_num":"1"', '"lo_num":1'),
    compact_legacy.replace('"lo_num":"1"', '"lo_num":' + huge_num),
    compact_legacy.replace('"base":10', '"base":"10"'),
    compact_legacy.replace('"max_terms":1', '"max_terms":"1"'),
]
for idx, bad in enumerate(bad_payloads):
    try:
        ExpansionCertificate.from_json(bad)
    except ValueError:
        pass
    else:
        raise AssertionError(f"bad payload #{idx} did not raise ValueError")
assert sys.get_int_max_str_digits() == 640
"""
        env = os.environ.copy()
        src_dir = str(Path(__file__).resolve().parents[1] / "src")
        existing_pp = env.get("PYTHONPATH", "")
        pp_parts = [p for p in existing_pp.split(os.pathsep) if p] if existing_pp else []
        if src_dir not in pp_parts:
            env["PYTHONPATH"] = os.pathsep.join([src_dir, *pp_parts])
        proc = subprocess.run(
            [sys.executable, "-X", "int_max_str_digits=640", "-c", probe],
            input=json.dumps([portable_json, legacy_raw_json, cert_901.terms_sha256]),
            env=env,
            capture_output=True,
            text=True,
        )
        self.assertEqual(proc.returncode, 0, f"stderr:\n{proc.stderr}\nstdout:\n{proc.stdout}")


class TestDecimalMapsAndBatchCertification(unittest.TestCase):
    def test_certify_decimal_maps_matches_individual_and_parses_once(self) -> None:
        digits_cases = [
            ("", None),
            ("000", None),
            ("99", None),
            ("23571113171923293137", None),
            (copeland_erdos_digits(120), None),
            (copeland_erdos_digits(120), 5),
        ]
        for digits, max_terms in digits_cases:
            got = ceexp.certify_decimal_maps(digits, max_terms=max_terms)
            self.assertEqual(
                set(got.keys()),
                {"engel", "pierce", "luroth", "continued_fraction", "greedy_egyptian"},
            )
            for algo, cert in got.items():
                expected = certify_expansion(algo, digits, max_terms=max_terms)
                self.assertEqual(cert, expected)
                self.assertEqual(cert.terms_sha256, expected.terms_sha256)
                self.assertEqual(cert.interval_sha256, expected.interval_sha256)
                ver = verify_certificate(cert, strict_maximal=True)
                self.assertTrue(ver.ok, ver)

        # Subset + alias handling
        sub = ceexp.certify_decimal_maps("2357111317", maps=["cf", "engel", "cf"])
        self.assertEqual(list(sub.keys()), ["continued_fraction", "engel"])
        self.assertEqual(sub["continued_fraction"], certify_expansion("continued_fraction", "2357111317"))
        self.assertEqual(ceexp.certify_decimal_maps("2357", maps=[]), {})

        # Verify digits string is parsed into an integer at most once across all 5 maps
        digs = copeland_erdos_digits(80)
        if _backend.gmpy2 is not None:
            with mock.patch(
                "ceexp.certificate._digits_to_mpz_or_int",
                wraps=ceexp.certificate._digits_to_mpz_or_int,
            ) as parse_spy:
                res = ceexp.certify_decimal_maps(digs)
            self.assertEqual(parse_spy.call_count, 1)
        else:
            with mock.patch(
                "ceexp.certificate.int_from_digits",
                wraps=ceexp.certificate.int_from_digits,
            ) as parse_spy:
                res = ceexp.certify_decimal_maps(digs)
            self.assertEqual(parse_spy.call_count, 1)
        self.assertEqual(len(res), 5)

    def test_certify_decimal_maps_validation(self) -> None:
        with self.assertRaises(ValueError):
            ceexp.certify_decimal_maps("2357", base=2)
        with self.assertRaises(ValueError):
            ceexp.certify_decimal_maps("2357", maps=["unknown_algo"])
        with self.assertRaises(TypeError):
            ceexp.certify_decimal_maps("2357", maps="engel")  # type: ignore[arg-type]

    def test_certify_batch_workers_and_fallback(self) -> None:
        self.assertEqual(ceexp.certify_batch([]), [])
        d1 = copeland_erdos_digits(60)
        d2 = "999983"
        single = ceexp.certify_batch([("engel", d1)])
        self.assertEqual(single, [certify_expansion("engel", d1)])

        tasks = [
            ("engel", d1),
            ("pierce", d1),
            ("luroth", d2),
            ("continued_fraction", d1),
            ("greedy_egyptian", d2),
        ]
        expected = [certify_expansion(algo, digs) for algo, digs in tasks]

        res_seq = ceexp.certify_batch(tasks, max_workers=1)
        self.assertEqual(res_seq, expected)

        res_par = ceexp.certify_batch(tasks, max_workers=2)
        self.assertEqual(res_par, expected)
        for cert in res_par:
            self.assertTrue(verify_certificate(cert, strict_maximal=True).ok)

    def test_certify_batch_validation(self) -> None:
        with self.assertRaises(ValueError):
            ceexp.certify_batch([("engel", "2357")], max_workers=0)
        with self.assertRaises(TypeError):
            ceexp.certify_batch([("engel", "2357")], max_workers=True)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            ceexp.certify_batch([("bad_algo", "2357")])

    def test_certify_batch_and_decimal_maps_no_dead_strict_maximal_param(self) -> None:
        assert "strict_maximal" not in inspect.signature(ceexp.certify_batch).parameters
        assert "strict_maximal" not in inspect.signature(ceexp.certify_decimal_maps).parameters
        with self.assertRaises(TypeError):
            ceexp.certify_batch([("engel", "2357")], strict_maximal=True)  # type: ignore[call-arg]
        with self.assertRaises(TypeError):
            ceexp.certify_decimal_maps("2357", strict_maximal=True)  # type: ignore[call-arg]


if __name__ == "__main__":
    unittest.main()
