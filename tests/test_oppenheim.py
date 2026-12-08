"""Tests for the unified exact and interval-certified Oppenheim engine."""
from __future__ import annotations

from fractions import Fraction
import unittest

import ceexp
from ceexp import _backend
from ceexp.certificate import (
    ExpansionCertificate,
    certify_expansion,
    certify_rational_interval,
    verify_certificate,
)
from ceexp.constant import champernowne_digits, copeland_erdos_digits
from ceexp.oppenheim import (
    CANTOR_PRODUCT,
    ENGEL,
    LUROTH,
    SYLVESTER,
    OppenheimScheme,
    certify_oppenheim,
    make_oppenheim_certifier,
    oppenheim_expansion,
    oppenheim_interval_certifier,
    reconstruct_oppenheim,
)


def _independent_fraction_oppenheim(
    x: Fraction,
    scheme: OppenheimScheme,
    max_terms: int,
) -> list[int]:
    """Independent pure-Fraction oracle for Oppenheim expansions (no shared helpers)."""
    cur = Fraction(x)
    out: list[int] = []
    for _ in range(max_terms):
        if cur <= 0:
            break
        if cur == 1:
            if scheme.unit_term == 1:
                out.append(1)
                break
            a = 2
        else:
            q, r = divmod(cur.denominator, cur.numerator)
            a = q if r == 0 else q + 1
        out.append(a)
        rem = a * cur - 1
        if rem == 0:
            break
        cur = rem * Fraction(scheme.h(a)) / Fraction(scheme.g(a))
    return out


class TestOppenheimDifferential(unittest.TestCase):
    def test_differential_point_expansions_against_builtins(self) -> None:
        samples = [
            Fraction(1, 1),
            Fraction(1, 2),
            Fraction(1, 3),
            Fraction(1, 7),
            Fraction(2, 5),
            Fraction(3, 7),
            Fraction(5, 11),
            Fraction(17, 29),
            Fraction(97, 101),
            Fraction(355, 1130),
            Fraction(999, 1000),
        ]
        for x in samples:
            with self.subTest(x=x):
                # Engel (terminating for all rationals)
                expected_engel = list(certify_rational_interval("engel", x, x).terms)
                self.assertEqual(oppenheim_expansion(x, ENGEL), expected_engel)
                self.assertEqual(reconstruct_oppenheim(expected_engel, ENGEL), x)

                # Sylvester / greedy_egyptian (terminating for all rationals)
                expected_sylvester = list(
                    certify_rational_interval("greedy_egyptian", x, x).terms
                )
                self.assertEqual(oppenheim_expansion(x, SYLVESTER), expected_sylvester)
                self.assertEqual(reconstruct_oppenheim(expected_sylvester, SYLVESTER), x)

                # Luroth (finite prefix via max_terms=12)
                expected_luroth = list(
                    certify_rational_interval("luroth", x, x, max_terms=12).terms
                )
                self.assertEqual(
                    oppenheim_expansion(x, LUROTH, max_terms=12),
                    expected_luroth,
                )

    def test_differential_rational_intervals_against_builtins(self) -> None:
        intervals = [
            (Fraction(1, 4), Fraction(1, 4) + Fraction(1, 10**6)),
            (Fraction(2, 5) - Fraction(1, 10**8), Fraction(2, 5) + Fraction(1, 10**8)),
            (Fraction(1, 2), Fraction(1, 1)),
            (Fraction(3, 4), Fraction(1, 1)),
            (Fraction(7, 8), Fraction(1, 1)),
            (Fraction(1, 3), Fraction(1, 2)),
            (Fraction(1, 3), Fraction(4, 9)),
            (Fraction(4, 15), Fraction(1, 3)),
            (Fraction(674613235377328, 10**15), Fraction(674613235377329, 10**15)),
            (Fraction(0, 1), Fraction(1, 2)),
            (Fraction(1, 2), Fraction(3, 2)),
        ]
        pairs = [
            ("engel", ENGEL),
            ("luroth", LUROTH),
            ("greedy_egyptian", SYLVESTER),
        ]
        for lo, hi in intervals:
            for algo, scheme in pairs:
                with self.subTest(algo=algo, lo=lo, hi=hi):
                    expected = list(certify_rational_interval(algo, lo, hi).terms)
                    got = oppenheim_interval_certifier(lo, hi, scheme=scheme)
                    self.assertEqual(got, expected)

    def test_differential_decimal_intervals_copeland_erdos_and_champernowne(self) -> None:
        ce_digits = copeland_erdos_digits(600)
        ch_base_digits = champernowne_digits(400)
        ch_digits = "".join(str(d) for d in ch_base_digits)
        for label, digits in (("CE_600", ce_digits), ("CH_400", ch_digits)):
            for fn, scheme in (
                (ceexp.engel, ENGEL),
                (ceexp.luroth, LUROTH),
                (ceexp.greedy_egyptian, SYLVESTER),
            ):
                with self.subTest(label=label, scheme=scheme.name):
                    expected = ceexp.certified_interval(fn, digits)
                    got = ceexp.certified_interval(
                        None,
                        digits,
                        interval_certifier=make_oppenheim_certifier(scheme),
                    )
                    self.assertEqual(got, expected)

        # Also verify base-b interval certification via certified_base_interval
        ch_base6 = champernowne_digits(200, base=6)
        for fn, scheme in (
            (ceexp.engel, ENGEL),
            (ceexp.luroth, LUROTH),
            (ceexp.greedy_egyptian, SYLVESTER),
        ):
            with self.subTest(base=6, scheme=scheme.name):
                expected_b = ceexp.certified_base_interval(fn, ch_base6, base=6)
                got_b = ceexp.certified_base_interval(
                    None,
                    ch_base6,
                    base=6,
                    interval_certifier=make_oppenheim_certifier(scheme),
                )
                self.assertEqual(got_b, expected_b)

    def test_differential_long_digits_6000_triggers_bit_pruning(self) -> None:
        digits = copeland_erdos_digits(6000)
        for fn, scheme in (
            (ceexp.engel, ENGEL),
            (ceexp.luroth, LUROTH),
            (ceexp.greedy_egyptian, SYLVESTER),
        ):
            with self.subTest(scheme=scheme.name):
                expected = ceexp.certified_interval(fn, digits)
                got = ceexp.certified_interval(
                    None,
                    digits,
                    interval_certifier=make_oppenheim_certifier(scheme),
                )
                self.assertEqual(got, expected)


class TestGeneralizedAndCantorSchemes(unittest.TestCase):
    def test_cantor_product_scheme_and_exact_identity(self) -> None:
        # Cantor product: 1 + x = prod_{k>=1} (1 + 1/a_k), h(a) = 1, g(a) = a + 1.
        for x in (
            Fraction(1, 1),
            Fraction(1, 2),
            Fraction(3, 5),
            Fraction(7, 13),
            Fraction(19, 41),
        ):
            terms = oppenheim_expansion(x, CANTOR_PRODUCT, max_terms=10)
            oracle = _independent_fraction_oppenheim(x, CANTOR_PRODUCT, max_terms=10)
            self.assertEqual(terms, oracle)

            # Verify partial product sum <= x and exact for terminating expansions.
            prod_val = Fraction(1)
            for a in terms:
                prod_val *= Fraction(a + 1, a)
            self.assertEqual(prod_val - 1, reconstruct_oppenheim(terms, CANTOR_PRODUCT))
            self.assertLessEqual(prod_val - 1, x)

        # Terminating example: x = 1/3 -> a_1 = 3, remainder 0 -> [3], 1 + 1/3 = 4/3
        self.assertEqual(oppenheim_expansion(Fraction(1, 3), CANTOR_PRODUCT), [3])
        # Terminating example: 3/5 -> 1 + 3/5 = 8/5 = (1 + 1/2)(1 + 1/15)
        terms_3_5 = oppenheim_expansion(Fraction(3, 5), CANTOR_PRODUCT)
        self.assertEqual(terms_3_5, [2, 15])
        self.assertEqual(reconstruct_oppenheim(terms_3_5, CANTOR_PRODUCT), Fraction(3, 5))

    def test_custom_rational_cantor_like_schemes_point_and_interval(self) -> None:
        # Custom scheme with Fraction-valued h(a), g(a):
        # h(a) = (a - 1) / 2, g(a) = (a + 1) / 3  =>  h(a)/g(a) = 3(a - 1)/(2(a + 1)) <= a - 1 for a >= 2
        custom_frac = OppenheimScheme(
            name="cantor_rational",
            h=lambda a: Fraction(a - 1, 2),
            g=lambda a: Fraction(a + 1, 3),
            unit_term=2,
        )
        # Custom scheme with integer h(a) = a - 1, g(a) = a + 2, unit_term=1
        custom_int = OppenheimScheme(
            name="shifted_luroth",
            h=lambda a: a - 1,
            g=lambda a: a + 2,
            unit_term=1,
        )

        for scheme in (CANTOR_PRODUCT, custom_frac, custom_int):
            for x in (Fraction(1, 1), Fraction(1, 2), Fraction(2, 5), Fraction(5, 9), Fraction(7, 11)):
                pts = oppenheim_expansion(x, scheme, max_terms=8)
                oracle = _independent_fraction_oppenheim(x, scheme, max_terms=8)
                self.assertEqual(pts, oracle)
                self.assertLessEqual(reconstruct_oppenheim(pts, scheme), x)

            # Interval soundness: certified prefix must agree with point expansions inside [lo, hi].
            lo = Fraction(314159, 10**6)
            hi = Fraction(314160, 10**6)
            cert_terms = oppenheim_interval_certifier(lo, hi, scheme=scheme)
            self.assertGreater(len(cert_terms), 0)
            for k in range(5):
                sample = lo + Fraction(k, 4) * (hi - lo)
                pt_terms = oppenheim_expansion(sample, scheme, max_terms=len(cert_terms) + 2)
                self.assertEqual(pt_terms[: len(cert_terms)], cert_terms)


class TestEdgeCasesAndValidation(unittest.TestCase):
    def test_x_equals_one_semantics(self) -> None:
        self.assertEqual(oppenheim_expansion(1, ENGEL), [1])
        self.assertEqual(oppenheim_expansion(Fraction(1, 1), SYLVESTER), [1])
        self.assertEqual(oppenheim_expansion(1, LUROTH, max_terms=5), [2, 2, 2, 2, 2])
        with self.assertRaises(ValueError):
            oppenheim_expansion(1, LUROTH)

        # Interval [lo, 1] with lo < 1 stops at [] for unit_term=1, certifies leading 2s for unit_term=2
        self.assertEqual(oppenheim_interval_certifier(Fraction(3, 4), Fraction(1, 1), scheme=ENGEL), [])
        self.assertEqual(oppenheim_interval_certifier(Fraction(3, 4), Fraction(1, 1), scheme=SYLVESTER), [])
        self.assertEqual(oppenheim_interval_certifier(Fraction(3, 4), Fraction(1, 1), scheme=LUROTH), [2, 2])

    def test_periodic_luroth_raises_without_max_terms(self) -> None:
        with self.assertRaises(ValueError):
            oppenheim_expansion(Fraction(2, 5), LUROTH)
        self.assertEqual(oppenheim_expansion(Fraction(2, 5), LUROTH, max_terms=5), [3, 3, 3, 3, 3])

    def test_boundary_crossing_and_left_endpoint_termination(self) -> None:
        # Interval straddling 1/2 stops immediately.
        eps = Fraction(1, 10**60)
        for scheme in (ENGEL, LUROTH, SYLVESTER, CANTOR_PRODUCT):
            self.assertEqual(
                oppenheim_interval_certifier(Fraction(1, 2) - eps, Fraction(1, 2) + eps, scheme=scheme),
                [],
            )
            # Left endpoint 1/3 terminates after [3] while right endpoint 4/9 continues -> [3]
            self.assertEqual(
                oppenheim_interval_certifier(Fraction(1, 3), Fraction(4, 9), scheme=scheme),
                [3],
            )
            # [4/15, 1/3]: 4/15 in I_4, 1/3 in I_3 -> []
            self.assertEqual(
                oppenheim_interval_certifier(Fraction(4, 15), Fraction(1, 3), scheme=scheme),
                [],
            )

    def test_high_precision_sub_float64_interval(self) -> None:
        # Width 10^-60 << float64 machine epsilon (~2.2e-16), where float64(lo) == float64(hi)
        base = Fraction(141592653589793238462643383279502884197, 10**39)
        lo = base + Fraction(1, 10**60)
        hi = base + Fraction(2, 10**60)
        terms = oppenheim_interval_certifier(lo, hi, scheme=ENGEL)
        self.assertGreater(len(terms), 5)
        self.assertEqual(oppenheim_expansion(lo, ENGEL)[: len(terms)], terms)
        self.assertEqual(oppenheim_expansion(hi, ENGEL)[: len(terms)], terms)

    def test_validation_errors(self) -> None:
        with self.assertRaises(ValueError):
            OppenheimScheme(name="", h=lambda a: 1)
        with self.assertRaises(ValueError):
            OppenheimScheme(name="bad_unit", h=lambda a: 1, unit_term=3)
        with self.assertRaises(TypeError):
            OppenheimScheme(name="bad_h", h="not_callable")  # type: ignore[arg-type]

        bad_nonpos = OppenheimScheme(name="nonpos", h=lambda a: 0)
        bad_float = OppenheimScheme(name="flt", h=lambda a: 1.0)  # type: ignore[arg-type, return-value]
        bad_range = OppenheimScheme(name="out_of_range", h=lambda a: a, g=lambda a: 1)
        with self.assertRaises(ValueError):
            oppenheim_expansion(Fraction(1, 2), bad_nonpos)
        with self.assertRaises(TypeError):
            oppenheim_expansion(Fraction(1, 2), bad_float)
        with self.assertRaises(ValueError):
            oppenheim_expansion(Fraction(2, 3), bad_range)

        for invalid_x in (0, -1, Fraction(3, 2), Fraction(-1, 2)):
            with self.assertRaises(ValueError):
                oppenheim_expansion(invalid_x, ENGEL)
        with self.assertRaises(TypeError):
            oppenheim_expansion(0.5, ENGEL)  # type: ignore[arg-type]
        with self.assertRaises(TypeError):
            oppenheim_expansion(True, ENGEL)
        with self.assertRaises(ValueError):
            oppenheim_expansion(Fraction(1, 2), ENGEL, max_terms=-1)

        with self.assertRaises(ValueError):
            oppenheim_interval_certifier(Fraction(-1, 2), Fraction(1, 2), scheme=ENGEL)
        with self.assertRaises(ValueError):
            oppenheim_interval_certifier(Fraction(2, 3), Fraction(1, 3), scheme=ENGEL)
        self.assertEqual(
            oppenheim_interval_certifier(Fraction(1, 2), Fraction(1, 1), max_terms=0, scheme=LUROTH),
            [],
        )


class TestCertificatesAndParity(unittest.TestCase):
    def test_certify_oppenheim_and_verify_certificate(self) -> None:
        lo = Fraction(674613235377328, 10**15)
        hi = Fraction(674613235377329, 10**15)
        for scheme in (ENGEL, LUROTH, SYLVESTER, CANTOR_PRODUCT):
            with self.subTest(scheme=scheme.name):
                cert = certify_oppenheim(lo, hi, scheme=scheme)
                self.assertEqual(cert.algorithm, f"oppenheim:{scheme.name}")
                self.assertEqual(cert.guarantee_level, "custom_interval_certifier")
                self.assertEqual(cert.interval, (lo, hi))
                self.assertGreater(len(cert.terms), 0)

                restored = ExpansionCertificate.from_json(cert.to_json())
                self.assertEqual(restored, cert)

                certifier = scheme.interval_certifier()
                res_ok = verify_certificate(restored, interval_certifier=certifier)
                self.assertTrue(res_ok.ok)
                self.assertEqual(res_ok.status, "OK")

                res_no_recompute = verify_certificate(restored, recompute=False)
                self.assertTrue(res_no_recompute.ok)
                self.assertEqual(res_no_recompute.status, "OK")

                res_missing = verify_certificate(restored)
                self.assertFalse(res_missing.ok)
                self.assertEqual(res_missing.status, "UNSUPPORTED_ALGORITHM")

        # Point certificate with default hi=None and custom algorithm label
        pt_cert = certify_oppenheim(
            Fraction(3, 7),
            scheme=SYLVESTER,
            algorithm="sylvester_point",
        )
        self.assertEqual(pt_cert.terms, (3, 11, 231))
        self.assertEqual(pt_cert.interval, (Fraction(3, 7), Fraction(3, 7)))
        self.assertEqual(pt_cert.algorithm, "sylvester_point")
        self.assertTrue(verify_certificate(pt_cert, interval_certifier=SYLVESTER.interval_certifier()).ok)

        # Decimal interval certificate via certify_expansion(..., interval_certifier=...)
        dec_cert = certify_expansion(
            None,
            "674613235377328",
            interval_certifier=CANTOR_PRODUCT.interval_certifier(),
            algorithm="oppenheim:cantor_product",
        )
        self.assertTrue(
            verify_certificate(dec_cert, interval_certifier=CANTOR_PRODUCT.interval_certifier()).ok
        )

        # Strict prefix check and tamper detection
        full_cert = certify_oppenheim(lo, hi, scheme=LUROTH, max_terms=6)
        short_cert = certify_oppenheim(lo, hi, scheme=LUROTH, max_terms=3)
        # Re-check short terms against full certifier (max_terms=None on short_cert won't truncate,
        # so simulate archived shorter prefix with max_terms=None).
        archived = ExpansionCertificate.from_dict({
            **full_cert.to_dict(),
            "max_terms": None,
            "terms": list(short_cert.terms),
            "terms_sha256": short_cert.terms_sha256,
            "interval_sha256": certify_oppenheim(lo, hi, scheme=LUROTH).interval_sha256,
        })
        luroth_ic = LUROTH.interval_certifier()
        self.assertEqual(
            verify_certificate(archived, interval_certifier=luroth_ic, strict_maximal=False).status,
            "OK_PREFIX_CERTIFIED",
        )
        self.assertEqual(
            verify_certificate(archived, interval_certifier=luroth_ic, strict_maximal=True).status,
            "NON_MAXIMAL_PREFIX",
        )

        tampered = ExpansionCertificate.from_dict({
            **full_cert.to_dict(),
            "terms": [999, *full_cert.terms[1:]],
        })
        self.assertEqual(
            verify_certificate(tampered, interval_certifier=luroth_ic).status,
            "HASH_MISMATCH",
        )

    def test_dual_backend_parity_with_force_stdlib(self) -> None:
        digits = copeland_erdos_digits(300)
        lo = Fraction(674613235377328, 10**15)
        hi = Fraction(674613235377329, 10**15)

        for scheme in (ENGEL, LUROTH, SYLVESTER, CANTOR_PRODUCT):
            with self.subTest(scheme=scheme.name):
                pt_default = oppenheim_expansion(Fraction(17, 29), scheme, max_terms=10)
                iv_default = ceexp.certified_interval(
                    None, digits, interval_certifier=scheme.interval_certifier()
                )
                cert_default = certify_oppenheim(lo, hi, scheme=scheme)

                with _backend.force_stdlib():
                    pt_stdlib = oppenheim_expansion(Fraction(17, 29), scheme, max_terms=10)
                    iv_stdlib = ceexp.certified_interval(
                        None, digits, interval_certifier=scheme.interval_certifier()
                    )
                    cert_stdlib = certify_oppenheim(lo, hi, scheme=scheme)

                self.assertEqual(pt_default, pt_stdlib)
                self.assertEqual(iv_default, iv_stdlib)
                self.assertEqual(cert_default.terms, cert_stdlib.terms)
                self.assertEqual(cert_default.terms_sha256, cert_stdlib.terms_sha256)
                self.assertEqual(cert_default.interval_sha256, cert_stdlib.interval_sha256)
                self.assertEqual(cert_stdlib.engine, "stdlib")
                self.assertTrue(all(type(t) is int for t in pt_default))
                self.assertTrue(all(type(t) is int for t in iv_default))


if __name__ == "__main__":
    unittest.main()
