"""Cross-discovery integration tests connecting ceexp library APIs to Papers 3, 4, and 5 (JOSS)."""
from __future__ import annotations

import math
import unittest
from fractions import Fraction
from unittest import mock

import ceexp.expansions as _exp
from ceexp import (
    ExpansionCertificate,
    certify_expansion,
    copeland_erdos_digits,
    engel,
    luroth,
    pierce,
    verify_certificate,
)
from ceexp.benchmark import first_divergence_index, run_float64
from ceexp.certificate import _compute_terms_sha256
from ceexp.residue import _is_prime_mr, legendre, multiplicative_order, ten_is_square_mod


def _quad_decimal_digits(a: int, b: int, c: int, D: int, n_digits: int) -> str:
    """Exact floor decimal digits of x = (a + b*sqrt(D))/c in (0, 1) with b > 0, c > 0."""
    scale = 10**n_digits
    # floor((scale*a + scale*b*sqrt(D)) / c) = (scale*a + isqrt(scale^2 * b^2 * D)) // c
    val = (scale * a + math.isqrt(scale * scale * b * b * D)) // c
    assert 0 < val < scale
    return str(val).zfill(n_digits)


def _rational_decimal_digits(num: int, den: int, n_digits: int) -> str:
    """Exact floor decimal digits of 0 < num/den < 1."""
    val = (num * (10**n_digits)) // den
    assert 0 < val < 10**n_digits
    return str(val).zfill(n_digits)


def _pierce_reflect_rule(terms: list[int]) -> list[int]:
    if terms == [2]:
        return [2]
    if terms[0] == 1:
        return terms[1:]
    return [1] + terms


class TestLibraryCrossPaper3(unittest.TestCase):
    """Cross-discovery checks: ceexp certification APIs x Paper 3 theorems."""

    def test_luroth_trap_orbits_and_late_entry_irrationals(self) -> None:
        n_digits = 140
        # Direct-entry trap family x_m = sqrt(m^2 - 1) - (m - 1) for m = 2^r + 1 in {3, 5, 9}
        for r, m in ((1, 3), (2, 5), (3, 9)):
            D = m * m - 1
            digits = _quad_decimal_digits(-(m - 1), 1, 1, D, n_digits)
            cert = certify_expansion("luroth", digits)
            self.assertTrue(verify_certificate(cert))
            restored = ExpansionCertificate.from_json(cert.to_json())
            self.assertEqual(restored, cert)
            self.assertTrue(verify_certificate(restored))

            expected_head = [2] * (r + 1) + [m + 1]
            self.assertEqual(list(cert.terms[: len(expected_head)]), expected_head)

            # Verify certified (2, 2, 2*u_k^2) doubly-exponential trap cycles
            pos = len(expected_head)
            u = m
            cycles_checked = 0
            while pos + 3 <= len(cert.terms):
                self.assertEqual(list(cert.terms[pos : pos + 3]), [2, 2, 2 * u * u])
                u = 2 * u * u - 1
                pos += 3
                cycles_checked += 1
            self.assertGreaterEqual(cycles_checked, 2, f"m={m} should certify >= 2 trap cycles")

        # 4 genuine late-entry quadratic irrationals from Paper 3 Remark 1
        late_cases = [
            ("phi - 1", -1, 1, 2, 5, [2, 5, 2, 3, 2, 4], 9),
            ("frac(sqrt(12))", -3, 1, 1, 12, [3, 2, 2, 8], 7),
            ("frac(sqrt(32))", -5, 1, 1, 32, [2, 4, 2, 2, 18], 17),
            ("frac(sqrt(42))", -6, 1, 1, 42, [3, 2, 2, 2, 14], 13),
        ]
        for label, a0, b0, c0, D, prefix, u0 in late_cases:
            digits = _quad_decimal_digits(a0, b0, c0, D, n_digits)
            cert = certify_expansion(luroth, digits)
            self.assertTrue(verify_certificate(cert), label)
            self.assertEqual(list(cert.terms[: len(prefix)]), prefix, label)

            pos = len(prefix)
            u = u0
            cycles_checked = 0
            while pos + 3 <= len(cert.terms):
                self.assertEqual(list(cert.terms[pos : pos + 3]), [2, 2, 2 * u * u], label)
                u = 2 * u * u - 1
                pos += 3
                cycles_checked += 1
            self.assertGreaterEqual(cycles_checked, 2, f"{label} should certify >= 2 trap cycles")

    def test_pierce_reflection_involution_and_fixed_point(self) -> None:
        # Exact fixed point x = 1/2: Pierce(1/2) = [2]; decimal enclosure [0.5, 0.5 + 10^-N]
        # straddles I_1 = (1/2, 1) and I_2 = (1/3, 1/2], so certify_expansion returns empty prefix.
        self.assertEqual(pierce(10**60, 2 * 10**60), [2])
        self.assertEqual(pierce(1, 2, guard=0), [2])
        cert_half = certify_expansion("pierce", "5" + "0" * 59)
        self.assertEqual(cert_half.terms, ())
        self.assertTrue(verify_certificate(cert_half))

        # Exact reduced fractions p/q <-> (q - p)/q via ceexp.pierce
        scale = 10**90
        for q in range(2, 26):
            for p in range(1, q):
                if math.gcd(p, q) != 1:
                    continue
                px = pierce(p * scale, q * scale)
                p1mx = pierce((q - p) * scale, q * scale)
                self.assertEqual(p1mx, _pierce_reflect_rule(px), f"{p}/{q}")
                self.assertEqual(px, _pierce_reflect_rule(p1mx), f"{p}/{q}")

        # Certified decimal intervals on non-dyadic, non-unit-fraction reduced pairs p/q <-> (q-p)/q
        for p, q in ((2, 7), (3, 11), (5, 13), (4, 17)):
            dx = _rational_decimal_digits(p, q, 80)
            d1mx = _rational_decimal_digits(q - p, q, 80)
            cx = certify_expansion("pierce", dx)
            c1mx = certify_expansion("pierce", d1mx)
            self.assertGreater(len(cx.terms), 0, f"{p}/{q}")
            self.assertTrue(verify_certificate(cx))
            self.assertTrue(verify_certificate(c1mx))
            self.assertEqual(list(c1mx.terms), _pierce_reflect_rule(list(cx.terms)))

    def test_obstruction_family_theorem7_and_cross_engine_parity(self) -> None:
        # Paper 3 Theorem 7: f_h(t) = t + t^3 / (1 + h t^4) vs tilde_f_h(t) = t - t^3 / (1 + h t^4)
        # At t = 1/b: Engel(f_h(1/b)) = [b, b^2 + 1, ...], Pierce(tilde_f_h(1/b)) = [b, b^2, ...]
        real_gmpy2 = _exp.gmpy2
        n_digits = 80
        for b in (3, 5, 7):
            b2 = b * b
            b4 = b2 * b2
            for h in (1, 2, b2 - 1):
                den = b * (b4 + h)
                num_e = (b4 + h) + b2
                num_p = (b4 + h) - b2
                dig_e = _rational_decimal_digits(num_e, den, n_digits)
                dig_p = _rational_decimal_digits(num_p, den, n_digits)

                cert_e = certify_expansion("engel", dig_e, max_terms=2)
                cert_p = certify_expansion("pierce", dig_p, max_terms=2)
                self.assertTrue(verify_certificate(cert_e))
                self.assertTrue(verify_certificate(cert_p))

                self.assertEqual(cert_e.terms, (b, b2 + 1))
                self.assertEqual(cert_p.terms, (b, b2))
                self.assertEqual(cert_e.terms_sha256, _compute_terms_sha256(cert_e.terms))
                self.assertEqual(cert_p.terms_sha256, _compute_terms_sha256(cert_p.terms))

                with mock.patch.object(_exp, "gmpy2", None):
                    cert_e_std = certify_expansion(engel, dig_e, max_terms=2)
                    cert_p_std = certify_expansion(pierce, dig_p, max_terms=2)
                self.assertEqual(cert_e_std.engine, "stdlib")
                self.assertEqual(cert_e.terms_sha256, cert_e_std.terms_sha256)
                self.assertEqual(cert_p.terms_sha256, cert_p_std.terms_sha256)
                if real_gmpy2 is not None:
                    self.assertEqual(cert_e.engine, "gmpy2")
                    self.assertTrue(verify_certificate(cert_e_std))
                    self.assertTrue(verify_certificate(cert_p_std))


class TestLibraryCrossPaper4(unittest.TestCase):
    """Cross-discovery checks: ceexp certification & residue APIs x Paper 4 theorems."""

    def test_rho1_2_certified_interval_and_expansions(self) -> None:
        # Exact M = 128 (> 101, Rosser-Schoenfeld Thm 10 threshold) Fraction sum + tail bound
        L = 1
        L_vals = [1]
        for n in range(2, 130):
            L = math.lcm(L, n)
            L_vals.append(L)
        M = 128
        y2 = [Fraction(pow(2, n, L_vals[n - 1]), L_vals[n - 1]) for n in range(1, M + 2)]
        A_M = sum(y2[i] * y2[i + 1] for i in range(M))
        B_M = sum(y2[i] * y2[i] for i in range(M))
        r = Fraction(864, 1000)
        eps_B = (r ** (2 * M + 2)) / (1 - r * r)
        eps_A = r * eps_B
        rho_lo = A_M / (B_M + eps_B)
        rho_hi = (A_M + eps_A) / B_M

        self.assertGreater(rho_lo, Fraction(674_613_235, 10**9))
        self.assertLess(rho_hi, Fraction(674_613_236, 10**9))

        # Common 15-digit prefix certified by [rho_lo, rho_hi]
        scale15 = 10**15
        lo15 = (rho_lo.numerator * scale15) // rho_lo.denominator
        hi15 = (rho_hi.numerator * scale15) // rho_hi.denominator
        self.assertEqual(lo15, hi15)
        prefix_15 = str(lo15)
        self.assertEqual(prefix_15, "674613235377328")

        # Exact interval_certifier wrapping the rigorous Fraction enclosure [rho_lo, rho_hi]
        def _cf_exact_interval(lo: Fraction, hi: Fraction, max_terms: int | None) -> list[int]:
            out: list[int] = []
            a_lo, a_hi = lo, hi
            while (max_terms is None or len(out) < max_terms) and a_lo.denominator > 0:
                q_lo = a_lo.numerator // a_lo.denominator
                q_hi = a_hi.numerator // a_hi.denominator
                if q_lo != q_hi:
                    break
                out.append(q_lo)
                r_lo = a_lo - q_lo
                r_hi = a_hi - q_lo
                if r_lo == 0 or r_hi == 0:
                    break
                a_lo, a_hi = Fraction(1, 1) / r_hi, Fraction(1, 1) / r_lo
            return out

        cert_cf_exact = certify_expansion(
            None,
            prefix_15,
            interval_certifier=lambda _lo, _hi, mt: _cf_exact_interval(rho_lo, rho_hi, mt),
            algorithm="rho1_2_cf_exact",
        )
        self.assertTrue(
            verify_certificate(
                cert_cf_exact,
                interval_certifier=lambda _lo, _hi, mt: _cf_exact_interval(rho_lo, rho_hi, mt),
            )
        )

        # Certify Engel, Pierce, Luroth, and CF on the 15-digit certified decimal prefix of rho_1(2)
        expected_counts = {
            "engel": 5,
            "pierce": 6,
            "luroth": 24,
            "continued_fraction": 15,
        }
        def _exact_terms(algo_name: str, x: Fraction, k: int) -> list[int]:
            out: list[int] = []
            cur = x
            for _ in range(k):
                if cur <= 0:
                    break
                if algo_name == "engel":
                    t = -(-cur.denominator // cur.numerator)
                    cur = t * cur - 1
                elif algo_name == "pierce":
                    t = cur.denominator // cur.numerator
                    cur = 1 - t * cur
                elif algo_name == "luroth":
                    t = 2 if cur == 1 else -(-cur.denominator // cur.numerator)
                    cur = (t - 1) * (t * cur - 1)
                else:
                    t = cur.numerator // cur.denominator
                    rem = cur - t
                    out.append(t)
                    if rem == 0:
                        break
                    cur = Fraction(1, 1) / rem
                    continue
                out.append(t)
            return out

        for algo, expected_len in expected_counts.items():
            cert = certify_expansion(algo, prefix_15)
            self.assertEqual(len(cert.terms), expected_len, algo)
            self.assertEqual(cert.terms_sha256, _compute_terms_sha256(cert.terms))
            res = verify_certificate(cert)
            self.assertTrue(res.ok, algo)
            self.assertEqual(res.status, "OK")
            # Check exact stopping: endpoints agree on `expected_len` terms and disagree at `expected_len + 1`.
            lo_f, hi_f = cert.interval
            t_lo = _exact_terms(algo, lo_f, expected_len + 1)
            t_hi = _exact_terms(algo, hi_f, expected_len + 1)
            self.assertEqual(t_lo[:expected_len], list(cert.terms), algo)
            self.assertEqual(t_hi[:expected_len], list(cert.terms), algo)
            self.assertNotEqual(t_lo, t_hi, algo)

        self.assertEqual(
            certify_expansion("continued_fraction", prefix_15).terms,
            cert_cf_exact.terms[:15],
        )

    def test_residue_api_vs_paper4_jacobsthal_and_fermat_crt(self) -> None:
        # Jacobsthal primes J_n = (2^n - (-1)^n)/3, including J_79 > 2^64 (Baillie-PSW)
        jac_prime_indices = (3, 4, 5, 7, 11, 13, 17, 19, 23, 31, 43, 61, 79)
        for n in jac_prime_indices:
            jn = (2**n - (-1 if n % 2 == 1 else 1)) // 3
            self.assertTrue(_is_prime_mr(jn), f"J_{n}={jn} should be prime")
            expected_ord = 2 if n == 3 else (4 if n == 4 else 2 * n)
            self.assertEqual(multiplicative_order(2, jn), expected_ord)
            self.assertEqual(legendre(2, jn), -1)
            # Paper 4 Theorem 2A cumulative-length residue on J_n (n >= 11 odd)
            if n >= 11:
                dn = 1 + n * (n - 1) // 2
                r = pow(2, dn, jn)
                self.assertEqual(r, 2 if n % 4 == 1 else jn - 2)

        for n in (6, 8, 9, 10, 12, 14, 15, 67):
            jn = (2**n - (-1 if n % 2 == 1 else 1)) // 3
            self.assertFalse(_is_prime_mr(jn), f"J_{n}={jn} is composite")

        # Paper 4 Theorem 1A & 1B Fermat-CRT identity cross-checked with ceexp.residue
        primes = [p for p in range(3, 80) if _is_prime_mr(p)]
        for b in (2, 3, 10):
            for q in primes[:8]:
                if b % q == 0:
                    continue
                ord_q = multiplicative_order(b, q)
                self.assertEqual((q - 1) % ord_q, 0)
                d_bq = ord_q // math.gcd(ord_q, q)
                # Zero-density rho_b(q) = 1 / phi(d_b(q)) over r in (Z / lcm(q, ord_q) Z)*
                L = math.lcm(q, ord_q)
                bq = pow(b, q, q)
                j0 = 0
                tot = 0
                for r in range(1, L + 1):
                    if math.gcd(r, L) == 1:
                        tot += 1
                        j = ((pow(b, q * r, q) - bq) % q) * pow(r, -1, q) % q
                        if j == 0:
                            j0 += 1
                phi_d = sum(1 for k in range(1, d_bq + 1) if math.gcd(k, d_bq) == 1)
                self.assertEqual(j0 * phi_d, tot)

                for p in primes:
                    if p == q or b % p == 0:
                        continue
                    n = q * p
                    j = ((pow(b, n, q) - bq) % q) * pow(p, -1, q) % q
                    self.assertEqual(pow(b, n, n), (j * p + pow(b, q, n)) % n)
                    if b == 10 and p not in (2, 5):
                        self.assertEqual(legendre(10, p) == 1, ten_is_square_mod(p))


class TestLibraryCrossPaper5JOSS(unittest.TestCase):
    """Cross-discovery checks: ceexp.certificate x Paper 5 (JOSS) 50k divergence points."""

    def test_joss_50k_float64_divergence_and_certificates(self) -> None:
        digits = copeland_erdos_digits(50_000)
        expected_f64_div = {
            "pierce": 7,
            "engel": 9,
            "continued_fraction": 16,
            "luroth": 21,
        }
        for name, expected_k in expected_f64_div.items():
            cert = certify_expansion(name, digits, max_terms=30)
            self.assertEqual(len(cert.terms), 30, name)
            res = verify_certificate(cert)
            self.assertTrue(res.ok, name)
            f64_terms = run_float64(digits, name, 30)
            self.assertEqual(first_divergence_index(list(cert.terms), f64_terms), expected_k, name)


if __name__ == "__main__":
    unittest.main()
