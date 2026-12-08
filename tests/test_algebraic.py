"""Tests and independent pure-Fraction oracle checks for ceexp.algebraic."""
from __future__ import annotations

import ast
import inspect
import unittest
from fractions import Fraction

from ceexp import _backend, verify_certificate
from ceexp.algebraic import (
    AlgebraicCertification,
    IntPolynomial,
    certify_algebraic,
    count_real_roots,
    isolate_roots,
    poly_content,
    poly_derivative,
    poly_eval,
    poly_gcd,
    poly_primitive_part,
    poly_pseudo_rem,
    poly_sign,
    poly_square_free_part,
    refine_root,
    sturm_sequence,
    sturm_variations_at,
    sturm_variations_at_inf,
)


# --- Independent pure-Fraction oracle (zero ceexp calls) ---
def _oracle_poly_eval(coeffs: tuple[int, ...], x: Fraction) -> Fraction:
    total = Fraction(0)
    xp = Fraction(1)
    for c in coeffs:
        total += c * xp
        xp *= x
    return total


def _oracle_cf_terms(x: Fraction, max_terms: int | None) -> list[int]:
    out: list[int] = []
    cur = x
    while max_terms is None or len(out) < max_terms:
        q = cur.numerator // cur.denominator
        out.append(q)
        rem = cur - q
        if rem == 0:
            break
        cur = Fraction(1, 1) / rem
    return out


def _oracle_map_step(mode: str, x: Fraction) -> tuple[int, Fraction]:
    if mode == "engel":
        a = (x.denominator + x.numerator - 1) // x.numerator
        return a, a * x - 1
    if mode == "pierce":
        b = x.denominator // x.numerator
        return b, 1 - b * x
    if mode == "luroth":
        a = 2 if x == 1 else (x.denominator + x.numerator - 1) // x.numerator
        return a, (a - 1) * (a * x - 1)
    if mode == "greedy_egyptian":
        a = (x.denominator + x.numerator - 1) // x.numerator
        return a, x - Fraction(1, a)
    raise ValueError(f"unsupported mode: {mode}")


def _oracle_certify_bounds(
    mode: str, lo: Fraction, hi: Fraction, max_terms: int | None
) -> tuple[int, ...]:
    if max_terms == 0:
        return ()
    if mode == "continued_fraction":
        if lo == hi:
            return tuple(_oracle_cf_terms(lo, max_terms))
        t_lo = _oracle_cf_terms(lo, max_terms)
        t_hi = _oracle_cf_terms(hi, max_terms)
        out: list[int] = []
        for a, b in zip(t_lo, t_hi):
            if a != b:
                break
            out.append(a)
        return tuple(out)
    if lo == hi:
        cap = 64 if (mode == "greedy_egyptian" and max_terms is None) else max_terms
        out_pt: list[int] = []
        cur = lo
        while cur > 0 and (cap is None or len(out_pt) < cap):
            t, cur = _oracle_map_step(mode, cur)
            out_pt.append(t)
        return tuple(out_pt)
    out_iv: list[int] = []
    x_lo, x_hi = lo, hi
    while x_lo > 0 and x_hi > 0 and (max_terms is None or len(out_iv) < max_terms):
        t_lo, nx_lo = _oracle_map_step(mode, x_lo)
        t_hi, nx_hi = _oracle_map_step(mode, x_hi)
        if t_lo != t_hi:
            break
        out_iv.append(t_lo)
        x_lo, x_hi = nx_lo, nx_hi
    return tuple(out_iv)


class TestIntPolynomialAlgebra(unittest.TestCase):
    def test_oracle_has_no_ceexp_dependencies(self) -> None:
        src = (
            inspect.getsource(_oracle_poly_eval)
            + "\n"
            + inspect.getsource(_oracle_cf_terms)
            + "\n"
            + inspect.getsource(_oracle_map_step)
            + "\n"
            + inspect.getsource(_oracle_certify_bounds)
        )
        tree = ast.parse(src)
        names = {node.id for node in ast.walk(tree) if isinstance(node, ast.Name)}
        forbidden = {"ceexp", "algebraic", "certify_rational_interval", "IntPolynomial"}
        self.assertEqual(names & forbidden, set())

    def test_construction_and_arithmetic(self) -> None:
        p = IntPolynomial((-2, 0, 1, 0, 0))
        self.assertEqual(p.coeffs, (-2, 0, 1))
        self.assertEqual(p.degree, 2)
        self.assertEqual(p.leading_coeff, 1)
        self.assertFalse(p.is_zero)
        self.assertTrue(bool(p))
        self.assertEqual(p, IntPolynomial.from_descending((1, 0, -2)))

        z = IntPolynomial((0, 0))
        self.assertEqual(z.coeffs, ())
        self.assertEqual(z.degree, -1)
        self.assertEqual(z.leading_coeff, 0)
        self.assertTrue(z.is_zero)
        self.assertFalse(bool(z))

        q = IntPolynomial((-1, 1))  # x - 1
        self.assertEqual((p + q).coeffs, (-3, 1, 1))
        self.assertEqual((p - q).coeffs, (-1, -1, 1))
        self.assertEqual((q * q).coeffs, (1, -2, 1))
        self.assertEqual((2 * q).coeffs, (-2, 2))
        self.assertEqual((q * 0), z)
        self.assertEqual((1 + q).coeffs, (0, 1))
        self.assertEqual((1 - q).coeffs, (2, -1))
        self.assertEqual((-p).coeffs, (2, 0, -1))

        with self.assertRaises(TypeError):
            IntPolynomial((True, 1))  # type: ignore[arg-type]

    def test_horner_eval_and_sign_against_oracle(self) -> None:
        # 3x^3 - 5x^2 + 2x - 7
        p = IntPolynomial((-7, 2, -5, 3))
        points = [
            0,
            1,
            -2,
            Fraction(1, 3),
            Fraction(-7, 5),
            Fraction(355, 113),
            Fraction(1 << 80, (1 << 79) + 3),
        ]
        for x in points:
            xf = Fraction(x)
            expected = _oracle_poly_eval(p.coeffs, xf)
            self.assertEqual(p.eval(x), expected)
            self.assertEqual(p(x), expected)
            self.assertEqual(poly_eval(p.coeffs, x), expected)
            exp_sign = 1 if expected > 0 else (-1 if expected < 0 else 0)
            self.assertEqual(p.sign_at(x), exp_sign)
            self.assertEqual(poly_sign(p.coeffs, x), exp_sign)

        self.assertEqual(IntPolynomial(()).eval(Fraction(3, 7)), Fraction(0))
        self.assertEqual(IntPolynomial(()).sign_at(Fraction(3, 7)), 0)

    def test_derivative_content_primitive_gcd_square_free(self) -> None:
        p = IntPolynomial((-6, 12, -6))  # -6 (x - 1)^2
        self.assertEqual(poly_derivative(p).coeffs, (12, -12))
        self.assertEqual(poly_content(p), 6)
        self.assertEqual(poly_primitive_part(p).coeffs, (-1, 2, -1))
        self.assertEqual(poly_primitive_part(p, normalize_sign=True).coeffs, (1, -2, 1))

        a = IntPolynomial((-1, 1)) ** 2 if hasattr(IntPolynomial((-1, 1)), "__pow__") else IntPolynomial((-1, 1)) * IntPolynomial((-1, 1))
        b = IntPolynomial((-1, 1)) * IntPolynomial((2, 1))
        g = poly_gcd(6 * a, 10 * b)
        self.assertEqual(g.coeffs, (-2, 2))  # 2 * (x - 1)

        sf = poly_square_free_part(6 * a * b)
        # Roots are 1 and -2: (x - 1)(x + 2) = x^2 + x - 2
        self.assertEqual(sf.primitive_part(normalize_sign=True).coeffs, (-2, 1, 1))
        self.assertEqual(poly_square_free_part((-5,)).coeffs, (-1,))
        self.assertEqual(poly_square_free_part(()).coeffs, ())

        # Pseudo-remainder sign preservation: (x^2 - 2) mod (-2x) -> -8 (or -4 after gcd)
        rem = poly_pseudo_rem((-2, 0, 1), (0, -2), preserve_sign=True)
        self.assertEqual(rem.coeffs, (-4,))
        self.assertEqual(p.cauchy_bound(), 3)
        self.assertEqual(IntPolynomial((5,)).cauchy_bound(), 1)

        with self.assertRaises(ZeroDivisionError):
            poly_pseudo_rem((1, 1), ())
        with self.assertRaises(ValueError):
            IntPolynomial((-1, 0, 1)).exact_div(IntPolynomial((-2, 2)))


class TestSturmAndIsolation(unittest.TestCase):
    def test_sturm_count_and_intervals(self) -> None:
        # x(x - 1)(x - 2) = x^3 - 3x^2 + 2x
        p = IntPolynomial((0, 2, -3, 1))
        seq = sturm_sequence(p)
        self.assertGreaterEqual(len(seq), 2)
        self.assertEqual(
            sturm_variations_at_inf(seq, positive=False)
            - sturm_variations_at_inf(seq, positive=True),
            3,
        )
        self.assertEqual(count_real_roots(p), 3)
        self.assertEqual(count_real_roots(p, 0, 2, closed_lo=True, closed_hi=True), 3)
        self.assertEqual(count_real_roots(p, 0, 2, closed_lo=False, closed_hi=True), 2)
        self.assertEqual(count_real_roots(p, 0, 2, closed_lo=True, closed_hi=False), 2)
        self.assertEqual(count_real_roots(p, 0, 2, closed_lo=False, closed_hi=False), 1)
        self.assertEqual(count_real_roots(p, 1, 1), 1)
        self.assertEqual(count_real_roots(p, 1, 1, closed_lo=False), 0)
        self.assertGreaterEqual(sturm_variations_at(seq, Fraction(1, 2)), 0)

        # No real roots: x^2 + 1
        self.assertEqual(count_real_roots((1, 0, 1)), 0)
        self.assertEqual(isolate_roots((1, 0, 1)), ())

    def test_isolate_roots_classical_and_repeated(self) -> None:
        # sqrt(2): x^2 - 2
        roots_sq2 = isolate_roots((-2, 0, 1))
        self.assertEqual(len(roots_sq2), 2)
        self.assertLessEqual(roots_sq2[0][1], 0)
        self.assertGreaterEqual(roots_sq2[1][0], 0)
        self.assertEqual(count_real_roots((-2, 0, 1), *roots_sq2[0]), 1)
        self.assertEqual(count_real_roots((-2, 0, 1), *roots_sq2[1]), 1)

        # Golden ratio: x^2 - x - 1
        roots_phi = isolate_roots((-1, -1, 1))
        self.assertEqual(len(roots_phi), 2)
        self.assertLessEqual(roots_phi[0][1], 0)
        self.assertGreaterEqual(roots_phi[1][0], 0)
        self.assertGreater(roots_phi[1][1], 1)
        self.assertEqual(count_real_roots((-1, -1, 1), *roots_phi[0]), 1)
        self.assertEqual(count_real_roots((-1, -1, 1), *roots_phi[1]), 1)

        # Tribonacci: x^3 - x^2 - x - 1
        roots_trib = isolate_roots((-1, -1, -1, 1))
        self.assertEqual(len(roots_trib), 1)
        self.assertEqual(count_real_roots((-1, -1, -1, 1), *roots_trib[0]), 1)

        # 2^(1/3): x^3 - 2
        roots_cbrt2 = isolate_roots((-2, 0, 0, 1))
        self.assertEqual(len(roots_cbrt2), 1)
        self.assertEqual(count_real_roots((-2, 0, 0, 1), *roots_cbrt2[0]), 1)

        # Repeated roots: (x - 1)^3 * (x^2 - 2)^2 * (3x - 1)^2
        p_lin1 = IntPolynomial((-1, 1))
        p_sq2 = IntPolynomial((-2, 0, 1))
        p_rat = IntPolynomial((-1, 3))
        p_rep = p_lin1 * p_lin1 * p_lin1 * p_sq2 * p_sq2 * p_rat * p_rat
        isolated = isolate_roots(p_rep)
        # Distinct roots: -sqrt(2), 1/3, 1, sqrt(2)
        self.assertEqual(len(isolated), 4)
        self.assertIn((Fraction(1), Fraction(1)), isolated)
        # 1/3 should lie inside the second interval
        lo_r, hi_r = isolated[1]
        self.assertLessEqual(lo_r, Fraction(1, 3))
        self.assertGreaterEqual(hi_r, Fraction(1, 3))

        # Closely spaced rational roots: (1000x - 1)(1000x - 2)
        p_close = IntPolynomial((-1, 1000)) * IntPolynomial((-2, 1000))
        close_iso = isolate_roots(p_close)
        self.assertEqual(len(close_iso), 2)
        for (a_i, b_i), target in zip(close_iso, (Fraction(1, 1000), Fraction(2, 1000))):
            self.assertLessEqual(a_i, target)
            self.assertGreaterEqual(b_i, target)


class TestAlgebraicCertification(unittest.TestCase):
    def _assert_certified_against_oracle(
        self,
        cert_res: AlgebraicCertification,
        poly_coeffs: tuple[int, ...],
        algo: str,
        max_terms: int | None,
    ) -> None:
        self.assertIsInstance(cert_res, AlgebraicCertification)
        lo, hi = cert_res.bounds
        self.assertLessEqual(lo, hi)
        self.assertEqual(cert_res.width, hi - lo)
        self.assertEqual(cert_res.terms, cert_res.certificate.terms)

        # Independent pure-Fraction root enclosure verification
        sf_coeffs = poly_square_free_part(poly_coeffs).coeffs
        if lo == hi:
            self.assertTrue(cert_res.exact_rational)
            self.assertEqual(_oracle_poly_eval(poly_coeffs, lo), Fraction(0))
        else:
            self.assertFalse(cert_res.exact_rational)
            v_lo = _oracle_poly_eval(sf_coeffs, lo)
            v_hi = _oracle_poly_eval(sf_coeffs, hi)
            self.assertLess(v_lo * v_hi, 0)

        # Independent expansion oracle verification
        expected_terms = _oracle_certify_bounds(algo, lo, hi, max_terms)
        self.assertEqual(cert_res.terms, expected_terms)

        # Stateless ceexp certificate verification + JSON round-trip
        ver = verify_certificate(cert_res.certificate, strict_maximal=True)
        self.assertTrue(ver.ok, f"verify_certificate failed: {ver}")
        self.assertEqual(ver.status, "OK")
        reloaded = type(cert_res.certificate).from_json(cert_res.certificate.to_json())
        ver_json = verify_certificate(reloaded, strict_maximal=True)
        self.assertTrue(ver_json.ok)
        self.assertEqual(ver_json.status, "OK")

    def test_sqrt2_and_fractional_part_all_expansions(self) -> None:
        # sqrt(2): x^2 - 2 on [1, 2]
        p_sqrt2 = (-2, 0, 1)
        res_cf = certify_algebraic(p_sqrt2, 1, 2, expansion="continued_fraction", max_terms=15)
        self.assertEqual(res_cf.terms, (1,) + (2,) * 14)
        self._assert_certified_against_oracle(res_cf, p_sqrt2, "continued_fraction", 15)

        for algo in ("engel", "greedy_egyptian"):
            res = certify_algebraic(p_sqrt2, 1, 2, expansion=algo, max_terms=6)
            self.assertEqual(len(res.terms), 6)
            self._assert_certified_against_oracle(res, p_sqrt2, algo, 6)

        # sqrt(2) - 1 in (0, 1): x^2 + 2x - 1 = 0
        p_frac = (-1, 2, 1)
        for algo in ("pierce", "luroth", "continued_fraction", "engel", "greedy_egyptian"):
            n_terms = 6 if algo in ("engel", "pierce", "greedy_egyptian") else 10
            res = certify_algebraic(p_frac, 0, 1, expansion=algo, max_terms=n_terms)
            self.assertEqual(len(res.terms), n_terms)
            self._assert_certified_against_oracle(res, p_frac, algo, n_terms)

    def test_golden_ratio_tribonacci_and_cbrt2(self) -> None:
        # Golden ratio phi: x^2 - x - 1 = 0 on [1, 2]
        p_phi = (-1, -1, 1)
        res_phi = certify_algebraic(p_phi, 1, 2, expansion="cf", max_terms=20)
        self.assertEqual(res_phi.terms, (1,) * 20)
        self._assert_certified_against_oracle(res_phi, p_phi, "continued_fraction", 20)

        # 1 / phi: x^2 + x - 1 = 0 on [0, 1]
        p_inv_phi = (-1, 1, 1)
        for algo in ("continued_fraction", "pierce", "luroth", "engel", "greedy_egyptian"):
            res_inv = certify_algebraic(p_inv_phi, 0, 1, expansion=algo, max_terms=5)
            self.assertEqual(len(res_inv.terms), 5)
            self._assert_certified_against_oracle(res_inv, p_inv_phi, algo, 5)

        # Tribonacci constant: x^3 - x^2 - x - 1 = 0 (unique real root, automatic isolation)
        p_trib = (-1, -1, -1, 1)
        res_trib = certify_algebraic(p_trib, expansion="continued_fraction", max_terms=12)
        self.assertEqual(len(res_trib.terms), 12)
        self._assert_certified_against_oracle(res_trib, p_trib, "continued_fraction", 12)

        # 2^(1/3): x^3 - 2 = 0 (unique real root, automatic isolation)
        p_cbrt2 = (-2, 0, 0, 1)
        res_cbrt2 = certify_algebraic(p_cbrt2, expansion="continued_fraction", max_terms=10)
        self.assertEqual(res_cbrt2.terms, (1, 3, 1, 5, 1, 1, 4, 1, 1, 8))
        self._assert_certified_against_oracle(res_cbrt2, p_cbrt2, "continued_fraction", 10)

        # 2^(1/3) - 1 in (0, 1): (x + 1)^3 - 2 = x^3 + 3x^2 + 3x - 1
        p_cbrt2_frac = (-1, 3, 3, 1)
        for algo in ("pierce", "luroth"):
            res_f = certify_algebraic(p_cbrt2_frac, 0, 1, expansion=algo, max_terms=5)
            self.assertEqual(len(res_f.terms), 5)
            self._assert_certified_against_oracle(res_f, p_cbrt2_frac, algo, 5)

    def test_exact_rational_roots_and_repeated_roots(self) -> None:
        # Exact rational root 1/2: 2x - 1 = 0 (midpoint, left/right endpoint, degenerate)
        p_half = (-1, 2)
        for lo, hi in (
            (0, 1),
            (Fraction(1, 2), 2),
            (0, Fraction(1, 2)),
            (Fraction(1, 2), Fraction(1, 2)),
        ):
            res_half = certify_algebraic(p_half, lo, hi, expansion="continued_fraction", max_terms=10)
            self.assertTrue(res_half.exact_rational)
            self.assertEqual(res_half.bounds, (Fraction(1, 2), Fraction(1, 2)))
            self.assertEqual(res_half.terms, (0, 2))
            self._assert_certified_against_oracle(res_half, p_half, "continued_fraction", 10)

        # Non-dyadic rational root 1/3 in degree-1 and degree-3 polynomial (3x - 1)(x^2 - 2)
        p_third = (-1, 3)
        res_third = certify_algebraic(p_third, 0, 1, expansion="continued_fraction", max_terms=10)
        self.assertTrue(res_third.exact_rational)
        self.assertEqual(res_third.bounds, (Fraction(1, 3), Fraction(1, 3)))
        self.assertEqual(res_third.terms, (0, 3))

        p_mixed = IntPolynomial((-1, 3)) * IntPolynomial((-2, 0, 1))
        res_mixed = certify_algebraic(p_mixed, 0, 1, expansion="continued_fraction", max_terms=10)
        self.assertTrue(res_mixed.exact_rational)
        self.assertEqual(res_mixed.bounds, (Fraction(1, 3), Fraction(1, 3)))
        self.assertEqual(res_mixed.terms, (0, 3))
        self._assert_certified_against_oracle(res_mixed, p_mixed.coeffs, "continued_fraction", 10)

        # Exact rational root x = 1 under Luroth (periodic 2, 2, ...) and Pierce (rejected)
        res_one_lur = certify_algebraic((-1, 1), 0, 2, expansion="luroth", max_terms=5)
        self.assertEqual(res_one_lur.terms, (2, 2, 2, 2, 2))
        self._assert_certified_against_oracle(res_one_lur, (-1, 1), "luroth", 5)
        with self.assertRaises(ValueError):
            certify_algebraic((-1, 1), 0, 2, expansion="pierce", max_terms=5)

        # Exact rational root x = 0 under continued_fraction vs positive-only maps
        res_zero = certify_algebraic((0, 1), -1, 1, expansion="continued_fraction", max_terms=4)
        self.assertEqual(res_zero.bounds, (Fraction(0), Fraction(0)))
        self.assertEqual(res_zero.terms, (0,))
        with self.assertRaises(ValueError):
            certify_algebraic((0, 1), -1, 1, expansion="engel", max_terms=4)

        # Repeated root polynomial: (x^2 - 2)^2 = x^4 - 4x^2 + 4
        p_rep = IntPolynomial((-2, 0, 1)) * IntPolynomial((-2, 0, 1))
        res_rep = certify_algebraic(p_rep, 1, 2, expansion="continued_fraction", max_terms=8)
        self.assertEqual(res_rep.terms, (1,) + (2,) * 7)
        self._assert_certified_against_oracle(res_rep, p_rep.coeffs, "continued_fraction", 8)

    def test_refine_root_precision_tol_and_root_index(self) -> None:
        lo, hi = refine_root((-2, 0, 1), 1, 2, precision_bits=80, tol=Fraction(1, 10**10))
        self.assertLessEqual(hi - lo, Fraction(1, 1 << 80))
        self.assertLess(lo * lo, 2)
        self.assertGreater(hi * hi, 2)

        # root_index selects negative vs positive root of x^2 - 2
        pos_cert = certify_algebraic((-2, 0, 1), root_index=1, precision_bits=64, target_terms=10)
        self.assertLessEqual(pos_cert.width, Fraction(1, 1 << 64))
        self.assertGreaterEqual(len(pos_cert.terms), 10)
        self._assert_certified_against_oracle(
            pos_cert, (-2, 0, 1), "continued_fraction", None
        )

        # Negative root must be rejected cleanly
        with self.assertRaises(ValueError):
            certify_algebraic((-2, 0, 1), root_index=0)

        # Interval with multiple roots rejected when verify_unique=True
        with self.assertRaises(ValueError):
            certify_algebraic((-2, 0, 1), -2, 2)

    def test_dual_backend_parity_with_force_stdlib(self) -> None:
        saved_gmpy2 = _backend.gmpy2
        saved_has_gmpy2 = _backend.HAS_GMPY2
        cases = [
            ((-2, 0, 1), 1, 2, "continued_fraction", 16),
            ((-1, 2, 1), 0, 1, "pierce", 6),
            ((-1, 1, 1), 0, 1, "luroth", 8),
            ((-1, -1, -1, 1), None, None, "engel", 5),
            ((-2, 0, 0, 1), None, None, "greedy_egyptian", 5),
            (
                (IntPolynomial((-1, 3)) * IntPolynomial((-2, 0, 1))).coeffs,
                0,
                1,
                "continued_fraction",
                8,
            ),
        ]

        default_results = [
            certify_algebraic(poly, lo, hi, expansion=algo, max_terms=m)
            for poly, lo, hi, algo, m in cases
        ]
        default_iso = isolate_roots((-1, -1, -1, 1))
        default_refined = refine_root((-2, 0, 1), 1, 2, precision_bits=96)

        with _backend.force_stdlib():
            self.assertIsNone(_backend.gmpy2)
            self.assertFalse(_backend.HAS_GMPY2)
            stdlib_results = [
                certify_algebraic(poly, lo, hi, expansion=algo, max_terms=m)
                for poly, lo, hi, algo, m in cases
            ]
            stdlib_iso = isolate_roots((-1, -1, -1, 1))
            stdlib_refined = refine_root((-2, 0, 1), 1, 2, precision_bits=96)

        self.assertIs(_backend.gmpy2, saved_gmpy2)
        self.assertEqual(_backend.HAS_GMPY2, saved_has_gmpy2)
        self.assertEqual(default_iso, stdlib_iso)
        self.assertEqual(default_refined, stdlib_refined)

        for d_res, s_res in zip(default_results, stdlib_results):
            self.assertEqual(d_res.bounds, s_res.bounds)
            self.assertEqual(d_res.exact_rational, s_res.exact_rational)
            self.assertEqual(d_res.bisection_steps, s_res.bisection_steps)
            self.assertEqual(d_res.terms, s_res.terms)
            self.assertEqual(d_res.certificate.terms_sha256, s_res.certificate.terms_sha256)
            self.assertEqual(d_res.certificate.interval_sha256, s_res.certificate.interval_sha256)
            self.assertEqual(d_res.certificate.lo_num, s_res.certificate.lo_num)
            self.assertEqual(d_res.certificate.hi_num, s_res.certificate.hi_num)
            self.assertEqual(d_res.certificate.den, s_res.certificate.den)
            self.assertTrue(verify_certificate(s_res.certificate, strict_maximal=True).ok)


if __name__ == "__main__":
    unittest.main()
