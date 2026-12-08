"""Unit and mathematical-invariant tests for ceexp.experimental.modular_residues."""
from __future__ import annotations

import importlib
import math
import unittest
import warnings
from fractions import Fraction

import ceexp
from ceexp import verify_certificate
from ceexp.experimental import (
    DiscriminantBridgeResult,
    bivariate_residue,
    certify_legendre_constant,
    discriminant_bridge,
    fractional_linear_residue,
    fractional_modular_residue,
    half_modular_residue,
    hypercube_corner_rank,
    inverse_modular_residue,
    is_full_product_lattice,
    iterated_inverse_residue,
    kth_power_modular_residue,
    legendre_bitstream,
    matrix_residue_gl2,
    modular_residue_operator,
    partial_modular_residue,
    power_residue,
)
from ceexp.experimental import modular_residues as modular_residues_module
from ceexp.experimental.modular_residues import _power_exponent


class TestModularResidues(unittest.TestCase):
    def test_removed_nicolian_shim_and_clean_public_api(self) -> None:
        # Unpublished `ceexp.nicolian` shim and `*_nicolian` aliases are removed before v1.6.0
        self.assertFalse(hasattr(ceexp, "nicolian"))
        with self.assertRaises(ImportError):
            importlib.import_module("ceexp.nicolian")

        # No `*_nicolian` (or any `"nicolian"`) name appears in top-level `ceexp.__all__`
        for exported_name in ceexp.__all__:
            self.assertNotIn("nicolian", exported_name.lower())

        removed_aliases = (
            "nicolian",
            "bivariate_nicolian",
            "fractional_linear_nicolian",
            "fractional_nicolian",
            "half_nicolian",
            "inverse_nicolian",
            "iterated_inverse_nicolian",
            "kth_power_nicolian",
            "matrix_nicolian_gl2",
            "partial_nicolian",
            "power_nicolian",
        )
        for alias_name in removed_aliases:
            self.assertNotIn(alias_name, ceexp.__all__)
            self.assertFalse(hasattr(ceexp, alias_name), f"Unexpected ceexp.{alias_name}")
            self.assertFalse(
                hasattr(modular_residues_module, alias_name),
                f"Unexpected ceexp.experimental.modular_residues.{alias_name}",
            )

        # Experimental modular-residue symbols are kept out of top-level `ceexp.__all__`
        for exp_name in (
            "bivariate_residue",
            "fractional_linear_residue",
            "iterated_inverse_residue",
            "lucas_sequence",
            "matrix_residue_gl2",
            "modular_residue_operator",
            "nth_root_chain",
            "power_residue",
        ):
            self.assertNotIn(exp_name, ceexp.__all__)

        with self.assertRaises(AttributeError):
            _ = ceexp.nonexistent_modular_symbol

    def test_canonical_modular_residues_emit_no_deprecation_warning(self) -> None:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            _ = modular_residues_module.modular_residue_operator(2, 5)
            _ = modular_residues_module.inverse_modular_residue(2, 5)
            _ = modular_residues_module.kth_power_modular_residue(2, 2, 5)
            _ = modular_residues_module.half_modular_residue(2, 5)
            _ = modular_residues_module.fractional_modular_residue(2, 3, 7)
            _ = modular_residues_module.partial_modular_residue((2, 3), 5)
            _ = modular_residues_module.fractional_linear_residue(7, 2, Fraction(1, 2))
            _ = modular_residues_module.power_residue(9, 2, Fraction(3, 2))
            _ = modular_residues_module.bivariate_residue(11, 2, 3, Fraction(1, 5), Fraction(2, 5))
            _ = modular_residues_module.matrix_residue_gl2((1, 1, 1, 0), 11, Fraction(1))
            _ = modular_residues_module.iterated_inverse_residue(5, 2, 3)
            _ = modular_residues_module.is_full_product_lattice((2, 3))
            _ = modular_residues_module.hypercube_corner_rank((2, 3))
            _ = modular_residues_module.discriminant_bridge(3, 7)
            _ = modular_residues_module.legendre_bitstream(2, 10)
            _ = modular_residues_module.certify_legendre_constant(2, 16)
        dep_warnings = [w for w in caught if issubclass(w.category, DeprecationWarning)]
        self.assertEqual(dep_warnings, [])

    def test_five_members_basic_identities(self) -> None:
        # At n = 1 all five members equal 0
        self.assertEqual(modular_residue_operator(2, 1), Fraction(0))
        self.assertEqual(inverse_modular_residue(2, 1), Fraction(0))
        self.assertEqual(kth_power_modular_residue(2, 3, 1), Fraction(0))
        self.assertEqual(half_modular_residue(2, 1), Fraction(0))
        self.assertEqual(fractional_modular_residue(2, 3, 1), Fraction(0))

        # Fermat's Little Theorem: N_b(p) = (b mod p) / p and N_b^{(-1)}(p) = (b^{-1} mod p) / p
        for p in (5, 7, 11, 13, 29):
            for b in (2, 3, 10):
                if b % p != 0:
                    self.assertEqual(modular_residue_operator(b, p), Fraction(b % p, p))
                    self.assertEqual(inverse_modular_residue(b, p), Fraction(pow(b, -1, p), p))
                    self.assertEqual(kth_power_modular_residue(b, 2, p), Fraction(b % p, p))

        # Half-order residue detects Legendre symbol on odd primes
        for p in (3, 5, 7, 11, 13, 17, 19, 23):
            for b in (2, 3, 5):
                if b % p == 0:
                    continue
                val = half_modular_residue(b, p)
                leg = ceexp.legendre(b, p)
                if leg == 1:
                    self.assertEqual(val, Fraction(1, p))
                else:
                    self.assertEqual(val, Fraction(p - 1, p))

        # Cubic reflection: for p == 1 (mod 3) and b not a cube mod p,
        # N_b^{(1/3)}(p) + N_{b^2}^{(1/3)}(p) = 1 - 1/p
        for p in (7, 13, 19, 31, 37):
            r = pow(2, (p - 1) // 3, p)
            if r != 1:
                self.assertEqual(
                    fractional_modular_residue(2, 3, p) + fractional_modular_residue(4, 3, p),
                    Fraction(p - 1, p),
                )

    def test_inverse_composite_crt_exceptions_exact_fraction(self) -> None:
        """Verify Theorem thm:inv-crt: mu_b^{(-1)}(k) = 33/64 at (2,5), 4375/8748 at (3,7), and 1/2 when gcd | 2."""

        def exact_mu_inverse_crt(b: int, k: int) -> tuple[Fraction, int, int]:
            assert math.gcd(b, k) == 1
            bk = b**k
            # Multiplicative order ord_k(b)
            if k == 1:
                omega = 1
            else:
                cur = b % k
                omega = 1
                while cur != 1:
                    cur = (cur * b) % k
                    omega += 1
            d_bk = omega // math.gcd(omega, k)
            g = math.gcd(k * bk, d_bk)
            period_l = math.lcm(k * bk, omega)

            total = Fraction(0)
            unit_count = 0
            bk_inv_mod_k = pow(bk, -1, k) if k > 1 else 0
            for p_rep in range(1, period_l + 1):
                if math.gcd(p_rep, period_l) != 1:
                    continue
                c_bk = pow(-(p_rep % bk), -1, bk)
                if k == 1:
                    big_c = c_bk
                else:
                    # Use positive exponent congruent to k*(1 - p_rep) mod omega
                    exp_pos = (k * (1 - p_rep)) % omega
                    c_k = ((pow(b, exp_pos, k) - 1) * pow(p_rep, -1, k)) % k
                    t_crt = ((c_k - c_bk) * bk_inv_mod_k) % k
                    big_c = c_bk + bk * t_crt
                self.assertGreaterEqual(big_c, 1)
                self.assertLess(big_c, k * bk)
                total += Fraction(big_c, k * bk)
                unit_count += 1
            return total / unit_count, g, unit_count

        # Sharp optimality exceptions (gcd > 2)
        mu_2_5, g_2_5, phi_2_5 = exact_mu_inverse_crt(2, 5)
        self.assertEqual(g_2_5, 4)
        self.assertEqual(phi_2_5, 64)
        self.assertEqual(mu_2_5, Fraction(33, 64))

        mu_3_7, g_3_7, phi_3_7 = exact_mu_inverse_crt(3, 7)
        self.assertEqual(g_3_7, 3)
        self.assertEqual(phi_3_7, 8748)
        self.assertEqual(mu_3_7, Fraction(4375, 8748))

        # Zero-bias symmetry when gcd(k * b^k, d_b(k)) | 2
        for b, k in ((2, 3), (2, 7), (2, 9), (3, 5), (5, 3)):
            mu_val, g_val, _ = exact_mu_inverse_crt(b, k)
            self.assertLessEqual(g_val, 2)
            self.assertEqual(mu_val, Fraction(1, 2), f"Expected 1/2 for (b={b}, k={k})")

        # Cross-check zero-wrap-around CRT formula against inverse_modular_residue on actual primes p
        primes_check = [p for p in ceexp.primes_up_to(100) if p >= 11]
        for b, k in ((2, 5), (3, 7)):
            bk = b**k
            bk_inv_mod_k = pow(bk, -1, k)
            for p in primes_check:
                c_bk = pow(-(p % bk), -1, bk)
                c_k = ((pow(b, k * (1 - p), k) - 1) * pow(p, -1, k)) % k
                big_c = c_bk + bk * (((c_k - c_bk) * bk_inv_mod_k) % k)
                expected = Fraction(big_c, k * bk) + Fraction(1, k * bk * p)
                self.assertEqual(inverse_modular_residue(b, k * p), expected)

    def test_kth_power_torsion_kernel_density_bias_and_divisibility_monotonicity(self) -> None:
        """Verify Paper 7 Theorem thm:kth-torsion across 2 <= b <= 7, 1 <= m <= 30, and 5 values of k."""

        def split_b_smooth(m: int, b: int) -> tuple[int, int]:
            u = m
            while True:
                g = math.gcd(u, b)
                if g == 1:
                    break
                while u % g == 0:
                    u //= g
            return m // u, u

        def mult_order(b: int, u: int) -> int:
            if u == 1:
                return 1
            cur = b % u
            ord_val = 1
            while cur != 1:
                cur = (cur * b) % u
                ord_val += 1
            return ord_val

        def euler_phi(n: int) -> int:
            res = n
            x = n
            d = 2
            while d * d <= x:
                if x % d == 0:
                    while x % d == 0:
                        x //= d
                    res -= res // d
                d += 1
            if x > 1:
                res -= res // x
            return res

        k_values = (1, 2, 3, 4, 6)
        div_pairs = [(k, ell) for k in k_values for ell in k_values if k < ell and ell % k == 0]
        self.assertEqual(len(div_pairs), 7)

        rho_checks = 0
        bias_checks = 0
        div_checks = 0
        sample_primes = [p for p in ceexp.primes_up_to(60) if p >= 31]

        for b in range(2, 8):
            for m in range(1, 31):
                _, u = split_b_smooth(m, b)
                w = mult_order(b, u)
                units_w = [r for r in range(1, w + 1) if math.gcd(r, w) == 1]
                phi_w = len(units_w)
                d_map: dict[int, int] = {}
                zero_loci: dict[int, set[int]] = {}
                rho_map: dict[int, Fraction] = {}

                for k in k_values:
                    d_k = w // math.gcd(w, m**k)
                    d_map[k] = d_k
                    big_l = math.lcm(m, w)

                    # Theoretical density |K_k(d_k)| / phi(d_k)
                    if d_k == 1:
                        ker_size = 1
                        phi_d = 1
                    else:
                        ker_size = sum(
                            1
                            for r in range(1, d_k + 1)
                            if math.gcd(r, d_k) == 1 and pow(r, k, d_k) == 1
                        )
                        phi_d = euler_phi(d_k)
                    pred_rho = Fraction(ker_size, phi_d)

                    # Direct evaluation over (Z / L Z)^x
                    zeros = 0
                    tot = 0
                    sum_j = Fraction(0)
                    for r in range(1, big_l + 1):
                        if math.gcd(r, big_l) != 1:
                            continue
                        rhs = (pow(b, (m**k) * (r**k), m) - pow(b, m**k, m)) % m if m > 1 else 0
                        j = (rhs * pow(r, -1, m)) % m if m > 1 else 0
                        tot += 1
                        if j == 0:
                            zeros += 1
                        sum_j += Fraction(j, m)

                    obs_rho = Fraction(zeros, tot)
                    obs_bias = Fraction(1, 2) - sum_j / tot
                    self.assertEqual(
                        obs_rho,
                        pred_rho,
                        f"|K_k(d)|/phi(d) mismatch at b={b}, m={m}, k={k}",
                    )
                    rho_checks += 1

                    if math.gcd(u, d_k) <= 2:
                        self.assertEqual(
                            obs_bias,
                            pred_rho / 2,
                            f"Composite k-torsion bias != rho/2 at b={b}, m={m}, k={k}",
                        )
                        bias_checks += 1

                    target = 1 % d_k
                    zset = {r for r in units_w if pow(r, k, d_k) == target}
                    zero_loci[k] = zset
                    rho_map[k] = Fraction(len(zset), phi_w)
                    self.assertEqual(rho_map[k], pred_rho)

                # Divisibility-chain monotonicity (k | ell)
                for k, ell in div_pairs:
                    self.assertEqual(d_map[k] % d_map[ell], 0)
                    self.assertTrue(
                        zero_loci[k].issubset(zero_loci[ell]),
                        f"Kernel inclusion failed for b={b}, m={m}, k={k}, ell={ell}",
                    )
                    self.assertLessEqual(
                        rho_map[k],
                        rho_map[ell],
                        f"Density monotonicity failed for b={b}, m={m}, k={k}, ell={ell}",
                    )
                    div_checks += 1

                # Cross-check kth_power_modular_residue against the CRT formula on sample primes
                for p in sample_primes[:2]:
                    if (b * m) % p == 0:
                        continue
                    for k in (1, 2, 3):
                        rhs_p = (
                            (pow(b, (m**k) * (p**k), m) - pow(b, m**k, m)) % m if m > 1 else 0
                        )
                        j_p = (rhs_p * pow(p, -1, m)) % m if m > 1 else 0
                        expected = (Fraction(j_p, m) + Fraction(pow(b, m**k), m * p)) % 1
                        self.assertEqual(kth_power_modular_residue(b, k, m * p), expected)

        self.assertEqual(rho_checks, 6 * 30 * 5)
        self.assertGreater(bias_checks, 0)
        self.assertEqual(div_checks, 6 * 30 * 7)

    def test_fractional_theorem_independent_oracle_primes_up_to_5000(self) -> None:
        """Independent oracle of thm:fractional: x-th power residue densities on primes p <= 5,000 for x in {2,3,4}, b in {2,3,5}."""
        primes_5k = ceexp.primes_up_to(5_000)

        # 1. Brute-force subgroup oracle on p <= 500 without Euler's criterion:
        #    N_b^{(1/x)}(p) == 1/p  <==>  b mod p in {z^x mod p : 1 <= z < p}
        primes_500 = [p for p in primes_5k if p <= 500]
        for x in (2, 3, 4):
            for p in primes_500:
                if p % x != 1:
                    continue
                xth_power_subgroup = {pow(z, x, p) for z in range(1, p)}
                self.assertEqual(len(xth_power_subgroup), (p - 1) // x)
                for b in (2, 3, 5):
                    if b % p == 0:
                        continue
                    val = fractional_modular_residue(b, x, p)
                    self.assertEqual(val == Fraction(1, p), (b % p) in xth_power_subgroup)

        # 2. Full verification over all splitting primes p <= 5,000 for x in {2, 3, 4}, b in {2, 3, 5}
        for x in (2, 3, 4):
            split_primes = [p for p in primes_5k if p % x == 1]
            for b in (2, 3, 5):
                usable = [p for p in split_primes if b % p != 0]
                self.assertGreater(len(usable), 300)
                count_r_eq_1 = 0
                count_r_eq_pm1 = 0
                for p in usable:
                    val = fractional_modular_residue(b, x, p)
                    r = pow(b, (p - 1) // x, p)
                    self.assertEqual(val, Fraction(r, p))
                    self.assertEqual(pow(r, x, p), 1)
                    if r == 1:
                        count_r_eq_1 += 1
                    if r == p - 1:
                        count_r_eq_pm1 += 1
                    # Exact reflection laws from thm:fractional(3)
                    if x == 3 and r != 1:
                        self.assertEqual(
                            val + fractional_modular_residue(b * b, 3, p),
                            Fraction(p - 1, p),
                        )
                    if x == 4 and pow(b, (p - 1) // 2, p) == p - 1:
                        self.assertEqual(
                            val + fractional_modular_residue(b**3, 4, p),
                            Fraction(1),
                        )

                observed_density = count_r_eq_1 / len(usable)
                expected_density = 1.0 / x  # None of b in {2,3,5} is a square/cube/4th power in Z
                self.assertLess(
                    abs(observed_density - expected_density),
                    0.035,
                    f"Density mismatch at x={x}, b={b}: got {observed_density:.5f} vs {expected_density:.5f}",
                )
                if x == 4:
                    observed_neg1_density = count_r_eq_pm1 / len(usable)
                    self.assertLess(abs(observed_neg1_density - 0.25), 0.025)

    def test_partial_and_vectorial_residues(self) -> None:
        bases = (2, 3, 5)
        # Full vectorial
        vec = partial_modular_residue(bases, 7, mode="standard")
        self.assertEqual(vec, (Fraction(2, 7), Fraction(3, 7), Fraction(5, 7)))

        # Single-axis partial residue (axis 1 only)
        p1 = partial_modular_residue(bases, 7, active_axes=(1,), mode="standard")
        self.assertEqual(p1, (Fraction(0), Fraction(3, 7), Fraction(0)))

        # Multi-axis partial residue (axes 0 and 2) across all modes
        p_inv = partial_modular_residue(bases, 7, active_axes=(0, 2), mode="inverse")
        self.assertEqual(p_inv, (inverse_modular_residue(2, 7), Fraction(0), inverse_modular_residue(5, 7)))

        p_k = partial_modular_residue(bases, 15, active_axes=(0,), mode="kth_power", k=2)
        self.assertEqual(p_k, (kth_power_modular_residue(2, 2, 15), Fraction(0), Fraction(0)))

        p_half = partial_modular_residue(bases, 11, active_axes=(0, 1), mode="half")
        self.assertEqual(p_half, (half_modular_residue(2, 11), half_modular_residue(3, 11), Fraction(0)))

        p_frac = partial_modular_residue(bases, 13, active_axes=(2,), mode="fractional", x=3)
        self.assertEqual(p_frac, (Fraction(0), Fraction(0), fractional_modular_residue(5, 3, 13)))

    def test_full_product_lattice_iff_criterion(self) -> None:
        # Theorem 5(c): full product iff gcd(b_i, b_j) in {1, 2} for all i < j
        self.assertTrue(is_full_product_lattice((2, 3)))
        self.assertTrue(is_full_product_lattice((4, 6)))  # gcd(4, 6) = 2 -> FULL!
        self.assertTrue(is_full_product_lattice((2, 6, 10)))  # pairwise gcd = 2 -> FULL!
        self.assertFalse(is_full_product_lattice((6, 9)))  # gcd(6, 9) = 3 -> proper sublattice
        self.assertFalse(is_full_product_lattice((4, 8)))  # gcd(4, 8) = 4 -> proper sublattice
        self.assertFalse(is_full_product_lattice((2, 6, 9)))

    def test_hypercube_corner_rank_law(self) -> None:
        # Independent primes -> full rank d, 2^d corners
        rank, corners = hypercube_corner_rank((2, 3, 5))
        self.assertEqual(rank, 3)
        self.assertEqual(len(corners), 8)

        # (2, 3, 6): 6 = 2*3 -> rank 2, 4 corners with e_0 ^ e_1 == e_2
        rank2, corners2 = hypercube_corner_rank((2, 3, 6))
        self.assertEqual(rank2, 2)
        self.assertEqual(len(corners2), 4)
        for e0, e1, e2 in corners2:
            self.assertEqual(e0 ^ e1, e2)

        # Perfect square base 4 -> rank 0, 1 corner (0,)
        rank0, corners0 = hypercube_corner_rank((4,))
        self.assertEqual(rank0, 0)
        self.assertEqual(corners0, frozenset({(0,)}))

    def test_discriminant_bridge_papers_6_and_7(self) -> None:
        # Verify split and inert regimes across multiple traces C and primes p
        for C in (3, 4, 5, 7, 10):
            delta = C * C - 4
            for p in (5, 7, 11, 13, 17, 19, 23, 29):
                if delta % p == 0:
                    continue
                res = discriminant_bridge(C, p)
                self.assertIsInstance(res, DiscriminantBridgeResult)
                self.assertEqual(res.discriminant, delta)
                self.assertEqual(res.order_modulus, p - res.legendre_symbol)
                self.assertEqual(res.dickson_trace_mod_p, 2 % p)
                self.assertTrue(res.unit_power_is_one)
                if res.legendre_symbol == 1:
                    self.assertEqual(res.regime, "split")
                    self.assertEqual(res.half_modular_residue_value, Fraction(1, p))
                else:
                    self.assertEqual(res.regime, "inert")
                    self.assertEqual(res.half_modular_residue_value, Fraction(p - 1, p))

        # Ramified prime p | Delta raises ValueError (C=3 -> Delta=5, p=5)
        with self.assertRaises(ValueError):
            discriminant_bridge(3, 5)

    def test_legendre_bitstream_and_certification(self) -> None:
        # Byte-packed residue-table and general Euler paths match bit-by-bit
        # across edge lengths (non-multiples and multiples of 8)
        for n_len in (1, 7, 8, 9, 100, 257):
            odd_primes = ceexp.first_primes(n_len + 1)[1:]
            for b in (2, 3, 5, 10, 7):
                num, n_bits = legendre_bitstream(b, n_len)
                self.assertEqual(n_bits, n_len)
                expected = 0
                for p in odd_primes:
                    expected = (expected << 1) | (1 if (pow(b, p >> 1, p) << 1) > p else 0)
                self.assertEqual(num, expected, f"Mismatch for b={b}, n_len={n_len}")

        # Direct certification bridge via ceexp.certify_rational_interval
        cert = certify_legendre_constant(2, 120, algorithm="continued_fraction")
        ver = verify_certificate(cert, strict_maximal=True)
        self.assertTrue(ver.ok)
        self.assertEqual(ver.status, "OK")
        self.assertGreater(len(cert.terms), 10)

    def test_fractional_linear_residue_exact_fraction_and_float(self) -> None:
        # Exact Fraction avoids IEEE-754 float drift: 180 * 0.7 = 125.99999999999999 < 126!
        exact = fractional_linear_residue(181, base=2, alpha=Fraction(7, 10))
        self.assertIsInstance(exact, Fraction)
        self.assertEqual(exact, Fraction(pow(2, 126, 181), 181))
        drifted = fractional_linear_residue(181, base=2, alpha=0.7)
        self.assertEqual(drifted, Fraction(pow(2, 125, 181), 181))
        self.assertNotEqual(exact, drifted)

        # Compatibility with half_modular_residue and fractional_modular_residue on odd primes
        for p in (5, 7, 11, 13, 29, 31):
            for b in (2, 3, 5):
                if b % p == 0:
                    continue
                self.assertEqual(
                    fractional_linear_residue(p, b, Fraction(1, 2)),
                    half_modular_residue(b, p),
                )
                self.assertEqual(
                    fractional_linear_residue(p, b, Fraction(1, 3)),
                    fractional_modular_residue(b, 3, p),
                )
                self.assertEqual(fractional_linear_residue(p, b, Fraction(0)), Fraction(1, p))
                self.assertEqual(fractional_linear_residue(p, b, Fraction(1)), Fraction(1, p))

        # Exact rational probe 0.3982 = 1991/5000 (exp08)
        self.assertEqual(
            fractional_linear_residue(10007, 2, Fraction(1991, 5000)),
            Fraction(pow(2, (10006 * 1991) // 5000, 10007), 10007),
        )

    def test_power_residue_exact_perfect_powers_and_float(self) -> None:
        # Exact Fraction path handles perfect powers without IEEE-754 drift
        self.assertEqual(_power_exponent(10**6, Fraction(2, 3)), 10000)
        self.assertEqual(
            power_residue(10**6, base=3, alpha=Fraction(2, 3)),
            Fraction(pow(3, 10000, 10**6), 10**6),
        )
        self.assertEqual(_power_exponent(2**12, Fraction(3, 4)), 512)
        self.assertEqual(
            power_residue(2**12, base=3, alpha=Fraction(3, 4)),
            Fraction(pow(3, 512, 2**12), 2**12),
        )
        self.assertEqual(_power_exponent(3**6, Fraction(2, 3)), 81)
        self.assertEqual(
            power_residue(3**6, base=2, alpha=Fraction(2, 3)),
            Fraction(pow(2, 81, 3**6), 3**6),
        )
        self.assertEqual(_power_exponent(5**6, Fraction(1, 3)), 25)
        self.assertEqual(_power_exponent(10**6 - 1, Fraction(2, 3)), 9999)
        self.assertEqual(_power_exponent(10**6 + 1, Fraction(2, 3)), 10000)

        # Sweep across cubes (including the 37+ cases where float (k^3)^(2/3) underflows)
        for k in range(2, 120):
            self.assertEqual(_power_exponent(k**3, Fraction(2, 3)), k * k)
            self.assertEqual(_power_exponent(k**3 - 1, Fraction(2, 3)), k * k - 1)

        # Large exact Fraction power beyond float64 range (> 1e308)
        self.assertEqual(_power_exponent(10**200, Fraction(3, 2)), 10**300)

        # Exact integer & denominator-1 Fraction paths
        self.assertEqual(power_residue(9, base=2, alpha=Fraction(3, 2)), Fraction(pow(2, 27, 9), 9))
        self.assertEqual(power_residue(5, base=3, alpha=2), kth_power_modular_residue(3, 2, 5))
        self.assertEqual(power_residue(5, base=3, alpha=Fraction(2, 1)), kth_power_modular_residue(3, 2, 5))

        # Floating-point approximation cases
        self.assertEqual(power_residue(4, base=2, alpha=1.5), Fraction(0))
        self.assertEqual(power_residue(9, base=2, alpha=1.5), Fraction(pow(2, 27, 9), 9))
        self.assertEqual(power_residue(5, base=3, alpha=2.0), kth_power_modular_residue(3, 2, 5))
        self.assertEqual(power_residue(10, base=3, alpha=0.5), Fraction(pow(3, 3, 10), 10))
        # Demonstrate IEEE-754 float approximation differs from exact Fraction at 10**6, 2/3
        self.assertEqual(_power_exponent(10**6, 2 / 3), 9999)

    def test_bivariate_residue_diagonal_ridges_and_independence(self) -> None:
        # Dependent bases (2, 4): diagonal ridge alpha + 2*beta == 1 -> N_{2,4} == 1/p
        for p in (11, 31, 41, 61, 71, 101):
            self.assertEqual(
                bivariate_residue(p, 2, 4, Fraction(1, 5), Fraction(2, 5)),
                Fraction(1, p),
            )
            self.assertEqual(
                bivariate_residue(p, 2, 4, Fraction(3, 5), Fraction(1, 5)),
                Fraction(1, p),
            )
        for p in (7, 13, 19, 31, 37):
            self.assertEqual(
                bivariate_residue(p, 2, 4, Fraction(1, 3), Fraction(1, 3)),
                Fraction(1, p),
            )
        for p in (5, 13, 17, 29, 37):
            self.assertEqual(
                bivariate_residue(p, 2, 4, Fraction(1, 2), Fraction(1, 4)),
                Fraction(1, p),
            )

        # Independent bases (2, 3) do NOT collapse to 1/p on the (2,4) ridge
        self.assertEqual(
            bivariate_residue(11, 2, 3, Fraction(1, 5), Fraction(2, 5)),
            Fraction(5, 11),
        )
        # Marginal reduction when beta = 0
        for p in (7, 11, 13, 17):
            self.assertEqual(
                bivariate_residue(p, 3, 5, Fraction(1, 3), Fraction(0)),
                fractional_linear_residue(p, 3, Fraction(1, 3)),
            )

    def test_matrix_residue_gl2_fibonacci_split_vs_inert(self) -> None:
        fib_mat = (1, 1, 1, 0)
        split_primes = (11, 19, 29, 31, 41, 59, 61, 71, 79, 89, 101)
        inert_primes = (7, 13, 17, 23, 37, 43, 47, 53, 67, 73, 83)

        # Split primes (p = +-1 mod 5): F^{p-1} == I mod p
        for p in split_primes:
            res = matrix_residue_gl2(fib_mat, p, Fraction(1), use_p_plus_1=False)
            self.assertTrue(res["is_identity"], f"Split prime p={p} failed F^(p-1)==I")
            self.assertFalse(res["is_neg_identity"])
            self.assertEqual(res["matrix"], (1, 0, 0, 1))
            self.assertEqual(res["trace"], Fraction(2, p))
            self.assertEqual(res["det"], 1)
            self.assertEqual(res["exponent"], p - 1)

            # At alpha = 1/2: if p == 1 (mod 4), F^{(p-1)/2} == +-I; if p == 3 (mod 4), det == -1 and trace == 0
            half_res = matrix_residue_gl2(fib_mat, p, Fraction(1, 2), use_p_plus_1=False)
            if p % 4 == 1:
                self.assertTrue(half_res["is_identity"] or half_res["is_neg_identity"])
                self.assertEqual(half_res["det"], 1)
            else:
                self.assertFalse(half_res["is_identity"])
                self.assertFalse(half_res["is_neg_identity"])
                self.assertEqual(half_res["det"], p - 1)
                self.assertEqual(half_res["trace"], Fraction(0, p))

        # Inert primes (p = +-2 mod 5): F^{p-1} != I, while F^{p+1} == -I mod p
        for p in inert_primes:
            res_m1 = matrix_residue_gl2(fib_mat, p, Fraction(1), use_p_plus_1=False)
            self.assertFalse(res_m1["is_identity"])

            res_p1 = matrix_residue_gl2(fib_mat, p, Fraction(1), use_p_plus_1=True)
            self.assertTrue(res_p1["is_neg_identity"], f"Inert prime p={p} failed F^(p+1)==-I")
            self.assertFalse(res_p1["is_identity"])
            self.assertEqual(res_p1["matrix"], (p - 1, 0, 0, p - 1))
            self.assertEqual(res_p1["trace"], Fraction(p - 2, p))
            self.assertEqual(res_p1["det"], 1)
            self.assertEqual(res_p1["exponent"], p + 1)

        # Exponent 0 gives identity; p=2 has +I == -I in F_2
        res_zero = matrix_residue_gl2(fib_mat, 7, Fraction(0))
        self.assertTrue(res_zero["is_identity"])
        self.assertEqual(res_zero["exponent"], 0)
        res_p2 = matrix_residue_gl2(fib_mat, 2, Fraction(1), use_p_plus_1=True)
        self.assertTrue(res_p2["is_identity"])
        self.assertTrue(res_p2["is_neg_identity"])

    def test_iterated_inverse_residue(self) -> None:
        # Exact prime-chain orbits for base=2
        self.assertEqual(iterated_inverse_residue(5, base=2, steps=5), [Fraction(3, 5), Fraction(2, 3)])
        self.assertEqual(iterated_inverse_residue(7, base=2, steps=5), [Fraction(4, 7)])
        self.assertEqual(iterated_inverse_residue(13, base=2, steps=5), [Fraction(7, 13), Fraction(4, 7)])
        self.assertEqual(
            iterated_inverse_residue(73, base=2, steps=5),
            [Fraction(37, 73), Fraction(19, 37), Fraction(10, 19)],
        )
        # Step truncation
        self.assertEqual(
            iterated_inverse_residue(73, base=2, steps=2),
            [Fraction(37, 73), Fraction(19, 37)],
        )
        # Composite intermediate step (17 -> 9, inverse_modular_residue(2, 9) = 8/9 -> stops at 8)
        self.assertEqual(
            iterated_inverse_residue(17, base=2, steps=5),
            [Fraction(9, 17), Fraction(8, 9)],
        )
        # Base 3 orbit: 7 -> 5/7 -> 2/5 -> 1/2
        self.assertEqual(
            iterated_inverse_residue(7, base=3, steps=5),
            [Fraction(5, 7), Fraction(2, 5), Fraction(1, 2)],
        )
        # Every step matches inverse_modular_residue(base, cur)
        orbit = iterated_inverse_residue(73, base=5, steps=6)
        cur = 73
        for term in orbit:
            self.assertEqual(term, inverse_modular_residue(5, cur))
            cur = term.numerator

    def test_validation_errors(self) -> None:
        with self.assertRaises(TypeError):
            modular_residue_operator(True, 5)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            modular_residue_operator(1, 5)
        with self.assertRaises(ValueError):
            inverse_modular_residue(2, 4)
        with self.assertRaises(ValueError):
            partial_modular_residue((), 5)
        with self.assertRaises(ValueError):
            partial_modular_residue((2, 3), 5, active_axes=(2,))
        with self.assertRaises(ValueError):
            partial_modular_residue((2, 3), 5, mode="unknown")
        with self.assertRaises(ValueError):
            is_full_product_lattice(())
        with self.assertRaises(ValueError):
            hypercube_corner_rank(())
        # New experimental operators validation
        with self.assertRaises(ValueError):
            fractional_linear_residue(1, 2, Fraction(1, 2))
        with self.assertRaises(ValueError):
            fractional_linear_residue(7, 1, Fraction(1, 2))
        with self.assertRaises(ValueError):
            fractional_linear_residue(7, 2, Fraction(-1, 2))
        with self.assertRaises(ValueError):
            fractional_linear_residue(7, 2, 1.1)
        with self.assertRaises(ValueError):
            fractional_linear_residue(7, 2, float("nan"))
        with self.assertRaises(TypeError):
            fractional_linear_residue(7, 2, True)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            power_residue(1, 2, 1.5)
        with self.assertRaises(ValueError):
            power_residue(5, 1, 1.5)
        with self.assertRaises(ValueError):
            power_residue(5, 2, 0.0)
        with self.assertRaises(ValueError):
            power_residue(5, 2, float("inf"))
        with self.assertRaises(TypeError):
            power_residue(5, 2, False)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            bivariate_residue(1, 2, 3, Fraction(1, 2), Fraction(1, 2))
        with self.assertRaises(ValueError):
            bivariate_residue(7, 2, 3, Fraction(3, 2), Fraction(1, 2))
        with self.assertRaises(ValueError):
            bivariate_residue(7, 2, 3, Fraction(1, 2), -0.1)
        with self.assertRaises(ValueError):
            matrix_residue_gl2((1, 2, 3), 5)  # type: ignore[arg-type]
        with self.assertRaises(TypeError):
            matrix_residue_gl2("1234", 5)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            matrix_residue_gl2((2, 0, 0, 2), 4)
        with self.assertRaises(ValueError):
            matrix_residue_gl2((1, 1, 1, 0), 1)
        with self.assertRaises(ValueError):
            matrix_residue_gl2((1, 1, 1, 0), 5, Fraction(3, 2))
        with self.assertRaises(TypeError):
            matrix_residue_gl2((1, 1, 1, 0), 5, use_p_plus_1="yes")  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            iterated_inverse_residue(4, base=2, steps=5)
        with self.assertRaises(ValueError):
            iterated_inverse_residue(1, base=2, steps=5)
        with self.assertRaises(ValueError):
            iterated_inverse_residue(7, base=2, steps=0)


if __name__ == "__main__":
    unittest.main()
