"""Unit and mathematical-invariant tests for ceexp.experimental.modular_residues and ceexp.nicolian shim."""
from __future__ import annotations

from fractions import Fraction
import types
import unittest
import warnings

import ceexp
from ceexp import nicolian as nicolian_module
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
    def test_module_namespace_no_collision_and_clean_public_api(self) -> None:
        # `from ceexp import nicolian` resolves to the module, never the function
        self.assertIsInstance(nicolian_module, types.ModuleType)
        self.assertIs(ceexp.nicolian, nicolian_module)
        self.assertNotIn("nicolian", ceexp.__all__)

        # No `*_nicolian` (or any `"nicolian"`) name appears in top-level `ceexp.__all__`
        for exported_name in ceexp.__all__:
            self.assertNotIn("nicolian", exported_name.lower())

        # New experimental symbols and legacy aliases are kept out of top-level `ceexp.__all__`
        for exp_name in (
            "bivariate_nicolian",
            "bivariate_residue",
            "fractional_linear_nicolian",
            "fractional_linear_residue",
            "fractional_nicolian",
            "half_nicolian",
            "inverse_nicolian",
            "iterated_inverse_nicolian",
            "iterated_inverse_residue",
            "kth_power_nicolian",
            "lucas_sequence",
            "matrix_nicolian_gl2",
            "matrix_residue_gl2",
            "modular_residue_operator",
            "nth_root_chain",
            "partial_nicolian",
            "power_nicolian",
            "power_residue",
        ):
            self.assertNotIn(exp_name, ceexp.__all__)

        # Shim aliases wrap the non-eponymous experimental functions
        shim_pairs = [
            ("nicolian", modular_residue_operator),
            ("inverse_nicolian", inverse_modular_residue),
            ("kth_power_nicolian", kth_power_modular_residue),
            ("half_nicolian", half_modular_residue),
            ("fractional_nicolian", fractional_modular_residue),
            ("partial_nicolian", partial_modular_residue),
            ("fractional_linear_nicolian", fractional_linear_residue),
            ("power_nicolian", power_residue),
            ("bivariate_nicolian", bivariate_residue),
            ("matrix_nicolian_gl2", matrix_residue_gl2),
            ("iterated_inverse_nicolian", iterated_inverse_residue),
        ]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", DeprecationWarning)
            for alias_name, canonical_fn in shim_pairs:
                alias_fn = getattr(nicolian_module, alias_name)
                self.assertIs(getattr(alias_fn, "__wrapped__", alias_fn), canonical_fn)

    def test_deprecated_nicolian_aliases_emit_deprecation_warning(self) -> None:
        alias_samples: list[tuple[str, object, tuple[object, ...]]] = [
            ("inverse_nicolian", inverse_modular_residue, (2, 5)),
            ("kth_power_nicolian", kth_power_modular_residue, (2, 2, 5)),
            ("half_nicolian", half_modular_residue, (2, 5)),
            ("fractional_nicolian", fractional_modular_residue, (2, 3, 7)),
            ("partial_nicolian", partial_modular_residue, ((2, 3), 5)),
            ("fractional_linear_nicolian", fractional_linear_residue, (7, 2, Fraction(1, 2))),
            ("power_nicolian", power_residue, (9, 2, Fraction(3, 2))),
            ("bivariate_nicolian", bivariate_residue, (11, 2, 3, Fraction(1, 5), Fraction(2, 5))),
            ("matrix_nicolian_gl2", matrix_residue_gl2, ((1, 1, 1, 0), 11, Fraction(1))),
            ("iterated_inverse_nicolian", iterated_inverse_residue, (5, 2, 3)),
        ]

        # 1. Accessing legacy `*_nicolian` aliases from top-level `ceexp` emits DeprecationWarning
        for alias_name, canonical_fn, args in alias_samples:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                fn = getattr(ceexp, alias_name)
            dep_warnings = [w for w in caught if issubclass(w.category, DeprecationWarning)]
            self.assertGreaterEqual(len(dep_warnings), 1, f"Missing DeprecationWarning for ceexp.{alias_name}")
            msg = str(dep_warnings[0].message)
            self.assertIn("v2.0", msg)
            self.assertIn(f"ceexp.experimental.modular_residues.{canonical_fn.__name__}", msg)  # type: ignore[attr-defined]
            self.assertIs(fn, canonical_fn)
            self.assertEqual(fn(*args), canonical_fn(*args))  # type: ignore[operator]

        # 2. Accessing AND calling legacy aliases from `ceexp.nicolian` both emit DeprecationWarning
        shim_samples = [("nicolian", modular_residue_operator, (2, 5)), *alias_samples]
        for alias_name, canonical_fn, args in shim_samples:
            with warnings.catch_warnings(record=True) as access_caught:
                warnings.simplefilter("always")
                shim_fn = getattr(nicolian_module, alias_name)
            access_deps = [w for w in access_caught if issubclass(w.category, DeprecationWarning)]
            self.assertGreaterEqual(
                len(access_deps), 1, f"Missing access DeprecationWarning for ceexp.nicolian.{alias_name}"
            )
            self.assertIn("v2.0", str(access_deps[0].message))
            self.assertIn(
                f"ceexp.experimental.modular_residues.{canonical_fn.__name__}",  # type: ignore[attr-defined]
                str(access_deps[0].message),
            )

            with warnings.catch_warnings(record=True) as call_caught:
                warnings.simplefilter("always")
                got = shim_fn(*args)
            call_deps = [w for w in call_caught if issubclass(w.category, DeprecationWarning)]
            self.assertGreaterEqual(
                len(call_deps), 1, f"Missing call DeprecationWarning for ceexp.nicolian.{alias_name}"
            )
            self.assertIn("v2.0", str(call_deps[0].message))
            self.assertEqual(got, canonical_fn(*args))  # type: ignore[operator]

        # 3. `from ceexp import ...` and `from ceexp.nicolian import ...` emit DeprecationWarning
        for stmt in (
            "from ceexp import inverse_nicolian",
            "from ceexp.nicolian import half_nicolian",
        ):
            with warnings.catch_warnings(record=True) as import_caught:
                warnings.simplefilter("always")
                exec(stmt, {})
            import_deps = [w for w in import_caught if issubclass(w.category, DeprecationWarning)]
            self.assertGreaterEqual(len(import_deps), 1, f"Missing DeprecationWarning for `{stmt}`")
            self.assertIn("v2.0", str(import_deps[0].message))

        # 4. Unknown attributes still raise AttributeError
        with self.assertRaises(AttributeError):
            getattr(ceexp, "nonexistent_nicolian_symbol")
        with self.assertRaises(AttributeError):
            getattr(nicolian_module, "nonexistent_nicolian_symbol")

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
                    self.assertEqual(res.half_nicolian_value, Fraction(1, p))
                else:
                    self.assertEqual(res.regime, "inert")
                    self.assertEqual(res.half_nicolian_value, Fraction(p - 1, p))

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
