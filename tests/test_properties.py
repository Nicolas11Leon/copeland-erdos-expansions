"""Randomized property-based tests for ceexp invariants and thread safety."""

import decimal
import math
import os
import random
import sys
import unittest
from fractions import Fraction
from math import isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import ceexp  # noqa: E402
from ceexp import _backend, benchmark, verify  # noqa: E402
from ceexp.experimental.modular_residues import (  # noqa: E402
    _power_exponent,
    bivariate_residue,
    modular_residue_operator,
)
from ceexp.residue import _prime_factors  # noqa: E402

try:
    from hypothesis import given, settings, strategies as st

    HAS_HYPOTHESIS = True
except ImportError:  # pragma: no cover - optional dev dependency
    HAS_HYPOTHESIS = False


class TestProperties(unittest.TestCase):
    def test_no_global_decimal_or_int_limit_side_effects(self) -> None:
        orig_prec = decimal.getcontext().prec
        orig_max_digits = sys.get_int_max_str_digits()

        digits = ceexp.copeland_erdos_digits(400)
        verify.engel_decimal(digits, 15)
        verify.pierce_decimal(digits, 15)
        self.assertEqual(decimal.getcontext().prec, orig_prec)

        # Round-trip a 10,000-digit random integer without mutating global limit.
        rng = random.Random(12345)
        big_str = str(rng.randrange(1, 10)) + "".join(
            str(rng.randrange(10)) for _ in range(9999)
        )
        parsed = ceexp.int_from_digits(big_str)
        self.assertEqual(ceexp.int_to_digits(parsed), big_str)
        self.assertEqual(sys.get_int_max_str_digits(), orig_max_digits)

        # Benchmark must also leave sys.get_int_max_str_digits untouched.
        benchmark.run_benchmark(
            n_digits=5000,
            decimal_precs=(50,),
            trunc_digits=(500,),
            modes=("engel",),
        )
        self.assertEqual(sys.get_int_max_str_digits(), orig_max_digits)

    def test_interval_certificate_property_random_reals(self) -> None:
        rng = random.Random(2026)
        expansions = (
            ceexp.engel,
            ceexp.pierce,
            ceexp.luroth,
            ceexp.continued_fraction,
        )
        for _ in range(15):
            prefix = "".join(str(rng.randrange(10)) for _ in range(250))
            if set(prefix) <= {"0"}:
                continue
            interior = prefix + "".join(str(rng.randrange(10)) for _ in range(80))
            for exp_fn in expansions:
                cert = ceexp.certified_interval(exp_fn, prefix)
                if not cert:
                    continue
                inner_terms = ceexp.certified_interval(exp_fn, interior)
                self.assertEqual(inner_terms[: len(cert)], cert)

    def test_luroth_external_reference_and_reconstruction(self) -> None:
        # 2/5 = 0.4 has the exact periodic Luroth expansion [3, 3, 3, ...].
        self.assertEqual(ceexp.luroth(2 * 10**60, 5 * 10**60)[:10], [3] * 10)

        # Reconstruct sqrt(2) - 1 from its certified Luroth terms and verify digits.
        K = 200
        sqrt2_m1 = ceexp.int_to_digits(isqrt(2 * 10 ** (2 * K)) - 10**K).zfill(K)
        terms = ceexp.certified_interval(ceexp.luroth, sqrt2_m1)
        self.assertGreater(len(terms), 80)
        val = Fraction(0)
        prefix_prod = 1
        for a in terms[:40]:
            val += Fraction(1, a * prefix_prod)
            prefix_prod *= a * (a - 1)
        recon_digits = ceexp.int_to_digits((val.numerator * 10**40) // val.denominator).zfill(40)
        self.assertEqual(recon_digits[:35], sqrt2_m1[:35])

    def test_series_u_exact_property_and_alias(self) -> None:
        # Exact mathematical identity check (zero fixed-point drift):
        # block [(4, 1)] in base 10 -> T_1 = 2/5, a_1 = 3, u_1 = 9*(2/5 - 1/3) = 3/5 exactly.
        single = ceexp.blockwise_series([(4, 1)], base=10, carry="ceil")
        self.assertEqual(single[0].denominator, 3)
        self.assertEqual(single[0].u_exact, Fraction(3, 5))
        # Exact-power degenerate case in carry="none": B_k = 1 in base 10 -> a_k = 10^k, u_k = 0
        ones = ceexp.blockwise_series([(1, 1)] * 12, base=10, carry="none")
        for idx, term in enumerate(ones, 1):
            self.assertEqual(term.denominator, 10**idx)
            self.assertEqual(term.u_exact, Fraction(0))
        for rule in ("prime", "digit", "mod_base", "digital_root"):
            for carry in ("ceil", "signed", "none"):
                s1 = ceexp.prime_blockwise_series(15, rule=rule, base=10, carry=carry)
                s2 = ceexp.nico_leon_series(15, rule=rule, base=10, carry=carry)
                self.assertEqual(s1, s2)
                for term in s1:
                    a = abs(term.denominator)
                    self.assertGreaterEqual(term.u_exact, 0)
                    # Proven bound from Prop 6: u_k < a / (a - 1) for a >= 2.
                    if a >= 2:
                        self.assertLess(term.u_exact, Fraction(a, a - 1))
                    self.assertAlmostEqual(float(term.u_exact), term.u, places=8)

    def test_multiplicative_order_large_primes_exact_minimality(self) -> None:
        # 60_013_200_343 - 1 = 2 * 3 * 100003 * 100019 (forces Pollard's rho split).
        for p in (60_013_200_343, 1_000_000_000_039, 100_000_000_000_031):
            ord_10 = ceexp.multiplicative_order(10, p)
            self.assertEqual((p - 1) % ord_10, 0)
            self.assertEqual(pow(10, ord_10, p), 1)
            for q in _prime_factors(ord_10):
                self.assertNotEqual(pow(10, ord_10 // q, p), 1)

    def test_input_validation_rejects_invalid_domains(self) -> None:
        with self.assertRaises(ValueError):
            ceexp.digits_in_base(5, base=1)
        with self.assertRaises(ValueError):
            ceexp.digits_in_base(0, base=10)
        with self.assertRaises(ValueError):
            ceexp.prime_blockwise_series(5, base=1)
        with self.assertRaises(ValueError):
            ceexp.multiplicative_order(10, 10)
        with self.assertRaises(ValueError):
            ceexp.multiplicative_order(2, 15)
        with self.assertRaises(ValueError):
            ceexp.legendre(10, 2)
        with self.assertRaises(ValueError):
            ceexp.legendre(10, 15)
        with self.assertRaises(ValueError):
            ceexp.certified_interval(ceexp.luroth, "23571113", max_terms=-1)
        with self.assertRaises(ValueError):
            ceexp.engel(2, 10, max_terms=-1)

    def test_max_terms_none_default_no_silent_truncation(self) -> None:
        digits = ceexp.copeland_erdos_digits(500)
        for fn in (ceexp.engel, ceexp.pierce, ceexp.luroth, ceexp.continued_fraction):
            full = ceexp.certified_interval(fn, digits)
            capped = ceexp.certified_interval(fn, digits, max_terms=5)
            self.assertEqual(len(capped), 5)
            self.assertEqual(full[:5], capped)
            self.assertGreater(len(full), 5)
            self.assertEqual(ceexp.certified_interval(fn, digits, max_terms=0), [])

    def test_signed_carry_exact_zero_residual_omits_spurious_term(self) -> None:
        # 1/3 + 1/96 = 11/32 = 0.34375; the third block completes 0.34375 with
        # exact residual 0, so no spurious third denominator may be emitted.
        terms = ceexp.blockwise_series([(3, 1), (437, 3), (5, 1)], base=10, carry="signed")
        self.assertEqual([t.denominator for t in terms], [3, 96])
        self.assertEqual(terms[0].u_exact, Fraction(3, 10))
        self.assertEqual(terms[1].u_exact, Fraction(96 * 96, 20000))
        # Adding a fourth nonzero block after exact zero residual resumes cleanly.
        terms4 = ceexp.blockwise_series([(3, 1), (437, 3), (5, 1), (1, 1)], base=10, carry="signed")
        self.assertEqual([t.denominator for t in terms4], [3, 96, 10**6])
        self.assertEqual(terms4[2].u_exact, Fraction(0))

    def test_blockwise_series_input_validation(self) -> None:
        with self.assertRaises(ValueError):
            ceexp.blockwise_series([(1, 1)], base=1)
        with self.assertRaises(ValueError):
            ceexp.blockwise_series([(8, 1)], base=3, carry="signed")
        with self.assertRaises(ValueError):
            ceexp.blockwise_series([(8, 1)], base=3, carry="ceil")
        with self.assertRaises(ValueError):
            ceexp.blockwise_series([(-1, 1)], base=10)
        with self.assertRaises(ValueError):
            ceexp.blockwise_series([(0, 0)], base=10)
        for bad_base in (0, 1, -2):
            with self.assertRaises(ValueError):
                ceexp.blocks([2, 3], "mod_base", base=bad_base)
            with self.assertRaises(ValueError):
                ceexp.prime_blockwise_series(1, rule="mod_base", base=bad_base)
            with self.assertRaises(ValueError):
                ceexp.nico_leon_series(1, rule="mod_base", base=bad_base)

    def test_blockwise_series_differential_exact_oracle(self) -> None:
        import random

        def exact_oracle(
            blks: list[tuple[int, int]], base: int, carry: str
        ) -> list[tuple[int, Fraction]]:
            target = Fraction(0)
            acc = Fraction(0)
            pos = 0
            out: list[tuple[int, Fraction]] = []
            for value, ndig in blks:
                pos += ndig
                if value == 0:
                    continue
                b_pos = base**pos
                block_frac = Fraction(value, b_pos)
                target += block_frac
                if carry == "none":
                    a = (2 * b_pos + value) // (2 * value)
                    err = abs(block_frac - Fraction(1, a))
                    out.append((a, Fraction(a * a) * err))
                    continue
                x = target - acc
                if carry == "ceil":
                    if x <= 0:
                        continue
                    a = -(-x.denominator // x.numerator)
                    sign = 1
                else:
                    if x == 0:
                        continue
                    sign = 1 if x > 0 else -1
                    ax = abs(x)
                    a = (2 * ax.denominator + ax.numerator) // (2 * ax.numerator)
                acc += Fraction(sign, a)
                out.append((sign * a, Fraction(a * a) * abs(target - acc)))
            return out

        rng = random.Random(20261202)
        for base in (2, 3, 5, 7, 10, 16):
            for _ in range(35):
                n_blks = rng.randint(1, 7)
                blks = []
                for _ in range(n_blks):
                    ndig = rng.randint(1, 3)
                    val = 0 if rng.random() < 0.15 else rng.randrange(base**ndig)
                    blks.append((val, ndig))
                for carry in ("ceil", "signed", "none"):
                    got = ceexp.blockwise_series(blks, base=base, carry=carry)
                    exp = exact_oracle(blks, base, carry)
                    self.assertEqual(
                        [(t.denominator, t.u_exact) for t in got],
                        exp,
                        f"mismatch for base={base} carry={carry} blks={blks}",
                    )
        # Explicit negative-residual signed case (overshoot followed by smaller block)
        neg_blks = [(4, 1), (1, 2), (2, 1)]
        for carry in ("ceil", "signed"):
            got = ceexp.blockwise_series(neg_blks, base=10, carry=carry)
            self.assertEqual(
                [(t.denominator, t.u_exact) for t in got],
                exact_oracle(neg_blks, 10, carry),
            )

    def test_luroth_endpoint_one_and_reconstruction(self) -> None:
        import tempfile
        from pathlib import Path
        from ceexp.expansions import _certified_single_pass_reference
        from ceexp.verify import reconstruct_luroth, verify_bfile

        terms = ceexp.luroth(10**60, 10**60, max_terms=4)
        self.assertEqual(terms, [2, 2, 2, 2])
        self.assertEqual(reconstruct_luroth(terms, 4), "9375")
        # Upper endpoint x = 1 in I_2 = [1/2, 1]: [0.99, 1.0] certifies six 2's
        self.assertEqual(ceexp.certified_interval(ceexp.luroth, "99"), [2, 2, 2, 2, 2, 2])
        self.assertEqual(_certified_single_pass_reference("luroth", "99"), [2, 2, 2, 2, 2, 2])
        self.assertEqual(
            ceexp.certified_base_interval(ceexp.luroth, [1, 1, 1], base=2), [2, 2, 2]
        )
        # End-to-end verify_bfile on the 6 certified terms for "99"
        with tempfile.TemporaryDirectory() as td:
            bf = Path(td) / "b_luroth_99.txt"
            bf.write_text("\n".join(f"{i} 2" for i in range(1, 7)) + "\n", encoding="utf-8")
            res = verify_bfile(bf, ceexp.luroth, "99")
            self.assertEqual(res.status, "OK")
            self.assertTrue(res.ok)
        # All-base prime non-sparsity base cases (Paper 1 Lemma 14): b = 2..15
        ps = ceexp.first_primes(6)
        for b in range(2, 16):
            blks = ceexp.blocks(ps, "prime", b)
            s_terms = ceexp.blockwise_series(blks, base=b, carry="ceil")
            d4 = sum(nd for _, nd in blks[:4])
            a3 = s_terms[2].denominator
            e3 = s_terms[2].u_exact / (a3 * a3)
            h4 = Fraction(ps[3], b**d4)
            c4 = Fraction(4 * b * (ps[3] ** 2), b**d4)
            self.assertLess(e3, h4)
            self.assertLessEqual(c4, Fraction(49, 128))

    def test_luroth_long_unit_endpoint_intervals(self) -> None:
        from ceexp.expansions import _certified_single_pass_reference

        # Intervals of the form [1 - b^-N, 1] must not lose the final 2 to outward bit-pruning.
        for n_ones in (1, 16, 128, 255, 256, 257, 512):
            got = ceexp.certified_base_interval(ceexp.luroth, [1] * n_ones, base=2)
            self.assertEqual(got, [2] * n_ones)
        self.assertEqual(
            ceexp.certified_base_interval(ceexp.luroth, [1] * 256, base=2, max_terms=100),
            [2] * 100,
        )
        # Base 10: [1 - 10^-N, 1] shares floor(N * log2(10)) twos.
        for n_nines, expected in ((2, 6), (100, 332), (300, 996)):
            digits = "9" * n_nines
            self.assertEqual(ceexp.certified_interval(ceexp.luroth, digits), [2] * expected)
            self.assertEqual(
                _certified_single_pass_reference("luroth", digits),
                [2] * expected,
            )

    def test_reconstruct_decimal_boundary_exactness(self) -> None:
        from ceexp.verify import reconstruct, reconstruct_luroth

        # Canonical Pierce boundary regression: 1/2 - 1/(2*10^40) = 0.4999...95
        self.assertEqual(reconstruct([2, 10**40], True, 4), "4999")
        self.assertEqual(reconstruct([2, 10**1000], True, 4), "4999")
        self.assertEqual(reconstruct([2, 10**40], False, 4), "5000")
        self.assertEqual(reconstruct([2], True, 4), "5000")
        self.assertEqual(reconstruct([2, 4], True, 4), "3750")

        # Seeded differential battery against exact Fraction on decimal boundaries
        rng = random.Random(20261203)
        for _ in range(150):
            a1 = rng.choice([2, 4, 5, 8, 10, 16, 20, 25, 50, 100])
            k = rng.randint(2, 5)
            terms = [a1]
            for _j in range(k - 1):
                terms.append(terms[-1] + rng.choice([1, 2, 5, 10**10, 10**35, 10**45]))
            nd = rng.choice([1, 2, 4, 8, 16])
            for alt in (True, False):
                sign = -1 if alt else 1
                val = Fraction(1, 1)
                for a in reversed(terms[1:]):
                    val = 1 + sign * (val / a)
                val /= terms[0]
                expected = str((val.numerator * (10**nd)) // val.denominator).zfill(nd)[:nd]
                self.assertEqual(reconstruct(terms, alt, nd), expected)
            # Luroth boundary check
            l_terms = [rng.choice([2, 3, 5, 10, 10**35]) for _j in range(rng.randint(1, 4))]
            l_val = Fraction(0, 1)
            for a in reversed(l_terms):
                l_val = (1 + l_val / (a - 1)) / a
            l_expected = str((l_val.numerator * (10**nd)) // l_val.denominator).zfill(nd)[:nd]
            self.assertEqual(reconstruct_luroth(l_terms, nd), l_expected)

    def test_multiplicative_order_and_decimal_helpers_regressions(self) -> None:
        from ceexp.residue import _is_prime_mr, legendre, multiplicative_order
        from ceexp.verify import engel_decimal, pierce_decimal

        # 79-bit Sorenson-Webster 12-base Miller-Rabin pseudoprime must be rejected by BPSW.
        sw12 = 318665857834031151167461
        self.assertFalse(_is_prime_mr(sw12))
        with self.assertRaises(ValueError):
            legendre(41, sw12)

        # Exact multiplicative order for prime p with sw12 | (p - 1).
        p = 34415912646075364326085789
        a = 18313114726912660933513424
        self.assertTrue(_is_prime_mr(p))
        self.assertEqual(multiplicative_order(a, p), 399165290221)

        # Terminating decimal inputs must not raise DivisionByZero in engel_decimal / pierce_decimal.
        self.assertEqual(engel_decimal("5", 4), [2])
        self.assertEqual(pierce_decimal("5", 4), [2])
        for k in range(1, 100):
            s = f"{k:02d}"
            self.assertGreaterEqual(len(engel_decimal(s, 20)), 1)
            self.assertGreaterEqual(len(pierce_decimal(s, 20)), 1)

    def test_digit_validation_and_int_max_str_digits_640(self) -> None:
        import subprocess
        import sys
        from pathlib import Path

        # Strict ASCII decimal digit validation prevents silent interval shifts.
        self.assertEqual(ceexp.certified_interval(ceexp.engel, "235711", max_terms=1), [5])
        for bad in ("235711\n", " 235711", "235711 ", "235_711", "+235711", "-235711"):
            with self.assertRaises(ValueError):
                ceexp.int_from_digits(bad)
            with self.assertRaises(ValueError):
                ceexp.certified_interval(ceexp.engel, bad, max_terms=1)

        # Subprocess with Python's minimum allowed int_max_str_digits=640.
        src_dir = str(Path(__file__).resolve().parents[1] / "src")
        env = dict(os.environ)
        env["PYTHONPATH"] = src_dir + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
        code = (
            "import ceexp; "
            "assert ceexp.int_from_digits('9' * 641) == 10**641 - 1; "
            "assert ceexp.int_to_digits(10**640) == '1' + '0' * 640; "
            "assert ceexp.certified_interval(ceexp.luroth, '2' * 641) == [5, 3, 2]"
        )
        proc = subprocess.run(
            [sys.executable, "-X", "int_max_str_digits=640", "-c", code],
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)

    def test_prime_block_exact_common_prefix_formula(self) -> None:
        """Verify Paper 1 Proposition (exact common-prefix length) across bases 2..16 and 210."""
        ps = ceexp.first_primes(18)
        branch_counts = {"exact_zero": 0, "pk_eq_b": 0, "ordinary": 0}
        for b in (*range(2, 17), 210):
            blks = ceexp.blocks(ps, "prime", b)
            terms = ceexp.blockwise_series(blks, base=b, carry="ceil")
            # Build exact base-b digits of CE_b for first 18 primes
            ce_digits: list[int] = []
            for p_val, nd in blks:
                buf = []
                tmp = p_val
                for _ in range(nd):
                    buf.append(tmp % b)
                    tmp //= b
                ce_digits.extend(reversed(buf))
            d_cum = 0
            s_exact = Fraction(0, 1)
            for idx, ((p_val, nd), t) in enumerate(zip(blks, terms), start=1):
                d_cum += nd
                s_exact += Fraction(1, t.denominator)
                if idx < 4:
                    continue
                # Extract first d_cum + 1 base-b digits of s_exact
                num, den = s_exact.numerator, s_exact.denominator
                s_digs: list[int] = []
                rem = num
                for _ in range(d_cum + 1):
                    rem *= b
                    q, rem = divmod(rem, den)
                    s_digs.append(q)
                pref = 0
                while pref < len(s_digs) and pref < len(ce_digits) and s_digs[pref] == ce_digits[pref]:
                    pref += 1
                if t.u_exact == 0:
                    expected = d_cum
                    branch_counts["exact_zero"] += 1
                elif p_val == b:
                    expected = d_cum - 2
                    branch_counts["pk_eq_b"] += 1
                else:
                    expected = d_cum - 1
                    branch_counts["ordinary"] += 1
                self.assertEqual(pref, expected, msg=f"base={b}, k={idx}, p_k={p_val}")
        for name, cnt in branch_counts.items():
            self.assertGreater(cnt, 0, msg=f"Branch {name!r} was not exercised")

    def test_cli_verify_rejects_malformed_digits_file(self) -> None:
        """CLI verify must reject scientific notation, signs, or letters instead of returning OK."""
        import io
        import tempfile
        from contextlib import redirect_stderr, redirect_stdout
        from pathlib import Path
        from ceexp.cli import main as cli_main

        with tempfile.TemporaryDirectory() as tmp:
            bfile = Path(tmp) / "engel.txt"
            bfile.write_text("1 5\n", encoding="utf-8")
            for bad_content in ("0.235711e-2\n", "-0.235711\n", "0.23x5711\n", "0.23.5711\n"):
                dfile = Path(tmp) / "digits.txt"
                dfile.write_text(bad_content, encoding="utf-8")
                out, err = io.StringIO(), io.StringIO()
                with redirect_stdout(out), redirect_stderr(err):
                    rc = cli_main(
                        [
                            "verify",
                            "--bfile",
                            str(bfile),
                            "--expansion",
                            "engel",
                            "--digits-file",
                            str(dfile),
                        ]
                    )
                self.assertNotEqual(rc, 0, msg=f"Expected non-zero exit for {bad_content!r}")
                self.assertNotIn("OK", out.getvalue())

            # Valid plain decimal file still certifies cleanly.
            ok_file = Path(tmp) / "ok.txt"
            ok_file.write_text("0.235711\n", encoding="utf-8")
            out, err = io.StringIO(), io.StringIO()
            with redirect_stdout(out), redirect_stderr(err):
                rc = cli_main(
                    [
                        "verify",
                        "--bfile",
                        str(bfile),
                        "--expansion",
                        "engel",
                        "--digits-file",
                        str(ok_file),
                    ]
                )
            self.assertEqual(rc, 0, msg=err.getvalue())
            self.assertIn("OK", out.getvalue())

    def test_cli_invalid_utf8_returns_exit_code_3(self) -> None:
        """Invalid UTF-8 in --digits-file or --bfile must return exit code 3 (not 1)."""
        import io
        import tempfile
        from contextlib import redirect_stderr, redirect_stdout
        from pathlib import Path
        from ceexp.cli import main as cli_main

        with tempfile.TemporaryDirectory() as tmp:
            ok_bfile = Path(tmp) / "ok.txt"
            ok_bfile.write_text("1 5\n", encoding="utf-8")
            bad_utf8 = Path(tmp) / "bad_utf8.bin"
            bad_utf8.write_bytes(b"0.235711\xff\n")

            out, err = io.StringIO(), io.StringIO()
            with redirect_stdout(out), redirect_stderr(err):
                rc1 = cli_main(
                    [
                        "verify",
                        "--bfile",
                        str(ok_bfile),
                        "--expansion",
                        "engel",
                        "--digits-file",
                        str(bad_utf8),
                    ]
                )
            self.assertEqual(rc1, 3)

            ok_digits = Path(tmp) / "digits.txt"
            ok_digits.write_text("0.235711\n", encoding="utf-8")
            out, err = io.StringIO(), io.StringIO()
            with redirect_stdout(out), redirect_stderr(err):
                rc2 = cli_main(
                    [
                        "verify",
                        "--bfile",
                        str(bad_utf8),
                        "--expansion",
                        "engel",
                        "--digits-file",
                        str(ok_digits),
                    ]
                )
            self.assertEqual(rc2, 3)

    def test_certified_interval_prefix_doubling_exact_match(self) -> None:
        """Prefix-doubling fast-path for max_terms must match full certification identically."""
        digs = ceexp.copeland_erdos_digits(5000)
        for fn in (ceexp.engel, ceexp.pierce, ceexp.luroth, ceexp.continued_fraction):
            full = ceexp.certified_interval(fn, digs)
            for k in (1, 20, 100):
                got = ceexp.certified_interval(fn, digs, max_terms=k)
                self.assertEqual(got, full[:k])
        zdigs = "0" * 80 + "2357111317192329313741434753596167717379838997"
        self.assertEqual(
            ceexp.certified_interval(ceexp.engel, zdigs, max_terms=2),
            ceexp.certified_interval(ceexp.engel, zdigs)[:2],
        )

    def test_power_of_two_boundary_lengths_and_fast_ce_generator(self) -> None:
        """Verify 2^k-1, 2^k, 2^k+1 lengths (short + PARTIAL) and bytearray copeland_erdos_digits."""
        # Fast bytearray decimal generator matches general concatenation_digits identically.
        fast_str = ceexp.copeland_erdos_digits(5000)
        ref_str = "".join(map(str, ceexp.concatenation_digits(5000, 10)))
        self.assertEqual(fast_str, ref_str)
        # Power-of-two boundary lengths around 1024 and 4096 (short query and 1-over-limit).
        for n_len in (1023, 1024, 1025, 4095, 4096, 4097):
            sub = fast_str[:n_len]
            for fn in (ceexp.engel, ceexp.pierce):
                full = ceexp.certified_interval(fn, sub)
                self.assertEqual(ceexp.certified_interval(fn, sub, max_terms=20), full[:20])
                self.assertEqual(ceexp.certified_interval(fn, sub, max_terms=len(full) + 1), full)


def _exact_cf_oracle(p: int, q: int) -> list[int]:
    out: list[int] = []
    n, d = p, q
    while d > 0:
        a, r = divmod(n, d)
        out.append(a)
        if r == 0:
            break
        n, d = d, r
    return out


def _exact_engel_oracle(p: int, q: int) -> list[int]:
    out: list[int] = []
    n = p
    while n > 0:
        a = (q + n - 1) // n
        out.append(a)
        n = a * n - q
    return out


def _exact_pierce_oracle(p: int, q: int) -> list[int]:
    out: list[int] = []
    n = p
    while n > 0:
        b = q // n
        out.append(b)
        n = q - b * n
    return out


def _exact_greedy_oracle(p: int, q: int, cap: int = 64) -> list[int]:
    out: list[int] = []
    n, d = p, q
    while n > 0 and len(out) < cap:
        g = (d + n - 1) // n
        out.append(g)
        n, d = n * g - d, d * g
    return out


def _exact_luroth_oracle(p: int, q: int, steps: int = 16) -> list[int]:
    out: list[int] = []
    x = Fraction(p, q)
    for _ in range(steps):
        if x <= 0:
            break
        if x == 1:
            a = 2
        else:
            a = (x.denominator + x.numerator - 1) // x.numerator
        out.append(a)
        x = (a - 1) * (a * x - 1)
    return out


if HAS_HYPOTHESIS:
    _SMALL_PRIMES = [
        p for p in range(3, 250) if all(p % d != 0 for d in range(2, isqrt(p) + 1))
    ]

    class TestHypothesisProperties(unittest.TestCase):
        @given(
            q=st.integers(min_value=2, max_value=200),
            data=st.data(),
        )
        @settings(max_examples=50, deadline=None)
        def test_property_point_interval_five_maps_exact_and_reconstruct(
            self, q: int, data: st.DataObject
        ) -> None:
            p = data.draw(st.integers(min_value=1, max_value=q - 1))
            g = math.gcd(p, q)
            p_red, q_red = p // g, q // g
            x = Fraction(p_red, q_red)

            # 1. Continued fraction
            cf_cert = ceexp.certify_rational_interval("continued_fraction", x, x)
            self.assertEqual(list(cf_cert.terms), _exact_cf_oracle(p_red, q_red))
            self.assertTrue(ceexp.verify_certificate(cf_cert, strict_maximal=True).ok)
            cf_val = Fraction(cf_cert.terms[-1], 1)
            for a in reversed(cf_cert.terms[:-1]):
                cf_val = a + Fraction(1, 1) / cf_val
            self.assertEqual(cf_val, x)

            # 2. Engel
            en_cert = ceexp.certify_rational_interval("engel", x, x)
            self.assertEqual(list(en_cert.terms), _exact_engel_oracle(p_red, q_red))
            self.assertTrue(ceexp.verify_certificate(en_cert, strict_maximal=True).ok)
            en_val = Fraction(0)
            prod = 1
            for a in en_cert.terms:
                prod *= a
                en_val += Fraction(1, prod)
            self.assertEqual(en_val, x)

            # 3. Pierce
            pi_cert = ceexp.certify_rational_interval("pierce", x, x)
            self.assertEqual(list(pi_cert.terms), _exact_pierce_oracle(p_red, q_red))
            self.assertTrue(ceexp.verify_certificate(pi_cert, strict_maximal=True).ok)
            pi_val = Fraction(0)
            prod = 1
            for idx, b in enumerate(pi_cert.terms):
                prod *= b
                pi_val += Fraction((-1) ** idx, prod)
            self.assertEqual(pi_val, x)

            # 4. Luroth (finite prefix since rational expansions are eventually periodic)
            lu_steps = 16
            lu_cert = ceexp.certify_rational_interval("luroth", x, x, max_terms=lu_steps)
            self.assertEqual(list(lu_cert.terms), _exact_luroth_oracle(p_red, q_red, lu_steps))
            self.assertTrue(ceexp.verify_certificate(lu_cert, strict_maximal=True).ok)
            lu_sum = Fraction(0)
            prefix_prod = 1
            for a in lu_cert.terms:
                lu_sum += Fraction(1, a * prefix_prod)
                prefix_prod *= a * (a - 1)
            if len(lu_cert.terms) < lu_steps:
                self.assertEqual(lu_sum, x)
            else:
                self.assertLessEqual(lu_sum, x)
                self.assertLessEqual(x, lu_sum + Fraction(1, prefix_prod))

            # 5. Greedy Egyptian
            gr_cert = ceexp.certify_rational_interval("greedy_egyptian", x, x)
            self.assertEqual(list(gr_cert.terms), _exact_greedy_oracle(p_red, q_red, cap=64))
            self.assertTrue(ceexp.verify_certificate(gr_cert, strict_maximal=True).ok)
            gr_val = sum((Fraction(1, denom) for denom in gr_cert.terms), Fraction(0))
            if len(gr_cert.terms) < 64:
                self.assertEqual(gr_val, x)
            else:
                self.assertLessEqual(gr_val, x)
                self.assertLess(x - gr_val, Fraction(1, gr_cert.terms[-1]))

        @given(
            n=st.integers(min_value=2, max_value=10**9),
            a=st.integers(min_value=1, max_value=5),
            b=st.integers(min_value=1, max_value=5),
            k=st.integers(min_value=2, max_value=200),
        )
        @settings(max_examples=80, deadline=None)
        def test_property_power_exponent_exact_oracle_and_inequality(
            self, n: int, a: int, b: int, k: int
        ) -> None:
            alpha = Fraction(a, b)
            r = _power_exponent(n, alpha)
            self.assertLessEqual(r**b, n**a)
            self.assertLess(n**a, (r + 1) ** b)
            self.assertEqual(_power_exponent(k**b, alpha), k**a)

        @given(
            p=st.sampled_from(_SMALL_PRIMES),
            k=st.integers(min_value=1, max_value=5),
            data=st.data(),
        )
        @settings(max_examples=80, deadline=None)
        def test_property_modular_residue_fermat_and_bivariate_ridge(
            self, p: int, k: int, data: st.DataObject
        ) -> None:
            b = data.draw(st.integers(min_value=2, max_value=p - 1))
            self.assertEqual(modular_residue_operator(b, p), Fraction(b % p, p))

            u = data.draw(st.integers(min_value=0, max_value=p - 1))
            v = data.draw(st.integers(min_value=0, max_value=p - 1))
            alpha = Fraction(u, p - 1)
            beta = Fraction(v, p - 1)
            self.assertEqual(
                bivariate_residue(p, b, b**k, alpha, beta),
                Fraction(pow(b, u + k * v, p), p),
            )

            # Exact ridge alpha + k * beta == 1 collapses to 1/p
            v_ridge = data.draw(st.integers(min_value=0, max_value=(p - 1) // k))
            u_ridge = (p - 1) - k * v_ridge
            self.assertEqual(
                bivariate_residue(
                    p, b, b**k, Fraction(u_ridge, p - 1), Fraction(v_ridge, p - 1)
                ),
                Fraction(1, p),
            )

        @given(
            digits=st.text(alphabet="0123456789", min_size=2, max_size=200),
        )
        @settings(max_examples=50, deadline=None)
        def test_property_backend_invariance_decimal_intervals_five_maps(
            self, digits: str
        ) -> None:
            algos = (
                "continued_fraction",
                "engel",
                "pierce",
                "luroth",
                "greedy_egyptian",
            )
            had_gmpy2 = _backend.HAS_GMPY2
            for algo in algos:
                fn = getattr(ceexp, algo)
                terms_out = ceexp.certified_interval(fn, digits)
                cert_out = ceexp.certify_expansion(algo, digits)
                with _backend.force_stdlib():
                    terms_in = ceexp.certified_interval(fn, digits)
                    cert_in = ceexp.certify_expansion(algo, digits)
                self.assertEqual(terms_out, terms_in)
                self.assertEqual(cert_out.terms, cert_in.terms)
                self.assertEqual(list(cert_out.terms), terms_out)
                self.assertEqual(cert_out.terms_sha256, cert_in.terms_sha256)
                self.assertEqual(cert_out.interval_sha256, cert_in.interval_sha256)
                self.assertEqual(cert_in.engine, "stdlib")
                if had_gmpy2:
                    self.assertEqual(cert_out.engine, "gmpy2")

        @given(
            q1=st.integers(min_value=2, max_value=300),
            q2=st.integers(min_value=2, max_value=300),
            data=st.data(),
        )
        @settings(max_examples=50, deadline=None)
        def test_property_backend_invariance_rational_intervals_five_maps(
            self, q1: int, q2: int, data: st.DataObject
        ) -> None:
            p1 = data.draw(st.integers(min_value=0, max_value=q1))
            p2 = data.draw(st.integers(min_value=0, max_value=q2))
            r1 = Fraction(p1, q1)
            r2 = Fraction(p2, q2)
            lo = min(r1, r2)
            hi = max(r1, r2)
            algos = (
                "continued_fraction",
                "engel",
                "pierce",
                "luroth",
                "greedy_egyptian",
            )
            had_gmpy2 = _backend.HAS_GMPY2
            for algo in algos:
                max_terms = 16 if (algo == "luroth" and lo == hi) else None
                cert_out = ceexp.certify_rational_interval(
                    algo, lo, hi, max_terms=max_terms
                )
                with _backend.force_stdlib():
                    cert_in = ceexp.certify_rational_interval(
                        algo, lo, hi, max_terms=max_terms
                    )
                self.assertEqual(cert_out.terms, cert_in.terms)
                self.assertEqual(cert_out.terms_sha256, cert_in.terms_sha256)
                self.assertEqual(cert_out.interval_sha256, cert_in.interval_sha256)
                self.assertEqual(cert_in.engine, "stdlib")
                if had_gmpy2:
                    self.assertEqual(cert_out.engine, "gmpy2")
else:
    class TestHypothesisProperties(unittest.TestCase):
        if os.environ.get("CI", "").strip().lower() not in ("", "0", "false", "no"):

            def test_hypothesis_properties_required_in_ci(self) -> None:
                self.fail("hypothesis is required in CI")

        else:

            @unittest.skip("hypothesis is not installed")
            def test_hypothesis_properties_skipped(self) -> None:
                pass


if __name__ == "__main__":
    unittest.main()
