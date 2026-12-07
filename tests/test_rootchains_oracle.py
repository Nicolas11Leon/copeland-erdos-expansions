"""Independent pure-Fraction differential oracle tests for ceexp.experimental.rootchains."""
from __future__ import annotations

import ast
import inspect
import unittest
from collections.abc import Sequence
from fractions import Fraction
from math import isqrt

from ceexp import _backend
from ceexp.experimental import rootchains as exp_rootchains

# ---------------------------------------------------------------------------
# Pure-Python independent oracle (Fraction, math.isqrt, int ONLY; zero ceexp)
# ---------------------------------------------------------------------------


def _oracle_iroot_floor(n: int, m: int) -> tuple[int, bool]:
    """Return (floor(n**(1/m)), is_exact) using only integer arithmetic and isqrt."""
    if m == 1:
        return n, True
    if m == 2:
        r = isqrt(n)
        return r, r * r == n
    if n <= 1:
        return n, True
    lo = 1
    hi = 1 << ((n.bit_length() + m - 1) // m + 1)
    while lo + 1 < hi:
        mid = (lo + hi) >> 1
        if mid**m <= n:
            lo = mid
        else:
            hi = mid
    return lo, (lo**m == n)


def _oracle_root_frac_interval(value: int, root_order: int, prec_bits: int) -> tuple[Fraction, Fraction]:
    """Return an exact Fraction bracket [lo, hi] for {value**(1/root_order)} of width <= 2^{-prec_bits}."""
    int_part, is_exact = _oracle_iroot_floor(value, root_order)
    if is_exact:
        return Fraction(0), Fraction(0)
    scaled = value << (root_order * prec_bits)
    q, q_exact = _oracle_iroot_floor(scaled, root_order)
    den = 1 << prec_bits
    f_lo = Fraction(q - (int_part << prec_bits), den)
    f_hi = f_lo if q_exact else Fraction(q + 1 - (int_part << prec_bits), den)
    return f_lo, f_hi


def oracle_root_chain(
    values: Sequence[int],
    base: int,
    *,
    model: str,
    root_order: int,
    prec_bits: int,
) -> tuple[tuple[int, ...], tuple[tuple[Fraction, Fraction], ...]]:
    """Independent pure-Fraction interval oracle for Model A & Model B m-th root chains."""
    r_lo = Fraction(0)
    r_hi = Fraction(0)
    carries: list[int] = []
    remainder_intervals: list[tuple[Fraction, Fraction]] = []

    for step_idx, v in enumerate(values):
        f_lo, f_hi = _oracle_root_frac_interval(v, root_order, prec_bits)
        scale = 1 if model == "A" else base
        s_lo = scale * r_lo + f_lo
        s_hi = scale * r_hi + f_hi
        c_lo = s_lo.numerator // s_lo.denominator
        c_hi = s_hi.numerator // s_hi.denominator
        if c_lo != c_hi:
            raise AssertionError(
                f"Oracle carry ambiguity at step {step_idx}: c_lo={c_lo}, c_hi={c_hi}"
            )
        r_lo = s_lo - c_lo
        r_hi = s_hi - c_lo
        carries.append(c_lo)
        remainder_intervals.append((r_lo, r_hi))

    return tuple(carries), tuple(remainder_intervals)


def _oracle_quad_unit_interval(trace_c: int, prec_bits: int) -> tuple[Fraction, Fraction]:
    """Exact Fraction bracket [lo, hi] containing t = (C - sqrt(C^2 - 4))/2 in (0, 1)."""
    delta = trace_c * trace_c - 4
    shifted = delta << (2 * prec_bits)
    s = isqrt(shifted)
    den = 2 << prec_bits
    lo = Fraction((trace_c << prec_bits) - (s + 1), den)
    hi = Fraction((trace_c << prec_bits) - s, den)
    # Independent root-sign verification: f(t) = t^2 - C*t + 1 decreases on (0, 1)
    if not (0 < lo < hi < 1 and (lo * lo - trace_c * lo + 1) > 0 and (hi * hi - trace_c * hi + 1) < 0):
        raise AssertionError(f"Invalid quadratic unit bracket for C={trace_c}")
    return lo, hi


def _oracle_step_map(mode: str, x: Fraction) -> tuple[int, Fraction]:
    """Single exact rational step for one of the five classical expansion maps."""
    if mode == "pierce":
        d = x.denominator // x.numerator
        return d, 1 - d * x
    if mode == "engel":
        d = (x.denominator + x.numerator - 1) // x.numerator
        return d, d * x - 1
    if mode == "luroth":
        d = 2 if x == 1 else (x.denominator + x.numerator - 1) // x.numerator
        return d, (d - 1) * (d * x - 1)
    if mode == "greedy_egyptian":
        d = (x.denominator + x.numerator - 1) // x.numerator
        return d, x - Fraction(1, d)
    raise ValueError(f"Unsupported mode: {mode!r}")


def oracle_quadratic_unit_expansions(
    trace_c: int,
    steps: int,
    *,
    prec_bits: int = 4096,
) -> dict[str, tuple[int, ...]]:
    """Independent pure-Fraction oracle for all 5 maps and trace recurrences of U_C."""
    lo, hi = _oracle_quad_unit_interval(trace_c, prec_bits)

    # 1. Continued fraction on [lo, hi] in (0, 1)
    cf_terms: list[int] = [0]
    cf_lo, cf_hi = lo, hi
    for _ in range(steps - 1):
        inv_lo, inv_hi = 1 / cf_hi, 1 / cf_lo
        q_lo = inv_lo.numerator // inv_lo.denominator
        q_hi = inv_hi.numerator // inv_hi.denominator
        if q_lo != q_hi:
            raise AssertionError(f"Insufficient precision for CF on C={trace_c}")
        cf_terms.append(q_lo)
        cf_lo, cf_hi = inv_lo - q_lo, inv_hi - q_lo

    # 2. Remaining four maps on [lo, hi]
    results: dict[str, tuple[int, ...]] = {"continued_fraction": tuple(cf_terms)}
    for mode in ("engel", "pierce", "luroth", "greedy_egyptian"):
        x_lo, x_hi = lo, hi
        terms: list[int] = []
        for _ in range(steps):
            d_lo, nx_lo = _oracle_step_map(mode, x_lo)
            d_hi, nx_hi = _oracle_step_map(mode, x_hi)
            if d_lo != d_hi:
                raise AssertionError(f"Insufficient precision for {mode} on C={trace_c}")
            terms.append(d_lo)
            if nx_lo <= nx_hi:
                x_lo, x_hi = nx_lo, nx_hi
            else:
                x_lo, x_hi = nx_hi, nx_lo
        results[mode] = tuple(terms)

    # 3. Independent Engel and Pierce trace recurrences
    e_traces = [trace_c]
    p_traces = [trace_c]
    for _ in range(steps - 1):
        e_prev = e_traces[-1]
        p_prev = p_traces[-1]
        e_traces.append(e_prev * e_prev - 2)
        p_traces.append(p_prev * p_prev * p_prev - 3 * p_prev)
    results["engel_traces"] = tuple(e_traces)
    results["pierce_traces"] = tuple(p_traces)
    return results


def _oracle_primes(count: int) -> list[int]:
    primes: list[int] = []
    cand = 2
    while len(primes) < count:
        if all(cand % d != 0 for d in range(2, isqrt(cand) + 1)):
            primes.append(cand)
        cand += 1
    return primes


# ---------------------------------------------------------------------------
# Differential tests (Oracle vs. default backend vs. force_stdlib())
# ---------------------------------------------------------------------------


class TestRootChainsDifferentialOracle(unittest.TestCase):
    def test_oracle_has_zero_rootchains_or_backend_dependencies(self) -> None:
        oracle_fns = (
            _oracle_iroot_floor,
            _oracle_root_frac_interval,
            oracle_root_chain,
            _oracle_quad_unit_interval,
            _oracle_step_map,
            oracle_quadratic_unit_expansions,
        )
        source = "\n".join(inspect.getsource(fn) for fn in oracle_fns)
        tree = ast.parse(source)
        names = {node.id for node in ast.walk(tree) if isinstance(node, ast.Name)}
        forbidden = {
            "ceexp",
            "exp_rootchains",
            "rootchains",
            "_backend",
            "gmpy2",
            "Decimal",
            "decimal",
            "certified_root_chain",
            "nth_root_chain",
            "quadratic_unit_expansions",
            "quad_rational_interval",
            "_isqrt",
            "_iroot",
            "_root_frac_bounds",
            "_run_quad_map",
            "_floor_quad",
            "_ceil_quad",
            "_inv_quad",
        }
        self.assertEqual(names & forbidden, set())

    def _assert_root_chain_parity(
        self,
        values: Sequence[int],
        *,
        base: int,
        model: str,
        root_order: int,
        guard_bits: int = 96,
        oracle_prec_bits: int = 384,
    ) -> None:
        expected_carries, expected_r_intervals = oracle_root_chain(
            values,
            base,
            model=model,
            root_order=root_order,
            prec_bits=oracle_prec_bits,
        )
        res_default = exp_rootchains.certified_root_chain(
            values,
            base=base,
            model=model,
            guard_bits=guard_bits,
            root_order=root_order,
        )
        with _backend.force_stdlib():
            res_stdlib = exp_rootchains.certified_root_chain(
                values,
                base=base,
                model=model,
                guard_bits=guard_bits,
                root_order=root_order,
            )

        # Bit-for-bit parity between default (gmpy2 if available) and stdlib backends
        self.assertEqual(res_default.carries, res_stdlib.carries)
        self.assertEqual(res_default.remainders, res_stdlib.remainders)
        self.assertEqual(res_default.mean_carry, res_stdlib.mean_carry)
        self.assertEqual(res_default.mean_remainder, res_stdlib.mean_remainder)
        self.assertEqual(res_default.carry_autocorrelation, res_stdlib.carry_autocorrelation)
        self.assertEqual(
            res_default.remainder_autocorrelation, res_stdlib.remainder_autocorrelation
        )
        self.assertEqual(res_default.star_discrepancy, res_stdlib.star_discrepancy)
        self.assertEqual(res_default.ks_discrepancy, res_stdlib.ks_discrepancy)
        self.assertEqual(res_default, res_stdlib)

        # Exact carries match pure-Fraction oracle
        self.assertEqual(res_default.carries, expected_carries)

        # Every quantized IEEE-754 float remainder lies within the 53-bit float
        # rounding box (<= 2^-54 for r in [0, 1)) plus the step truncation and
        # shrinking-precision slack around the independent pure-Fraction interval.
        n_steps = len(values)
        b_bits_64 = (base**64).bit_length()
        for step_idx, (r_float, (r_lo, r_hi)) in enumerate(
            zip(res_default.remainders, expected_r_intervals, strict=True)
        ):
            if model == "A":
                step_bits = max(128, guard_bits)
            elif base & (base - 1) == 0:
                step_bits = (n_steps - 1 - step_idx) * (base.bit_length() - 1) + guard_bits
            else:
                step_bits = ((n_steps - 1 - step_idx) * b_bits_64 + 63) // 64 + guard_bits
            quant_tol = (
                Fraction(1, 1 << 54)
                + Fraction(1, 1 << min(64, step_bits))
                + Fraction((step_idx + 1) * (base + 1), 1 << step_bits)
            )
            r_frac = Fraction(r_float)
            self.assertLessEqual(
                r_frac,
                r_hi + quant_tol,
                f"Quantized remainder exceeded r_hi + tol at step {step_idx}",
            )
            self.assertGreaterEqual(
                r_frac + quant_tol,
                r_lo,
                f"Quantized remainder below r_lo - tol at step {step_idx}",
            )

    def test_model_a_and_b_sqrt_primes_oracle_dual_backend(self) -> None:
        primes = _oracle_primes(25)
        # Model A (base=1)
        self._assert_root_chain_parity(primes, base=1, model="A", root_order=2)
        # Model B across multiple bases (power-of-2 and non-power-of-2)
        for base in (2, 3, 5, 10):
            self._assert_root_chain_parity(primes, base=base, model="B", root_order=2)
            self._assert_root_chain_parity(
                primes[:12], base=base, model="B", root_order=2, guard_bits=48
            )

    def test_model_a_and_b_cbrt_primes_oracle_dual_backend(self) -> None:
        primes = _oracle_primes(25)
        self._assert_root_chain_parity(primes, base=1, model="A", root_order=3)
        for base in (2, 3, 5, 10):
            self._assert_root_chain_parity(primes, base=base, model="B", root_order=3)

        # Also verify nth_root_chain convenience wrapper across both backends
        res_default = exp_rootchains.nth_root_chain(primes, m=3, base=2, model="B")
        with _backend.force_stdlib():
            res_stdlib = exp_rootchains.nth_root_chain(primes, m=3, base=2, model="B")
        oracle_carries, _ = oracle_root_chain(
            primes, 2, model="B", root_order=3, prec_bits=384
        )
        self.assertEqual(res_default, res_stdlib)
        self.assertEqual(res_default.carries, oracle_carries)

    def test_mixed_perfect_powers_and_lucas_sequence_oracle(self) -> None:
        mixed = [0, 1, 2, 4, 8, 9, 16, 27, 64, 5, 7, 125]
        for root_order in (2, 3):
            self._assert_root_chain_parity(mixed, base=1, model="A", root_order=root_order)
            self._assert_root_chain_parity(mixed, base=2, model="B", root_order=root_order)
            self._assert_root_chain_parity(mixed, base=3, model="B", root_order=root_order)

        lucas_vals = exp_rootchains.lucas_sequence(20)
        self._assert_root_chain_parity(lucas_vals, base=1, model="A", root_order=2)
        self._assert_root_chain_parity(lucas_vals, base=2, model="B", root_order=2)

    def test_quadratic_unit_expansions_oracle_and_dual_backend_parity(self) -> None:
        for trace_c in (3, 4, 5, 6, 10):
            steps = 6
            expected = oracle_quadratic_unit_expansions(trace_c, steps=steps, prec_bits=4096)

            res_default = exp_rootchains.quadratic_unit_expansions(trace_c, steps=steps)
            with _backend.force_stdlib():
                res_stdlib = exp_rootchains.quadratic_unit_expansions(trace_c, steps=steps)

            # Bit-for-bit parity between backends
            self.assertEqual(res_default, res_stdlib)

            # Exact match against pure-Fraction oracle on all 5 maps and trace recurrences
            self.assertEqual(res_default.discriminant, trace_c * trace_c - 4)
            self.assertEqual(res_default.continued_fraction, expected["continued_fraction"])
            self.assertEqual(res_default.engel, expected["engel"])
            self.assertEqual(res_default.pierce, expected["pierce"])
            self.assertEqual(res_default.luroth, expected["luroth"])
            self.assertEqual(res_default.greedy_egyptian, expected["greedy_egyptian"])
            self.assertEqual(res_default.engel_traces, expected["engel_traces"])
            self.assertEqual(res_default.pierce_traces, expected["pierce_traces"])

    def test_quad_rational_interval_and_fib_residual_dual_backend_parity(self) -> None:
        for args in ((3, -1, 2, 5), (0, 1, 1, 2), (1, 2, 7, 9), (5, -1, 2, 21)):
            lo_d, hi_d = exp_rootchains.quad_rational_interval(*args, prec_bits=256)
            with _backend.force_stdlib():
                lo_s, hi_s = exp_rootchains.quad_rational_interval(*args, prec_bits=256)
            self.assertEqual((lo_d, hi_d), (lo_s, hi_s))

        for n in (5, 20, 50):
            fib_d = exp_rootchains.fibonacci_triple_residual(n, prec_bits=256)
            with _backend.force_stdlib():
                fib_s = exp_rootchains.fibonacci_triple_residual(n, prec_bits=256)
            self.assertEqual(fib_d, fib_s)


if __name__ == "__main__":
    unittest.main()
