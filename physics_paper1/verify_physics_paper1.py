#!/usr/bin/env python3
"""Self-contained exact verification and empirical suite for:
  Nicolian Mathematical Physics — Paper 1:
  "Kinematic Thresholds, Higher-Order Noise-Shaped Carry Dynamics, and
   Prime-Indexed Ising Partition Functions: Exact Arithmetic Models Certified with ceexp"

Uses pure Python 3 standard library plus the `ceexp` library (v1.5.0+/1.6.0.dev0).
Strictly separates [EXACT] theorem verifications from [EMP] finite-sample experiments.

Run via:
    PYTHONPATH=src python3 physics_paper1/verify_physics_paper1.py
"""
from __future__ import annotations

from decimal import Decimal, localcontext
from fractions import Fraction
import math
from pathlib import Path
import sys
import time

_REPO_SRC = Path(__file__).resolve().parent.parent / "src"
if str(_REPO_SRC) not in sys.path:
    sys.path.insert(0, str(_REPO_SRC))

from ceexp import (  # noqa: E402
    certify_rational_interval,
    discriminant_bridge,
    fibonacci_triple_residual,
    first_primes,
    hypercube_corner_rank,
    legendre,
    primes_up_to,
    verify_certificate,
)


# ---------------------------------------------------------------------------
# Section 2: Relativistic 2-Body and k-Body Kinematic Thresholds
# ---------------------------------------------------------------------------


def _fibonacci_list(limit: int) -> list[int]:
    fib = [0, 1]
    while len(fib) <= limit:
        fib.append(fib[-1] + fib[-2])
    return fib


def verify_section2_kinematics() -> None:
    print("=" * 72)
    print("[SECTION 2] Relativistic 2-Body (Lucas-Kallen) & k-Body (k-bonacci) Thresholds")
    print("=" * 72)

    # 1. Exact Theorem 1: Biparametric Lucas-Kallen identity lambda = 4 * d^(n-1)
    #    U_{n+1} = C*U_n - d*U_{n-1}, U_0 = 0, U_1 = 1
    #    m1^2 = U_{n-1}, m2^2 = U_{n+1}, M^2 = U_{n-1} + 2*U_n + U_{n+1}
    total_triples = 0
    for c_val in range(1, 21):
        for d_val in (-5, -3, -2, -1, 1, 2, 3, 5):
            us = [0, 1]
            for _ in range(30):
                us.append(c_val * us[-1] - d_val * us[-2])
            for n in range(1, 26):
                m1_sq = us[n - 1]
                m2_sq = us[n + 1]
                big_m_sq = m1_sq + 2 * us[n] + m2_sq
                lam = (big_m_sq - m1_sq - m2_sq) ** 2 - 4 * m1_sq * m2_sq
                assert lam == 4 * (d_val ** (n - 1)), (
                    f"Lucas-Kallen mismatch at C={c_val}, d={d_val}, n={n}"
                )
                total_triples += 1
    assert total_triples == 4_000
    print(
        f"  [EXACT] Theorem 1 (Biparametric Lucas-Kallen lambda = 4*d^(n-1)) "
        f"verified on {total_triples:,} (C, d, n) triples."
    )

    # Verify Paper 7 discriminant bridge on d=1, 3 <= C <= 12, p <= 200
    bridge_ok = 0
    for c_val in range(3, 13):
        delta = c_val * c_val - 4
        for p in primes_up_to(200):
            if p == 2 or delta % p == 0:
                continue
            br = discriminant_bridge(c_val, p)
            assert br.unit_power_is_one and br.dickson_trace_mod_p == 2 % p
            bridge_ok += 1
    print(
        f"  [EXACT] Paper 7 discriminant bridge (d=1, T^2 - CT + 1) verified via "
        f"ceexp.discriminant_bridge on {bridge_ok:,} (C, p) pairs."
    )

    # 2. Two-mechanism floating-point failure benchmark (1 <= n <= 200, normalized M=1)
    #    M^2 = 1, m1^2 = F_n / F_{n+4}, m2^2 = F_{n+2} / F_{n+4}
    #    True sign of M - m1 - m2 is (-1)^n (open for even n, closed for odd n).
    fib = _fibonacci_list(210)
    poly_correct = 0
    poly_zero = 0
    poly_opp = 0
    poly_vs_bits_mismatch = 0

    sub_correct = 0
    sub_zero = 0
    sub_opp = 0
    sub_vs_bits_mismatch = 0

    ceexp_certified = 0

    for n in range(1, 201):
        true_sign = 1 if n % 2 == 0 else -1
        # Verify ceexp.fibonacci_triple_residual certifies exact sign for all 200 cases
        res = fibonacci_triple_residual(n, prec_bits=256)
        if true_sign > 0:
            assert res.lower_bound > 0
        else:
            assert res.upper_bound < 0
        ceexp_certified += 1

        # Exact normalized inputs converted to IEEE-754 float64
        x1 = fib[n] / fib[n + 4]
        x2 = fib[n + 2] / fib[n + 4]

        # Exact decision corresponding to the RECEIVED float64 bits
        f1 = Fraction(x1)
        f2 = Fraction(x2)
        lam_bits = (Fraction(1) - f1 - f2) ** 2 - 4 * f1 * f2
        bits_sign = 1 if lam_bits > 0 else (-1 if lam_bits < 0 else 0)

        # (a) Polynomial discriminant in float64
        lam_f = (1.0 - x1 - x2) ** 2 - 4.0 * x1 * x2
        p_sign = 1 if lam_f > 0.0 else (-1 if lam_f < 0.0 else 0)
        if p_sign == true_sign:
            poly_correct += 1
        elif p_sign == 0:
            poly_zero += 1
        else:
            poly_opp += 1
        if p_sign != bits_sign:
            poly_vs_bits_mismatch += 1

        # (b) Direct mass subtraction 1 - sqrt(x1) - sqrt(x2) in float64
        diff_f = 1.0 - math.sqrt(x1) - math.sqrt(x2)
        s_sign = 1 if diff_f > 0.0 else (-1 if diff_f < 0.0 else 0)
        if s_sign == true_sign:
            sub_correct += 1
        elif s_sign == 0:
            sub_zero += 1
        else:
            sub_opp += 1
        if s_sign != bits_sign:
            sub_vs_bits_mismatch += 1

    assert ceexp_certified == 200
    assert (poly_correct, poly_zero, poly_opp, poly_vs_bits_mismatch) == (119, 0, 81, 0)
    assert (sub_correct, sub_zero, sub_opp, sub_vs_bits_mismatch) == (37, 163, 0, 163)
    print(
        f"  [EXACT] 200-case normalized Fibonacci decay pilot: "
        f"poly=({poly_correct} ok, {poly_zero} zero, {poly_opp} opp, {poly_vs_bits_mismatch} vs-bits), "
        f"direct=({sub_correct} ok, {sub_zero} zero, {sub_opp} opp, {sub_vs_bits_mismatch} vs-bits), "
        f"ceexp.fibonacci_triple_residual={ceexp_certified}/200 certified."
    )

    # 3. Theorem 2: k-Body k-bonacci Exponential Threshold Cancellation (k = 2, 3, 4, 5)
    print("  [EXACT] Theorem 2 (k-Body k-bonacci threshold decay Delta_n^{(k)} -> 0):")
    for k, name in (
        (2, "Fibonacci (2-body)"),
        (3, "Tribonacci (3-body)"),
        (4, "Tetranacci (4-body)"),
        (5, "Pentanacci (5-body)"),
    ):
        seq = [0] * (k - 1) + [1]
        for _ in range(130):
            seq.append(sum(seq[-k:]))
        with localcontext() as ctx:
            ctx.prec = 140
            vals: dict[int, Decimal] = {}
            signs: list[str] = []
            for n in range(10, 81):
                dv = Decimal(seq[n + 2 * k]).sqrt() - sum(
                    Decimal(seq[n + 2 * j]).sqrt() for j in range(k)
                )
                vals[n] = dv
                if n < 50:
                    signs.append("+" if dv > 0 else "-")
            assert abs(vals[80]) < Decimal("1e-12")
            print(
                f"    k={k} {name:20s}: n=20: {vals[20]:+.4e}, "
                f"n=50: {vals[50]:+.4e}, n=80: {vals[80]:+.4e} | "
                f"signs[10..29]={''.join(signs[:20])}"
            )


# ---------------------------------------------------------------------------
# Section 3: Higher-Order Sigma-Delta (MASH-m) Carry Dynamics & Reset Margin
# ---------------------------------------------------------------------------


def _autocorr_int(xs: list[int], max_lag: int = 4) -> list[float]:
    n = len(xs)
    mu = sum(xs) / n
    var = sum((x - mu) ** 2 for x in xs) / n
    return [
        sum((xs[i] - mu) * (xs[i + h] - mu) for i in range(n - h)) / ((n - h) * var)
        for h in range(1, max_lag + 1)
    ]


def _run_mash_chain(seq: list[int], order: int, prec: int = 128) -> tuple[list[int], float, float]:
    """Exact fixed-point MASH (1-1-...-1) chain of order m >= 1 on sqrt(x_k)."""
    shift = 1 << prec
    r = [0] * order
    # Maintain backward differences of each stage's carry c^{(j)} for j=1..order:
    # Stage j contributes Delta^{j-1} c^{(j)} to y_k^{(m)}.
    c_hist = [[0] * j for j in range(order)]
    ys: list[int] = []
    for x in seq:
        fl = math.isqrt(x)
        if fl * fl == x:
            u = 0
        else:
            u = math.isqrt(x << (2 * prec)) - (fl << prec)
        inp = u
        y_val = 0
        for j in range(order):
            s = r[j] + inp
            c = 1 if s >= shift else 0
            r[j] = s - (shift if c else 0)
            inp = r[j]
            # Compute backward difference Delta^j c using binomial weights
            # Delta^j c_k = sum_{t=0}^j (-1)^t C(j, t) c_{k-t}
            if j == 0:
                y_val += c
            else:
                hist = c_hist[j]
                diff_term = c
                for t in range(1, j + 1):
                    coeff = math.comb(j, t)
                    if t % 2 == 1:
                        diff_term -= coeff * hist[t - 1]
                    else:
                        diff_term += coeff * hist[t - 1]
                # Shift history
                c_hist[j] = [c] + hist[:-1]
                y_val += diff_term
        ys.append(y_val)
    # Drop first `order` transient samples so stationary statistics match theory
    ys_stat = ys[order:]
    n = len(ys_stat)
    mu = sum(ys_stat) / n
    var = sum((y - mu) ** 2 for y in ys_stat) / n
    return ys_stat, mu, var


def verify_section3_mash_and_reset() -> None:
    print("\n" + "=" * 72)
    print("[SECTION 3] Higher-Order Sigma-Delta (MASH-m) Carry Law & Reset Margin")
    print("=" * 72)

    # 1. Exact algebraic check of binomial variance & autocorrelations for m = 1, 2, 3, 4
    for m in (1, 2, 3, 4):
        c2m = math.comb(2 * m, m)
        var_exact = Fraction(1 + c2m, 12)
        # Check sum_{t=0}^m C(m, t)^2 == C(2m, m) (Vandermonde identity)
        assert sum(math.comb(m, t) ** 2 for t in range(m + 1)) == c2m
        rhos_iid = [
            Fraction(((-1) ** h) * math.comb(2 * m, m - h), 1 + c2m)
            if h <= m
            else Fraction(0)
            for h in range(1, 5)
        ]
        rhos_rot = [
            Fraction(1 + ((-1) ** h) * math.comb(2 * m, m - h), 1 + c2m)
            if h <= m
            else Fraction(1, 1 + c2m)
            for h in range(1, 5)
        ]
        print(
            f"  [EXACT] MASH-{m}: Var={var_exact} ({float(var_exact):.5f}), "
            f"rho_iid={[str(x) for x in rhos_iid]}, "
            f"rho_rot={[str(x) for x in rhos_rot]}"
        )

    # 2. Exact 1st-order reset-phase margin verification (p/q = 3/8, tol = 10^-5)
    #    Cycle-by-cycle worst-case interval tracking: [r_lo, r_hi] += [u - tol, u + tol]
    u_nom = Fraction(3, 8)
    tol = Fraction(1, 100_000)
    for label, r0, expected_first_div in (
        ("r0 = 0", Fraction(0), 8),
        ("r0 = 1/16", Fraction(1, 16), 6_253),
    ):
        r_lo = r0
        r_hi = r0
        first_div = 0
        for step in range(1, 10_000):
            s_lo = r_lo + (u_nom - tol)
            s_hi = r_hi + (u_nom + tol)
            c_lo = math.floor(s_lo)
            c_hi = math.floor(s_hi)
            if c_lo != c_hi:
                first_div = step
                break
            r_lo = s_lo - c_lo
            r_hi = s_hi - c_hi
        assert first_div == expected_first_div, (
            f"Reset margin mismatch for {label}: got {first_div}, expected {expected_first_div}"
        )
        print(
            f"  [EXACT] Reset-phase margin ({label}, u=3/8 +/- 1e-5): "
            f"guaranteed={first_div - 1:,} cycles, first divergence at cycle {first_div:,}."
        )

    # 3. Empirical MASH-2 & MASH-3 on primes, naturals, Fibonacci
    primes20k = first_primes(20_000)
    nats20k = list(range(1, 20_001))
    fib3k = _fibonacci_list(3_000)[1:]
    for order in (2, 3):
        print(f"  [EMP] MASH-{order} empirical carry dynamics:")
        for label, seq in (
            ("Primes sqrt(p_k) (20k)", primes20k),
            ("Naturals sqrt(n) (20k)", nats20k),
            ("Fibonacci sqrt(F_n) (3k)", fib3k),
        ):
            ys, mu, var = _run_mash_chain(seq, order=order)
            ac = [round(v, 5) for v in _autocorr_int(ys, 4)]
            print(f"    {label:25s}: mean={mu:.5f}, var={var:.5f}, rho(1..4)={ac}")


# ---------------------------------------------------------------------------
# Section 4: Prime-Indexed Ising Spin Models via Vectorial Half-Nicolian
# ---------------------------------------------------------------------------


def verify_section4_ising_nicolian() -> None:
    print("\n" + "=" * 72)
    print("[SECTION 4] Prime-Indexed Ising Models <-> Vectorial Half-Nicolian")
    print("=" * 72)

    odd_primes = [p for p in primes_up_to(200_000) if p >= 7]
    configs = [
        ("Triangle (2, 3, 6) FM", (2, 3, 6), 1.0),
        ("Triangle (2, 3, 6) AFM", (2, 3, 6), -1.0),
        ("Independent (2, 3, 5) FM", (2, 3, 5), 1.0),
        ("4-spin (2, 3, 5, 30) FM", (2, 3, 5, 30), 1.0),
    ]
    beta = 1.0
    for name, bases, j_sign in configs:
        rank, corners = hypercube_corner_rank(bases)
        d = len(bases)
        # Exact theoretical energy spectrum and partition function Z(beta=1) over W_b
        theo_counts: dict[int, int] = {}
        z_exact = 0.0
        for corner in corners:
            spins = [1 if e == 0 else -1 for e in corner]
            energy = 0
            for i in range(d):
                for j in range(i + 1, d):
                    energy -= int(j_sign) * spins[i] * spins[j]
            theo_counts[energy] = theo_counts.get(energy, 0) + 1
            z_exact += math.exp(-beta * energy)
        z_exact /= len(corners)

        # Empirical over odd primes <= 200,000
        emp_counts: dict[int, int] = {}
        z_emp = 0.0
        n_used = 0
        for p in odd_primes:
            if any(b % p == 0 for b in bases):
                continue
            spins = [legendre(b, p) for b in bases]
            energy = 0
            for i in range(d):
                for j in range(i + 1, d):
                    energy -= int(j_sign) * spins[i] * spins[j]
            emp_counts[energy] = emp_counts.get(energy, 0) + 1
            z_emp += math.exp(-beta * energy)
            n_used += 1
        z_emp /= n_used

        assert set(emp_counts.keys()) == set(theo_counts.keys()), (
            f"Unexpected energy level in {name}"
        )
        print(
            f"  [EXACT+EMP] {name:24s} (rank={rank}, |W_b|={len(corners)}, n={n_used:,}): "
            f"Z_theo(1)={z_exact:.6f} vs Z_emp(1)={z_emp:.6f}"
        )
        for e in sorted(theo_counts):
            p_th = theo_counts[e] / len(corners)
            p_em = emp_counts[e] / n_used
            print(f"    E={e:+3d}: P_theo={p_th:.5f}, P_emp={p_em:.5f}")


# ---------------------------------------------------------------------------
# Section 5: Reproducible ceexp Interval Certifications
# ---------------------------------------------------------------------------


def verify_section5_ceexp_certs() -> None:
    print("\n" + "=" * 72)
    print("[SECTION 5] ceexp Interval Certifications (strict_maximal=True)")
    print("=" * 72)

    algos = (
        "continued_fraction",
        "engel",
        "pierce",
        "luroth",
        "greedy_egyptian",
    )

    # 1. Exact rational enclosure of Fibonacci 2-body residual Delta_20 via ceexp
    r20 = fibonacci_triple_residual(20, prec_bits=512)
    # 2. Exact rational enclosure of Z_{(2,3,6),FM}(beta=1) / 6 = (e^3 + 3*e^{-1}) / 24 in (0, 1)
    #    Using Taylor series for e^3 and e^{-1} up to 100 terms (error < 10^-90)
    def exp_interval(x: int, terms: int = 80) -> tuple[Fraction, Fraction]:
        s = Fraction(0)
        term = Fraction(1)
        for k in range(terms):
            if k > 0:
                term = term * x / k
            s += term
        # Rigorous remainder bound |x|^N / N! * 2 (for |x| <= 3, N=80 -> < 10^-80)
        rem = Fraction(abs(x) ** terms * 2, math.factorial(terms))
        return s - rem, s + rem

    e3_lo, e3_hi = exp_interval(3, 80)
    em1_lo, em1_hi = exp_interval(-1, 80)
    z_norm_lo = (e3_lo + 3 * em1_lo) / 24
    z_norm_hi = (e3_hi + 3 * em1_hi) / 24
    assert Fraction(0) < z_norm_lo < z_norm_hi < Fraction(1)

    total_certs = 0
    for label, lo, hi in (
        ("Delta_20 (Fib 2-body)", r20.lower_bound, r20.upper_bound),
        ("Z_(2,3,6)(1)/6 (Ising)", z_norm_lo, z_norm_hi),
    ):
        print(f"  Constant {label}:")
        for algo in algos:
            cert = certify_rational_interval(algo, lo, hi)
            ver = verify_certificate(cert, strict_maximal=True)
            assert ver.ok and ver.status == "OK", f"Cert failed for {label}, {algo}: {ver}"
            total_certs += 1
            print(
                f"    {algo:19s}: len={len(cert.terms):3d} "
                f"prefix={list(cert.terms[:5])!s:42s} "
                f"terms_sha256={cert.terms_sha256[:12]}"
            )
    assert total_certs == 10
    print(f"  [EXACT] All {total_certs}/{total_certs} ceexp certificates verified (strict_maximal=True).")


def main() -> None:
    t0 = time.perf_counter()
    verify_section2_kinematics()
    verify_section3_mash_and_reset()
    verify_section4_ising_nicolian()
    verify_section5_ceexp_certs()
    elapsed = time.perf_counter() - t0
    print("\n" + "=" * 72)
    print(f"ALL NICOLIAN MATHEMATICAL PHYSICS PAPER 1 VERIFICATIONS PASSED in {elapsed:.3f}s.")
    print("=" * 72)


if __name__ == "__main__":
    main()
