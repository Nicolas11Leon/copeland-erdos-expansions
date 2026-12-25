#!/usr/bin/env python3
"""Exact verifier for Paper 17: Positional Stretching, Liouville Transitions & Modular Thermometry."""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from ceexp import certify_decimal_maps  # noqa: E402
from ceexp.analyzers import (  # noqa: E402
    analyze_digits_seismograph,
    analyze_modular_thermometer,
)
from ceexp.generators import (  # noqa: E402
    iter_factorials,
    iter_hcns,
    iter_kbonacci,
    iter_powers,
    iter_primes,
    iter_primorials,
    iter_semiprimes,
    iter_sqrt_digits,
    iter_tau_r_records,
    take,
)
from ceexp.operators import (  # noqa: E402
    concat_digits,
    cross_pad,
    diag_mul,
    interleave,
    pad_const,
    pad_func,
    pad_linear,
)

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")

CERT_PATH = Path(__file__).resolve().parent / "paper17_certificates.json"


def _verify_power_cascade(
    r: int,
    base: int,
    label: str,
    dig: str,
    gap_fn: object,
) -> list[int]:
    """Verify exact closed-form Engel cascade e_k = (base/r) * base^(g(k) + L_k - 1)."""
    assert base % r == 0 and 2 <= r < base
    c = base // r
    eng = list(certify_decimal_maps(dig, maps=("engel",))["engel"].terms)
    assert len(eng) >= 10, f"Too few Engel terms for {label}: {len(eng)}"
    for k in range(1, len(eng) + 1):
        lk = len(str(r**k))  # base = 10
        gk = 0 if k == 1 else int(gap_fn(k))  # type: ignore[operator]
        exp10 = 0 if k == 1 else gk + lk - 1
        expected = c * (base**exp10)
        assert eng[k - 1] == expected, f"{label} k={k}: got {eng[k-1]} != {expected}"
    return eng


def verify_all(*, write_certs: bool = False) -> dict[str, object]:
    """Verify all theorems and tables of Paper 17 in exact integer arithmetic."""
    # 1. Theorem 1: Universal Exact Engel Cascade for r^k in base b = c*r across all g >= 0.
    pow2 = take(iter_powers(2), 45)
    eng_m0 = _verify_power_cascade(2, 10, "2^k M0", concat_digits(pow2, max_digits=600), lambda _k: 0)
    eng_m1 = _verify_power_cascade(2, 10, "2^k M1", pad_const(pow2, 1, max_digits=600), lambda _k: 1)
    eng_m2 = _verify_power_cascade(2, 10, "2^k M2", pad_linear(pow2, max_digits=800), lambda k: k)
    eng_q = _verify_power_cascade(
        2, 10, "2^k Quad", pad_func(pow2, lambda j: j * j, max_digits=800), lambda k: k * k
    )
    # Dual base factor r = 5, c = 2 in base 10.
    pow5 = take(iter_powers(5), 25)
    eng_5_m2 = _verify_power_cascade(5, 10, "5^k M2", pad_linear(pow5, max_digits=600), lambda k: k)
    assert eng_5_m2[:4] == [2, 2000, 200000, 2000000]

    # Verify float64 breaks at term #4 for PowersOf2 M2 and Tribonacci M2.
    seis_p2 = analyze_digits_seismograph(pad_linear(pow2, max_digits=120))
    assert seis_p2.float64_engel_divergence == 4
    trib = take(iter_kbonacci(3, init=(1, 1, 2)), 20)
    seis_trib = analyze_digits_seismograph(pad_linear(trib, max_digits=120))
    assert seis_trib.float64_engel_divergence == 4
    assert seis_trib.max_cf_term == 444

    # 2. Theorem 2: Diophantine destruction of sqrt(2) - 1 under stretching.
    sq2_d = take(iter_sqrt_digits(2), 60)
    s_m0 = analyze_digits_seismograph(concat_digits(sq2_d, max_digits=150), cf_window=15)
    s_m1 = analyze_digits_seismograph(pad_const(sq2_d, 1, max_digits=150), cf_window=15)
    s_m2 = analyze_digits_seismograph(pad_linear(sq2_d, max_digits=150), cf_window=15)
    s_q = analyze_digits_seismograph(pad_func(sq2_d, lambda j: j * j, max_digits=200), cf_window=15)
    s_e = analyze_digits_seismograph(pad_func(sq2_d, lambda j: 1 << j, max_digits=300), cf_window=15)
    s_fac = analyze_digits_seismograph(
        pad_func(sq2_d, lambda j: min(math.factorial(j), 300), max_digits=500),
        cf_window=15,
    )
    assert s_m0.max_cf_term == 2
    assert s_m1.max_cf_term == 38
    assert s_m2.max_cf_term == 399
    assert s_q.max_cf_term == 39_999
    assert s_e.max_cf_term == 39_999
    assert s_fac.max_cf_term == 399

    # Cross-family combinators check (distinct Fibonacci F_2.. = [1, 2, 3, 5, ...]).
    primes_30 = take(iter_primes(), 30)
    fib_distinct = take(iter_kbonacci(2), 31)[1:]
    hcns_20 = take(iter_hcns(include_one=False), 20)
    c_hcn_fib = analyze_digits_seismograph(
        cross_pad(hcns_20, fib_distinct, max_terms=10, max_digits=120, cap_zeros=15)
    )
    c_p_fib = analyze_digits_seismograph(
        concat_digits(diag_mul(primes_30, fib_distinct), max_terms=16, max_digits=120)
    )
    c_ev_od = analyze_digits_seismograph(
        concat_digits(
            interleave([2 * i for i in range(1, 20)], [2 * i - 1 for i in range(1, 20)]),
            max_terms=24,
            max_digits=120,
        )
    )
    assert c_hcn_fib.float64_engel_divergence == 5
    assert c_hcn_fib.max_cf_term == 137
    assert c_ev_od.max_cf_term == 126
    assert c_p_fib.max_cf_term > 0

    # 3. Theorem 3: Modular power residue thermometry f_b(n) = b^n mod n.
    pow2_50 = take(iter_powers(2), 50)
    for even_b in (2, 6, 10):
        rep_ev = analyze_modular_thermometer(pow2_50, base=even_b)
        assert rep_ev.extinction_count == 50
        assert rep_ev.mean_normalized == 0.0
    rep_p2_b3 = analyze_modular_thermometer(pow2_50, base=3)
    assert rep_p2_b3.extinction_count == 0
    assert abs(rep_p2_b3.mean_normalized - (1.0 - 2.0**-50) / 50.0) < 1e-12

    therm_fams = {
        "Primes(1000)": take(iter_primes(), 1000),
        "Semiprimes(1000)": take(iter_semiprimes(), 1000),
        "Squares(1000)": [k * k for k in range(2, 1002)],
        "HCN(60)": take(iter_hcns(include_one=False), 60),
        "Antisemiprimes(50)": [r.value for r in take(iter_tau_r_records(2), 50)],
        "Primorials(15)": take(iter_primorials(), 15),
        "Factorials(20)": take(iter_factorials(start=2), 20),
        "PowersOf2(50)": pow2_50,
    }
    therm_table: dict[str, dict[str, dict[str, object]]] = {}
    for fname, seq in therm_fams.items():
        therm_table[fname] = {}
        for b in (2, 3, 6, 10):
            rep = analyze_modular_thermometer(seq, base=b)
            therm_table[fname][str(b)] = {
                "mean": round(rep.mean_normalized, 4),
                "ext": rep.extinction_count,
                "n": rep.sample_size,
            }

    assert float(therm_table["Primes(1000)"]["2"]["mean"]) < 0.005
    assert 0.22 < float(therm_table["Semiprimes(1000)"]["2"]["mean"]) < 0.28
    assert 0.48 < float(therm_table["Squares(1000)"]["2"]["mean"]) < 0.53

    payload: dict[str, object] = {
        "schema": "ceexp.paper17.certificates.v1",
        "powers_of_2_counts": {
            "M0": len(eng_m0),
            "M1": len(eng_m1),
            "M2": len(eng_m2),
            "Quad": len(eng_q),
        },
        "powers_of_2_m2_engel_15": eng_m2[:15],
        "powers_of_5_m2_engel_8": eng_5_m2[:8],
        "powers_of_2_m2_f64_break": seis_p2.float64_engel_divergence,
        "tribonacci_m2_f64_break": seis_trib.float64_engel_divergence,
        "sqrt2_max_cf": {
            "M0": s_m0.max_cf_term,
            "M1": s_m1.max_cf_term,
            "M2": s_m2.max_cf_term,
            "Quad": s_q.max_cf_term,
            "Exp": s_e.max_cf_term,
            "Fact": s_fac.max_cf_term,
        },
        "cross_hcn_fib": {
            "f64_break": c_hcn_fib.float64_engel_divergence,
            "max_cf": c_hcn_fib.max_cf_term,
        },
        "thermometer": therm_table,
    }
    raw = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    digest = hashlib.sha256(raw.encode("utf-8")).hexdigest()
    if write_certs:
        CERT_PATH.write_text(raw, encoding="utf-8")
    return {"sha256": digest, "payload": payload}


def main() -> None:
    write_flag = "--write" in sys.argv
    res = verify_all(write_certs=write_flag)
    print(f"Paper 17 verification PASSED | certs sha256={res['sha256']}")


if __name__ == "__main__":
    main()
