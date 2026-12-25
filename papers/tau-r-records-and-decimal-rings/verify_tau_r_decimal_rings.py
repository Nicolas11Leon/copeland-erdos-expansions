#!/usr/bin/env python3
"""Exact verifier for Paper 16: tau_r-Records, Z[1/b] Arithmetic, and Carry-Locking."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from ceexp.analyzers import root_carry_locking_stats  # noqa: E402
from ceexp.generators import (  # noqa: E402
    decimal_cross_level_uncovered,
    decimal_level_irreducibles,
    iter_coprime_hcns,
    iter_hcns,
    iter_primes,
    iter_primorials,
    iter_semiprimes,
    iter_tau_r_records,
    iter_z_inv_b_primes,
    take,
    tau_r_from_exponents,
)
from ceexp.operators import rad  # noqa: E402

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")

CERT_PATH = Path(__file__).resolve().parent / "paper16_certificates.json"


def verify_all(*, write_certs: bool = False) -> dict[str, object]:
    """Run all exact assertions for Paper 16 and return canonical certificate payload."""
    # 1. Theorem 1 & 2: tau_2 records (antisemiprimes) up to 50 records.
    tau2_50 = take(iter_tau_r_records(2), 50)
    assert len(tau2_50) == 50
    expected_tau2_14 = [
        4, 12, 30, 60, 180, 210, 420, 1260,
        2310, 4620, 13860, 30030, 60060, 180180,
    ]
    assert [r.value for r in tau2_50[:14]] == expected_tau2_14

    # Check cubefree rigidity (v_p <= 2) and double-primorial structure on all 50.
    primorial_set = set(take(iter_primorials(), 25))
    primorial_set.add(1)
    for rec in tau2_50:
        assert all(e <= 2 for e in rec.exponents), f"Not cubefree: {rec}"
        assert list(rec.exponents) == sorted(rec.exponents, reverse=True)
        # Double-primorial decomposition: n = p_k# * p_m# with m <= k.
        pk = 1
        pm = 1
        for p, e in zip(rec.primes, rec.exponents, strict=True):
            pk *= p
            if e == 2:
                pm *= p
        assert pk * pm == rec.value
        assert pk in primorial_set and pm in primorial_set

    # Verify exact first appearance of multiplier 30 = p_3# at record #27.
    first_e3_eq_2 = next(
        (idx + 1, r.value, r.score, list(r.exponents))
        for idx, r in enumerate(tau2_50)
        if len(r.exponents) >= 3 and r.exponents[2] == 2
    )
    assert first_e3_eq_2 == (27, 194_090_796_900, 48, [2, 2, 2, 1, 1, 1, 1, 1, 1, 1])

    # 2. General tau_r (r+1)-free rigidity for r = 3 (40 records) and r = 4 (30 records).
    tau3_40 = take(iter_tau_r_records(3), 40)
    tau4_30 = take(iter_tau_r_records(4), 30)
    for rec in tau3_40:
        assert all(e <= 3 for e in rec.exponents)
        assert rec.score == tau_r_from_exponents(rec.exponents, 3)
    for rec in tau4_30:
        assert all(e <= 4 for e in rec.exponents)
        assert rec.score == tau_r_from_exponents(rec.exponents, 4)

    # 3. Theorem 4: Z[1/10] arithmetic & finite-level D_k irreducibles.
    z10_primes = take(iter_z_inv_b_primes(10), 10)
    assert z10_primes == [3, 7, 11, 13, 17, 19, 23, 29, 31, 37]
    assert decimal_level_irreducibles(1, base=10) == [5, 6, 7, 8, 9]
    uncov2 = decimal_cross_level_uncovered(2, base=10)
    assert 11 in uncov2 and 4 not in uncov2 and 81 not in uncov2

    z10_hcns = list(iter_coprime_hcns(10, limit=200_000))
    assert z10_hcns == [
        1, 3, 9, 21, 63, 189, 441, 567, 693,
        2079, 4851, 6237, 9009, 27027, 63063, 81081, 153153,
    ]
    z10_tau2 = [r.value for r in iter_tau_r_records(2, limit=200_000, coprime_to=10)]
    assert z10_tau2 == [9, 63, 231, 693, 3003, 9009, 51051, 153153]

    # 4. Proposition 5: 100% primorial radical collapse & P13 rigid-vs-ballistic transition.
    hcns_200k = list(iter_hcns(limit=200_000))
    assert len(hcns_200k) == 31
    assert all(rad(n) in primorial_set for n in hcns_200k)

    z10_primorials = set(take(iter_primorials(coprime_to=10), 20))
    z10_primorials.add(1)
    assert all(rad(n) in z10_primorials for n in z10_hcns)

    st_p = root_carry_locking_stats(take(iter_primes(), 2000))
    st_sp = root_carry_locking_stats(take(iter_semiprimes(), 2000))
    st_hcn = root_carry_locking_stats(hcns_200k)
    st_z10 = root_carry_locking_stats(z10_hcns)
    assert st_p.jump_count == 0 and st_p.max_delta == 1
    assert st_sp.jump_count == 0 and st_sp.max_delta == 1
    assert st_sp.lock_count > st_p.lock_count  # 95.8% > 93.5%
    assert st_hcn.jump_rate > 0.75 and st_hcn.max_delta == 75
    assert st_z10.jump_rate > 0.85 and st_z10.max_delta == 107

    payload: dict[str, object] = {
        "schema": "ceexp.paper16.certificates.v1",
        "tau2_first_20": [
            {"n": r.value, "tau2": r.score, "exps": list(r.exponents)}
            for r in tau2_50[:20]
        ],
        "tau2_record_27_first_e3": {
            "index": first_e3_eq_2[0],
            "n": first_e3_eq_2[1],
            "tau2": first_e3_eq_2[2],
            "exps": first_e3_eq_2[3],
        },
        "tau2_50th": {"n": tau2_50[-1].value, "tau2": tau2_50[-1].score},
        "tau3_first_10": [
            {"n": r.value, "tau3": r.score, "exps": list(r.exponents)}
            for r in tau3_40[:10]
        ],
        "tau4_first_10": [
            {"n": r.value, "tau4": r.score, "exps": list(r.exponents)}
            for r in tau4_30[:10]
        ],
        "z10_hcns_200k": z10_hcns,
        "z10_tau2_200k": z10_tau2,
        "carry_locking": {
            "primes_2000": {
                "lock_rate": round(st_p.lock_rate, 4),
                "jump_count": st_p.jump_count,
                "max_delta": st_p.max_delta,
            },
            "semiprimes_2000": {
                "lock_rate": round(st_sp.lock_rate, 4),
                "jump_count": st_sp.jump_count,
                "max_delta": st_sp.max_delta,
            },
            "hcns_200k": {
                "lock_rate": round(st_hcn.lock_rate, 4),
                "jump_rate": round(st_hcn.jump_rate, 4),
                "max_delta": st_hcn.max_delta,
            },
            "z10_hcns_200k": {
                "lock_rate": round(st_z10.lock_rate, 4),
                "jump_rate": round(st_z10.jump_rate, 4),
                "max_delta": st_z10.max_delta,
            },
        },
    }
    raw = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    digest = hashlib.sha256(raw.encode("utf-8")).hexdigest()
    if write_certs:
        CERT_PATH.write_text(raw, encoding="utf-8")
    return {"sha256": digest, "payload": payload}


def main() -> None:
    write_flag = "--write" in sys.argv
    res = verify_all(write_certs=write_flag)
    print(f"Paper 16 verification PASSED | certs sha256={res['sha256']}")


if __name__ == "__main__":
    main()
