"""Model B (full Q-smooth limit), and Model A (squarefree divisors of Q) as a cross-check, on the coprime intervals (Q/2, Q) and (Q, 2Q), Q = P_m#, computed with the
definition of the paper: m survives on the left iff there are no t | m (t >= 2) and s in S_inf(Q) with
m < t s < Q (on the right: Q < t s < m). Writing e = m / t (1 < e < m... ), the kill condition on the left is
nxt(e) * (m / e) < Q, i.e. m < Q e / nxt(e); on the right, prv(e) * (m / e) > Q, i.e. m > Q e / prv(e).
Every cofactor e is used (no sqrt(Q) cutoff). Exact integer arithmetic; standard library only."""
from __future__ import annotations

import bisect
import heapq
import sys
from fractions import Fraction
from math import gcd, isqrt

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError("FAIL: " + msg)
    print("ok  ", msg, flush=True)


PRIMES = [2, 3, 5, 7, 11, 13, 17, 19]
THETA = {2: Fraction(37, 48), 3: Fraction(13, 15), 4: Fraction(11, 12), 5: Fraction(37, 40), 6: Fraction(17, 18),
         7: Fraction(37, 39), 8: Fraction(23, 24)}
THETA_R = {2: Fraction(47, 36), 3: Fraction(7, 6), 4: Fraction(11, 10), 5: Fraction(13, 12), 6: Fraction(17, 16),
           7: Fraction(19, 18), 8: Fraction(23, 22)}


def smooth_up_to(ps: list[int], limit: int) -> list[int]:
    out, heap, seen = [], [1], {1}
    while heap:
        x = heapq.heappop(heap)
        out.append(x)
        for p in ps:
            y = x * p
            if y <= limit and y not in seen:
                seen.add(y)
                heapq.heappush(heap, y)
    return out


def run(mi: int, isp: bytearray, model: str = "B") -> dict[str, object]:
    ps = PRIMES[:mi]
    Q = 1
    for p in ps:
        Q *= p
    if model == "B":
        sm = smooth_up_to(ps, 2 * Q + 2)
    else:  # Model A: squarefree divisors u | Q only (plus 2Q as a sentinel)
        sm = sorted(set(d for d in smooth_up_to(ps, Q) if Q % d == 0) | {2 * Q, 4 * Q})
    cop = bytearray(2 * Q)
    for m in range(1, 2 * Q):
        cop[m] = 1
    for p in ps:
        cop[0::p] = bytearray(len(cop[0::p]))
    half = Q // 2
    surv_l = bytearray(cop[half + 1:Q])        # index m - (half + 1)
    surv_r = bytearray(cop[Q + 1:2 * Q])       # index m - (Q + 1)
    for e in range(2, Q):
        if not cop[e]:
            continue
        i = bisect.bisect_right(sm, e)
        n_e = sm[i]
        p_e = sm[i - 1]
        # left: multiples m = e t, t >= 2, half < m < Q, m < Q e / n_e  <=>  m * n_e < Q * e
        lo = max(half + 1, 2 * e)
        hi = min(Q - 1, (Q * e - 1) // n_e)
        if lo <= hi:
            start = ((lo + e - 1) // e) * e
            if start <= hi:
                a, b = start - (half + 1), hi - (half + 1)
                surv_l[a:b + 1:e] = bytearray(len(range(a, b + 1, e)))
        # right: Q < m < 2Q, m = e t (t >= 2), m * p_e > Q * e
        lo = max(Q + 1, 2 * e, (Q * e) // p_e + 1)
        hi = 2 * Q - 1
        if lo <= hi:
            start = ((lo + e - 1) // e) * e
            if start <= hi:
                a, b = start - (Q + 1), hi - (Q + 1)
                surv_r[a:b + 1:e] = bytearray(len(range(a, b + 1, e)))
    left = [half + 1 + i for i, v in enumerate(surv_l) if v]
    right = [Q + 1 + i for i, v in enumerate(surv_r) if v]
    pi_l = sum(1 for m in range(half + 1, Q) if isp[m])
    pi_r = sum(1 for m in range(Q + 1, 2 * Q) if isp[m])
    imp_l = [m for m in left if not isp[m]]
    imp_r = [m for m in right if not isp[m]]
    th, TH = THETA[mi], THETA_R[mi]
    return {"Q": Q, "pi_l": pi_l, "B_l": len(left), "I_l": len(imp_l),
            "below": sum(1 for m in imp_l if m * th.denominator < th.numerator * Q),
            "P_l": f"{100 * pi_l / len(left):.2f}", "Ipi_l": f"{len(imp_l) / pi_l:.4f}",
            "min_l": min(imp_l) if imp_l else None,
            "pi_r": pi_r, "B_r": len(right), "I_r": len(imp_r),
            "above": sum(1 for m in imp_r if m * TH.denominator > TH.numerator * Q),
            "P_r": f"{100 * pi_r / len(right):.2f}", "Ipi_r": f"{len(imp_r) / pi_r:.4f}",
            "max_r": max(imp_r) if imp_r else None}


def main() -> int:
    top = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    N = 2 * 9699690 + 2
    isp = bytearray([1]) * (N + 1)
    isp[0:2] = b"\x00\x00"
    for i in range(2, isqrt(N) + 1):
        if isp[i]:
            isp[i * i:: i] = bytearray(len(isp[i * i:: i]))
    for mi in range(2, top + 1):
        r = run(mi, isp)
        print(f"     P{mi}# Model B: {r}", flush=True)
        check(r["below"] == 0 and r["above"] == 0, f"P{mi}#: zero Model B breaches below theta* Q and above Theta* Q")
        ra = run(mi, isp, "A")
        print(f"     P{mi}# Model A: {ra}", flush=True)
    print("MODEL B COMPLETE: DONE")
    return 0


if __name__ == "__main__":
    sys.exit(main())
