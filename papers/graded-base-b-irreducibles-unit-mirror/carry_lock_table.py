"""Carry-lock column of the cross-paper table (Section 8): zero-carry steps
Delta_j = isqrt(a_{j+1}) - isqrt(a_j) = 0 over the 599 steps between the first 600 terms of each family.
Exact integer arithmetic only (math.isqrt); standard library only."""
from __future__ import annotations

import sys
from math import gcd, isqrt

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError("FAIL: " + msg)
    print("ok  ", msg)


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True


def d_level(m: int, B: int) -> bool:
    """m in D_k: no divisor of m*B strictly inside (m, B)."""
    N = m * B
    return not any(N % a == 0 for a in range(m + 1, B))


def m_level(m: int, B: int, b: int) -> bool:
    """m in M_k: b does not divide m and no divisor of m*B strictly inside (B, m)."""
    if m % b == 0:
        return False
    N = m * B
    return not any(N % a == 0 for a in range(B + 1, m))


def zero_steps(seq: list[int]) -> int:
    s = seq[:600]
    return sum(1 for i in range(599) if isqrt(s[i + 1]) == isqrt(s[i]))


def main() -> int:
    B = 10 ** 4
    primes = [n for n in range(2, 5000) if is_prime(n)]
    d4 = [m for m in range(1, B) if d_level(m, B)]
    d4_imp = [m for m in d4 if not is_prime(m)]
    m4, m = [], B + 1
    while len(m4) < 600:
        if m_level(m, B, 10):
            m4.append(m)
        m += 1
    m4_imp, m = [], B + 1
    while len(m4_imp) < 600:
        if not is_prime(m) and m_level(m, B, 10):
            m4_imp.append(m)
        m += 1
    check(len(d4) == 2105 and len(d4_imp) == 1545, "|D_4^(10)| = 2105, composite impostors 1545")
    table = {"primes": zero_steps(primes), "D4 all": zero_steps(d4), "D4 impostors": zero_steps(d4_imp),
             "M4 all": zero_steps(m4), "M4 impostors": zero_steps(m4_imp)}
    for name, z in table.items():
        print(f"     {name:13s} {z}/599 = {100 * z / 599:.1f}%")
    check(table == {"primes": 534, "D4 all": 582, "D4 impostors": 577, "M4 all": 596, "M4 impostors": 595},
          "zero-carry counts 534, 582, 577, 596, 595 out of 599 steps")
    check(gcd(1, 1) == 1, "done")
    print("ALL CARRY-LOCK CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
