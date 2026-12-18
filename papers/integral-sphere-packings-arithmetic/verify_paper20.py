#!/usr/bin/env python3
"""Exact verifier for Paper 20:
Arithmetic Dynamics of Integral Sphere Packings: Mod-24/Mod-3 Extinction Filters,
Single-Plane Eisenstein Collapse, 3D Soddy Completeness, CF Seismograph, and R^{2,1} Euler Bricks.
Runs cleanly on stdlib, gmpy2, and rust backends.
"""
from __future__ import annotations

import heapq
import math
import time

import ceexp
from ceexp import _backend, certified_interval, continued_fraction


def apollonian_2d(kmax: int) -> list[int]:
    root = (0, 1, 1, 4)
    seen = {root}
    h = [(4, root)]
    cs = {1, 4}
    while h:
        mk, t = heapq.heappop(h)
        if mk > kmax:
            break
        s = sum(t)
        for i in range(4):
            kn = 2 * s - 3 * t[i]
            if kn > t[i] and kn <= kmax:
                nt = tuple(sorted(t[:i] + (kn,) + t[i + 1 :]))
                if nt not in seen:
                    seen.add(nt)
                    cs.add(kn)
                    heapq.heappush(h, (nt[-1], nt))
    return sorted(cs)


def soddy_3d_plane(kmax: int) -> set[int]:
    root = (1, 1, 1, 3)
    seen = {root}
    h = [(3, root)]
    cs = {1, 3}
    while h:
        mk, t = heapq.heappop(h)
        if mk > kmax:
            break
        s = sum(t)
        for i in range(4):
            kn = s - 2 * t[i]
            if kn > t[i] and kn <= kmax:
                nt = tuple(sorted(t[:i] + (kn,) + t[i + 1 :]))
                if nt not in seen:
                    seen.add(nt)
                    cs.add(kn)
                    heapq.heappush(h, (nt[-1], nt))
    return cs


def soddy_3d_full(kmax: int) -> list[int]:
    root = (0, 0, 1, 1, 1)
    seen = {root}
    h = [(1, root)]
    cs = {1}
    while h:
        mk, t = heapq.heappop(h)
        if mk > kmax:
            break
        s = sum(t)
        for i in range(5):
            kn = s - 2 * t[i]
            if kn > t[i] and kn <= kmax:
                nt = tuple(sorted(t[:i] + (kn,) + t[i + 1 :]))
                if nt not in seen:
                    seen.add(nt)
                    cs.add(kn)
                    heapq.heappush(h, (nt[-1], nt))
    return sorted(cs)


def is_prime_small(n: int) -> bool:
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def main() -> None:
    t0 = time.perf_counter()
    print(f"Paper 20 verifier | ceexp {ceexp.__version__} | backend={_backend.current_backend()}")

    # 1. Theorem 2.1: Apollonian 2D (0,1,1,4) mod-24 orbit, extinction filter & omissions
    ap = apollonian_2d(15_000)
    ap_set = set(ap)
    assert sorted(set(k % 24 for k in ap)) == [0, 1, 4, 9, 12, 16]
    admis_ap = [n for n in range(1, 15_001) if (n % 24) in (0, 1, 4, 9, 12, 16)]
    omissions_ap = [n for n in admis_ap if n not in ap_set]
    assert len(ap) == 3646 and len(omissions_ap) == 104
    for p in (2, 3, 5, 7):
        e = 1
        while p**e <= 15_000:
            if e % 2 == 1:
                assert (p**e) not in ap_set
            else:
                assert (p**e) in ap_set
            e += 1
    assert 73 in ap_set and (73 * 73) in ap_set
    print("  [OK] Theorem 2.1 Apollonian 2D mod-24 filter, odd-power extinction & 104 omissions verified")

    # 2. Gaussian Z[i] Apollonian: full orbit (409, 1321, 2713, 3361, 5233) & forward subtree (10369)
    def nm(z: tuple[int, int]) -> int:
        return z[0] * z[0] + z[1] * z[1]

    # Full orbit through minimal root (0, -1, 1, 2i) up to norm 15,000
    froot = tuple(sorted([(0, 0), (1, 0), (0, 2), (3, 4)]))
    fseen = {froot}
    fh = [(25, froot)]
    fnorms = {1, 4, 25}
    while fh:
        mn, t = heapq.heappop(fh)
        if mn > 15_000:
            break
        sx = sum(z[0] for z in t)
        sy = sum(z[1] for z in t)
        for i in range(4):
            zn = (2 * sx - 3 * t[i][0], 2 * sy - 3 * t[i][1])
            nn = nm(zn)
            if nn <= 15_000:
                nt = tuple(sorted(t[:i] + (zn,) + t[i + 1 :]))
                if nt not in fseen:
                    fseen.add(nt)
                    if nn > 0:
                        fnorms.add(nn)
                    heapq.heappush(fh, (max(nm(z) for z in nt), nt))
    assert sorted(set(n % 24 for n in fnorms)) == [0, 1, 4, 9, 12, 16]
    f_primes = sorted(n for n in fnorms if is_prime_small(n))
    assert f_primes[:5] == [409, 1321, 2713, 3361, 5233]
    assert all(p % 24 == 1 for p in f_primes)

    # Strictly norm-increasing forward subtree from (0, 1, 2i, 3+4i)
    gseen = {froot}
    gh = [(25, froot)]
    gnorms = {1, 4, 25}
    b_pyth = 0
    while gh:
        mn, t = heapq.heappop(gh)
        if mn > 2_000_000:
            break
        sx = sum(z[0] for z in t)
        sy = sum(z[1] for z in t)
        has0 = (0, 0) in t
        for i in range(4):
            zn = (2 * sx - 3 * t[i][0], 2 * sy - 3 * t[i][1])
            nn = nm(zn)
            if nn > nm(t[i]) and nn <= 2_000_000:
                nt = tuple(sorted(t[:i] + (zn,) + t[i + 1 :]))
                if nt not in gseen:
                    gseen.add(nt)
                    gnorms.add(nn)
                    assert not (zn[1] == 0 and zn not in ((0, 0), (1, 0)))
                    assert not (zn[0] == 0 and zn not in ((0, 0), (0, 2)))
                    if has0 and t[i] != (0, 0):
                        rt = math.isqrt(nn)
                        assert rt * rt == nn
                        b_pyth += 1
                    heapq.heappush(gh, (max(nm(z) for z in nt), nt))
    assert sorted(set(n % 24 for n in gnorms)) == [0, 1, 4, 9, 12, 16]
    assert 10369 in gnorms and b_pyth > 200
    print(f"  [OK] Gaussian Z[i] Apollonian full-orbit primes {f_primes[:5]} & {b_pyth}/{b_pyth} Pythagorean boundary verified")

    # 3. Theorem 3.1(2): Single-plane Soddy 3D == Eisenstein norms up to 1,000
    s_plane = soddy_3d_plane(1000)
    eisen = {x * x + x * y + y * y for x in range(40) for y in range(40) if 1 <= x * x + x * y + y * y <= 1000}
    assert s_plane == eisen and len(s_plane) == 277
    print("  [OK] Theorem 3.1(2) Soddy 3D single-plane == Eisenstein norms (277/277 exact <= 1000)")

    # 4. Theorem 3.1(1,3): Full Soddy 3D mod-3 filter & 0 omissions up to K=500
    s_full = soddy_3d_full(500)
    expected_s = [n for n in range(1, 501) if (n % 3) in (0, 1)]
    assert s_full == expected_s and len(s_full) == 333
    print("  [OK] Theorem 3.1(1,3) Full Soddy 3D mod-3 filter & 0 omissions (333/333 <= 500)")

    # 5. Table 1: CF Seismograph — 106-digit spike in Soddy 3D vs Khinchin in Apollonian 2D
    dig_soddy = "".join(str(x) for x in s_full[:120])[:350]
    cf_soddy = list(certified_interval(continued_fraction, dig_soddy, max_terms=250))
    max_soddy = max(cf_soddy[1:])
    assert len(str(max_soddy)) == 106 and str(max_soddy).startswith("1009069822531585")

    dig_ap = "".join(str(x) for x in ap[:120])[:350]
    cf_ap = list(certified_interval(continued_fraction, dig_ap, max_terms=250))
    k_ap = math.exp(sum(math.log(a) for a in cf_ap[1:]) / len(cf_ap[1:]))
    assert max(cf_ap[1:]) == 266 and abs(k_ap - 2.7544) < 0.01
    print(f"  [OK] CF Seismograph verified: Soddy 3D max={len(str(max_soddy))} digits vs Apollonian 2D max=266 (K={k_ap:.4f})")

    # 6. Unit-square Z[sqrt(2)] Pell ladder & Theorem 5.1 R^{2,1} Pythagorean + Dual Twin Euler bricks
    A, B = 2, 0
    for _ in range(25):
        assert A * A - 2 * B * B == 4
        A, B = 3 * A + 4 * B, 2 * A + 3 * B
    for x, y, z in [(3, 4, 5), (5, 12, 13), (8, 15, 17), (7, 24, 25), (20, 21, 29)]:
        a, b, c = x * z, y * z, x * y
        assert a * a - c * c == (x * x) ** 2
        assert b * b - c * c == (y * y) ** 2
        assert a * a + b * b == (z * z) ** 2
        d2 = a * a + b * b - c * c
        assert d2 == x**4 + x * x * y * y + y**4 and math.isqrt(d2) ** 2 != d2
    # Dual twin R^{2,1} Euler brick pair sharing real base (481, 600, f=769)
    for a, b, c, u, v, f, d2 in (
        (481, 600, 360, 319, 480, 769, 461_761),
        (481, 600, 480, 31, 360, 769, 360_961),
    ):
        assert a * a + b * b == f * f
        assert a * a - c * c == u * u
        assert b * b - c * c == v * v
        assert a * a + b * b - c * c == d2 and math.isqrt(d2) ** 2 != d2
    print("  [OK] Unit-square Z[sqrt(2)] Pell ladder, Theorem 5.1 & dual twin R^{2,1} Euler bricks verified")

    print(f"ALL PAPER 20 CHECKS PASSED in {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
