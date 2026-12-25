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

if not __debug__:
    raise SystemExit("Verification requires assertions. Run Python without -O or -OO.")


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

    # 2. Gaussian Z[i] Apollonian: bounded-coordinate subgraph (409, 1321, 2713, 3361, 5233) & forward subtree (10369)
    def nm(z: tuple[int, int]) -> int:
        return z[0] * z[0] + z[1] * z[1]

    def gauss_bounded(limit: int) -> tuple[list[int], int]:
        froot = tuple(sorted([(0, 0), (1, 0), (0, 2), (3, 4)]))
        fseen = {froot}
        fh = [(25, froot)]
        fnorms = {1, 4, 25}
        while fh:
            mn, t = heapq.heappop(fh)
            if mn > limit:
                break
            sx = sum(z[0] for z in t)
            sy = sum(z[1] for z in t)
            for i in range(4):
                zn = (2 * sx - 3 * t[i][0], 2 * sy - 3 * t[i][1])
                nn = nm(zn)
                if nn <= limit:
                    nt = tuple(sorted(t[:i] + (zn,) + t[i + 1 :]))
                    if nt not in fseen:
                        fseen.add(nt)
                        if nn > 0:
                            fnorms.add(nn)
                        heapq.heappush(fh, (max(nm(z) for z in nt), nt))
        return sorted(fnorms), len(fseen)

    # Bounded-coordinate subgraph with all four norms <= 15,000 (and <= 250,000 for Table 1 N_2 mean & count)
    fnorms_15k, _ = gauss_bounded(15_000)
    assert sorted(set(n % 24 for n in fnorms_15k)) == [0, 1, 4, 9, 12, 16]
    f_primes = [n for n in fnorms_15k if is_prime_small(n)]
    assert f_primes[:5] == [409, 1321, 2713, 3361, 5233]
    assert all(p % 24 == 1 for p in f_primes)

    fnorms_250k, states_250k = gauss_bounded(250_000)
    assert states_250k == 3592 and len(fnorms_250k) == 931
    assert sorted(set(n % 24 for n in fnorms_250k)) == [0, 1, 4, 9, 12, 16]
    assert fnorms_250k[:120] == fnorms_15k[:120]

    # Strictly norm-increasing forward subtree from (0, 1, 2i, 3+4i)
    froot = tuple(sorted([(0, 0), (1, 0), (0, 2), (3, 4)]))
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
    print(
        f"  [OK] Gaussian Z[i] bounded subgraph (250k: {states_250k} states, {len(fnorms_250k)} norms, "
        f"primes {f_primes[:5]}) & {b_pyth}/{b_pyth} Pythagorean boundary verified"
    )

    # 3. Theorem 3.1(2) & Remark 3.2: Single-plane Soddy 3D == Eisenstein norms <= 1,000 + Northshield bridge
    s_plane = soddy_3d_plane(1000)
    eisen = {x * x + x * y + y * y for x in range(40) for y in range(40) if 1 <= x * x + x * y + y * y <= 1000}
    assert s_plane == eisen and len(s_plane) == 277
    admis_mod3_1k = [n for n in range(1, 1001) if (n % 3) in (0, 1)]
    assert len(admis_mod3_1k) - len(s_plane) == 390
    for bary in ((1, 1, 1, -1), (12, 12, 3, -8)):
        a, b, c, d = bary
        assert (a + b + c + d) ** 2 == a * a + b * b + c * c + d * d
        tot = a + b + c + d
        ks = (tot - a, tot - b, tot - c, tot - d)
        assert sum(ks) ** 2 == 3 * sum(x * x for x in ks)
        bary2 = (-a, a + b, a + c, a + d)
        tot2 = sum(bary2)
        ks2 = tuple(tot2 - v for v in bary2)
        assert ks2 == (sum(ks) - 2 * ks[0], ks[1], ks[2], ks[3])
    print("  [OK] Theorem 3.1(2) & Remark 3.2 Soddy plane == Eisenstein norms (277/277, 390 vs mod-3) & Northshield bridge verified")

    # 4. Theorem 3.1(1,3): Full Soddy 3D mod-3 filter & 0 omissions up to K=500
    s_full = soddy_3d_full(500)
    expected_s = [n for n in range(1, 501) if (n % 3) in (0, 1)]
    assert s_full == expected_s and len(s_full) == 333
    print("  [OK] Theorem 3.1(1,3) Full Soddy 3D mod-3 filter & 0 omissions (333/333 <= 500)")

    # 5. Table 1 N_2 means & Table 2 certified CF protocol (exact integer rounding bounds)
    def n2_mean(vals: list[int]) -> float:
        return sum(pow(2, n, n) / n for n in vals) / len(vals)

    sp_sorted = sorted(s_plane)
    assert f"{n2_mean(ap):.4f}" == "0.3630"
    assert f"{n2_mean(fnorms_250k):.4f}" == "0.4169"
    assert f"{n2_mean(sp_sorted):.4f}" == "0.2557"
    assert f"{n2_mean(s_full):.4f}" == "0.3105"

    def exact_k_4dp(pos_terms: list[int]) -> int:
        count = len(pos_terms)
        p_val = math.prod(pos_terms)
        k = round(10000 * math.exp(sum(math.log(v) for v in pos_terms) / count))
        while not ((2 * k - 1) ** count < p_val * 20000**count < (2 * k + 1) ** count):
            k += 1 if p_val * 20000**count >= (2 * k + 1) ** count else -1
        assert (2 * k - 1) ** count < p_val * 20000**count < (2 * k + 1) ** count
        return k

    dig_ap_333 = "".join(str(x) for x in ap[:120])
    dig_ap_350 = "".join(str(x) for x in ap)[:350]
    dig_gf_350 = "".join(str(x) for x in fnorms_250k)[:350]
    dig_gf_445 = "".join(str(x) for x in fnorms_250k[:120])
    dig_sp_320 = "".join(str(x) for x in sp_sorted[:120])
    dig_sp_350 = "".join(str(x) for x in sp_sorted)[:350]
    dig_s3_288 = "".join(str(x) for x in s_full[:120])
    dig_s3_350 = "".join(str(x) for x in s_full)[:350]

    cf_specs = [
        ("2D 333d cap=250", dig_ap_333, 333, 250, 249, "cap", 27544, "266", 3),
        ("2D 333d cap=10000", dig_ap_333, 333, 10000, 333, "uncert.", 25519, "266", 3),
        ("2D 350d cap=250", dig_ap_350, 350, 250, 249, "cap", 27544, "266", 3),
        ("2D 350d cap=10000", dig_ap_350, 350, 10000, 350, "uncert.", 25784, "976", 3),
        ("Z[i] 350d cap=250", dig_gf_350, 350, 250, 249, "cap", 26075, "352", 3),
        ("Z[i] 350d cap=10000", dig_gf_350, 350, 10000, 332, "uncert.", 27453, "1943", 4),
        ("Z[i] 445d cap=10000", dig_gf_445, 445, 10000, 426, "uncert.", 27084, "14385", 5),
        ("Plane 320d cap=250", dig_sp_320, 320, 250, 249, "cap", 25857, "393", 3),
        ("Plane 320d cap=10000", dig_sp_320, 320, 10000, 302, "uncert.", 27575, "393", 3),
        ("Plane 350d cap=10000", dig_sp_350, 350, 10000, 337, "uncert.", 26793, "393", 3),
        ("3D 288d cap=250", dig_s3_288, 288, 250, 56, "uncert.", 1919916, "1009069822531585", 106),
        ("3D 288d cap=10000", dig_s3_288, 288, 10000, 56, "uncert.", 1919916, "1009069822531585", 106),
        ("3D 350d cap=250", dig_s3_350, 350, 250, 56, "uncert.", 1919916, "1009069822531585", 106),
        ("3D 350d cap=10000", dig_s3_350, 350, 10000, 56, "uncert.", 1919916, "1009069822531585", 106),
    ]
    for label, digits, exp_len, cap, exp_pos, exp_stop, exp_k, exp_pfx, exp_max_len in cf_specs:
        assert len(digits) == exp_len, f"{label}: len={len(digits)} != {exp_len}"
        cf_vals = list(certified_interval(continued_fraction, digits, max_terms=cap))
        assert cf_vals[0] == 0
        pos = cf_vals[1:]
        stop = "cap" if len(cf_vals) == cap else "uncert."
        k_int = exact_k_4dp(pos)
        max_str = str(max(pos))
        assert len(pos) == exp_pos, f"{label}: pos={len(pos)} != {exp_pos}"
        assert stop == exp_stop, f"{label}: stop={stop} != {exp_stop}"
        assert k_int == exp_k, f"{label}: K={k_int} != {exp_k}"
        assert max_str.startswith(exp_pfx) and len(max_str) == exp_max_len, f"{label}: max={max_str[:20]} ({len(max_str)}d)"
    print(f"  [OK] Table 1 N_2 means & all {len(cf_specs)} Table 2 certified CF rows (integer-bounded K) verified")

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
