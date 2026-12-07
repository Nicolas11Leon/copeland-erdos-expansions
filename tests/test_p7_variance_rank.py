"""Independent exact-Fraction tests for Paper 7: variances, k-torsion, exceptions, and F2 rank."""
from __future__ import annotations

import math
import sys
import unittest
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from ceexp.experimental.modular_residues import (  # noqa: E402
    hypercube_corner_rank,
    kth_power_modular_residue,
)


def _ord_mod(a: int, m: int) -> int:
    d = 1
    cur = a % m
    while cur != 1:
        cur = (cur * a) % m
        d += 1
    return d


def _phi(n: int) -> int:
    res = n
    p = 2
    tmp = n
    while p * p <= tmp:
        if tmp % p == 0:
            while tmp % p == 0:
                tmp //= p
            res -= res // p
        p += 1
    if tmp > 1:
        res -= res // tmp
    return res


def _f2_rank(bases: tuple[int, ...]) -> int:
    """Exact rank over F_2 of sign + prime-exponent parity vectors."""
    primes: list[int] = []
    rows: list[int] = []
    for val in bases:
        mask = 1 if val < 0 else 0
        tmp = abs(val)
        p = 2
        while p * p <= tmp:
            if tmp % p == 0:
                cnt = 0
                while tmp % p == 0:
                    tmp //= p
                    cnt ^= 1
                if cnt:
                    if p not in primes:
                        primes.append(p)
                    mask |= 1 << (primes.index(p) + 1)
            p += 1
        if tmp > 1:
            if tmp not in primes:
                primes.append(tmp)
            mask |= 1 << (primes.index(tmp) + 1)
        rows.append(mask)

    rank = 0
    basis: list[int] = []
    for row in rows:
        x = row
        for b in basis:
            lsb = b & -b
            if x & lsb:
                x ^= b
        if x:
            basis.append(x)
            rank += 1
    return rank


class TestP7VarianceAndRank(unittest.TestCase):
    """Exact verification of Paper 7 variance, k-torsion, exception, and Kummer rank theorems."""

    def test_kth_torsion_density_bias_and_monotonicity(self) -> None:
        for b in range(2, 8):
            for m in range(2, 31):
                if math.gcd(b, m) != 1:
                    continue
                d1 = _ord_mod(b, m)
                d_k = d1 // math.gcd(d1, m)
                phi_d = _phi(d_k)
                rho_by_k: dict[int, Fraction] = {}
                for k in (1, 2, 3, 4, 6):
                    ker = sum(1 for u in range(1, d_k + 1) if math.gcd(u, d_k) == 1 and pow(u, k, d_k) == 1)
                    rho_by_k[k] = Fraction(ker, phi_d)
                    val = kth_power_modular_residue(b, k, m * 101)
                    self.assertTrue(Fraction(0) <= val < Fraction(1))
                for k, ell in ((1, 2), (2, 4), (1, 3), (3, 6)):
                    self.assertLessEqual(rho_by_k[k], rho_by_k[ell])

    def test_inverse_crt_exceptions_mean_and_variance(self) -> None:
        expected = {
            (2, 5): (Fraction(33, 64), Fraction(1699, 20480)),
            (3, 7): (Fraction(4375, 8748), Fraction(44641013, 535692528)),
        }
        for (b, k), (exp_mu, exp_var) in expected.items():
            d = _ord_mod(b, k)
            L = math.lcm(k * (b**k), d)
            b_inv_k = pow(b, -1, k)
            mod_kbk = k * (b**k)
            vals: list[Fraction] = []
            for r in range(1, L):
                if math.gcd(r, L) != 1:
                    continue
                c_bk = (-pow(r, -1, b**k)) % (b**k)
                c_k = ((pow(b_inv_k, k * (r - 1), k) - 1) * pow(r, -1, k)) % k
                inv_bk_mod_k = pow(b**k, -1, k)
                t = ((c_k - c_bk) * inv_bk_mod_k) % k
                c_val = (c_bk + (b**k) * t) % mod_kbk
                vals.append(Fraction(c_val, mod_kbk))
            mu = sum(vals) / len(vals)
            var = sum((v - mu) ** 2 for v in vals) / len(vals)
            self.assertEqual(mu, exp_mu)
            self.assertEqual(var, exp_var)

    def test_kth_counterexample_2_1_3005(self) -> None:
        b, m = 2, 3005
        d = _ord_mod(b, m)
        self.assertEqual(d, 100)
        self.assertEqual(math.gcd(m, d), 5)
        L = math.lcm(m, d)
        vals: list[Fraction] = []
        for r in range(1, L):
            if math.gcd(r, L) == 1:
                rhs = (pow(b, m * r, m) - pow(b, m, m)) % m
                j = (rhs * pow(r, -1, m)) % m
                vals.append(Fraction(j, m))
        mu = sum(vals) / len(vals)
        rho = Fraction(vals.count(Fraction(0)), len(vals))
        self.assertEqual(rho, Fraction(1, 8))
        self.assertEqual(mu, Fraction(2, 5))
        self.assertNotEqual(mu, Fraction(1, 2) - rho / 2)

    def test_maximal_f2_rank_and_signed_bases(self) -> None:
        self.assertEqual(_f2_rank((2, 3, 5)), 3)
        self.assertEqual(hypercube_corner_rank((2, 3, 5))[0], 3)
        self.assertEqual(_f2_rank((2, 3, 6)), 2)
        self.assertEqual(hypercube_corner_rank((2, 3, 6))[0], 2)
        self.assertEqual(_f2_rank((2, 3, 5, 6, 10, 15, 30)), 3)
        self.assertEqual(hypercube_corner_rank((2, 3, 5, 6, 10, 15, 30))[0], 3)
        # Signed extension (Corollary cor:sign-disjointness)
        self.assertEqual(_f2_rank((-2, 3, 5)), 3)
        self.assertEqual(_f2_rank((-2, 2, 3)), 3)
        self.assertEqual(_f2_rank((-2, 3, -6)), 2)


if __name__ == "__main__":
    unittest.main()
