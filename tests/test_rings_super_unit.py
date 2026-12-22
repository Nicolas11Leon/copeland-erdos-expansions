"""Super-unit irreducibles, prime-purity thresholds and hereditary trees (#446).

The tables of Paper 22 (``LP26v``, Tables 1 and 2), Paper 23 (``LP26w``: the upper wall, the
largest coprime composite survivors of base 2, the atlas of the thresholds) and Paper 24
(``LP26x``: the trees of bases 10 and 2), against oracles of their definitions on small cases.
The deep rows of the frontier of base 2 (``k = 18`` to ``20``), of the survivors of base 2
(``k = 17`` to ``20``) and of the subtrees of base 10 run with ``CEEXP_RINGS_SLOW=1``.
"""

from __future__ import annotations

import math
import os
import unittest
from fractions import Fraction

from ceexp.constant import primes_up_to
from ceexp.generators import (
    PrimePurityCertificate,
    certify_prime_purity_thresholds,
    decimal_level_irreducibles,
    decimal_super_unit_irreducibles,
    hereditary_irreducible_tree,
    super_unit_wall,
)
from ceexp.generators.rings import _factor, _has_divisor_between
from ceexp.residue import _is_prime_mr

SLOW = os.environ.get("CEEXP_RINGS_SLOW") == "1"


def divisors(n: int) -> list[int]:
    return [d for d in range(1, n + 1) if n % d == 0]


def super_unit_by_definition(m: int, base: int, k: int) -> bool:
    """m in M_k: m > b^k, b does not divide m, and no a, c in (b^k, m) with a c = m b^k."""
    bound = base**k
    if m <= bound or m % base == 0:
        return False
    return not any((m * bound) % a == 0 and bound < (m * bound) // a < m for a in range(bound + 1, m))


def level_by_definition(m: int, base: int, k: int) -> bool:
    """m in D_k: no a, c < b^k with a c = m b^k."""
    bound = base**k
    return not any((m * bound) % a == 0 and (m * bound) // a < bound for a in range(1, bound))


def smooth_neighbours(base: int, limit: int) -> list[int]:
    primes = sorted(_factor(base))
    out = [1]
    for p in primes:
        grown = []
        for n in out:
            while n <= limit:
                grown.append(n)
                n *= p
        out = grown
    return sorted(out)


class TestDefinitions(unittest.TestCase):
    def test_membership_against_the_definitions(self) -> None:
        for base in (2, 3, 4, 6, 10, 12, 15):
            for k in (1, 2, 3):
                bound = base**k
                if bound > 250:
                    continue
                level = {p: e * k for p, e in _factor(base).items()}
                cache: dict[tuple[int, ...], list[int]] = {}
                below = [m for m in range(1, bound) if not _has_divisor_between(_factor(m), level, m, bound, cache)]
                self.assertEqual(below, decimal_level_irreducibles(k, base=base), (base, k))
                self.assertEqual(below, [m for m in range(1, bound) if level_by_definition(m, base, k)])
                limit = 3 * bound
                above = decimal_super_unit_irreducibles(k, base=base, limit=limit)
                self.assertEqual(above, [m for m in range(bound + 1, limit + 1) if super_unit_by_definition(m, base, k)], (base, k))
                coprime = decimal_super_unit_irreducibles(k, base=base, limit=limit, coprime=True)
                self.assertEqual(coprime, [m for m in above if math.gcd(m, base) == 1])

    def test_the_wall_is_the_largest_ratio_of_consecutive_divisors(self) -> None:
        for base in range(2, 40):
            for k in (1, 2, 3):
                ds = divisors(base**k)
                self.assertEqual(super_unit_wall(k, base=base), max(Fraction(v, u) for u, v in zip(ds, ds[1:])), (base, k))
        # Above the wall only primes are super-unit irreducibles (Paper 23, Theorem 2.1).
        for base, k in ((10, 1), (22, 2), (102, 1)):
            wall = super_unit_wall(k, base=base)
            top = (math.ceil(wall) + 2) * base**k
            for m in decimal_super_unit_irreducibles(k, base=base, limit=top):
                if Fraction(m, base**k) > wall:
                    self.assertTrue(_is_prime_mr(m), (base, k, m))
        self.assertEqual(super_unit_wall(1, base=102), Fraction(17, 6))
        self.assertIn(17**2, decimal_super_unit_irreducibles(1, base=102))

    def test_the_tree_against_its_definition(self) -> None:
        for base, k in ((2, 8), (3, 5), (4, 4), (6, 3), (10, 3), (12, 2)):
            levels = {j: set(decimal_level_irreducibles(j, base=base)) for j in range(1, k + 1)}
            for nonzero in (False, True):
                expected = [
                    m
                    for m in range(1, base**k)
                    if all(m // base ** (k - j) in levels[j] for j in range(1, k + 1))
                    and (not nonzero or 0 not in digits_of(m, base))
                ]
                self.assertEqual(hereditary_irreducible_tree(k, base=base, nonzero=nonzero), expected, (base, k, nonzero))
            # Exponential growth (Paper 24, Theorem 3.1).
            self.assertGreaterEqual(len(hereditary_irreducible_tree(k, base=base)), base ** (k // 2))
            self.assertGreaterEqual(len(hereditary_irreducible_tree(k, base=base, nonzero=True)), (base - 1) ** (k // 2))

    def test_subtrees_below_a_root(self) -> None:
        full = hereditary_irreducible_tree(4, base=10)
        # 523 lies in D_3 and four of its children in D_4, but its prefix 52 is no node of T_2.
        for root in (5, 7, 9, 53, 70, 99, 512, 523):
            digits = len(str(root))
            self.assertEqual(hereditary_irreducible_tree(4, base=10, root=root), [m for m in full if m // 10 ** (4 - digits) == root])
        self.assertEqual(hereditary_irreducible_tree(3, base=10, root=4), [])  # 4 is no node of T_1
        self.assertEqual(hereditary_irreducible_tree(3, base=10, nonzero=True, root=70), [])
        self.assertEqual(hereditary_irreducible_tree(2, base=10, root=75), [75])


def digits_of(m: int, base: int) -> list[int]:
    out = []
    while m:
        m, r = divmod(m, base)
        out.append(r)
    return out[::-1]


class TestPaper22LevelTables(unittest.TestCase):
    def test_fermat_frontiers_and_odd_prime_powers(self) -> None:
        # Table 1: the least odd composite of D_k^(2), k = 4 to 20 (18 to 20 slow), and the least
        # composite coprime to p of D_K^(p) for odd prime powers.
        frontier = {
            4: 15, 5: 25, 6: 51, 7: 85, 8: 185, 9: 289, 10: 629, 11: 1139, 12: 2227, 13: 4369,
            14: 8777, 15: 17161, 16: 33667, 17: 66049, 18: 133897, 19: 264967, 20: 527621,
        }
        for k, expected in frontier.items():
            if k > 17 and not SLOW:
                continue
            with self.subTest(k=k):
                level = decimal_level_irreducibles(k, base=2)
                self.assertEqual(next(m for m in level if m % 2 and not _is_prime_mr(m)), expected)
        for p, k, expected in ((3, 3, 20), (3, 4, 55), (3, 5, 121), (3, 6, 319), (3, 7, 841), (5, 3, 49), (5, 4, 203), (7, 3, 106)):
            level = decimal_level_irreducibles(k, base=p)
            self.assertEqual(next(m for m in level if m % p and not _is_prime_mr(m)), expected, (p, k))


class TestPaper23UpperWall(unittest.TestCase):
    # Table "Sharp Universal Upper Wall": b, k, W_k(b), composites of M_k^(b) in
    # (b^k, (ceil(W) + 1) b^k), their largest m / b^k (5 decimals), how many exceed p_1 and W.
    TABLE = (
        (2, 10, Fraction(2), 123, "1.84668", 0),
        (3, 7, Fraction(3), 596, "2.85368", 0),
        (5, 5, Fraction(5), 1594, "4.55584", 0),
        (10, 1, Fraction(5, 2), 5, "2.50000", 1),
        (10, 2, Fraction(2), 34, "1.94000", 0),
        (10, 5, Fraction(2), 18241, "1.99996", 0),
        (6, 6, Fraction(2), 6411, "1.99970", 0),
        (12, 4, Fraction(2), 3304, "1.99952", 0),
        (30, 3, Fraction(2), 3811, "1.99948", 0),
        (22, 2, Fraction(11, 4), 198, "2.75000", 8),
        (22, 3, Fraction(2), 3218, "1.99962", 0),
        (26, 2, Fraction(13, 4), 296, "3.25000", 24),
        (26, 3, Fraction(2), 5376, "1.99966", 0),
        (34, 2, Fraction(17, 4), 558, "4.25000", 70),
        (34, 3, Fraction(17, 8), 13010, "2.12500", 39),
        (38, 2, Fraction(19, 4), 734, "4.75000", 122),
        (39, 2, Fraction(3), 747, "2.98028", 0),
        (65, 2, Fraction(5), 2288, "4.99290", 0),
    )

    def test_upper_wall_table(self) -> None:
        for base, k, wall, count, largest, above_p1 in self.TABLE:
            with self.subTest(base=base, k=k):
                bound = base**k
                self.assertEqual(super_unit_wall(k, base=base), wall)
                found = decimal_super_unit_irreducibles(k, base=base, limit=(math.ceil(wall) + 1) * bound - 1)
                composites = [m for m in found if not _is_prime_mr(m)]
                self.assertEqual(len(composites), count)
                self.assertEqual(f"{max(composites) / bound:.5f}", largest)
                p1 = min(_factor(base))
                self.assertEqual(sum(1 for m in composites if m > p1 * bound), above_p1)
                self.assertFalse([m for m in composites if Fraction(m, bound) > wall])
                # The default limit is the wall itself: the same composites.
                self.assertEqual([m for m in decimal_super_unit_irreducibles(k, base=base) if not _is_prime_mr(m)], composites)

    # Table "largest coprime composite survivor M_max(2, k)", k = 3 to 20.
    M_MAX_BASE_2 = {
        3: 9, 4: 21, 5: 49, 6: 93, 7: 217, 8: 427, 9: 961, 10: 1891, 11: 3937, 12: 7781,
        13: 16129, 14: 31877, 15: 64643, 16: 129667, 17: 259081, 18: 519811, 19: 1042441,
        20: 2083337,
    }

    def test_largest_coprime_composite_survivors_of_base_2(self) -> None:
        for k, expected in self.M_MAX_BASE_2.items():
            if k > 16 and not SLOW:
                continue
            with self.subTest(k=k):
                survivors = decimal_super_unit_irreducibles(k, base=2, coprime=True)
                self.assertEqual(max(m for m in survivors if not _is_prime_mr(m)), expected)
                bound = (2 ** ((k + 1) // 2) - 1) * (2 ** -(-(k + 1) // 2) - 1)
                self.assertLessEqual(expected, bound)


class TestThresholds(unittest.TestCase):
    # Paper 23, table "mirror atlas": b, theta*, (p*, u*), L_L, Theta*, (p_*, u_*), L_R,
    # theta* Theta* to 5 decimals.
    ATLAS = (
        (6, (37, 48), 48, (47, 36), 48, "1.00637"),
        (10, (11, 16), 16, (3, 2), 16, "1.03125"),
        (14, (17, 28), 28, (13, 8), 28, "0.98661"),
        (15, (137, 225), 225, (2, 1), 3, "1.21778"),
        (21, (11, 21), 21, (19, 9), 21, "1.10582"),
        (22, (5, 8), 8, (7, 4), 8, "1.09375"),
        (26, (5, 8), 104, (7, 4), 8, "1.09375"),
        (30, (13, 15), 24, (7, 6), 24, "1.01111"),
        (33, (37, 81), 81, (79, 33), 81, "1.09353"),
        (34, (137, 256), 256, (127, 68), 256, "0.99948"),
        (35, (2, 5), 125, (23, 7), 25, "1.31429"),
        (38, (157, 256), 256, (7, 4), 16, "1.07324"),
        (39, (41, 81), 81, (7, 3), 9, "1.18107"),
        (42, (5, 6), 12, (5, 4), 12, "1.04167"),
        (55, (2, 5), 5, (3, 1), 5, "1.20000"),
        (66, (13, 16), 16, (5, 4), 16, "1.01562"),
        (70, (3, 4), 14, (3, 2), 4, "1.12500"),
        (105, (2, 3), 15, (2, 1), 3, "1.33333"),
        (210, (11, 12), 70, (11, 10), 40, "1.00833"),
        (254, (4099, 8128), 8128, (8123, 4096), 8128, "1.00012"),
        (2310, (37, 40), 40, (13, 12), 40, "1.00208"),
        (30030, (17, 18), 70, (17, 16), 60, "1.00347"),
        (510510, (37, 39), 96, (19, 18), 60, "1.00142"),
    )
    # Paper 22, Table 2: theta*(b) and its pair, for the bases of the atlas and 254.
    PAPER_22 = {
        6: (37, 48), 10: (11, 16), 14: (17, 28), 15: (137, 225), 21: (11, 21), 30: (13, 15),
        35: (2, 5), 42: (5, 6), 70: (3, 4), 105: (2, 3), 210: (11, 12), 254: (4099, 8128),
        2310: (37, 40), 30030: (17, 18), 510510: (37, 39),
    }

    def test_atlas_of_the_thresholds(self) -> None:
        for base, low, low_window, high, high_window, product in self.ATLAS:
            with self.subTest(base=base):
                cert = certify_prime_purity_thresholds(base)
                self.assertEqual(cert, PrimePurityCertificate(base, Fraction(*low), low, low_window, Fraction(*high), high, high_window))
                self.assertEqual(f"{float(cert.lower_threshold * cert.upper_threshold):.5f}", product)
                self.assertTrue(cert.verify())
                p1 = min(_factor(base))
                self.assertTrue(Fraction(1, p1) < cert.lower_threshold < 1 < cert.upper_threshold < p1)
        for base, pair in self.PAPER_22.items():
            cert = certify_prime_purity_thresholds(base)
            self.assertEqual((cert.lower_threshold, cert.lower_witness), (Fraction(*pair), pair))

    def test_thresholds_against_every_prime_below_a_bound(self) -> None:
        # An oracle with no window: every prime below 2 * 10^4 that does not divide b.
        for base in (6, 10, 14, 15, 22, 30, 35, 42, 70, 105, 210):
            smooth = smooth_neighbours(base, 1 << 40)
            low = high = None
            for p in primes_up_to(20_000):
                if base % p == 0:
                    continue
                i = next(j for j, s in enumerate(smooth) if s > p)
                below, above = Fraction(p, smooth[i - 1]), Fraction(p, smooth[i])
                low = above if low is None or above < low else low
                high = below if high is None or below > high else high
            cert = certify_prime_purity_thresholds(base)
            self.assertEqual((cert.lower_threshold, cert.upper_threshold), (low, high), base)

    def test_radical_invariance_and_base_10(self) -> None:
        for small, large in ((6, 12), (6, 18), (10, 20), (10, 1000), (30, 60), (254, 508)):
            a, b = certify_prime_purity_thresholds(small), certify_prime_purity_thresholds(large)
            self.assertEqual((a.lower_threshold, a.upper_threshold), (b.lower_threshold, b.upper_threshold))
        cert = certify_prime_purity_thresholds(10)
        self.assertEqual((cert.lower_threshold, cert.upper_threshold), (Fraction(11, 16), Fraction(3, 2)))

    def test_verify_rejects_a_wrong_certificate(self) -> None:
        cert = certify_prime_purity_thresholds(10)
        wrong = (
            PrimePurityCertificate(10, Fraction(3, 4), (3, 4), 16, Fraction(3, 2), (3, 2), 16),  # 11/16 beats it
            PrimePurityCertificate(10, Fraction(11, 16), (11, 16), 16, Fraction(7, 5), (7, 5), 16),  # 3/2 beats it
            PrimePurityCertificate(10, Fraction(11, 16), (11, 16), 8, Fraction(3, 2), (3, 2), 16),  # window too small
            PrimePurityCertificate(10, Fraction(11, 16), (11, 16), 15, Fraction(3, 2), (3, 2), 16),  # 15 is not smooth
            PrimePurityCertificate(10, Fraction(11, 16), (11, 32), 16, Fraction(3, 2), (3, 2), 16),  # wrong neighbour
            PrimePurityCertificate(10, Fraction(11, 16), (11, 16), 16, Fraction(3, 2), (3, 2), 2),  # window below 3
            PrimePurityCertificate(9, Fraction(11, 16), (11, 16), 16, Fraction(3, 2), (3, 2), 16),  # a prime power
            PrimePurityCertificate(10, Fraction(11, 16), (11, 16), 16, Fraction(3, 2), (6, 4), 16),  # 5 precedes 6
            PrimePurityCertificate(10, Fraction(11, 16), (11, 16), 16, Fraction(3, 2), (3, 2), 4),  # 8/5 in [4, 8]
            PrimePurityCertificate(10, Fraction(11, 16), (11, 16), 16, Fraction(3, 2), (9, 6), 16),  # 9 is no prime
        )
        self.assertTrue(cert.verify())
        for bad in wrong:
            self.assertFalse(bad.verify(), bad)


class TestPaper24Trees(unittest.TestCase):
    def test_base_10_levels(self) -> None:
        # Table "level cardinalities of T_k^(10)": zero-free and full trees, and their subtrees
        # with a first digit of 7 or more.
        nonzero = {1: 5, 2: 32, 3: 180, 4: 1022, 5: 6034, 6: 37155}
        full = {1: 5, 2: 36, 3: 226, 4: 1398, 5: 9044}
        nonzero_high = {1: 3, 2: 24, 3: 158, 4: 978, 5: 5962, 6: 37082}
        full_high = {1: 3, 2: 27, 3: 199, 4: 1337, 5: 8939}
        for k, count in nonzero.items():
            tree = hereditary_irreducible_tree(k, base=10, nonzero=True)
            self.assertEqual(len(tree), count)
            self.assertEqual(sum(1 for m in tree if m // 10 ** (k - 1) >= 7), nonzero_high[k])
        for k, count in full.items():
            tree = hereditary_irreducible_tree(k, base=10)
            self.assertEqual(len(tree), count)
            self.assertEqual(sum(1 for m in tree if m // 10 ** (k - 1) >= 7), full_high[k])

    def test_base_10_subtrees(self) -> None:
        # Table "zero-free subtree evolution by leading digit", k = 1 to 14.
        rows = {
            5: (1, 4, 8, 15, 22, 23, 21, 15, 10, 9, 3, 1, 1, 0),
            6: (1, 4, 14, 29, 50, 50, 56, 36, 32, 23, 9, 5, 3, 1),
            7: (1, 7, 29, 85, 176, 297, 422, 536, 585, 607, 503, 457, 357, 250),
        }
        depth = {5: 14, 6: 14, 7: 14} if SLOW else {5: 10, 6: 10, 7: 7}
        for root, counts in rows.items():
            for k in range(1, depth[root] + 1):
                with self.subTest(root=root, k=k):
                    self.assertEqual(len(hereditary_irreducible_tree(k, base=10, nonzero=True, root=root)), counts[k - 1])
        if SLOW:
            # The last node below 6, and the level after it.
            self.assertEqual(hereditary_irreducible_tree(15, base=10, nonzero=True, root=6), [655399466398913])
            self.assertEqual(hereditary_irreducible_tree(16, base=10, nonzero=True, root=6), [])

    def test_base_2_census(self) -> None:
        # Table "binary hereditary tree": nodes, odd nodes and odd primes, k = 2 to 15.
        census = {
            2: (2, 1, 1), 3: (4, 2, 2), 4: (7, 3, 2), 5: (13, 6, 4), 6: (22, 9, 5), 7: (39, 17, 9),
            8: (69, 30, 12), 9: (121, 52, 23), 10: (211, 90, 35), 11: (376, 165, 57),
            12: (666, 290, 86), 13: (1190, 524, 140), 14: (2139, 949, 240), 15: (3838, 1699, 396),
        }
        for k, (nodes, odd, odd_primes) in census.items():
            tree = hereditary_irreducible_tree(k, base=2)
            odds = [m for m in tree if m % 2]
            self.assertEqual((len(tree), len(odds), sum(1 for m in odds if _is_prime_mr(m))), (nodes, odd, odd_primes), k)


class TestArguments(unittest.TestCase):
    def test_errors(self) -> None:
        for call in (
            lambda: decimal_super_unit_irreducibles(0),
            lambda: decimal_super_unit_irreducibles(1, base=1),
            lambda: hereditary_irreducible_tree(0),
            lambda: hereditary_irreducible_tree(2, root=0),
            lambda: hereditary_irreducible_tree(2, root=100),
            lambda: super_unit_wall(0),
            lambda: certify_prime_purity_thresholds(1),
            lambda: certify_prime_purity_thresholds(8),  # a prime power
            lambda: certify_prime_purity_thresholds(7),
        ):
            with self.assertRaises(ValueError):
                call()
        for call in (
            lambda: decimal_super_unit_irreducibles(1.0),  # type: ignore[arg-type]
            lambda: decimal_super_unit_irreducibles(True),
            lambda: decimal_super_unit_irreducibles(1, limit=30.0),  # type: ignore[arg-type]
            lambda: decimal_super_unit_irreducibles(1, coprime=1),  # type: ignore[arg-type]
            lambda: hereditary_irreducible_tree(2, nonzero=None),  # type: ignore[arg-type]
            lambda: hereditary_irreducible_tree(2, root=5.0),  # type: ignore[arg-type]
            lambda: super_unit_wall(1, base=10.0),  # type: ignore[arg-type]
            lambda: certify_prime_purity_thresholds(10.0),  # type: ignore[arg-type]
        ):
            with self.assertRaises(TypeError):
                call()
        self.assertEqual(decimal_super_unit_irreducibles(2, limit=100), [])
        self.assertEqual(decimal_super_unit_irreducibles(1, limit=11), [11])


if __name__ == "__main__":
    unittest.main()
