"""The partitioned census of the semiprime zeros of g_2 (Phase 2 of #363, #448)."""

from __future__ import annotations

import json
import random
import sys
import tempfile
import unittest
from math import isqrt
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = ROOT / "scripts"
if not (SCRIPTS_DIR / "census_semiprime_zeros.py").exists():
    raise unittest.SkipTest("scripts/census_semiprime_zeros.py is not packaged in sdist")
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import census_semiprime_zeros as census  # noqa: E402

from ceexp import primes_up_to  # noqa: E402
from ceexp.residue import _is_prime_mr  # noqa: E402

ARCHIVE = ROOT / "docs" / "campaigns" / "semiprime_zeros_base2" / "manifest.json"
# Paper 19, Theorem 4.1: the three zeros up to 10^10.
PAPER_19 = [[89, 233, 20737], [127, 1801, 228727], [73, 48544121, 3543720833]]


def g2(n: int, primes: tuple[int, int]) -> int:
    """g_2(pq) = sum over d | pq of mu(pq / d) f_2(d), with f_2(d) = 2^d mod d and f_2(1) = 0."""
    p, q = primes

    def f(d: int) -> int:
        return pow(2, d, d) if d > 1 else 0

    return f(n) - f(p) - f(q) + f(1)


class TestCriterion(unittest.TestCase):
    def test_zero_iff_two_to_the_n_is_four(self) -> None:
        rng = random.Random(448)
        primes = [p for p in primes_up_to(20_000) if p > 2]
        for _ in range(2_000):
            p, q = sorted(rng.sample(primes, 2))
            n = p * q
            self.assertEqual(g2(n, (p, q)), pow(2, n, n) - 4)
        for p, q, n in PAPER_19:
            self.assertEqual(g2(n, (p, q)), 0)


class TestCensus(unittest.TestCase):
    def census(self, lo: int, hi: int) -> tuple[list[census.Zero], int]:
        primes, orders = census.odd_order_primes(isqrt(hi))
        return census.census_range(lo, hi, primes, orders, {})

    def test_paper_19(self) -> None:
        zeros, scanned = self.census(0, 10**10)
        self.assertEqual([list(z) for z in zeros], PAPER_19)
        self.assertEqual(scanned, 173_839)
        self.assertEqual(len(census.odd_order_primes(10**5)[0]), 2_797)  # odd-order primes below 10^5
        self.assertEqual([list(z) for z in self.census(0, 10**7)[0]], PAPER_19[:2])

    def test_against_every_semiprime(self) -> None:
        # The independent segment: every semiprime below 2 * 10^6, with no order or congruence.
        brute, tested = census.independent_zeros(2 * 10**6)
        self.assertEqual(tested, 328_564)
        self.assertEqual(brute, self.census(0, 2 * 10**6)[0])
        for bound in (20_736, 20_737, 228_726, 228_727):
            self.assertEqual(census.independent_zeros(bound)[0], self.census(0, bound)[0], bound)

    def test_every_zero_holds_the_obstructions(self) -> None:
        # Paper 19: odd orders, q = 2 (mod ord_p(2)), 2^(p - 2) = 1 (mod q), p, q = +-1 (mod 8).
        from ceexp import multiplicative_order

        for p, q, n in PAPER_19:
            t = multiplicative_order(2, p)
            self.assertEqual((t % 2, (q - 2) % t, pow(2, p - 2, q), p % 8 in (1, 7), q % 8 in (1, 7)), (1, 0, 1, True, True))
            self.assertTrue(_is_prime_mr(p) and _is_prime_mr(q) and n == p * q)

    def test_partitions_do_not_change_the_census(self) -> None:
        bound = 10**9
        runs = [census.run_census(bound, k) for k in (1, 3, 7)]
        self.assertEqual({r["zeros_sha256"] for r in runs}, {runs[0]["zeros_sha256"]})
        self.assertEqual({r["scanned"] for r in runs}, {17_345})
        self.assertEqual(runs[0]["zeros"], PAPER_19[:2])
        self.assertEqual(census.plan(10, 3), [(0, 3), (3, 6), (6, 10)])
        with self.assertRaises(ValueError):
            census.plan(10, 0)


class TestManifest(unittest.TestCase):
    def test_resume_keeps_the_partitions_already_done(self) -> None:
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "manifest.json"
            fresh = census.run_census(10**9, 5, path, independent=10**5)
            stored = json.loads(path.read_text())
            self.assertEqual(stored, fresh)
            # An interrupted run: two partitions done, one of them tampered with.
            partial = {**stored, "partitions": stored["partitions"][:2], "complete": False}
            partial["partitions"][1] = {**partial["partitions"][1], "scanned": 1}
            path.write_text(json.dumps(partial))
            with mock.patch.object(census, "census_range", wraps=census.census_range) as spy:
                resumed = census.run_census(10**9, 5, path, independent=10**5)
            self.assertEqual(spy.call_count, 4)  # the tampered partition and the three missing
            self.assertEqual(resumed["sha256"], fresh["sha256"])
            self.assertTrue(resumed["independent"]["agrees"])

    def test_partitions_must_cover_the_range_in_order(self) -> None:
        good = census.run_census(10**8, 4)["partitions"]
        census.check_partitions(good, 10**8)
        gap = [good[0], *good[2:]]
        overlap = [good[0], {**good[1], "lo": good[1]["lo"] - 1}, *good[2:]]
        short = good[:-1]
        tampered = [good[0], {**good[1], "zeros": [[89, 233, 20737]]}, *good[2:]]
        outside = [{**good[0], "zeros": [[127, 1801, 228727]], "hi": 200_000}]
        for bad in (gap, overlap, short, tampered):
            with self.assertRaises(ValueError):
                census.check_partitions(bad, 10**8)
        rehashed = [census.partition_record(0, 200_000, [(127, 1801, 228727)], 0)]
        with self.assertRaises(ValueError):
            census.check_partitions(rehashed, 200_000)  # a zero outside its partition
        with self.assertRaises(ValueError):
            census.check_partitions(outside, 200_000)

    def test_check_from_the_command_line(self) -> None:
        with tempfile.TemporaryDirectory() as folder:
            census.main(["--bound", str(10**8), "--partitions", "3", "--independent", str(10**5), "--out", folder])
            census.main(["--check", "--out", folder])
            report = Path(folder) / "report.md"
            self.assertIn("| 228,727 | 127 | 1,801 | 7 | 25 |", report.read_text())
            report.write_text("stale")
            with self.assertRaises(SystemExit):
                census.main(["--check", "--out", folder])
            census.main(["--render", "--out", folder])
            census.main(["--check", "--out", folder])
            path = Path(folder) / "manifest.json"
            stored = json.loads(path.read_text())
            stored["zeros"] = stored["zeros"][:1]
            path.write_text(json.dumps(stored))
            with self.assertRaises(SystemExit):
                census.main(["--check", "--out", folder])


@unittest.skipUnless(ARCHIVE.is_file(), "the archived census is not in this checkout")
class TestArchivedCensus(unittest.TestCase):
    def test_archived_manifest(self) -> None:
        manifest = json.loads(ARCHIVE.read_text(encoding="utf-8"))
        self.assertEqual((manifest["schema"], manifest["base"], manifest["complete"]), (census.SCHEMA, 2, True))
        census.check_partitions(manifest["partitions"], manifest["bound"])
        zeros = sorted((z for r in manifest["partitions"] for z in r["zeros"]), key=lambda z: z[2])
        self.assertEqual(manifest["zeros"], zeros)
        self.assertEqual(manifest["zeros_sha256"], census.zeros_digest(manifest["bound"], zeros))
        refreshed = census.finish(json.loads(ARCHIVE.read_text(encoding="utf-8")))
        self.assertEqual(refreshed["sha256"], manifest["sha256"])
        self.assertEqual((ARCHIVE.parent / "report.md").read_text(encoding="utf-8"), census.render_report(manifest))
        self.assertTrue(manifest["independent"]["agrees"])
        self.assertEqual(manifest["sieve"]["verdicts"][0]["classification"], "PROVED_THEOREM")
        # Its zeros up to 10^10 are those of Paper 19, and a fresh census agrees there.
        self.assertEqual([z for z in zeros if z[2] <= 10**10], PAPER_19)
        primes, orders = census.odd_order_primes(10**5)
        fresh, _ = census.census_range(0, 10**10, primes, orders, {})
        self.assertEqual([list(z) for z in fresh], PAPER_19)


if __name__ == "__main__":
    unittest.main()
