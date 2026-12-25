"""Primitive Euler bricks of R^{2,1} by largest edge (#449, section 8).

The sweep of ``scripts/sweep_r21_bricks.py`` reproduces the census of Paper 20 (38 primitive
bricks with every edge at most 4,000: 20, 3, 11 and 4 in the regimes ``c < a < b``,
``a < c < b``, ``b < c < f`` and ``c > f``), its named bricks and its Pythagorean family, and
agrees with a brute force that tests every ``c`` against every Pythagorean pair ``(a, b)``.
"""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from collections import Counter
from math import gcd, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "docs" / "campaigns" / "r21_euler_bricks" / "manifest.json"
if not (ROOT / "scripts" / "sweep_r21_bricks.py").exists():
    raise unittest.SkipTest("scripts/sweep_r21_bricks.py is not packaged in sdist")
sys.path.insert(0, str(ROOT / "scripts"))

import sweep_r21_bricks as sw  # noqa: E402
from ceexp.generators.rings import _factor  # noqa: E402


def _square(n: int) -> bool:
    return n >= 0 and isqrt(n) ** 2 == n


def brute_force(bound: int) -> list[tuple[int, int, int, str]]:
    """Every primitive brick with all edges at most ``bound``, with none of the sweep's
    arithmetic: Pythagorean pairs ``a < b`` by direct search, then every ``c``."""
    out = []
    for b in range(2, bound + 1):
        for a in range(1, b):
            f2 = a * a + b * b
            if not _square(f2):
                continue
            f = isqrt(f2)
            for c in range(1, bound + 1):
                if c in (a, b, f) or gcd(gcd(a, b), c) != 1:
                    continue
                if _square(abs(a * a - c * c)) and _square(abs(b * b - c * c)):
                    regime = "c<a<b" if c < a else "a<c<b" if c < b else "b<c<f" if c < f else "c>f"
                    out.append((a, b, c, regime))
    return sorted(out)


class TestPaper20(unittest.TestCase):
    def test_census_with_every_edge_at_most_4000(self) -> None:
        bricks = list(sw.sweep(0, 4000))
        self.assertEqual(len(bricks), 38)
        self.assertEqual(Counter(sw.REGIMES[x[7]] for x in bricks), {"c<a<b": 20, "a<c<b": 3, "b<c<f": 11, "c>f": 4})
        self.assertFalse([x for x in bricks if x[8]])  # no perfect cuboid

    def test_named_bricks(self) -> None:
        found = {(x[0], x[1], x[2]): x for x in sw.sweep(0, 700)}
        # (a, b, c): (u, v, f, d^2)
        named = {
            (15, 20, 12): (9, 16, 25, 481),
            (60, 63, 65): (25, 16, 87, 3_344),
            (260, 273, 252): (64, 105, 377, None),
            (481, 600, 360): (319, 480, 769, 461_761),
            (481, 600, 480): (31, 360, 769, 360_961),
        }
        for edges, (u, v, f, d2) in named.items():
            brick = found[edges]
            self.assertEqual(brick[3:6], (u, v, f), edges)
            if d2 is not None:
                self.assertEqual(brick[6], d2, edges)

    def test_pythagorean_family(self) -> None:
        # (x z, y z, x y) for every primitive triple (x, y, z), x < y: regime c < a < b, never perfect.
        found = {(x[0], x[1], x[2]): x for x in sw.sweep(0, 4000)}
        for m in range(2, 64):
            for n in range(1, m):
                if (m - n) % 2 == 0 or gcd(m, n) != 1:
                    continue
                x, y = sorted((m * m - n * n, 2 * m * n))
                z = m * m + n * n
                if y * z > 4000:
                    continue
                brick = found[(x * z, y * z, x * y)]
                self.assertEqual((sw.REGIMES[brick[7]], brick[8]), ("c<a<b", False))
                self.assertEqual(brick[6], x**4 + x * x * y * y + y**4)


class TestAgainstBruteForce(unittest.TestCase):
    def test_every_brick_to_1000(self) -> None:
        swept = sorted((x[0], x[1], x[2], sw.REGIMES[x[7]]) for x in sw.sweep(0, 1000))
        self.assertEqual(swept, brute_force(1000))

    def test_leg_partners_by_both_methods(self) -> None:
        for m in (720720, 4324320, 21621600, 367567200, 963761198, 2**20 * 3**5, 5**6 * 13**3):
            factors = _factor(m)
            simple = []
            for d in sw._divisors_below({p: 2 * e for p, e in factors.items()}, m):
                e = m * m // d
                a = (e - d) // 2
                if (e - d) % 2 == 0 and 0 < a < m:
                    simple.append(a)
            self.assertEqual(sorted(sw.leg_partners(m, factors)), sorted(simple), m)

    def test_legs_are_legs(self) -> None:
        for m in (5, 25, 65, 325, 1105, 5525, 32045, 1185665):
            legs = sw.legs(m, _factor(m))
            self.assertEqual(legs, [x for x in range(1, m) if _square(m * m - x * x)], m)


class TestHarness(unittest.TestCase):
    def test_partitions_workers_and_resume_agree(self) -> None:
        one = sw.run_sweep(12_000, 12_000)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "manifest.json"
            blocks = sw.run_sweep(12_000, 1_000, path)
            saved = json.loads(path.read_text(encoding="utf-8"))
            saved["partitions"] = saved["partitions"][:4] + saved["partitions"][6:]
            sw.write_atomically(path, saved)
            resumed = sw.run_sweep(12_000, 1_000, path)
        parallel = sw.run_sweep(12_000, 2_500, workers=2)
        self.assertEqual(len({m["bricks_sha256"] for m in (one, blocks, resumed, parallel)}), 1)
        self.assertEqual(blocks["sha256"], resumed["sha256"])

    def test_tampering_is_detected(self) -> None:
        manifest = sw.run_sweep(3_000, 1_000)
        record = manifest["partitions"][1]
        record["bricks"] = record["bricks"][:-1]
        with self.assertRaises(ValueError):
            sw.check_partitions(manifest["partitions"], 3_000)


@unittest.skipUnless(ARCHIVE.is_file(), "the archived sweep is not in this checkout")
class TestArchive(unittest.TestCase):
    def test_archived_manifest(self) -> None:
        manifest = json.loads(ARCHIVE.read_text(encoding="utf-8"))
        self.assertEqual(manifest["schema"], sw.SCHEMA)
        self.assertNotIn("bricks", manifest)  # kept in the partitions only
        sw.check_partitions(manifest["partitions"], manifest["bound"])
        refreshed = sw.finish(json.loads(ARCHIVE.read_text(encoding="utf-8")))
        for key in ("bricks_sha256", "by_regime", "perfect", "scanned", "sha256"):
            self.assertEqual(refreshed[key], manifest[key], key)
        self.assertEqual(sw.stored(refreshed), manifest)
        self.assertEqual((ARCHIVE.parent / "report.md").read_text(encoding="utf-8"), sw.render_report(refreshed))
        bricks = refreshed["bricks"]
        # Paper 20's census and a fresh sweep of the start.
        self.assertEqual(len([x for x in bricks if max(x[1], x[2]) <= 4000]), 38)
        # b <= 4000 with c free: c > f forces c <= (a^2 + 1) / 2 < 8 * 10^6, inside the sweep.
        free_c = [tuple(x[:3]) for x in bricks if x[1] <= 4000]
        self.assertEqual(len(free_c), 40)
        self.assertEqual(sorted(x for x in free_c if x[2] > 4000), [(215, 912, 23113), (720, 2652, 25925)])
        start = [x for x in bricks if max(x[1], x[2]) <= 20_000]
        self.assertEqual([list(x) for x in sw.sweep(0, 20_000)], start)


if __name__ == "__main__":
    unittest.main()
