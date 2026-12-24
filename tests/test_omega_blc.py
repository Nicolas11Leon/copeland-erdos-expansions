"""Bounds on Tromp's halting probability of binary lambda calculus (#449, section 7).

The explorer of ``scripts/omega_blc.py`` is checked against Tromp's own table (``Omega`` in
github.com/tromp/AIT: the halting programs of 4, 8 and 9 bits) and against an independent
reducer: every halting leaf becomes a concrete program, whose application to a finite input
ending in a free variable ``z`` is reduced by normal-order substitution, a different machine,
to ``<X, z>``.
"""

from __future__ import annotations

import json
import os
import sys
import unittest
from fractions import Fraction
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "docs" / "campaigns" / "omega_blc" / "manifest.json"
if not (ROOT / "scripts" / "omega_blc.py").exists():
    raise unittest.SkipTest("scripts/omega_blc.py is not packaged in sdist")
sys.path.insert(0, str(ROOT / "scripts"))

import omega_blc as ob  # noqa: E402

# --- An independent normal-order reducer on de Bruijn terms -----------------------------------
# ('v', i), ('l', body), ('a', f, x); ('z',) the rest of the input; ('bot',) a free index of
# the program, which diverges when it reaches the head.


def _shift(t: tuple, d: int, cutoff: int = 0) -> tuple:
    tag = t[0]
    if tag == "v":
        return ("v", t[1] + d) if t[1] >= cutoff else t
    if tag == "l":
        return ("l", _shift(t[1], d, cutoff + 1))
    if tag == "a":
        return ("a", _shift(t[1], d, cutoff), _shift(t[2], d, cutoff))
    return t


def _subst(t: tuple, j: int, s: tuple) -> tuple:
    tag = t[0]
    if tag == "v":
        return s if t[1] == j else t
    if tag == "l":
        return ("l", _subst(t[1], j + 1, _shift(s, 1)))
    if tag == "a":
        return ("a", _subst(t[1], j, s), _subst(t[2], j, s))
    return t


def _beta(body: tuple, arg: tuple) -> tuple:
    return _shift(_subst(body, 0, _shift(arg, 1)), -1)


BOTTOM = "bottom"
TOWER = "tower"


def hnf(t: tuple, limit: int = 20_000, max_lambdas: int | None = None) -> tuple[int, tuple, list[tuple]] | str | None:
    """``(lambdas, head, args)`` of the head normal form; ``BOTTOM`` when a free index of the
    program reaches the head (the term has no head normal form); ``TOWER`` once more than
    ``max_lambdas`` abstractions lead (no head normal form of fewer can follow, under beta);
    ``None`` past ``limit``."""
    lambdas = 0
    for _ in range(limit):
        while t[0] == "l":
            lambdas += 1
            t = t[1]
            if max_lambdas is not None and lambdas > max_lambdas:
                return TOWER
        args = []
        head = t
        while head[0] == "a":
            args.append(head[2])
            head = head[1]
        args.reverse()
        if head[0] == "bot":
            return BOTTOM
        if head[0] != "l" or not args:
            return lambdas, head, args
        t = _beta(head[1], args[0])
        for a in args[1:]:
            t = ("a", t, a)
    return None


def _program(world: ob.World) -> tuple:
    """The code of the branch as a concrete term: unread subterms become the identity, and a
    free index becomes ``bot``."""

    def build(ident: int, depth: int) -> tuple:
        if ident in world.partial:  # a free index found while parsing it
            return ("bot",)
        expansion = world.metas.get(ident)
        if expansion is None:
            return ("l", ("v", 0))
        if expansion[0] == ob.VAR:
            return ("v", expansion[1]) if expansion[1] < depth else ("bot",)
        if expansion[0] == ob.LAM:
            return ("l", build(expansion[1][1], depth + 1))
        return ("a", build(expansion[1][1], depth), build(expansion[2][1], depth))

    return build(0, 0)


def _input(world: ob.World) -> tuple:
    """``<b_1, <b_2, ... <b_u, z>>>`` with the bits read (unread ones 0) up to the deepest tail."""
    true, false = ("l", ("l", ("v", 1))), ("l", ("l", ("v", 0)))
    stream: tuple = ("z",)
    for k in range(world.deepest, 0, -1):
        bit = true if world.bits.get(k, 0) == 0 else false
        stream = ("l", ("a", ("a", ("v", 0), _shift(bit, 1)), _shift(stream, 1)))
    return stream


def halts_on(world: ob.World) -> bool | None:
    """Whether the concrete program of the branch gives ``<X, z>``; ``None`` if undecided."""
    result = hnf(("a", _program(world), _input(world)), max_lambdas=1)
    if result is None:
        return None
    if result in (BOTTOM, TOWER):
        return False
    lambdas, head, args = result  # type: ignore[misc]
    if lambdas != 1 or head != ("v", 0) or len(args) != 2:
        return False
    y = hnf(args[1], max_lambdas=0)
    if y is None:
        return None
    return y == (0, ("z",), [])  # BOTTOM or any other form is not z


class TestTrompAnchors(unittest.TestCase):
    def test_halting_programs_of_tromps_table(self) -> None:
        tally = ob.explore(9, 1000)
        self.assertEqual([d for d, c in enumerate(tally.halt) if c], [4, 8, 9])
        low, high = tally.bounds()
        # Tromp: .000100011 < Omega_lambda < .0010101 (binary)
        self.assertEqual(Fraction(low, 1 << 9), Fraction(0b000100011, 1 << 9))
        self.assertLess(Fraction(high, 1 << 9), Fraction(0b0010101, 1 << 7))

    def test_identity_halts_after_four_bits(self) -> None:
        seen: list[tuple[str, int]] = []
        ob.explore(4, 100, on_leaf=lambda kind, w: seen.append((kind, w.reads)))
        self.assertIn((ob.HALT, 4), seen)  # 0010 = \x. x, which returns <b_1, rest>
        self.assertIn(("fail", 1), seen)  # 1... is a free index at depth 0


class TestMeasure(unittest.TestCase):
    def test_leaves_cover_every_stream(self) -> None:
        for bits, steps in ((6, 50), (12, 200), (16, 1000)):
            with self.subTest(bits=bits, steps=steps):
                ob.explore(bits, steps).check_total()

    def test_bounds_tighten_with_more_bits(self) -> None:
        previous = (Fraction(0), Fraction(1))
        for bits in range(4, 19, 2):
            low, high = ob.explore(bits, 1000).bounds()
            low_f, high_f = Fraction(low, 1 << bits), Fraction(high, 1 << bits)
            self.assertGreaterEqual(low_f, previous[0])
            self.assertLessEqual(high_f, previous[1])
            previous = (low_f, high_f)

    def test_prefixes_partition_the_streams(self) -> None:
        full = ob.explore(14, 500)
        for r in (1, 3, 5):
            with self.subTest(r=r):
                parts = [ob.explore(14, 500, prefix) for prefix in product((0, 1), repeat=r)]
                for name in ("halt", "fail", "undecided_steps"):
                    self.assertEqual([sum(c) for c in zip(*(getattr(p, name) for p in parts))], getattr(full, name))
                self.assertEqual(sum(p.undecided_bits for p in parts), full.undecided_bits)


class TestIndependentReducer(unittest.TestCase):
    def test_every_halting_leaf_halts_under_normal_order(self) -> None:
        halting: list[ob.World] = []
        ob.explore(16, 1000, on_leaf=lambda kind, w: halting.append(w.copy()) if kind == ob.HALT else None)
        self.assertGreater(len(halting), 30)
        for world in halting:
            self.assertIs(halts_on(world), True, (world.metas, world.bits, world.deepest))

    def test_failing_leaves_do_not_halt_under_normal_order(self) -> None:
        failing: list[ob.World] = []
        ob.explore(14, 1000, on_leaf=lambda kind, w: failing.append(w.copy()) if kind == "fail" else None)
        decided = [halts_on(w) for w in failing]
        self.assertGreater(len(failing), 200)
        self.assertEqual(decided.count(False), len(failing))

    @unittest.skipUnless(os.environ.get("CEEXP_OMEGA_SLOW") == "1", "set CEEXP_OMEGA_SLOW=1 (80 s)")
    def test_deeper_leaves(self) -> None:
        # 4,274 halting leaves at 24 bits and 13,386 failing ones at 22, all confirmed.
        for kind, bits, expected in ((ob.HALT, 24, True), ("fail", 22, False)):
            leaves: list[ob.World] = []
            ob.explore(bits, 1000, on_leaf=lambda k, w: leaves.append(w.copy()) if k == kind else None)
            self.assertEqual({halts_on(w) for w in leaves}, {expected}, (kind, bits))


@unittest.skipUnless(ARCHIVE.is_file(), "the archived campaign is not in this checkout")
class TestArchive(unittest.TestCase):
    def test_archived_manifest(self) -> None:
        manifest = json.loads(ARCHIVE.read_text(encoding="utf-8"))
        self.assertEqual(manifest["schema"], ob.SCHEMA)
        refreshed = ob.finish(json.loads(ARCHIVE.read_text(encoding="utf-8")))
        for key in ("levels", "bounds", "undecided", "certified", "sha256"):
            self.assertEqual(refreshed[key], manifest[key], key)
        self.assertEqual((ARCHIVE.parent / "report.md").read_text(encoding="utf-8"), ob.render_report(manifest))
        # The bounds of the first 18 levels are those of a fresh exploration stopped there.
        fresh = [[level, str(lo), str(hi)] for level, lo, hi in ob.bounds_by_level(ob.explore(18, manifest["max_steps"]))]
        self.assertEqual(manifest["levels"][:19], fresh)


if __name__ == "__main__":
    unittest.main()
