"""OEIS candidates of Papers 18, 22 and 23 and the integer b-file verifier (#449, #204).

The generators of ``scripts/oeis_sequences.py`` are checked against the definitions (the
library's ``decimal_level_irreducibles`` and ``decimal_super_unit_irreducibles``) and against
the tables of the papers, and the archived b-files of ``docs/oeis/bfiles`` against the
generators: every term with ``CEEXP_OEIS_SLOW=1``, the fast ones otherwise.
"""

from __future__ import annotations

import os
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if not (ROOT / "scripts" / "oeis_sequences.py").exists():
    raise unittest.SkipTest("scripts/oeis_sequences.py is not packaged in sdist")
sys.path.insert(0, str(ROOT / "scripts"))

import oeis_sequences as oeis  # noqa: E402
from ceexp.generators import decimal_level_irreducibles, decimal_super_unit_irreducibles  # noqa: E402
from ceexp.residue import _is_prime_mr  # noqa: E402
from ceexp.constant import int_to_digits  # noqa: E402
from ceexp.verify import parse_bfile, verify_integer_bfile  # noqa: E402

SLOW = os.environ.get("CEEXP_OEIS_SLOW") == "1"
BFILES = ROOT / "docs" / "oeis" / "bfiles"


class TestVerifyIntegerBfile(unittest.TestCase):
    def check(self, lines: list[str], term: object, offset: int = 1) -> tuple[str, bool, int, int | None]:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "b.txt"
            path.write_text("\n".join(lines) + "\n", encoding="utf-8")
            result = verify_integer_bfile(path, term, offset)  # type: ignore[arg-type]
        return result.status, result.ok, result.checked, result.mismatch_index

    def test_statuses(self) -> None:
        squares = ["# squares", *(f"{n} {n * n}" for n in range(1, 6))]
        self.assertEqual(self.check(squares, lambda n: n * n), ("OK", True, 5, None))
        self.assertEqual(self.check(squares, [1, 4, 9, 16, 25]), ("OK", True, 5, None))
        self.assertEqual(self.check(squares, [1, 4, 9]), ("PARTIAL", False, 3, None))
        self.assertEqual(self.check([*squares[:4], "4 15"], lambda n: n * n), ("MISMATCH", False, 4, 4))
        self.assertEqual(self.check(squares, lambda n: n * n, offset=0)[:2], ("INDEX_ERROR", False))
        self.assertEqual(self.check(["# nothing"], lambda n: n)[:2], ("EMPTY", False))

    def test_large_values_and_calls_in_order(self) -> None:
        big = 7**6000  # beyond the 4300-digit limit of int(str)
        calls: list[int] = []

        def term(n: int) -> int:
            calls.append(n)
            return big + n

        self.assertEqual(self.check([f"{n} {int_to_digits(big + n)}" for n in (3, 4, 5)], term, offset=3)[:2], ("OK", True))
        self.assertEqual(calls, [3, 4, 5])


class TestGeneratorsAgainstDefinitions(unittest.TestCase):
    def test_level_irreducibles_in_several_bases(self) -> None:
        for base in (2, 3, 6, 10, 12, 15):
            for k in range(1, 6):
                if base**k > 300_000:
                    break
                expected = len(decimal_level_irreducibles(k, base=base))
                with self.subTest(base=base, k=k):
                    self.assertEqual(oeis.count_level_irreducibles(k, base), expected)
                    self.assertEqual(oeis.count_level_irreducibles(k, base, segment=997), expected)
                    for split in (1, 3, 40, base**k):
                        self.assertEqual(oeis.count_level_irreducibles(k, base, split=split), expected)

    def test_base_2_recursion(self) -> None:
        by_recursion = oeis.level_irreducibles_base2(18)
        for k in range(1, 19):
            self.assertEqual(by_recursion[k - 1], oeis.count_level_irreducibles(k, 2), k)
            self.assertEqual(oeis.count_odd_level_irreducibles_base2(k, segment=7), oeis.count_odd_level_irreducibles_base2(k), k)

    def test_extremes_of_base_2(self) -> None:
        for k in range(4, 17):
            d = decimal_level_irreducibles(k, base=2)
            expected = min([m for m in d if m % 2 and m > 1 and not _is_prime_mr(m)] + [1 << k])
            self.assertEqual(oeis.first_composite_impostor_base2(k), expected, k)
        for k in range(3, 15):
            survivors = decimal_super_unit_irreducibles(k, base=2, coprime=True)
            self.assertEqual(oeis.largest_super_unit_composite_base2(k), max(m for m in survivors if not _is_prime_mr(m)), k)

    def test_the_deterministic_range_stops_the_extremes(self) -> None:
        with self.assertRaises(oeis.BeyondDeterministicRange):
            oeis.first_composite_impostor_base2(120)


class TestPaperTables(unittest.TestCase):
    def test_paper_18(self) -> None:
        self.assertEqual([oeis.count_level_irreducibles(k, 10) for k in range(1, 7)], [5, 36, 268, 2105, 17411, 149348])
        base2 = oeis.level_irreducibles_base2(20)
        self.assertEqual([base2[k - 1] for k in (8, 12, 16, 20)], [90, 1206, 16937, 244533])

    def test_paper_22_first_composite_impostors(self) -> None:
        expected = [15, 25, 51, 85, 185, 289, 629, 1139, 2227, 4369, 8777, 17161, 33667, 66049, 133897, 264967, 527621]
        self.assertEqual([oeis.first_composite_impostor_base2(k) for k in range(4, 21)], expected)
        # Fermat frontier: m_imp(2, 2r + 1) = (2^r + 1)^2 exactly when 2^r + 1 is a Fermat prime.
        for r in range(2, 40):
            fermat = _is_prime_mr(2**r + 1)
            self.assertEqual(oeis.first_composite_impostor_base2(2 * r + 1) == (2**r + 1) ** 2, fermat, r)

    def test_paper_23_largest_survivors(self) -> None:
        expected = [9, 21, 49, 93, 217, 427, 961, 1891, 3937, 7781, 16129, 31877, 64643, 129667, 259081, 519811, 1042441, 2083337]
        self.assertEqual([oeis.largest_super_unit_composite_base2(k) for k in range(3, 21)], expected)

    def test_paper_23_atlas_at_the_primorials(self) -> None:
        atlas = {2: ((37, 48), (47, 36)), 3: ((13, 15), (7, 6)), 4: ((11, 12), (11, 10)), 5: ((37, 40), (13, 12)),
                 6: ((17, 18), (17, 16)), 7: ((37, 39), (19, 18))}
        for m, pair in atlas.items():
            self.assertEqual(oeis.primorial_thresholds(m), pair, m)


class TestArchivedBfiles(unittest.TestCase):
    """The b-files of docs/oeis/bfiles, term by term (the costly ones with CEEXP_OEIS_SLOW=1)."""

    FAST_TERMS = {
        "level_irreducibles_base10": 6,
        "level_irreducibles_base2": 24,
        "lower_threshold_primorial_numerator": 40,
        "lower_threshold_primorial_denominator": 40,
        "upper_threshold_primorial_numerator": 40,
        "upper_threshold_primorial_denominator": 40,
    }

    def test_every_sequence_has_its_bfile(self) -> None:
        self.assertEqual(sorted(p.stem.removeprefix("b_") for p in BFILES.glob("b_*.txt")), sorted(oeis.SEQUENCES))
        names = [p.name.lower() for p in BFILES.iterdir()]
        self.assertEqual(len(names), len(set(names)), "names that differ only by case collide on macOS and Windows")

    def test_terms(self) -> None:
        for path in sorted(BFILES.glob("b_*.txt")):
            name = path.stem.removeprefix("b_")
            offset = oeis.SEQUENCES[name][0]
            rows = parse_bfile(path)
            self.assertEqual([n for n, _ in rows], list(range(offset, offset + len(rows))), name)
            if SLOW:
                with self.subTest(name=name):
                    self.assertTrue(oeis.check_bfile(path).ok, name)
                continue
            count = min(len(rows), self.FAST_TERMS.get(name, len(rows)))
            reference = [value for _, value, _ in oeis.terms(name, count)]
            with self.subTest(name=name):
                self.assertEqual([value for _, value in rows[:count]], reference)


if __name__ == "__main__":
    unittest.main()
