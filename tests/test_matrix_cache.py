"""Key and integrity of the cache of ``ExperimentMatrix`` (V421-1.4, #500).

On 4.2.0 the key hashed the names, the window and the digits joined by NUL characters, so
``("A\\0B", "C")`` and ``("A", "B\\0C")`` shared an entry; an entry was read with coercions and
without checking that it answered the request, so ``max_cf_term = -7`` came back as a result; and a
truncated entry raised ``JSONDecodeError`` (audit S16). The key now hashes the canonical JSON of the
request, an entry carries its own SHA-256 and is used only when every field matches the request
exactly, anything else is computed again without an exception, and entries are written through a
temporary file and ``os.replace``.
"""

from __future__ import annotations

import hashlib
import json
import os
import tempfile
import threading
import unittest
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Any
from unittest import mock

from ceexp.engine import runner
from ceexp.engine.report import MatrixCell
from ceexp.engine.runner import ExperimentMatrix
from ceexp.operators.positional import concat_digits, pad_linear

FAMILIES = {"primes": [2, 3, 5, 7, 11, 13, 17, 19], "squares": [1, 4, 9, 16, 25, 36, 49]}


def _concat(seq: Sequence[int]) -> str:
    return concat_digits(seq)


def _linear(seq: Sequence[int]) -> str:
    return pad_linear(seq, start_zeros=1, step=1)


OPERATORS: dict[str, Callable[[Sequence[int]], str]] = {"concat": _concat, "linear": _linear}


def _matrix(cache: str | Path, families: dict[str, list[int]] | None = None) -> ExperimentMatrix:
    return ExperimentMatrix(families or FAMILIES, OPERATORS, cache_dir=cache)


def _entries(cache: str | Path) -> list[Path]:
    return sorted(Path(cache).glob("*.json"))


class MatrixCacheTests(unittest.TestCase):
    def setUp(self) -> None:
        self.fresh = ExperimentMatrix(FAMILIES, OPERATORS).run()

    def test_keys_of_ambiguous_names_differ(self) -> None:
        pairs = [
            ("A\0B", "C"),
            ("A", "B\0C"),
            ("A\0", "BC"),
            ("", "A\0B\0C"),
            ("A", "B"),
            ('A"', "B"),
            ("A", '"B'),
            ("A\\", "B"),
            ("A,", "B"),
            ("A", ",B"),
            ("Á", "B"),
            ("A\u0000B", "C\u0000"),
        ]
        keys = {runner._cache_ids(family, operator, "123", 12)[0] for family, operator in pairs}
        self.assertEqual(len(keys), len(pairs))
        self.assertNotEqual(runner._cache_ids("A", "B", "123", 12)[0], runner._cache_ids("A", "B", "123", 13)[0])
        self.assertNotEqual(runner._cache_ids("A", "B", "123", 12)[0], runner._cache_ids("A", "B", "1234", 12)[0])

    def test_cold_warm_and_parallel_runs_agree(self) -> None:
        with tempfile.TemporaryDirectory() as cache:
            cold = _matrix(cache).run()
            self.assertEqual(len(_entries(cache)), 4)
            warm = _matrix(cache).run()
            parallel = _matrix(cache).run(workers=2)
        self.assertEqual(cold, self.fresh)
        self.assertEqual(warm, self.fresh)
        self.assertEqual(parallel, self.fresh)

    def test_a_warm_run_reads_the_entries(self) -> None:
        with tempfile.TemporaryDirectory() as cache:
            _matrix(cache).run()
            with mock.patch.object(runner, "_evaluate_cell", side_effect=AssertionError("computed again")):
                self.assertEqual(_matrix(cache).run(), self.fresh)

    def test_altered_entries_are_computed_again(self) -> None:
        cell_changes: dict[str, Any] = {
            "max_cf_term": [-7, "7", 7.0, True, None, [7]],
            "digits_len": [-1, "10", 10.5, False, None, 10**6],
            "float64_engel_divergence": [-3, "4", 4.0, True, [4]],
            "engel_prefix": ["5", [5, "500"], [5, -1], [5, 5.0], {"0": 5}, None, list(range(1, 10))],
            "cf_prefix": ["0", [0, "1"], [0, -1], [0, 1.0], None, list(range(11))],
            "sha256": [0, "", "abc", "G" * 64, "A" * 64, None],
            "family": ["other", 0, None],
            "operator": ["other", 0, None],
        }
        entry_changes: dict[str, Any] = {
            "format": ["ceexp.ExperimentMatrix/1", None, 2],
            "cf_window": [13, "12", 12.0, True, None],
            "digits_sha256": ["0" * 64, None, 0],
            "entry_sha256": ["0" * 64, None, 0],
        }
        cases = 0
        with tempfile.TemporaryDirectory() as cache:
            _matrix(cache).run()
            path = _entries(cache)[0]
            original = path.read_text(encoding="utf-8")
            for where, changes in (("cell", cell_changes), ("entry", entry_changes)):
                for field, values in changes.items():
                    for value in values:
                        data = json.loads(original)
                        (data["cell"] if where == "cell" else data)[field] = value
                        path.write_text(json.dumps(data), encoding="utf-8")
                        with self.subTest(where=where, field=field, value=value):
                            self.assertEqual(_matrix(cache).run(), self.fresh)
                            self.assertEqual(json.loads(path.read_text(encoding="utf-8")), json.loads(original))
                        cases += 1
            for label, mutate in (
                ("a plausible count", lambda d: d["cell"].update(max_cf_term=d["cell"]["max_cf_term"] + 1)),
                ("a plausible prefix", lambda d: d["cell"].update(cf_prefix=d["cell"]["cf_prefix"][:-1])),
                ("extra field in the entry", lambda d: d.update(extra=1)),
                ("missing field in the entry", lambda d: d.pop("cf_window")),
                ("extra field in the cell", lambda d: d["cell"].update(extra=1)),
                ("missing field in the cell", lambda d: d["cell"].pop("sha256")),
            ):
                data = json.loads(original)
                mutate(data)
                path.write_text(json.dumps(data), encoding="utf-8")
                with self.subTest(label):
                    self.assertEqual(_matrix(cache).run(), self.fresh)
                cases += 1
        self.assertEqual(cases, 62)

    def test_truncated_unreadable_and_foreign_entries_are_computed_again(self) -> None:
        with tempfile.TemporaryDirectory() as cache:
            _matrix(cache).run()
            paths = _entries(cache)
            path = paths[0]
            original = path.read_text(encoding="utf-8")
            contents: list[str | bytes] = [original[:cut] for cut in (0, 1, len(original) // 2, len(original) - 1)]
            contents += ["[]", "null", "7", '"text"', "{}", b"\xff\xfe\x00not utf-8"]
            # The entry of another cell under this key: valid in itself, written for another request.
            contents.append(paths[1].read_text(encoding="utf-8"))
            for content in contents:
                if isinstance(content, bytes):
                    path.write_bytes(content)
                else:
                    path.write_text(content, encoding="utf-8")
                with self.subTest(content=content[:40]):
                    self.assertEqual(_matrix(cache).run(), self.fresh)
                    self.assertEqual(path.read_text(encoding="utf-8"), original)
            path.unlink()
            path.mkdir()  # an entry that cannot be read as a file
            with self.assertRaises(OSError):
                _matrix(cache).run()  # its replacement fails too, as any write to the cache would

    def test_entries_of_4_2_0_are_not_read(self) -> None:
        with tempfile.TemporaryDirectory() as cache:
            fresh_cells = {(c.family, c.operator): c for c in self.fresh.cells}
            for (family, operator), cell in fresh_cells.items():
                digits = OPERATORS[operator](FAMILIES[family])
                old = hashlib.sha256()
                old.update(f"{family}\0{operator}\0{12}\0".encode())
                old.update(digits.encode("ascii"))
                stale = MatrixCell(**{**cell.to_dict(), "max_cf_term": 999_999, "engel_prefix": (1,), "cf_prefix": (1,)})  # type: ignore[arg-type]
                (Path(cache) / f"{old.hexdigest()}.json").write_text(json.dumps(stale.to_dict(), sort_keys=True), encoding="utf-8")
            old_files = {p.name: p.read_text(encoding="utf-8") for p in _entries(cache)}
            self.assertEqual(_matrix(cache).run(), self.fresh)
            self.assertEqual(len(_entries(cache)), 8)
            for name, text in old_files.items():
                self.assertEqual((Path(cache) / name).read_text(encoding="utf-8"), text)

    def test_concurrent_writers_leave_one_whole_entry(self) -> None:
        cell = self.fresh.cells[0]
        with tempfile.TemporaryDirectory() as cache:
            matrix = _matrix(cache)
            key, digest = runner._cache_ids(cell.family, cell.operator, OPERATORS[cell.operator](FAMILIES[cell.family]), 12)
            start = threading.Barrier(8)

            def write() -> None:
                start.wait()
                for _ in range(50):
                    matrix._save_cached(key, cell, digest)

            threads = [threading.Thread(target=write) for _ in range(8)]
            for thread in threads:
                thread.start()
            for thread in threads:
                thread.join()
            self.assertEqual([p.name for p in Path(cache).iterdir()], [f"{key}.json"])
            self.assertEqual(matrix._load_cached(key, cell.family, cell.operator, cell.digits_len, digest), cell)

    def test_a_failed_write_leaves_no_temporary_file(self) -> None:
        with tempfile.TemporaryDirectory() as cache:
            with mock.patch.object(runner.os, "replace", side_effect=OSError("disk full")):
                with self.assertRaises(OSError):
                    _matrix(cache).run()
            self.assertEqual(list(Path(cache).iterdir()), [])
            self.assertEqual(_matrix(cache).run(), self.fresh)
            self.assertEqual(len(_entries(cache)), 4)

    def test_recovery_after_a_cut(self) -> None:
        # A writer killed between its temporary file and the replacement leaves the temporary file
        # behind, and a torn entry from an older writer may remain: the next run computes the cell
        # again, and the leftover file is never read.
        with tempfile.TemporaryDirectory() as cache:
            _matrix(cache).run()
            path = _entries(cache)[0]
            text = path.read_text(encoding="utf-8")
            leftover = path.with_name(f".{path.stem}.dead.tmp")
            leftover.write_text(text[:10], encoding="utf-8")
            path.write_text(text[: len(text) // 3], encoding="utf-8")
            self.assertEqual(_matrix(cache).run(), self.fresh)
            self.assertEqual(path.read_text(encoding="utf-8"), text)
            self.assertEqual(leftover.read_text(encoding="utf-8"), text[:10])

    def test_entries_respect_the_umask(self) -> None:
        if os.name != "posix":
            self.skipTest("permissions follow the umask on POSIX only")
        with tempfile.TemporaryDirectory() as cache:
            probe = Path(cache) / "probe"
            probe.write_text("", encoding="utf-8")
            expected = probe.stat().st_mode & 0o777
            probe.unlink()
            _matrix(cache).run()
            for path in _entries(cache):
                self.assertEqual(path.stat().st_mode & 0o777, expected)


if __name__ == "__main__":
    unittest.main()
