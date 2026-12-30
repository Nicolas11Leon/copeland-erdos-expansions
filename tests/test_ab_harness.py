"""Tests of the A5.2 comparison scripts of the gates of v4.1.0 (``benchmarks/ab_*.py``,
``benchmarks/api_compat.py``): their tables, ratios, controls and exit codes, and the guard
against the load of other programs (``benchmarks/foreign_load.py``)."""

from __future__ import annotations

import argparse
import contextlib
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

BENCH_DIR = Path(__file__).resolve().parents[1] / "benchmarks"
BENCH_SCRIPTS = ("ab_release.py", "ab_telemetry.py", "api_compat.py", "bench_release.py", "code_diff.py", "foreign_load.py", "python_work.py")
if not all((BENCH_DIR / name).exists() for name in BENCH_SCRIPTS):
    raise unittest.SkipTest("benchmarks/ab_*.py and benchmarks/api_compat.py are not packaged in sdist")
if str(BENCH_DIR) not in sys.path:
    sys.path.insert(0, str(BENCH_DIR))

import ab_release  # noqa: E402
import ab_telemetry  # noqa: E402
import api_compat  # noqa: E402
import code_diff  # noqa: E402
import foreign_load  # noqa: E402
import python_work  # noqa: E402


def _doc(times: dict[tuple[str, str, int], float], fingerprint: str = "f") -> dict:
    return {
        "ceexp_core": "test",
        "threads": 1,
        "asm": {},
        "points": [
            {"group": g, "name": n, "size": s, "seconds": t, "fingerprint": fingerprint}
            for (g, n, s), t in times.items()
        ],
    }


class TestAbTelemetry(unittest.TestCase):
    def test_builds_are_label_and_path(self) -> None:
        self.assertEqual(ab_telemetry.parse_build("qa=/tmp/t"), ("qa", Path("/tmp/t")))
        for bad in ("qa", "=/tmp/t", "qa=", "qa~2=/tmp/t"):
            with self.assertRaises(argparse.ArgumentTypeError):
                ab_telemetry.parse_build(bad)

    def test_best_of_the_rounds_ratios_and_control(self) -> None:
        mul, sqr = ("int", "mul", 10), ("int", "sqr", 10)
        runs = {
            "old": [_doc({mul: 2.0, sqr: 1.0}), _doc({mul: 1.0, sqr: 3.0})],
            "old~2": [_doc({mul: 1.1, sqr: 1.0})],
            "new": [_doc({mul: 0.5, sqr: 1.5}), _doc({mul: 0.9})],
        }
        keys, best, prints = ab_telemetry.best_times(runs)
        self.assertEqual(keys, [mul, sqr])
        self.assertEqual(best["old"], {mul: 1.0, sqr: 1.0})
        rows = ab_telemetry.compare("old", ["new"], keys, best, prints, ab_telemetry.median_times(runs))
        self.assertEqual([r["name"] for r in rows], ["mul", "sqr"])
        self.assertAlmostEqual(rows[0]["ratios"]["new"], 0.5)
        self.assertAlmostEqual(rows[0]["aa"], 1.1)
        self.assertAlmostEqual(rows[1]["ratios"]["new"], 1.5)
        self.assertTrue(all(r["same_fingerprint"] for r in rows))
        table = ab_telemetry.render(rows, "old", ["new"])
        self.assertIn("| int | `mul` | 10 | 1.000000 | 0.500000 | 0.500 | 0.467 | 1.100 | 0.733 | yes |", table)
        self.assertIn("| int | `sqr` | 10 | 1.000000 | 1.500000 | 1.500 **>1 %** | 0.750 | 1.000 | 0.500 | yes |", table)
        self.assertIn("A/A spread: 1.000 to 1.100; new: 1 of 2 points above 1.01, 0 also at the median; "
                      "fingerprints differing: 0", table)

    def test_a_point_missing_from_a_run_is_left_out_and_fingerprints_compared(self) -> None:
        a, b = ("kernel", "a", 1), ("kernel", "b", 1)
        runs = {
            "old": [_doc({a: 1.0, b: 1.0})],
            "old~2": [_doc({a: 1.0, b: 1.0})],
            "new": [_doc({a: 1.0}, fingerprint="g")],
        }
        rows = ab_telemetry.compare("old", ["new"], *ab_telemetry.best_times(runs), ab_telemetry.median_times(runs))
        self.assertEqual([r["name"] for r in rows], ["a"])
        self.assertFalse(rows[0]["same_fingerprint"])
        self.assertIn("| NO |", ab_telemetry.render(rows, "old", ["new"]))

    def test_main_runs_the_baseline_twice_per_round_in_fresh_processes(self) -> None:
        calls: list[list[str]] = []

        def fake_run(cmd: list[str], **kwargs: object) -> SimpleNamespace:
            calls.append(cmd)
            seconds = {"old": 2.0, "new": 1.0}[Path(cmd[0]).name]
            return SimpleNamespace(stdout=json.dumps(_doc({("int", "mul", 10): seconds})))

        with tempfile.TemporaryDirectory() as td, mock.patch.object(ab_telemetry.subprocess, "run", fake_run):
            out = io.StringIO()
            with contextlib.redirect_stdout(out), contextlib.redirect_stderr(io.StringIO()):
                code = ab_telemetry.main(
                    ["--build", "old=/old", "--build", "new=/new", "--rounds", "3", "--seed", "1", "--out", td,
                     "--", "--only", "int"]
                )
            summary = json.loads((Path(td) / "summary.json").read_text(encoding="utf-8"))
            files = sorted(p.name for p in Path(td).glob("r*.json"))
        self.assertEqual(code, 0)
        self.assertEqual(len(calls), 9)
        self.assertEqual(sum(Path(c[0]).name == "old" for c in calls), 6)
        self.assertTrue(all(c[1:] == ["--json", "--only", "int"] for c in calls))
        self.assertEqual(summary["args"], ["--only", "int"])
        self.assertAlmostEqual(summary["rows"][0]["ratios"]["new"], 0.5)
        self.assertEqual(len(files), 9)
        self.assertIn("r01_old_2.json", files)
        self.assertIn("0.500", out.getvalue())

    def test_main_refuses_a_single_build_or_repeated_labels(self) -> None:
        for argv in (["--build", "a=/x"], ["--build", "a=/x", "--build", "a=/y"]):
            with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
                ab_telemetry.main([*argv, "--out", "unused"])


def _release_runs(digest_qa: str = "d") -> dict:
    def runs(seconds: list[float], peak: float, digest: str = "d") -> list[dict]:
        return [{"seconds": s, "peak_mib": peak, "sha256": digest} for s in seconds]

    return {
        "pi": {
            "4.0.0": runs([1.0, 1.2, 1.1], 20.0),
            "4.0.0+rust": runs([0.5, 0.6, 0.7], 22.0),
            "qa": runs([0.99, 1.3, 1.0], 20.0),
            "qa+rust": runs([0.52, 0.5, 0.9], 22.5, digest_qa),
        }
    }


class TestAbRelease(unittest.TestCase):
    def test_ratios_of_the_best_and_median_and_of_the_peak(self) -> None:
        rows = ab_release.compare(_release_runs(), "4.0.0", "qa")
        self.assertEqual([r["configuration"] for r in rows], ["pure Python", "+rust"])
        self.assertAlmostEqual(rows[0]["ratio_best"], 0.99)
        self.assertAlmostEqual(rows[0]["ratio_median"], 1.0 / 1.1)
        self.assertAlmostEqual(rows[1]["ratio_best"], 1.0)
        self.assertAlmostEqual(rows[1]["ratio_median"], 0.52 / 0.6)
        self.assertAlmostEqual(rows[1]["ratio_peak"], 22.5 / 22.0)
        self.assertIsNone(rows[0]["aa_best"])
        table = ab_release.render(rows, "4.0.0", "qa")
        self.assertIn("| `pi` | +rust | 0.5000 | 0.5000 | 1.000 | - | 0.867 | - | 1.286 | 22.0 | 22.5 | 1.023 **>1 %** | - | 3 |", table)
        self.assertIn("Time above 1 %: []\nAlso at the median: []", table)
        self.assertIn("Peak above 1 %: [('pi', '+rust', 1.023)]", table)
        self.assertNotIn("A/A spread", table)

    def test_differing_digests_fail(self) -> None:
        self.assertEqual(ab_release.differing_digests(_release_runs()), {})
        self.assertEqual(ab_release.differing_digests(_release_runs("e")), {"pi": {"d", "e"}})
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "release.json"
            path.write_text(json.dumps(_release_runs("e")), encoding="utf-8")
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()) as err:
                self.assertEqual(ab_release.main(["read", str(path)]), 1)
            self.assertIn("DIGESTS DIFFER in pi", err.getvalue())

    def test_run_alternates_the_release_twice_and_the_candidate_in_every_configuration(self) -> None:
        calls: list[tuple[str, tuple[str, ...]]] = []

        def fake_run(src: Path, native: object, call: str, canonical: str, hidden: tuple[str, ...]) -> dict:
            calls.append((src.name, hidden))
            seconds = {"old": 2.0, "new": 1.0}[src.name] * (2 if "ceexp_core" in hidden else 1)
            return {"seconds": seconds, "peak_mib": 10.0, "sha256": "d",
                    "rust": "ceexp_core" not in hidden, "gmpy2": "gmpy2" not in hidden}

        trees = {"4.0.0": (Path("old"), Path("core-old")), "qa": (Path("new"), Path("core-new"))}
        with contextlib.redirect_stderr(io.StringIO()):
            runs = ab_release.run(trees, ["digits"], rounds=3, seed=1, runner=fake_run)
        self.assertEqual(len(calls), 3 * 3 * 4)
        # The three runs that a ratio compares go together, and every round takes the four configurations.
        pieces = [calls[i : i + 3] for i in range(0, len(calls), 3)]
        self.assertTrue(all(sorted(src for src, _ in piece) == ["new", "old", "old"] for piece in pieces))
        self.assertTrue(all(len({hidden for _, hidden in piece}) == 1 for piece in pieces))
        for i in range(0, len(pieces), 4):
            self.assertEqual(len({piece[0][1] for piece in pieces[i : i + 4]}), 4)
        self.assertGreater(len({tuple(src for src, _ in piece) for piece in pieces}), 1)
        self.assertEqual(sorted(runs["digits"]), sorted(
            name + suffix for name in ("4.0.0", "4.0.0~2", "qa") for suffix in ab_release.VARIANTS
        ))
        rows = ab_release.compare(runs, "4.0.0", "qa")
        self.assertEqual(len(rows), 4)
        self.assertTrue(all(abs(r["ratio_best"] - 0.5) < 1e-12 and r["aa_best"] == 1.0 for r in rows))
        self.assertIn("A/A spread of the time: 1.000 to 1.000", ab_release.render(rows, "4.0.0", "qa"))

    def test_run_stops_when_a_configuration_loads_a_hidden_package(self) -> None:
        def leaky_run(src: Path, native: object, call: str, canonical: str, hidden: tuple[str, ...]) -> dict:
            return {"seconds": 1.0, "peak_mib": 1.0, "sha256": "d", "rust": True, "gmpy2": True}

        trees = {"4.0.0": (Path("old"), Path("core-old")), "qa": (Path("new"), Path("core-new"))}
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
            ab_release.run(trees, ["digits"], rounds=1, seed=1, runner=leaky_run)

    def test_read_takes_the_file_written_by_run(self) -> None:
        runs = _release_runs()
        runs["pi"]["4.0.0~2"] = [{"seconds": 1.05, "peak_mib": 20.0, "sha256": "d"}]
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "ab.json"
            path.write_text(json.dumps({"meta": {"rounds": 3}, "runs": runs}), encoding="utf-8")
            with contextlib.redirect_stdout(io.StringIO()) as out:
                self.assertEqual(ab_release.main(["read", str(path)]), 0)
        self.assertIn("| `pi` | pure Python | 1.0000 | 0.9900 | 0.990 | 1.050 |", out.getvalue())
        self.assertIn("A/A spread of the time: 1.050 to 1.050", out.getvalue())


    def test_another_release_runs_once_per_round_and_gets_its_own_table(self) -> None:
        calls: list[str] = []

        def fake_run(src: Path, native: object, call: str, canonical: str, hidden: tuple[str, ...]) -> dict:
            calls.append(src.name)
            return {"seconds": {"old": 4.0, "older": 2.0, "new": 1.0}[src.name], "peak_mib": 10.0, "sha256": "d",
                    "rust": "ceexp_core" not in hidden, "gmpy2": "gmpy2" not in hidden}

        real_run = ab_release.run
        with tempfile.TemporaryDirectory() as td, mock.patch.object(
            ab_release, "run", lambda *args, **kwargs: real_run(*args, runner=fake_run, **kwargs)
        ):
            path = Path(td) / "ab.json"
            argv = ["run", "--base", "4.2.0", "--base-src", "old", "--base-native", "core", "--src", "new", "--native", "core",
                    "--also", f"4.1.0=older{os.pathsep}core", "--rounds", "3", "--seed", "1", "--only", "digits"]
            with contextlib.redirect_stdout(io.StringIO()) as out, contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(ab_release.main([*argv, "--json", str(path)]), 0)
            meta = json.loads(path.read_text(encoding="utf-8"))["meta"]
            with contextlib.redirect_stdout(io.StringIO()) as read:
                self.assertEqual(ab_release.main(["read", str(path), "--base", "4.1.0"]), 0)
        self.assertEqual([calls.count(name) for name in ("old", "older", "new")], [2 * 3 * 4, 3 * 4, 3 * 4])
        first, second = out.getvalue().split("\n\n| workload")
        self.assertIn("| 4.2.0 best (s) | qa best (s) |", first)
        self.assertIn("| `digits` | pure Python | 4.0000 | 1.0000 | 0.250 | 1.000 | 0.250 | 1.000 | 0.250 |", first)
        self.assertIn("| `digits` | pure Python | 2.0000 | 1.0000 | 0.500 | - | 0.500 | - | 0.500 |", second)
        self.assertEqual("| workload" + second, read.getvalue())
        self.assertEqual(list(meta["trees"]), ["4.2.0", "4.1.0", "qa"])
        self.assertIsNone(meta["foreign"])

    def test_the_layout_control_adds_functions_that_nothing_calls(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            package = Path(tmp) / "src" / "ceexp"
            (package / "__pycache__").mkdir(parents=True)
            (package / "__init__.py").write_text("value = 7", encoding="utf-8")
            padded = ab_release.padded_tree(Path(tmp) / "src", 3, Path(tmp) / "t9") / "ceexp"
            self.assertEqual((package / "__init__.py").read_text(encoding="utf-8"), "value = 7")
            self.assertEqual(sorted(path.name for path in package.iterdir()), ["__init__.py", "__pycache__"])
            self.assertTrue(list((padded / "__pycache__").glob("_layout_pad.*.pyc")))
            shown = subprocess.run(
                [sys.executable, "-c", "import ceexp; print(ceexp.value, len([f for f in vars(ceexp._layout_pad) if f[:2] == '_f']))"],
                env={**os.environ, "PYTHONPATH": str(padded.parent)}, capture_output=True, text=True, check=True,
            ).stdout
        self.assertEqual(shown.split(), ["7", "3"])

    def test_padded_trees_run_in_the_same_rounds_with_a_table_each(self) -> None:
        seconds = {"base": 4.0, "cand": 2.0}
        calls: list[str] = []

        def fake(src: Path, native: Path, call: str, canonical: str, hidden: tuple[str, ...]) -> dict:
            side = "base" if native.name == "old" else "cand"
            pads = len(list((src / "ceexp").glob("_layout_pad.py")))
            calls.append(f"{side}{pads}")
            return {"seconds": seconds[side] + pads, "peak_mib": 20.0, "sha256": "d",
                    "rust": "ceexp_core" not in hidden, "gmpy2": "gmpy2" not in hidden}

        real = ab_release.run
        with tempfile.TemporaryDirectory() as tmp:
            for side in ("base", "cand"):
                (Path(tmp) / side / "ceexp").mkdir(parents=True)
                (Path(tmp) / side / "ceexp" / "__init__.py").write_text("", encoding="utf-8")
            argv = ["run", "--base", "4.2.0", "--base-src", f"{tmp}/base", "--base-native", "old", "--src", f"{tmp}/cand",
                    "--native", "new", "--label", "qa", "--rounds", "2", "--seed", "1", "--only", "digits", "--pad", "5"]
            out = io.StringIO()
            with mock.patch.object(ab_release, "run", lambda *a, **k: real(*a, runner=fake, **k)):
                with contextlib.redirect_stdout(out), contextlib.redirect_stderr(io.StringIO()):
                    self.assertEqual(ab_release.main(argv), 0)
        variants = len(ab_release.VARIANTS)
        self.assertEqual({side: calls.count(side) for side in set(calls)},
                         {"base0": 4 * variants, "base1": 2 * variants, "cand0": 2 * variants, "cand1": 2 * variants})
        tables = out.getvalue().split("\n\n| workload")
        self.assertEqual(len(tables), 3)
        self.assertIn("| `digits` | pure Python | 4.0000 | 2.0000 | 0.500 | 1.000 |", tables[0])
        self.assertIn("4.2.0 with 5 unused functions best (s)", tables[1])
        self.assertIn("| `digits` | pure Python | 4.0000 | 5.0000 | 1.250 **>1 %** | 1.000 |", tables[1])
        self.assertIn("| `digits` | pure Python | 4.0000 | 3.0000 | 0.750 | 1.000 |", tables[2])
        for pads in (["0"], ["5", "--pad", "5"]):
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                ab_release.main([*argv[:-1], *pads])

    def test_crossed_libraries_and_a_choice_of_configurations(self) -> None:
        calls: list[tuple[str, str, tuple[str, ...]]] = []

        def fake(src: Path, native: Path, call: str, canonical: str, hidden: tuple[str, ...]) -> dict:
            calls.append((src.name, native.name, hidden))
            return {"seconds": 2.0 if native.name == "core-old" else 1.0, "peak_mib": 20.0, "sha256": "d",
                    "rust": "ceexp_core" not in hidden, "gmpy2": "gmpy2" not in hidden}

        real = ab_release.run
        argv = ["run", "--base", "4.2.0", "--base-src", "old", "--base-native", "core-old", "--src", "new", "--native", "core-new",
                "--label", "qa", "--rounds", "3", "--seed", "1", "--only", "ln", "--cross", "--variants", "pure", "+rust"]
        out = io.StringIO()
        with mock.patch.object(ab_release, "run", lambda *a, **k: real(*a, runner=fake, **k)):
            with contextlib.redirect_stdout(out), contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(ab_release.main(argv), 0)
        self.assertEqual({hidden for _, _, hidden in calls}, {("gmpy2", "ceexp_core"), ("gmpy2",)})
        pairs = [(src, native) for src, native, _ in calls]
        self.assertEqual({pair: pairs.count(pair) for pair in set(pairs)},
                         {("old", "core-old"): 12, ("new", "core-new"): 6, ("old", "core-new"): 6, ("new", "core-old"): 6})
        tables = out.getvalue().split("\n\n| workload")
        self.assertEqual(len(tables), 3)
        self.assertIn("4.2.0 with the ceexp_core of qa best (s)", tables[1])
        self.assertIn("| `ln` | +rust | 2.0000 | 1.0000 | 0.500 | 1.000 |", tables[1])
        self.assertIn("qa with the ceexp_core of 4.2.0 best (s)", tables[2])
        self.assertIn("| `ln` | +rust | 2.0000 | 2.0000 | 1.000 | 1.000 |", tables[2])
        self.assertNotIn("+gmpy2", out.getvalue())

    def test_the_other_releases_need_a_label_and_two_folders(self) -> None:
        self.assertEqual(ab_release.parse_tree(f"4.1.0=a{os.pathsep}b"), ("4.1.0", (Path("a"), Path("b"))))
        for bad in ("a", f"=a{os.pathsep}b", "4.1.0=a", f"4.1.0={os.pathsep}b", f"4.1.0=a{os.pathsep}"):
            with self.assertRaises(argparse.ArgumentTypeError):
                ab_release.parse_tree(bad)
        argv = ["run", "--base-src", "a", "--base-native", "b", "--native", "b", "--also"]
        for repeated in ("4.0.0", "qa", "4.1.0~2"):  # the default labels, and that of the control
            with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
                ab_release.main([*argv, f"{repeated}=a{os.pathsep}b"])


class TestPythonWork(unittest.TestCase):
    def test_the_counts_of_every_tree_are_compared_with_the_first(self) -> None:
        old = {"instructions": {"a.py:f": 90, "a.py:g": 10}, "c_calls": {"len": 3}, "faults": 1500}
        new = {"instructions": {"a.py:f": 40, "a.py:h": 12, "a.py:g": 10}, "c_calls": {"len": 3, "type": 1}, "faults": 1490}
        self.assertEqual(python_work.largest_changes(old["instructions"], new["instructions"], 5), [("a.py:f", -50), ("a.py:h", 12)])
        self.assertEqual(python_work.largest_changes(old["instructions"], old["instructions"], 5), [])
        rows = [("digits", "+rust", {"4.2.0": old, "same": old, "4.2.1": new})]
        table = python_work.render(rows, 1).splitlines()
        self.assertEqual(table[2], "| `digits` | +rust | 100 | 100 | 1.0000 | 62 | 0.6200 | 3 / 3 / 4 | 1,500 / 1,500 / 1,490 | "
                                   "same: none; 4.2.1: `a.py:f` -50 |")
        self.assertEqual({line.count("|") for line in table}, {table[0].count("|")})
        self.assertEqual({line.count("|") for line in python_work.render(rows, 0).splitlines()}, {table[0].count("|") - 1})

    @unittest.skipUnless(sys.version_info >= (3, 12) and os.name == "posix", "needs sys.monitoring and resource")
    def test_a_call_counts_the_same_twice(self) -> None:
        tree = (BENCH_DIR.parent / "src", BENCH_DIR)
        hidden = ("gmpy2", "ceexp_core")
        first, second = (python_work.count(tree, "operators.concat_digits(range(1, 50))", hidden) for _ in range(2))
        self.assertEqual((first["instructions"], first["c_calls"]), (second["instructions"], second["c_calls"]))
        self.assertGreater(first["instructions"]["positional.py:concat_digits"], 0)
        self.assertEqual(sorted(first), ["c_calls", "faults", "instructions"])
        with self.assertRaisesRegex(RuntimeError, "SyntaxError"):
            python_work.count(tree, "1 +", hidden)
        inverted = python_work.CHILD.replace("bool(_backend.HAS_GMPY2)", "not _backend.HAS_GMPY2")
        with mock.patch.object(python_work, "CHILD", inverted), self.assertRaisesRegex(RuntimeError, "gmpy2 is not as"):
            python_work.count(tree, "1", hidden)

    def test_two_trees_with_different_labels(self) -> None:
        for trees in (["4.2.0"], ["4.2.0", "4.2.0"]):
            argv = [part for label in trees for part in ("--tree", f"{label}=a{os.pathsep}b")]
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                python_work.main(argv)


class TestCodeDiff(unittest.TestCase):
    X86 = """
0000000000001040 <crate::sum>:
    1040:\tpush   %rbx
    1041:\tlea    0x2f10(%rip),%rdi        # 3f58 <anon.0123.1.llvm.77>
    1048:\tjmp    1050 <crate::sum+0x10>
    104a:\tnopw   0x0(%rax,%rax,1)
    1050:\tadd    $0x1,%rbx
    1054:\tcall   1090 <<alloc::vec::Vec<u64>>::reserve::{closure#0}>
    1059:\tjne    1050 <crate::sum+0x10>
    105b:\tret
    105c:\tint3

0000000000001060 <crate::pair::<u8>>:
    1060:\tret

0000000000001070 <crate::pair::<u8>>:
    1070:\txor    %eax,%eax
    1072:\tret
"""
    AARCH64 = """
0000000000002008 <crate::load>:
    2008:\tadrp\tx8, 9000 <anon.0123.1.llvm.77+0x10>
    200c:\tb.eq\t2018 <crate::load+0x10>  // b.none
    2010:\tldr\tq0, [x8, #976]
    2014:\tb\t201c <crate::load+0x14>
    2018:\tadd\tx9, x8, #0x3d0
    201c:\tldr\tw1, [x2, #8]
    2020:\tret
"""

    def test_addresses_data_and_padding_do_not_count(self) -> None:
        old = code_diff.functions(self.X86)
        self.assertEqual(
            old["crate::sum"][0].code,
            ("push %rbx", "lea DATA(%rip),%rdi", "jmp <@3>", "add $0x1,%rbx",
             "call <<alloc::vec::Vec<u64>>::reserve::{closure#0}>", "jne <@3>", "ret"),
        )
        # The same code 0x30 further, without the padding before its loop and with its data elsewhere.
        moved = """
0000000000001070 <crate::sum>:
    1070:\tpush   %rbx
    1071:\tlea    0x3310(%rip),%rdi        # 4388 <anon.0123.1.llvm.99>
    1078:\tjmp    107a <crate::sum+0xa>
    107a:\tadd    $0x1,%rbx
    107e:\tcall   10c0 <<alloc::vec::Vec<u64>>::reserve::{closure#0}>
    1083:\tjne    107a <crate::sum+0xa>
    1085:\tret
"""
        new = code_diff.functions(moved)
        self.assertEqual(new["crate::sum"][0].code, old["crate::sum"][0].code)
        self.assertEqual((old["crate::sum"][0].start, new["crate::sum"][0].start), (0x1040, 0x1070))

    def test_the_offsets_from_a_page_are_data_on_aarch64(self) -> None:
        old = code_diff.functions(self.AARCH64)["crate::load"][0].code
        self.assertEqual(
            old,
            ("adrp x8,DATA", "b.eq <@4>", "ldr q0,[x8,DATA]", "b <@5>", "add x9,x8,DATA", "ldr w1,[x2,#8]", "ret"),
        )
        elsewhere = self.AARCH64.replace("#976", "#2448").replace("#0x3d0", "#0x990").replace("9000 <", "7000 <")
        self.assertEqual(code_diff.functions(elsewhere)["crate::load"][0].code, old)
        # The offset of a field is not the address of data; a stub of the linker is not code.
        field = code_diff.functions(self.AARCH64.replace("[x2, #8]", "[x2, #16]"))
        self.assertNotEqual(field["crate::load"][0].code, old)
        stub = "    2024:\tb\t2100 <crate::next>\n    2028:\tldr\tq0, [x8, #976]\n    202c:\tb\t2014 <crate::load+0xc>\n"
        fixed = code_diff.functions(self.AARCH64.replace("adrp\t", "adr\t") + stub)
        self.assertEqual(fixed["crate::load"][0].code, old)

    def test_functions_with_one_name_are_paired_by_their_code(self) -> None:
        old, new = code_diff.functions(self.X86), code_diff.functions(self.X86)
        name = "crate::pair::<u8>"
        ret, xor = old[name]
        new[name] = [code_diff.Function(0x1074, ("mov $0x1,%eax", "ret")), ret]
        del old["crate::sum"]
        found = code_diff.compare(old, new)
        self.assertEqual(found.same, [(name, ret, ret)])
        self.assertEqual(found.changed, [(name, xor, new[name][0])])
        self.assertEqual((found.only_old, [added for added, _ in found.only_new]), ([], ["crate::sum"]))
        report = code_diff.render(found, ("A", "B"), ["pair"]).splitlines()
        self.assertTrue(report[0].startswith("1 of the 2 functions that both builds have"))
        self.assertIn("| `crate::sum` | - | 7 |", report)
        self.assertIn(f"| `{name}` | 2 → 2, other ones | 48 | 52 |", report)

    def test_main_compares_two_files(self) -> None:
        texts = {"old": self.X86, "new": self.X86, "empty": ""}
        out = io.StringIO()
        with mock.patch.object(code_diff, "disassemble", side_effect=lambda path, objdump: texts[path]):
            with contextlib.redirect_stdout(out):
                self.assertEqual(code_diff.main(["old", "new", "--labels", "4.2.0", "4.2.1"]), 0)
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                code_diff.main(["old", "empty"])
        self.assertIn("3 of the 3 functions that both builds have run the same instructions in 4.2.0 and in 4.2.1", out.getvalue())


class TestForeignLoad(unittest.TestCase):
    CPUS = 4

    def setUp(self) -> None:
        self.others = self.now = 0.0
        self.idle: list[float] = []  # share of the other programs in each reading of the wait
        self.sleeps = 0

    def _pass(self, seconds: float, share: float) -> None:
        self.now += seconds
        self.others += share * seconds * self.CPUS

    def _sleep(self, seconds: float) -> None:
        self.sleeps += 1
        self._pass(seconds, self.idle.pop(0) if self.idle else 0.0)

    def _guard(self, limit: float | None) -> foreign_load.Guard:
        return foreign_load.Guard(limit, read=lambda: (self.others, self.now), sleep=self._sleep, cpus=self.CPUS)

    def test_without_a_limit_a_piece_runs_once_and_nothing_is_read(self) -> None:
        guard = foreign_load.Guard(read=mock.Mock(side_effect=AssertionError))
        self.assertEqual(guard.run(lambda: "result", "piece"), "result")
        self.assertIsNone(guard.summary())

    def test_a_disturbed_piece_is_discarded_and_run_again_once_the_machine_is_calm(self) -> None:
        shares = [0.05, 0.5, 0.3, 0.02]  # of the other programs during each run of a piece
        done: list[float] = []

        def work() -> float:
            done.append(shares[len(done)])
            self._pass(10.0, done[-1])
            return done[-1]

        guard = self._guard(0.1)
        with contextlib.redirect_stderr(io.StringIO()) as err:
            self.assertEqual(guard.run(work, "digits, round 1"), 0.05)
            self.assertEqual(self.sleeps, 2)
            self.idle = [0.9, 0.0, 0.9, 0.0, 0.0]  # two calm readings in a row end the wait
            self.assertEqual(guard.run(work, "digits, round 2"), 0.02)
        self.assertEqual(done, shares)
        self.assertEqual(self.sleeps, 2 + 5 + 2)
        self.assertIn("digits, round 2: repeated, other programs took 50% of the CPUs", err.getvalue())
        summary = guard.summary()
        assert summary is not None
        self.assertEqual((summary["kept"], summary["discarded"]), (2, 2))
        self.assertAlmostEqual(summary["median_share"], 0.035)
        self.assertAlmostEqual(summary["highest_share"], 0.05)

    @unittest.skipUnless(os.path.exists(foreign_load.STAT), "needs /proc/stat")
    def test_the_readings_of_linux_grow_with_the_work_of_this_process(self) -> None:
        busy, own = foreign_load.busy_seconds(), foreign_load.own_seconds()
        while foreign_load.own_seconds() < own + 0.05:
            sum(range(10_000))
        self.assertGreater(foreign_load.busy_seconds(), busy)

    def test_the_limit_is_a_share(self) -> None:
        for bad in ("0", "-0.1", "8", "8%", "nan"):
            with self.assertRaises(argparse.ArgumentTypeError):
                foreign_load._limit(bad)


class TestApiCompat(unittest.TestCase):
    def test_signatures_compare_without_memory_addresses(self) -> None:
        old = {"ceexp.f": "(x, g=<function h at 0x7f00aa>)", "ceexp.gone": "()", "ceexp.k": "(x)"}
        new = {"ceexp.f": "(x, g=<function h at 0x7fffbb>)", "ceexp.k": "(x, y)", "ceexp.new": "()"}
        self.assertEqual(
            api_compat.compare_surfaces(old, new),
            {"missing": ["ceexp.gone"], "changed": ["ceexp.k"], "added": ["ceexp.new"]},
        )

    def test_golden_cases_compare_by_value(self) -> None:
        old = {"schema_version": 1, "cases": {"a": 1, "b": [2, 3]}}
        new = {"schema_version": 1, "cases": {"a": 1, "b": [2, 4], "c": 5}}
        self.assertEqual(
            api_compat.compare_golden(old, new), {"missing": [], "changed": ["b"], "added": ["c"]}
        )
        with self.assertRaises(ValueError):
            api_compat.compare_golden(old, {"schema_version": 2, "cases": {}})

    def test_exit_code_counts_only_what_the_release_loses(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            old, new = Path(td) / "old.json", Path(td) / "new.json"
            old.write_text(json.dumps({"ceexp.f": "(x)"}), encoding="utf-8")
            new.write_text(json.dumps({"ceexp.f": "(x)", "ceexp.g": "()"}), encoding="utf-8")
            with contextlib.redirect_stdout(io.StringIO()) as out:
                self.assertEqual(api_compat.main(["surface", str(old), str(new)]), 0)
            self.assertIn("missing 0, changed 0, added 1", out.getvalue())
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(api_compat.main(["surface", str(new), str(old)]), 1)

    def test_the_surface_of_this_tree_lists_the_public_api(self) -> None:
        names = api_compat.surface()
        self.assertIn("ceexp.copeland_erdos_digits", names)
        self.assertIn("ceexp.primes_up_to_buffer", names)
        self.assertTrue(names["ceexp.copeland_erdos_digits"].startswith("("))


if __name__ == "__main__":
    unittest.main()
