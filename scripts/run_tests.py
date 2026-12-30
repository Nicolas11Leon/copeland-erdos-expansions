#!/usr/bin/env python3
"""Run the test suite with several of its files at the same time.

    PYTHONPATH=src python3 scripts/run_tests.py [-j N] [--timeout SECONDS] [PATTERN ...]

Each file of ``tests/`` that matches a pattern (``test*.py`` without one) runs by itself with

    python3 -m unittest discover -s tests -p FILE -v

that is, with the command of the whole suite, in a process of its own that takes the
interpreter, the ``-W`` options and the environment of this one. ``-j`` processes run at the
same time, one per processor by default. ``ALONE`` names the files that compare a duration
with a limit of a few seconds or less: they run at the end, one by one, so that the other
files cannot slow them down.

A file fails when its process does, when it runs and skips no test at all, and when it takes
longer than ``--timeout``. The output of every file is printed as soon as it ends, inside a
group of the log on GitHub Actions; anywhere else only the files that fail print theirs. The
last lines give the number of tests, which must be that of ``python3 -m unittest discover -s
tests``, and the exit status is 0 when every file passed and 1 otherwise.
"""

from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
import tempfile
import threading
import time
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# The slowest files, which start first so that none is left running by itself at the end. A
# file that is not here only starts later, so a new or renamed file needs no change.
LONGEST = (
    "test_nlpreal_ball_dispatch.py",
    "test_native_transcendentals.py",
    "test_native_dispatch.py",
    "test_oeis_sequences.py",
    "test_scaled_rational_batch.py",
    "test_native_zeta.py",
    "test_sweep_r21_bricks.py",
    "test_progress_and_sign.py",
    "test_api_golden.py",
)

ALONE = ("test_ceexp_binary.py", "test_rational_intervals_above_one.py", "test_audit_v4_2_1.py")


@dataclass(frozen=True)
class Result:
    """What one test file did."""

    name: str
    status: int | None  # None when it was stopped at the timeout
    tests: int
    skipped: int
    seconds: float
    output: bytes

    @property
    def problem(self) -> str:
        """Why the file fails, or an empty string."""
        if self.status is None:
            return "stopped at the timeout"
        if self.status:
            return f"exit status {self.status}"
        return "" if self.tests or self.skipped else "no test ran"


def select(patterns: Sequence[str]) -> list[str]:
    """The files of ``tests/`` that match a pattern, those of ``LONGEST`` first."""
    names = {path.name for pattern in patterns for path in (ROOT / "tests").glob(pattern) if path.suffix == ".py"}
    return sorted(names, key=lambda name: (LONGEST.index(name) if name in LONGEST else len(LONGEST), name))


def run(name: str, timeout: float) -> Result:
    """The tests of one file, in a process of its own."""
    options = [f"-W{option}" for option in sys.warnoptions]
    command = [sys.executable, *options, "-m", "unittest", "discover", "-s", "tests", "-p", name, "-v"]
    start = time.monotonic()
    with tempfile.TemporaryFile() as log:
        status: int | None
        try:
            status = subprocess.run(command, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, timeout=timeout).returncode
        except subprocess.TimeoutExpired:
            status = None
        seconds = time.monotonic() - start
        log.seek(0)
        output = log.read()
    tests = re.findall(rb"(?m)^Ran (\d+) tests? in ", output)
    skipped = re.findall(rb"(?m)^(?:OK|FAILED) \(.*?\bskipped=(\d+)", output)
    return Result(name, status, int(tests[-1]) if tests else 0, int(skipped[-1]) if skipped else 0, seconds, output)


def report(result: Result) -> None:
    """Print how a file ended, and its output when it failed or the log can fold it."""
    on_github = os.environ.get("GITHUB_ACTIONS") == "true"
    line = f"{result.name}: {result.tests} tests, {result.skipped} skipped, {result.seconds:.1f} s"
    if result.problem:
        line = f"{'::error::' if on_github else ''}FAILED ({result.problem}) {line}"
    folded = on_github and not result.problem
    out = [f"::group::{line}\n" if folded else f"{line}\n"]
    if folded or result.problem:
        out += [result.output.decode("utf-8", "replace").rstrip(), "\n"]
    if folded:
        out.append("::endgroup::\n")
    sys.stdout.buffer.write("".join(out).encode("utf-8", "replace"))
    sys.stdout.buffer.flush()


def run_all(names: Sequence[str], jobs: int, timeout: float) -> list[Result]:
    """Every file, ``jobs`` at a time, in the given order of start."""
    pending = list(names)
    results: list[Result] = []
    lock = threading.Lock()

    def worker() -> None:
        while True:
            with lock:
                if not pending:
                    return
                name = pending.pop(0)
            result = run(name, timeout)
            with lock:
                results.append(result)
                report(result)

    threads = [threading.Thread(target=worker) for _ in range(jobs)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    return results


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run the test suite with several of its files at the same time.")
    parser.add_argument("patterns", nargs="*", default=["test*.py"], metavar="PATTERN", help="files of tests/ to run")
    parser.add_argument("-j", "--jobs", type=int, default=os.cpu_count() or 1, help="processes at the same time")
    parser.add_argument("--timeout", type=float, default=1200.0, help="seconds that a file may take")
    args = parser.parse_args(argv)
    names = select(args.patterns)
    if args.jobs < 1 or not names:
        parser.error("no file of tests/ matches" if args.jobs >= 1 else "-j takes a positive number")
    start = time.monotonic()
    results = run_all([name for name in names if name not in ALONE], args.jobs, args.timeout)
    results += run_all([name for name in names if name in ALONE], 1, args.timeout)
    slowest = sorted(results, key=lambda result: -result.seconds)[:5]
    print("slowest: " + ", ".join(f"{result.name} {result.seconds:.0f} s" for result in slowest))
    failed = [f"{result.name} ({result.problem})" for result in results if result.problem]
    print(
        f"{len(results)} files, {sum(result.tests for result in results)} tests, "
        f"{sum(result.skipped for result in results)} skipped, {args.jobs} at a time, {time.monotonic() - start:.0f} s"
    )
    print("FAILED: " + ", ".join(sorted(failed)) if failed else "OK")
    return 1 if failed or len(results) != len(names) else 0


if __name__ == "__main__":
    sys.exit(main())
