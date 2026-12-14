"""Cross-validate the research verifiers on every backend of ``ceexp``.

Runs every ``verify_*.py`` of ``paper*/`` and ``papers/*/`` and the two JOSS scripts
(``paper/reproduce_joss_table.py`` and ``paper/reproduce_applications.py``, with
``--verify``) once per backend, with ``CEEXP_BACKEND`` set to ``stdlib``, ``gmpy2`` and
``rust`` (the backends that are not installed are skipped, unless ``--backends`` names
them), and requires:

* every run to exit with status 0, and
* every backend to print the same output, once what changes from one run or one
  environment to the next is masked: durations (with the cells of Markdown table columns
  whose header gives a unit of time), memory sizes, speedup ratios, timestamps, worker
  counts, the versions of the optional packages and the name of the backend that a
  script reports. A fixed-width field pads a value by its width, so the spaces around
  each placeholder are reduced to one.

Each script checks its own claims; this checks that the three backends make every
script print the same certified values, tables and digests, so that a kernel can
neither change a published number nor pass on one backend and fail on another.

Usage::

    PYTHONPATH=src python3 scripts/cross_validate_verifiers.py
    PYTHONPATH=src python3 scripts/cross_validate_verifiers.py --backends stdlib,rust paper3/verify_paper3.py
    PYTHONPATH=src python3 scripts/cross_validate_verifiers.py --keep /tmp/xval   # raw and masked outputs

The exit status is 0 when every script passes on every backend and agrees across them.
"""

from __future__ import annotations

import argparse
import difflib
import os
import re
import subprocess
import sys
import time
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BACKENDS = ("stdlib", "gmpy2", "rust")
JOSS_SCRIPTS = ("paper/reproduce_joss_table.py", "paper/reproduce_applications.py")

# A number as the verifiers print one: optional sign, groups of three digits after a
# thousands separator, decimals and exponent.
_NUM = r"[-+]?\d+(?:[,_]\d{3})*(?:\.\d+)?(?:[eE][-+]?\d+)?"
# Masks, applied in order to every line. Each replaces a measurement by a placeholder that
# keeps the line readable in a diff.
MASKS: tuple[tuple[re.Pattern[str], str], ...] = (
    # Durations: 12.3 ms, 0.5s, 9.58 us/input, 1.2 µs, 3 min, in 5.730 seconds.
    (re.compile(rf"{_NUM}\s*(?:ns|us|µs|μs|ms|s|sec|secs|seconds?|min|minutes?)\b"), "<time>"),
    # Memory sizes: 0.9 KB, 13.3 MiB, 512 bytes.
    (re.compile(rf"{_NUM}\s*(?:[kKMGT]i?B|bytes)\b"), "<size>"),
    # Speedup ratios, written against their number: 4.3x, (634x speedup), 1.5e6x, 2.0×.
    (re.compile(rf"{_NUM}[x×](?![0-9A-Za-z_])"), "<ratio>"),
    # Timestamps: 2026-12-14T05:48:12.345Z, 2026-12-14 05:48:12.
    (re.compile(r"\b\d{4}-\d{2}-\d{2}[T ]\d{2}:\d{2}:\d{2}(?:\.\d+)?(?:Z|[+-]\d{2}:?\d{2})?"), "<timestamp>"),
    # Process pools: "parallel workers: 8", "8 workers", "with 4 processes".
    (re.compile(r"\b\d+\s+(?:workers?|processes|threads|cores|CPUs?)\b"), "<workers>"),
    (re.compile(r"\b(workers?|processes|threads|cores|CPUs?)(\s*[:=]\s*)\d+\b"), r"\1\2<workers>"),
    # The backend a script reports: "default backend: gmpy2", "under default (rust)",
    # "gmpy2=True", "HAS_GMPY2=False", "HAS_RUST=True", "engine=rust".
    (re.compile(r"\b(backend\s*[:=]?\s*)(?:stdlib|gmpy2|rust|auto)\b", re.IGNORECASE), r"\1<backend>"),
    (re.compile(r"\bdefault \((?:stdlib|gmpy2|rust|auto)\)"), "default (<backend>)"),
    (re.compile(r"\b(HAS_GMPY2|HAS_RUST|gmpy2|rust)\s*=\s*(?:True|False)\b"), r"\1=<flag>"),
    # The versions of the optional packages: "gmpy2=2.3.2", "mpmath=None".
    (re.compile(r"\b(gmpy2|mpmath|ceexp_core|ceexp-core)\s*=\s*(?:None|\d[\w.+-]*)"), r"\1=<version>"),
    (re.compile(r"\b(engine\s*[:=]\s*)['\"]?\w+['\"]?"), r"\1<engine>"),
)
# The placeholders of MASKS and of the table cells. Applied after them, the last two
# patterns leave exactly one space before and after each placeholder: "|  12.3x" and
# "| 9.8x" both become "| <ratio>", and "direct=12.345s" and "direct= 0.123s" both
# "direct= <time>".
_PLACEHOLDER = r"<(?:time|size|ratio|timestamp|workers|backend|flag|engine|version)>"
PADDING: tuple[tuple[re.Pattern[str], str], ...] = (
    (re.compile(rf"\s*({_PLACEHOLDER})"), r" \1"),
    (re.compile(rf"({_PLACEHOLDER})[ \t]+"), r"\1 "),
)


@dataclass(frozen=True)
class Run:
    """One script on one backend."""

    returncode: int
    stdout: str
    stderr: str
    seconds: float


# A Markdown table: the rule under its header, and a header cell that names a unit of
# time, as in "(ms)", "(s)" or "[us]". The cells of such a column are timings printed
# without their unit.
_TABLE_RULE = re.compile(r"^\s*\|?\s*:?-{3,}:?\s*(?:\|\s*:?-{3,}:?\s*)*\|?\s*$")
_TIME_HEADER = re.compile(r"(?:^|\s)[(\[](?:ns|us|µs|μs|ms|s|sec|secs|seconds|min)[)\]]")


def _cells(row: str) -> list[str]:
    return row.strip().strip("|").split("|")


def mask(text: str) -> str:
    """``text`` with every volatile measurement replaced by its placeholder."""
    rows = text.splitlines()
    lines = []
    timed: set[int] = set()  # the time columns of the current table
    for i, line in enumerate(rows):
        if not line.lstrip().startswith("|"):
            timed = set()
        elif i + 1 < len(rows) and _TABLE_RULE.match(rows[i + 1]) and not _TABLE_RULE.match(line):
            timed = {j for j, cell in enumerate(_cells(line)) if _TIME_HEADER.search(cell)}
        elif timed and not _TABLE_RULE.match(line):
            cells = _cells(line)
            line = "|" + "|".join(" <time> " if j in timed else cell for j, cell in enumerate(cells)) + "|"
        for pattern, replacement in MASKS + PADDING:
            line = pattern.sub(replacement, line)
        lines.append(line.rstrip())
    return "\n".join(lines)


def discover() -> list[tuple[str, tuple[str, ...]]]:
    """The verifiers that CI runs, as (path relative to the root, arguments)."""
    scripts: list[tuple[str, tuple[str, ...]]] = []
    folders = sorted(ROOT.glob("paper*/")) + sorted(ROOT.glob("papers/*/"))
    for folder in folders:
        if folder.is_dir():
            for script in sorted(folder.glob("verify_*.py")):
                scripts.append((script.relative_to(ROOT).as_posix(), ()))
    scripts += [(path, ("--verify",)) for path in JOSS_SCRIPTS if (ROOT / path).is_file()]
    return scripts


def installed_backends() -> tuple[str, ...]:
    """The backends of ``BACKENDS`` that this interpreter can honour."""
    found = []
    for name in BACKENDS:
        check = subprocess.run(
            [sys.executable, "-c", "import ceexp"],
            cwd=ROOT,
            env=_env(name),
            capture_output=True,
            text=True,
        )
        if check.returncode == 0:
            found.append(name)
    return tuple(found)


def _env(backend: str) -> dict[str, str]:
    env = dict(os.environ)
    src = str(ROOT / "src")
    env["PYTHONPATH"] = src + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    env["CEEXP_BACKEND"] = backend
    env["PYTHONHASHSEED"] = "0"
    return env


def run(script: str, args: Sequence[str], backend: str, timeout: float) -> Run:
    """``script`` with ``args`` on ``backend``, from the repository root, as CI runs it."""
    t0 = time.perf_counter()
    try:
        done = subprocess.run(
            [sys.executable, script, *args],
            cwd=ROOT,
            env=_env(backend),
            capture_output=True,
            text=True,
            timeout=timeout,
        )
    except subprocess.TimeoutExpired as exc:
        out = exc.stdout.decode() if isinstance(exc.stdout, bytes) else exc.stdout or ""
        return Run(-1, out, f"timed out after {timeout:.0f} s", time.perf_counter() - t0)
    return Run(done.returncode, done.stdout, done.stderr, time.perf_counter() - t0)


def compare(script: str, runs: dict[str, Run], context: int) -> list[str]:
    """The problems of ``script``: failed runs, then differences from the first backend."""
    problems = []
    for backend, result in runs.items():
        if result.returncode != 0:
            tail = "\n".join((result.stdout + "\n" + result.stderr).strip().splitlines()[-15:])
            problems.append(f"{script} failed on {backend} (exit {result.returncode}):\n{tail}")
    first, *others = runs
    for backend in others:
        for stream in ("stdout", "stderr"):
            a = mask(getattr(runs[first], stream)).splitlines()
            b = mask(getattr(runs[backend], stream)).splitlines()
            if a != b:
                diff = difflib.unified_diff(a, b, f"{first} {stream}", f"{backend} {stream}", n=context, lineterm="")
                problems.append(f"{script}: {stream} differs between {first} and {backend}:\n" + "\n".join(diff))
    return problems


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("scripts", nargs="*", help="verifiers to run (default: those of CI)")
    parser.add_argument("--backends", help="comma-separated backends (default: the installed ones)")
    parser.add_argument("--timeout", type=float, default=1800.0, help="seconds per run (default 1800)")
    parser.add_argument("--context", type=int, default=2, help="context lines of the diffs (default 2)")
    parser.add_argument("--keep", type=Path, help="write the raw and masked outputs to this folder")
    opts = parser.parse_args(argv)

    if opts.backends:
        backends = tuple(name.strip() for name in opts.backends.split(",") if name.strip())
        unknown = sorted(set(backends) - set(BACKENDS))
        if unknown:
            parser.error(f"unknown backends: {', '.join(unknown)}")
    else:
        backends = installed_backends()
    if len(backends) < 2:
        print(f"need at least two backends to compare; available: {', '.join(backends) or 'none'}")
        return 1
    known = discover()
    if opts.scripts:
        wanted = {Path(s).as_posix() for s in opts.scripts}
        scripts = [(path, args) for path, args in known if path in wanted]
        missing = sorted(wanted - {path for path, _ in scripts})
        if missing:
            parser.error(f"not a verifier of CI: {', '.join(missing)}")
    else:
        scripts = known

    print(f"Cross-validating {len(scripts)} scripts on {', '.join(backends)} ({sys.executable})", flush=True)
    problems: list[str] = []
    totals = dict.fromkeys(backends, 0.0)
    for script, args in scripts:
        runs: dict[str, Run] = {}
        for backend in backends:
            runs[backend] = run(script, args, backend, opts.timeout)
            totals[backend] += runs[backend].seconds
            if opts.keep is not None:
                stem = opts.keep / backend / script.replace("/", "__")
                stem.parent.mkdir(parents=True, exist_ok=True)
                for stream in ("stdout", "stderr"):
                    text = getattr(runs[backend], stream)
                    stem.with_suffix(f".{stream}").write_text(text, encoding="utf-8")
                    stem.with_suffix(f".{stream}.masked").write_text(mask(text) + "\n", encoding="utf-8")
        found = compare(script, runs, opts.context)
        problems += found
        timings = ", ".join(f"{b} {runs[b].seconds:.1f} s" for b in backends)
        print(f"{'FAIL' if found else 'ok  '} {script}{' ' + ' '.join(args) if args else ''} ({timings})", flush=True)

    print(f"Total: {', '.join(f'{b} {totals[b]:.0f} s' for b in backends)}")
    if problems:
        print(f"\n{len(problems)} problem(s):\n")
        print("\n\n".join(problems))
        return 1
    print(f"All {len(scripts)} scripts pass on every backend and print the same output on all of them.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
