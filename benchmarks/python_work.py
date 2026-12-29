"""The work of the public calls in several trees, counted instead of timed.

A ratio of times tells that a call got slower, not why. This script counts what one call of
the public API executes in each tree: the bytecode instructions of every Python function, the
calls into C, and the page faults of the process, in fresh interpreters and under the four
configurations of ``bench_release.py``. The instructions and the calls do not depend on the
load of the machine nor on where its objects lie. So an apparent regression of
``ab_release.py`` whose counts are the same is not work that the code added in Python: it is
time in C, the layout of the process (``ab_release.py --pad``) or noise.

    python3 benchmarks/python_work.py --tree 4.2.0=/path/to/4.2.0/src:/path/to/core-4.2.0 \\
        --tree 4.2.1=src:/path/to/core --only algebraic radicals

Every tree is compared with the first one, and ``--top`` functions with the largest change are
named. Counting takes about 100 times as long as the call. It needs Python 3.12
(``sys.monitoring``) with gmpy2, and Linux or macOS (``resource``).
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

import bench_release
from ab_release import parse_tree

# The child: hide packages, import ceexp, and count one call. The page faults are read in a
# process of their own, since counting takes memory as well.
CHILD = r"""
import collections, json, resource, sys
call, hidden, count = sys.argv[1:4]
for name in filter(None, hidden.split(",")):
    sys.modules[name] = None
import ceexp
from ceexp import _backend, analyzers, compute, generators, operators
scope = {"ceexp": ceexp, "analyzers": analyzers, "compute": compute,
         "generators": generators, "operators": operators}
code = compile(call, "<workload>", "eval")
if count == "faults":
    before = resource.getrusage(resource.RUSAGE_SELF).ru_minflt
    r = eval(code, scope)
    faults = resource.getrusage(resource.RUSAGE_SELF).ru_minflt - before
    print(json.dumps({"faults": faults, "ceexp_core": bool(getattr(_backend, "HAS_RUST", False)),
                      "gmpy2": bool(_backend.HAS_GMPY2)}))
    sys.exit()
events, tool = sys.monitoring.events, 3
instructions, c_calls = collections.Counter(), collections.Counter()
def on_instruction(code, offset):
    instructions[code] += 1
def on_call(code, offset, function, arg0):
    if not hasattr(function, "__code__"):
        c_calls[getattr(function, "__qualname__", None) or type(function).__name__] += 1
sys.monitoring.use_tool_id(tool, "python_work")
sys.monitoring.register_callback(tool, events.INSTRUCTION, on_instruction)
sys.monitoring.register_callback(tool, events.CALL, on_call)
sys.monitoring.set_events(tool, events.INSTRUCTION | events.CALL)
r = eval(code, scope)
sys.monitoring.set_events(tool, 0)
functions = collections.Counter()
for code, n in instructions.items():
    functions[code.co_filename.replace("\\", "/").rsplit("/", 1)[-1] + ":" + code.co_qualname] += n
print(json.dumps({"instructions": functions, "c_calls": c_calls}))
"""


def count(tree: tuple[Path, Path], call: str, hidden: tuple[str, ...]) -> dict[str, Any]:
    """The counts of one call in a tree: ``instructions`` by function, ``c_calls`` by callable
    and ``faults``."""
    env = {key: value for key, value in os.environ.items() if key != "CEEXP_BACKEND"}
    env["PYTHONPATH"] = os.pathsep.join(str(path) for path in tree)
    env["PYTHONHASHSEED"] = "0"  # the order of a set may change the path of a call
    counts: dict[str, Any] = {}
    for what in ("work", "faults"):
        argv = [sys.executable, "-c", CHILD, call, ",".join(hidden), what]
        done = subprocess.run(argv, env=env, capture_output=True, text=True, encoding="utf-8", check=False)
        if done.returncode != 0:
            raise RuntimeError(f"{call!r} failed:\n{done.stderr}")
        counts.update(json.loads(done.stdout))
    for package in ("ceexp_core", "gmpy2"):
        if counts.pop(package) != (package not in hidden):
            raise RuntimeError(f"{tree[0]}: {package} is not as the configuration asks")
    return counts


def largest_changes(a: dict[str, int], b: dict[str, int], top: int) -> list[tuple[str, int]]:
    """The ``top`` functions whose instructions changed most from ``a`` to ``b``."""
    changes = [(name, b.get(name, 0) - a.get(name, 0)) for name in {**a, **b}]
    return sorted((c for c in changes if c[1]), key=lambda c: (-abs(c[1]), c[0]))[:top]


def render(rows: list[tuple[str, str, dict[str, dict[str, Any]]]], top: int) -> str:
    """The counts of every tree as Markdown, each compared with the first tree."""
    base, *others = rows[0][2]
    head = ["workload", "configuration", f"instructions {base}"]
    for label in others:
        head += [f"instructions {label}", f"{label} / {base}"]
    head += ["calls into C " + " / ".join((base, *others)), "page faults " + " / ".join((base, *others))]
    if top:
        head.append(f"largest changes from {base}")
    lines = ["| " + " | ".join(head) + " |", "| :--- | :--- |" + " ---: |" * (len(head) - 2 - bool(top)) + " :--- |" * bool(top)]
    for workload, configuration, counts in rows:
        total = {label: sum(c["instructions"].values()) for label, c in counts.items()}
        cells = [f"`{workload}`", configuration, f"{total[base]:,}"]
        for label in others:
            cells += [f"{total[label]:,}", f"{total[label] / total[base]:.4f}"]
        cells.append(" / ".join(f"{sum(c['c_calls'].values()):,}" for c in counts.values()))
        cells.append(" / ".join(f"{c['faults']:,}" for c in counts.values()))
        if top:
            named = []
            for label in others:
                changes = largest_changes(counts[base]["instructions"], counts[label]["instructions"], top)
                named.append(f"{label}: " + (", ".join(f"`{name}` {change:+,}" for name, change in changes) or "none"))
            cells.append("; ".join(named))
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Python instructions, calls into C and page faults of the public calls.")
    parser.add_argument(
        "--tree", action="append", type=parse_tree, required=True, metavar="LABEL=SRC:NATIVE",
        help="a tree, its src folder and the folder of its ceexp_core package (repeatable; the first one is the baseline)",
    )
    parser.add_argument("--only", nargs="+", choices=sorted(bench_release.WORKLOADS), help="workloads to count")
    parser.add_argument(
        "--variants", nargs="+", choices=[suffix or "pure" for suffix, _ in bench_release.VARIANTS],
        help="configurations to count (default: all)",
    )
    parser.add_argument("--top", type=int, default=3, help="functions named for each tree (default 3)")
    parser.add_argument("--jobs", type=int, default=1, help="processes at a time (default 1)")
    parser.add_argument("--json", type=Path, help="write the counts of every function to this file")
    args = parser.parse_args(argv)
    if sys.version_info < (3, 12):
        parser.error("sys.monitoring needs Python 3.12")
    trees = dict(args.tree)
    if len(trees) < 2 or len(trees) != len(args.tree):
        parser.error("give two trees or more, with different labels")
    variants = [v for v in bench_release.VARIANTS if not args.variants or (v[0] or "pure") in args.variants]
    cells = [(workload, v) for workload in args.only or list(bench_release.WORKLOADS) for v in variants]
    with ThreadPoolExecutor(max(1, args.jobs)) as pool:
        futures = [
            [pool.submit(count, tree, bench_release.WORKLOADS[workload][0], hidden) for tree in trees.values()]
            for workload, (_, hidden) in cells
        ]
        rows = [
            (workload, suffix or "pure Python", {label: f.result() for label, f in zip(trees, of_cell, strict=True)})
            for (workload, (suffix, _)), of_cell in zip(cells, futures, strict=True)
        ]
    if args.json:
        doc = [{"workload": w, "configuration": c, "counts": counts} for w, c, counts in rows]
        args.json.write_text(json.dumps(doc, indent=1), encoding="utf-8")
    print(render(rows, args.top))
    return 0


if __name__ == "__main__":
    sys.exit(main())
