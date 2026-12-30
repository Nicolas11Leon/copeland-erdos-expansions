"""A5.2 comparison of a candidate tree with a release through the public API, with an A/A control.

``bench_release.py`` times the workloads of the public API, each in fresh interpreters,
under four configurations of each tree: pure Python, ``+gmpy2``, ``+rust`` and
``+rust+gmpy2``. Its rounds run the configurations in a fixed order, and its tables compare
medians. ``run`` takes the same workloads, configurations and child process under protocol
A5.2: every round runs each configuration of the release twice (the second run is the A/A
control) and of the candidate once. The runs of one configuration, which its ratio compares,
follow one another in a new random order, and so do the configurations. A cell takes the best
of the rounds. Above 1.01, the ratio candidate / release is an apparent regression, to be
confirmed by a repetition; the A/A ratio, the second run of the release over the first,
shows how far the noise of the machine reaches in that cell. The peak resident set gets
the same reading. Every configuration of a workload must return the same digest.

    python3 benchmarks/ab_release.py run --base-src /path/to/4.0.0/src \\
        --base-native /path/to/core-4.0.0 --native /path/to/core-qa --label qa \\
        --rounds 11 --seed 20261220 --json /tmp/ab_release.json --only digits zeta
    python3 benchmarks/ab_release.py read /tmp/ab_release.json --base 4.0.0 --label qa

The candidate is the ``src`` tree of this checkout unless ``--src`` names another one; a
native folder holds the package ``ceexp_core`` built from its tree. ``--also 4.1.0=SRC:NATIVE``
adds another release, run once in the same rounds, with a table of its own. ``read`` prints
the table of any two trees of a file, and also takes the one written by ``bench_release.py
--json``, which has no A/A control. Both exit with 1 when the configurations of a workload
returned different digests. With ``--max-foreign 0.08`` the runs of a configuration in a round
during which other programs took more than 8 % of the CPUs are run again, all of them
(``benchmarks/foreign_load.py``).

``--pad 450`` is the control of the layout of the process: the release and the candidate also
run with 450 functions that nothing calls, each compared with the release in a table of its
own. Their workloads run the same code as without them, so a ratio that comes and goes with
the pads belongs to where the objects of the process lie, not to the code. ``--cross`` tells
the two halves of a version apart: the release also runs with the ``ceexp_core`` of the
candidate, and the candidate with that of the release, which must have the same contract
version. ``--variants`` limits a repetition to the configurations in doubt.
"""

from __future__ import annotations

import argparse
import compileall
import json
import os
import random
import shutil
import statistics
import sys
import tempfile
from collections.abc import Callable
from pathlib import Path
from typing import Any, Optional

import bench_release
import foreign_load

CONTROL = "~2"  # suffix of the label of the second run of the release in each round
THRESHOLD = 1.01
VARIANTS = [suffix for suffix, _ in bench_release.VARIANTS]

Runs = dict[str, dict[str, list[dict[str, Any]]]]
Runner = Callable[[Path, Optional[Path], str, str, tuple[str, ...]], dict[str, Any]]


def run(
    trees: dict[str, tuple[Path, Path]],
    workloads: list[str],
    rounds: int,
    seed: int | None,
    runner: Runner = bench_release._run,
    guard: Optional[foreign_load.Guard] = None,
    configurations: Optional[list[str]] = None,
) -> Runs:
    """The runs of every workload, by configuration. ``trees`` maps the label of the
    release, of any other releases and, last, of the candidate to their ``src`` and native
    folders. The first one runs twice in each round, the others once. ``configurations`` are
    suffixes of ``VARIANTS``, all of them by default."""
    guard = guard or foreign_load.Guard()
    variants = [v for v in bench_release.VARIANTS if configurations is None or v[0] in configurations]
    base, *others = trees
    sides = [(base, trees[base]), (base + CONTROL, trees[base]), *((name, trees[name]) for name in others)]
    rng = random.Random(seed)
    runs: Runs = {}
    for workload in workloads:
        call, canonical = bench_release.WORKLOADS[workload]
        runs[workload] = {name + suffix: [] for name, _ in sides for suffix, _ in variants}
        for r in range(1, rounds + 1):
            for suffix, hidden in rng.sample(variants, len(variants)):
                order = rng.sample(sides, len(sides))
                what = f"{workload}{suffix or ' in pure Python'}, round {r}"
                results = guard.run(
                    lambda: [runner(src, native, call, canonical, hidden) for _, (src, native) in order], what
                )
                for (name, _), result in zip(order, results, strict=True):
                    for package, key in (("ceexp_core", "rust"), ("gmpy2", "gmpy2")):
                        if result[key] != (package not in hidden):
                            raise SystemExit(f"{workload} under {name}{suffix}: {package} loaded = {result[key]}")
                    runs[workload][name + suffix].append(result)
            print(f"{workload}: round {r} of {rounds}", file=sys.stderr, flush=True)
    return runs


def padded_tree(src: Path, functions: int, destination: Path) -> Path:
    """A copy of ``src`` at ``destination`` whose ``ceexp`` also imports ``functions`` functions
    that nothing calls, compiled to bytecode."""
    shutil.copytree(src, destination, ignore=shutil.ignore_patterns("__pycache__"))
    package = destination / "ceexp"
    lines = ['"""Functions that nothing calls: a control of the layout of the process."""']
    lines += [f"\n\ndef _f{i}(x, y={i}):\n    return (x * {i} + y) // ({i} + 1) - {i}" for i in range(functions)]
    (package / "_layout_pad.py").write_text("\n".join(lines) + "\n", encoding="utf-8")
    with open(package / "__init__.py", "a", encoding="utf-8") as f:
        f.write("\nfrom . import _layout_pad as _layout_pad\n")
    compileall.compile_dir(str(destination), quiet=1)
    return destination


def _p95(values: list[float]) -> float:
    ordered = sorted(values)
    return ordered[round(0.95 * (len(ordered) - 1))]


def compare(runs: Runs, base: str, label: str) -> list[dict[str, Any]]:
    """One row per workload and configuration that both sides ran, with the A/A ratios
    when the runs hold the control."""
    rows = []
    for workload, per_config in runs.items():
        for variant in VARIANTS:
            b, c, a = (per_config.get(name + variant) for name in (base, label, base + CONTROL))
            if not b or not c:
                continue
            tb, tc = [float(r["seconds"]) for r in b], [float(r["seconds"]) for r in c]
            mb, mc = [float(r["peak_mib"]) for r in b], [float(r["peak_mib"]) for r in c]
            row: dict[str, Any] = {
                "workload": workload,
                "configuration": variant or "pure Python",
                "base_best": min(tb),
                "best": min(tc),
                "ratio_best": min(tc) / min(tb),
                "ratio_median": statistics.median(tc) / statistics.median(tb),
                "ratio_p95": _p95(tc) / _p95(tb),
                "base_peak": min(mb),
                "peak": min(mc),
                "ratio_peak": min(mc) / min(mb),
                "aa_best": None,
                "aa_median": None,
                "aa_peak": None,
                "runs": len(tc),
            }
            if a:
                ta = [float(r["seconds"]) for r in a]
                row["aa_best"] = min(ta) / min(tb)
                row["aa_median"] = statistics.median(ta) / statistics.median(tb)
                row["aa_peak"] = min(float(r["peak_mib"]) for r in a) / min(mb)
            rows.append(row)
    return rows


def differing_digests(runs: Runs) -> dict[str, set[str]]:
    """The workloads whose configurations did not all return the same digest."""
    out = {}
    for workload, per_config in runs.items():
        digests = {str(r["sha256"]) for results in per_config.values() for r in results}
        if len(digests) != 1:
            out[workload] = digests
    return out


def _ratio(value: float | None, flag: bool = False) -> str:
    if value is None:
        return "-"
    return f"{value:.3f}" + (" **>1 %**" if flag and value > THRESHOLD else "")


def render(rows: list[dict[str, Any]], base: str, label: str) -> str:
    """The rows as a Markdown table, the cells above the threshold and the spread of the
    A/A control."""
    lines = [
        f"| workload | configuration | {base} best (s) | {label} best (s) | {label} / {base} best | A/A best "
        f"| {label} / {base} median | A/A median | {label} / {base} p95 | peak {base} (MiB) | peak {label} (MiB) "
        f"| peak {label} / {base} | A/A peak | runs |",
        "| :--- | :--- |" + " ---: |" * 12,
    ]
    for r in rows:
        lines.append(
            f"| `{r['workload']}` | {r['configuration']} | {r['base_best']:.4f} | {r['best']:.4f} | "
            f"{_ratio(r['ratio_best'], True)} | {_ratio(r['aa_best'])} | {_ratio(r['ratio_median'])} | "
            f"{_ratio(r['aa_median'])} | {_ratio(r['ratio_p95'])} | "
            f"{r['base_peak']:.1f} | {r['peak']:.1f} | {_ratio(r['ratio_peak'], True)} | "
            f"{_ratio(r['aa_peak'])} | {r['runs']} |"
        )
    above = {
        key: [(r["workload"], r["configuration"], round(r[key], 3)) for r in rows if r[key] > THRESHOLD]
        for key in ("ratio_best", "ratio_peak")
    }
    both = [(r["workload"], r["configuration"]) for r in rows if min(r["ratio_best"], r["ratio_median"]) > THRESHOLD]
    lines += ["", f"Time above 1 %: {above['ratio_best']}", f"Also at the median: {both}"]
    lines.append(f"Peak above 1 %: {above['ratio_peak']}")
    for key, what in (("aa_best", "time"), ("aa_peak", "peak")):
        values = [r[key] for r in rows if r[key] is not None]
        if values:
            lines.append(f"A/A spread of the {what}: {min(values):.3f} to {max(values):.3f}")
    return "\n".join(lines)


def _load(path: str) -> Runs:
    with open(path, encoding="utf-8") as f:
        doc = json.load(f)
    runs: Runs = doc["runs"] if "meta" in doc and "runs" in doc else doc
    return runs


def parse_tree(text: str) -> tuple[str, tuple[Path, Path]]:
    """``LABEL=SRC:NATIVE`` as a label and its two folders."""
    label, _, paths = text.partition("=")
    src, _, native = paths.partition(os.pathsep)
    if not label or not src or not native:
        raise argparse.ArgumentTypeError(f"--also takes LABEL=SRC{os.pathsep}NATIVE, not {text!r}")
    return label, (Path(src), Path(native))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="A5.2 comparison of a candidate tree with a release.")
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("run", help="run the workloads under A5.2 with an A/A control")
    p.add_argument("--base-src", type=Path, required=True, help="src folder of the release")
    p.add_argument("--base-native", type=Path, required=True, help="folder of the ceexp_core package of the release")
    p.add_argument(
        "--src", type=Path, default=bench_release.REPO / "src", help="src folder of the candidate (default: this checkout)"
    )
    p.add_argument("--native", type=Path, required=True, help="folder of the ceexp_core package of the candidate")
    p.add_argument("--base", default="4.0.0", help="label of the release (default 4.0.0)")
    p.add_argument("--label", default="qa", help="label of the candidate (default qa)")
    p.add_argument(
        "--also",
        action="append",
        type=parse_tree,
        default=[],
        metavar="LABEL=SRC:NATIVE",
        help="another release, run once in each round and compared in a table of its own (repeatable)",
    )
    p.add_argument(
        "--pad",
        action="append",
        type=int,
        default=[],
        metavar="N",
        help="layout control: the release and the candidate also run with N functions that nothing calls (repeatable)",
    )
    p.add_argument(
        "--cross",
        action="store_true",
        help="also run the release with the ceexp_core of the candidate, and the candidate with that of the release",
    )
    p.add_argument("--rounds", type=int, default=11, help="rounds (default 11)")
    p.add_argument("--seed", type=int, help="seed of the order of the runs in each round")
    p.add_argument("--only", nargs="+", choices=sorted(bench_release.WORKLOADS), help="workloads to run")
    p.add_argument(
        "--variants", nargs="+", choices=[suffix or "pure" for suffix in VARIANTS], help="configurations to run (default: all)"
    )
    p.add_argument("--json", type=Path, help="write every run to this file")
    foreign_load.add_argument(p, "configuration of a round")
    r = sub.add_parser("read", help="print the table of a file of run or of bench_release.py --json")
    r.add_argument("json")
    r.add_argument("--base", default="4.0.0", help="label of the release (default 4.0.0)")
    r.add_argument("--label", default="qa", help="label of the candidate (default qa)")
    args = parser.parse_args(argv)

    if args.command == "run":
        if args.rounds < 1:
            parser.error("--rounds must be at least 1")
        if any(n < 1 for n in args.pad) or len(set(args.pad)) != len(args.pad):
            parser.error("--pad takes different numbers of functions, at least 1")
        releases = [args.base, *(label for label, _ in args.also)]
        labels = [*releases, args.label]
        if len(set(labels)) != len(labels) or any(CONTROL in label for label in labels):
            parser.error("--base, --also and --label must differ and must not hold '~2'")
        tables = [(base, args.label) for base in releases]
        guard = foreign_load.Guard(args.max_foreign)
        with tempfile.TemporaryDirectory(prefix="ab_release_") as folder:
            trees = {args.base: (args.base_src, args.base_native), **dict(args.also)}
            for label, src, native in (
                (args.base, args.base_src, args.base_native),
                (args.label, args.src, args.native),
            ):
                for n in args.pad:
                    name = f"{label} with {n} unused functions"
                    trees[name] = (padded_tree(src, n, Path(folder) / f"t{len(trees)}"), native)
                    tables.append((args.base, name))
            if args.cross:
                for name, tree in (
                    (f"{args.base} with the ceexp_core of {args.label}", (args.base_src, args.native)),
                    (f"{args.label} with the ceexp_core of {args.base}", (args.src, args.base_native)),
                ):
                    trees[name] = tree
                    tables.append((args.base, name))
            trees[args.label] = (args.src, args.native)
            configurations = None if args.variants is None else ["" if v == "pure" else v for v in args.variants]
            workloads = args.only or list(bench_release.WORKLOADS)
            runs = run(trees, workloads, args.rounds, args.seed, guard=guard, configurations=configurations)
        if args.json:
            meta = {
                "rounds": args.rounds,
                "seed": args.seed,
                "trees": {name: [str(path) for path in paths] for name, paths in trees.items()},
                "foreign": guard.summary(),
            }
            args.json.write_text(json.dumps({"meta": meta, "runs": runs}, indent=1), encoding="utf-8")
    else:
        tables = [(args.base, args.label)]
        runs = _load(args.json)
    print("\n\n".join(render(compare(runs, base, label), base, label) for base, label in tables))
    differing = differing_digests(runs)
    for workload, digests in differing.items():
        print(f"DIGESTS DIFFER in {workload}: {sorted(digests)}", file=sys.stderr)
    return 1 if differing else 0


if __name__ == "__main__":
    sys.exit(main())
