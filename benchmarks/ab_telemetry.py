"""A5.2 comparison of builds of the telemetry example, with an A/A control.

``rust/ceexp_core/examples/telemetry.rs`` times the operations of ``ceexp_core::bigint::Int``
at 10^3 to 10^6 digits and the eight hot kernels of the library, with a fingerprint of
every result. This script runs two or more builds of it on one machine, one fresh process
per run. The first build given is the baseline: every round runs it twice, the second run
being the A/A control, and every other build once, all in a new random order. A point
takes the best and the median of the rounds of each run. Every other build gets its ratios
to the baseline; above 1.01 at the best it is an apparent regression, to be confirmed by a
repetition (protocol A5.2), and above it at both the likely ones. The A/A ratios, of the
second run of the baseline to the first, show how far the noise of the machine reaches at
that point.

Build the example of each tree with the same profile, and copy it out after each build:

    (cd rust && cargo build --release -p ceexp_core --example telemetry)
    cp rust/target/release/examples/telemetry /tmp/telemetry-qa

Then, with the arguments after ``--`` passed to every run of the example:

    python3 benchmarks/ab_telemetry.py --build 4.0.0=/tmp/telemetry-4.0.0 \\
        --build qa=/tmp/telemetry-qa --rounds 11 --seed 20261220 --out /tmp/ab
    python3 benchmarks/ab_telemetry.py --build ... --out /tmp/ab -- --only int

Every run is kept in ``--out`` as ``rNN_LABEL.json``, and the table in ``summary.json``. With
``--max-foreign 0.08`` a run during which other programs took more than 8 % of the CPUs is
repeated (``benchmarks/foreign_load.py``).
"""

from __future__ import annotations

import argparse
import json
import random
import re
import statistics
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import foreign_load

Key = tuple[str, str, int]
CONTROL = "~2"  # label of the second run of the baseline in each round, after its own
THRESHOLD = 1.01


def parse_build(text: str) -> tuple[str, Path]:
    """``LABEL=PATH`` as a pair."""
    label, sep, path = text.partition("=")
    if not sep or not label or not path or label.endswith(CONTROL):
        raise argparse.ArgumentTypeError(f"--build takes LABEL=PATH, not {text!r}")
    return label, Path(path)


def best_times(
    runs: dict[str, list[dict[str, Any]]],
) -> tuple[list[Key], dict[str, dict[Key, float]], dict[Key, set[str]]]:
    """The points in their order of appearance, the best time of each run label at each
    point, and the fingerprints seen at each point over every run."""
    keys: list[Key] = []
    best: dict[str, dict[Key, float]] = {label: {} for label in runs}
    prints: dict[Key, set[str]] = {}
    for label, docs in runs.items():
        for doc in docs:
            for point in doc["points"]:
                key = (point["group"], point["name"], point["size"])
                if key not in prints:
                    keys.append(key)
                prints.setdefault(key, set()).add(point["fingerprint"])
                old = best[label].get(key)
                best[label][key] = point["seconds"] if old is None else min(old, point["seconds"])
    return keys, best, prints


def median_times(runs: dict[str, list[dict[str, Any]]]) -> dict[str, dict[Key, float]]:
    """The median time of each run label at each point."""
    times: dict[str, dict[Key, list[float]]] = {label: {} for label in runs}
    for label, docs in runs.items():
        for doc in docs:
            for point in doc["points"]:
                times[label].setdefault((point["group"], point["name"], point["size"]), []).append(point["seconds"])
    return {label: {key: statistics.median(values) for key, values in by.items()} for label, by in times.items()}


def compare(
    base: str,
    others: list[str],
    keys: list[Key],
    best: dict[str, dict[Key, float]],
    prints: dict[Key, set[str]],
    median: dict[str, dict[Key, float]],
) -> list[dict[str, Any]]:
    """One row per point that every run measured (``--cap`` can skip a point in a run)."""
    control = base + CONTROL
    rows = []
    for key in keys:
        if not all(key in best[label] for label in (base, control, *others)):
            continue
        b, m = best[base][key], median[base][key]
        rows.append(
            {
                "group": key[0],
                "name": key[1],
                "size": key[2],
                "times": {label: best[label][key] for label in (base, control, *others)},
                "ratios": {label: best[label][key] / b for label in others},
                "medians": {label: median[label][key] / m for label in others},
                "aa": best[control][key] / b,
                "aa_median": median[control][key] / m,
                "same_fingerprint": len(prints[key]) == 1,
            }
        )
    return rows


def render(rows: list[dict[str, Any]], base: str, others: list[str]) -> str:
    """The rows as a Markdown table, and a line of totals."""
    head = ["group", "name", "size", f"{base} (s)"]
    for label in others:
        head += [f"{label} (s)", f"{label} / {base}", "median"]
    head += ["A/A", "median", "same fingerprint"]
    align = [":---", ":---"] + ["---:"] * (len(head) - 3) + [":---"]
    lines = ["| " + " | ".join(head) + " |", "| " + " | ".join(align) + " |"]
    for row in rows:
        cells = [row["group"], f"`{row['name']}`", f"{row['size']:,}", f"{row['times'][base]:.6f}"]
        for label in others:
            ratio = row["ratios"][label]
            flag = " **>1 %**" if ratio > THRESHOLD else ""
            cells += [f"{row['times'][label]:.6f}", f"{ratio:.3f}{flag}", f"{row['medians'][label]:.3f}"]
        cells += [f"{row['aa']:.3f}", f"{row['aa_median']:.3f}", "yes" if row["same_fingerprint"] else "NO"]
        lines.append("| " + " | ".join(cells) + " |")
    if rows:
        aa = [row["aa"] for row in rows]
        totals = [f"A/A spread: {min(aa):.3f} to {max(aa):.3f}"]
        for label in others:
            above = [row for row in rows if row["ratios"][label] > THRESHOLD]
            both = sum(row["medians"][label] > THRESHOLD for row in above)
            totals.append(f"{label}: {len(above)} of {len(rows)} points above {THRESHOLD}, {both} also at the median")
        totals.append(f"fingerprints differing: {sum(not row['same_fingerprint'] for row in rows)}")
        lines += ["", "; ".join(totals)]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="A5.2 comparison of builds of the telemetry example.")
    parser.add_argument(
        "--build",
        action="append",
        type=parse_build,
        required=True,
        metavar="LABEL=PATH",
        help="a build of the example; the first one is the baseline (give two or more)",
    )
    parser.add_argument("--rounds", type=int, default=11, help="rounds (default 11)")
    parser.add_argument("--seed", type=int, help="seed of the order of the runs in each round")
    parser.add_argument("--out", type=Path, required=True, help="folder for the runs and summary.json")
    foreign_load.add_argument(parser, "run")
    parser.add_argument("example_args", nargs=argparse.REMAINDER, help="after --, arguments of the example")
    args = parser.parse_args(argv)
    labels = [label for label, _ in args.build]
    files = {re.sub(r"[^A-Za-z0-9._-]", "_", label) for label in [*labels, labels[0] + CONTROL]}
    if len(labels) < 2 or len(set(labels)) != len(labels) or len(files) != len(labels) + 1:
        parser.error("give two or more builds with distinct labels")
    if args.rounds < 1:
        parser.error("--rounds must be at least 1")
    example_args = args.example_args[1:] if args.example_args[:1] == ["--"] else args.example_args

    base, others = labels[0], labels[1:]
    paths = dict(args.build)
    plan = [(base, paths[base]), (base + CONTROL, paths[base])] + [(label, paths[label]) for label in others]
    args.out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(args.seed)
    runs: dict[str, list[dict[str, Any]]] = {label: [] for label, _ in plan}
    meta: dict[str, dict[str, Any]] = {}
    guard = foreign_load.Guard(args.max_foreign)
    for r in range(1, args.rounds + 1):
        order = plan[:]
        rng.shuffle(order)
        for label, path in order:
            t0 = time.monotonic()

            def one_run(path: Path = path) -> subprocess.CompletedProcess[str]:
                return subprocess.run(
                    [str(path), "--json", *example_args], capture_output=True, text=True, check=True
                )

            proc = guard.run(one_run, f"round {r}, {label}")
            doc = json.loads(proc.stdout)
            name = re.sub(r"[^A-Za-z0-9._-]", "_", label)
            (args.out / f"r{r:02d}_{name}.json").write_text(proc.stdout, encoding="utf-8")
            runs[label].append(doc)
            meta.setdefault(label, {k: doc.get(k) for k in ("ceexp_core", "threads", "asm")})
            print(f"round {r} {label}: {time.monotonic() - t0:.1f} s", file=sys.stderr, flush=True)

    keys, best, prints = best_times(runs)
    rows = compare(base, others, keys, best, prints, median_times(runs))
    summary = {
        "rounds": args.rounds,
        "seed": args.seed,
        "args": example_args,
        "builds": {label: str(path) for label, path in args.build},
        "meta": meta,
        "foreign": guard.summary(),
        "rows": rows,
    }
    (args.out / "summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(render(rows, base, others))
    return 0


if __name__ == "__main__":
    sys.exit(main())
