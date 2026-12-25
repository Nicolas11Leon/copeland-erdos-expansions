"""What readers and buffers cost: opening, consuming, converting to objects (#439).

The table of ``docs/readers_and_buffers.md``. Three groups of calls, each timed in fresh
processes:
- ``container``: a checkpointed ``.ceexp`` v3 container of 100,000 continued-fraction terms
  drawn from the Gauss–Kuzmin law (seed 439), in blocks of 1,024 terms (98 blocks), built
  before the clock starts. ``verify_ceexp_block`` called k times, against one ``CeexpReader``
  opened and asked k times (k = 1, 4, 16, the blocks spread over the container); a window of
  100 terms by ``read_terms`` on a reader opened for it, against ``from_ceexp`` and a slice;
  and the sum of the terms block by block with ``iter_blocks``.
- ``primes``: the 283,146 primes up to 4,000,000 as a list (``primes_up_to``) and as a
  buffer (``primes_up_to_buffer``); one pass (``sum``), two bisections, 100,000 reads at
  random positions, and the conversion of the buffer to a list.
- ``radicals``: the radicals of ``range(1, 400_001)`` as ``list(rad_sequence(...))`` and
  as ``rad_sequence_buffer(...)``, then one pass over each.

A process runs one group: each call in turn, in an order that rotates from one round to the
next, as the best time per call of a batch of at least 50 ms and three calls. The first call
of the first line of each group runs again at the end, as an A/A control. The table gives, for each call,
the best and the median over ``--rounds`` rounds, and the ratio to the first call of its
line. ``--memory`` adds, in other processes, the peak that ``tracemalloc`` traces while one
call builds its result (the values of a list are ``int`` objects; those of a buffer are its
bytes). ``--config`` hides ``gmpy2`` and ``ceexp-core`` as ``bench_release.py`` does.

    PYTHONPATH=src python3 benchmarks/bench_readers_and_buffers.py --config rust --rounds 7
"""

from __future__ import annotations

import argparse
import json
import os
import statistics
import subprocess
import sys
from pathlib import Path

HIDDEN = {"stdlib": "gmpy2,ceexp_core", "gmpy2": "ceexp_core", "rust": "gmpy2", "rust+gmpy2": ""}
ROOT = Path(__file__).resolve().parents[1]

CHILD = r"""
import bisect, json, random, sys, time
for name in filter(None, sys.argv[1].split(",")):
    sys.modules[name] = None
group, order, memory, again = sys.argv[2], json.loads(sys.argv[3]), sys.argv[4] == "1", sys.argv[5]
import ceexp
from ceexp import _backend
from ceexp.certificate import ExpansionCertificate, _compute_interval_sha256, _compute_terms_sha256
from ceexp.operators import rad_sequence, rad_sequence_buffer

calls = {}
if group == "container":
    rng = random.Random(439)
    terms = [0]
    for _ in range(99_999):
        x = 2.0 ** rng.random() - 1.0  # P(a >= k) = log2(1 + 1/k), the Gauss-Kuzmin law
        terms.append(min(int(1.0 / x), 10**9) if x > 0.0 else 10**9)
    terms = tuple(terms)
    cert = ExpansionCertificate(
        algorithm="continued_fraction", base=10, digits=None, base_digits=None,
        lo_num="0", hi_num="1", den="1", max_terms=None, terms=terms, terms_sha256=_compute_terms_sha256(terms),
        interval_sha256=_compute_interval_sha256("continued_fraction", 10, "0", "1", "1", None),
        ceexp_version="4.1.0", engine="stdlib",
    )
    data = ceexp.to_ceexp(cert, block_size=1024)
    blocks = ceexp.CeexpReader(data).block_count
    for k in (1, 4, 16):
        indices = [round(i * (blocks - 1) / max(k - 1, 1)) for i in range(k)] if k > 1 else [blocks // 2]
        calls[f"verify_ceexp_block x{k}"] = lambda ix=indices: [ceexp.verify_ceexp_block(data, i) for i in ix]
        calls[f"CeexpReader + verify_block x{k}"] = lambda ix=indices: [r.verify_block(i) for r in [ceexp.CeexpReader(data)] for i in ix]
    calls["from_ceexp, then 100 terms"] = lambda: ceexp.from_ceexp(data).terms[50_000:50_100]
    calls["CeexpReader + read_terms, 100 terms"] = lambda: ceexp.CeexpReader(data).read_terms(50_000, 50_100)
    calls["CeexpReader + iter_blocks, sum"] = lambda: sum(sum(b.terms) for b in ceexp.CeexpReader(data).iter_blocks())
    check = {"terms": sum(terms)}
elif group == "primes":
    as_list, as_view = ceexp.primes_up_to(4_000_000), ceexp.primes_up_to_buffer(4_000_000)
    assert as_view.tolist() == as_list and len(as_list) == 283_146
    positions = random.Random(439).choices(range(len(as_list)), k=100_000)
    calls["primes_up_to"] = lambda: ceexp.primes_up_to(4_000_000)
    calls["primes_up_to_buffer"] = lambda: ceexp.primes_up_to_buffer(4_000_000)
    calls["sum(list)"] = lambda: sum(as_list)
    calls["sum(buffer)"] = lambda: sum(as_view)
    calls["bisections on the list"] = lambda: bisect.bisect_right(as_list, 3_000_000) - bisect.bisect_left(as_list, 1_000_000)
    calls["bisections on the buffer"] = lambda: bisect.bisect_right(as_view, 3_000_000) - bisect.bisect_left(as_view, 1_000_000)
    calls["100,000 reads from the list"] = lambda: sum([as_list[i] for i in positions])
    calls["100,000 reads from the buffer"] = lambda: sum([as_view[i] for i in positions])
    calls["buffer.tolist()"] = lambda: as_view.tolist()
    check = {"sum": sum(as_list)}
else:
    numbers = range(1, 400_001)
    as_list, as_view = list(rad_sequence(numbers)), rad_sequence_buffer(numbers)
    assert as_view.tolist() == as_list
    calls["list(rad_sequence)"] = lambda: list(rad_sequence(numbers))
    calls["rad_sequence_buffer"] = lambda: rad_sequence_buffer(numbers)
    calls["sum(list)"] = lambda: sum(as_list)
    calls["sum(buffer)"] = lambda: sum(as_view)
    check = {"sum": sum(as_list)}

out = {"backends": [_backend.native() is not None, _backend.HAS_GMPY2], "check": check, "times": {}, "traced": {}}
if memory:
    import tracemalloc
    for name in order:
        tracemalloc.start()
        result = calls[name]()
        out["traced"][name] = tracemalloc.get_traced_memory()[1]
        tracemalloc.stop()
        del result
else:
    for name in [*order, again]:
        best, n, total = float("inf"), 0, 0.0
        while n < 3 or total < 0.05:
            start = time.perf_counter()
            calls[name]()
            elapsed = time.perf_counter() - start
            best, n, total = min(best, elapsed), n + 1, total + elapsed
        key = name if name not in out["times"] else name + " (A/A)"
        out["times"][key] = best
print(json.dumps(out))
"""

GROUPS = {
    "container": [
        ["verify_ceexp_block x1", "CeexpReader + verify_block x1"],
        ["verify_ceexp_block x4", "CeexpReader + verify_block x4"],
        ["verify_ceexp_block x16", "CeexpReader + verify_block x16"],
        ["from_ceexp, then 100 terms", "CeexpReader + read_terms, 100 terms", "CeexpReader + iter_blocks, sum"],
    ],
    "primes": [
        ["primes_up_to", "primes_up_to_buffer"],
        ["sum(list)", "sum(buffer)"],
        ["bisections on the list", "bisections on the buffer"],
        ["100,000 reads from the list", "100,000 reads from the buffer"],
        ["primes_up_to", "buffer.tolist()"],
    ],
    "radicals": [["list(rad_sequence)", "rad_sequence_buffer"], ["sum(list)", "sum(buffer)"]],
}
MEMORY = {"primes": ["primes_up_to", "primes_up_to_buffer"], "radicals": ["list(rad_sequence)", "rad_sequence_buffer"]}


def child(group: str, order: list[str], memory: bool, *, hidden: str, src: str, native: str | None) -> dict[str, object]:
    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "CEEXP_BACKEND")}
    env["PYTHONPATH"] = os.pathsep.join(path for path in (src, native) if path)
    done = subprocess.run(
        [sys.executable, "-c", CHILD, hidden, group, json.dumps(order), "1" if memory else "0", GROUPS[group][0][0]],
        check=True, capture_output=True, text=True, env=env,
    )
    result: dict[str, object] = json.loads(done.stdout)
    return result


def fmt(seconds: float) -> str:
    if seconds < 1e-3:
        return f"{seconds * 1e6:,.1f} µs"
    return f"{seconds * 1e3:,.2f} ms"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", choices=sorted(HIDDEN), default="rust")
    parser.add_argument("--rounds", type=int, default=7)
    parser.add_argument("--src", default=str(ROOT / "src"))
    parser.add_argument("--native", help="folder of the ceexp_core package")
    parser.add_argument("--memory", action="store_true", help="also trace the peak of the calls that build a result")
    parser.add_argument("--json", type=Path, help="also write every result to this file")
    args = parser.parse_args()
    hidden = HIDDEN[args.config]
    expected = [args.config.startswith("rust"), args.config.endswith("gmpy2")]
    times: dict[str, dict[str, list[float]]] = {group: {} for group in GROUPS}
    checks: dict[str, object] = {}
    for r in range(args.rounds):
        for group, lines in GROUPS.items():
            names = list(dict.fromkeys(name for line in lines for name in line))
            order = names[r % len(names) :] + names[: r % len(names)]
            row = child(group, order, False, hidden=hidden, src=args.src, native=args.native)
            if row["backends"] != expected:
                raise SystemExit(f"{group} ran on {row['backends']}, not on {args.config}")
            if checks.setdefault(group, row["check"]) != row["check"]:
                raise SystemExit(f"{group} gave {row['check']}, not {checks[group]}")
            for name, seconds in row["times"].items():  # type: ignore[union-attr]
                times[group].setdefault(name, []).append(seconds)
        print(f"round {r + 1} of {args.rounds}", file=sys.stderr, flush=True)
    traced: dict[str, dict[str, int]] = {}
    if args.memory:
        for group, names in MEMORY.items():
            traced[group] = child(group, names, True, hidden=hidden, src=args.src, native=args.native)["traced"]  # type: ignore[assignment]
    if args.json:
        args.json.write_text(json.dumps({"config": args.config, "rounds": args.rounds, "checks": checks, "times": times, "traced": traced}))
    print(f"| `{args.config}`, {args.rounds} rounds | call | best | median | ratio to the first of the line (best, median) |")
    print("| :--- | :--- | ---: | ---: | ---: |")
    for group, lines in GROUPS.items():
        for line in lines:
            base = times[group][line[0]]
            for name in line:
                t = times[group][name]
                ratio = f"{min(base) / min(t):.2f}×, {statistics.median(base) / statistics.median(t):.2f}×" if name != line[0] else ""
                print(f"| {group} | {name} | {fmt(min(t))} | {fmt(statistics.median(t))} | {ratio} |")
    for group, lines in GROUPS.items():
        first = lines[0][0]
        aa = [a / b for a, b in zip(times[group][first], times[group][first + " (A/A)"])]
        print(f"\nA/A of `{first}` ({group}): {min(aa):.3f} to {max(aa):.3f} over the rounds", end="")
    print()
    for group, peaks in traced.items():
        for name, peak in peaks.items():
            print(f"\ntraced peak, {group}, {name}: {peak / 2**20:,.2f} MiB", end="")
    print()


if __name__ == "__main__":
    main()
