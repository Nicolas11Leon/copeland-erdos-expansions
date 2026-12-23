"""The records of tau and tau_r on the canonical tree against another tree (#429).

Each call of ``CALLS`` runs in fresh processes on two trees, the base and this one (``--src``),
and on the base again as an A/A control, in an order that rotates and turns around from one
round to the next. A process times every call as the best of a batch of at least 50 ms and
three calls, and returns the SHA-256 of the records, which must be the same in every column.
The calls are the records of tau_r for r = 3 to 5 up to 10**40 to 10**150, the highly composite
numbers and those coprime to 10, the shortest calls (one record, or the records up to 10**3 or
10**4), where the fixed cost of a stream weighs most, and the records of tau_2 up to 10**800,
whose direct enumeration (#428) this change leaves alone, as a control. ``--config`` hides
``gmpy2`` and ``ceexp-core`` as ``bench_release.py`` does: on ``stdlib`` the calls take the
Python generators, and on ``rust`` the record streams of ``ceexp-core``.

    python3 benchmarks/bench_record_tree.py --base-src /path/to/base/src --base-native /path/to/base/core \\
        --native /path/to/this/core --config rust --rounds 11
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

HIDDEN = {"stdlib": "gmpy2,ceexp_core", "gmpy2": "ceexp_core", "rust": "gmpy2", "rust+gmpy2": ""}

CALLS = {
    "tau_3 up to 10**80": "list(g.iter_tau_r_records(3, limit=10**80))",
    "tau_3 up to 10**150": "list(g.iter_tau_r_records(3, limit=10**150))",
    "tau_3 up to 10**80, coprime to 10": "list(g.iter_tau_r_records(3, limit=10**80, coprime_to=10))",
    "tau_4 up to 10**60": "list(g.iter_tau_r_records(4, limit=10**60))",
    "tau_5 up to 10**40": "list(g.iter_tau_r_records(5, limit=10**40))",
    "tau up to 10**18": "list(g.iter_hcns(limit=10**18))",
    "tau coprime to 10 up to 10**15": "list(g.iter_coprime_hcns(10, limit=10**15))",
    "tau, the first record": "list(islice(g.iter_hcns(), 1))",
    "tau up to 10**3": "list(g.iter_hcns(limit=10**3))",
    "tau_3 up to 10**4": "list(g.iter_tau_r_records(3, limit=10**4))",
    "tau_3, the first 5 records": "list(islice(g.iter_tau_r_records(3), 5))",
    "tau_2 up to 10**800 (control)": "list(g.iter_tau_r_records(2, limit=10**800))",
}

CHILD = r"""
import hashlib, json, sys, time
from itertools import islice
for name in filter(None, sys.argv[1].split(",")):
    sys.modules[name] = None
from ceexp import _backend
from ceexp import generators as g
calls = json.loads(sys.argv[2])
out = {"native": _backend.native() is not None, "gmpy2": bool(_backend.HAS_GMPY2)}
for key, code in calls.items():
    fn = eval("lambda: " + code, {"g": g, "islice": islice})
    best, spent, reps = float("inf"), 0.0, 0
    while spent < 0.05 or reps < 3:
        start = time.perf_counter()
        records = fn()
        elapsed = time.perf_counter() - start
        best, spent, reps = min(best, elapsed), spent + elapsed, reps + 1
    digest = hashlib.sha256(repr(records).encode()).hexdigest()
    out[key] = {"time": best, "records": len(records), "sha256": digest}
print(json.dumps(out))
"""


def child(src: str, native: str | None, hidden: str) -> dict[str, object]:
    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "CEEXP_BACKEND")}
    env["PYTHONPATH"] = os.pathsep.join(path for path in (src, native) if path)
    done = subprocess.run(
        [sys.executable, "-c", CHILD, hidden, json.dumps(CALLS)], check=True, capture_output=True, text=True, env=env
    )
    result: dict[str, object] = json.loads(done.stdout)
    return result


def fmt(seconds: float) -> str:
    if seconds < 1e-3:
        return f"{seconds * 1e6:,.1f} µs"
    return f"{seconds * 1e3:,.2f} ms" if seconds < 1 else f"{seconds:,.3f} s"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--rounds", type=int, default=7)
    parser.add_argument("--base-src", required=True, help="source tree of the base")
    parser.add_argument("--base-native", help="folder of the ceexp_core package of the base")
    parser.add_argument("--src", default=str(Path(__file__).resolve().parents[1] / "src"))
    parser.add_argument("--native", help="folder of the ceexp_core package of this tree")
    parser.add_argument("--config", choices=sorted(HIDDEN), default="rust")
    parser.add_argument("--json", type=Path, help="also write every time to this file")
    args = parser.parse_args()
    hidden = HIDDEN[args.config]
    columns = [(args.base_src, args.base_native)] * 2 + [(args.src, args.native)]
    times: list[dict[str, list[float]]] = [{} for _ in columns]
    outputs: dict[str, list[object]] = {}
    for rnd in range(args.rounds):
        order = list(range(len(columns)))
        order = order[rnd % len(order) :] + order[: rnd % len(order)]
        if rnd % 2:
            order.reverse()
        for i in order:
            out = child(*columns[i], hidden)
            if [out.pop("native"), out.pop("gmpy2")] != [args.config.startswith("rust"), args.config.endswith("gmpy2")]:
                raise SystemExit(f"column {i} ran on other backends than {args.config}")
            for key, row in out.items():
                assert isinstance(row, dict)
                if outputs.setdefault(key, [row["records"], row["sha256"]]) != [row["records"], row["sha256"]]:
                    raise SystemExit(f"column {i} gives other records for {key}")
                times[i].setdefault(key, []).append(row["time"])
        print(f"round {rnd + 1} of {args.rounds}", file=sys.stderr, flush=True)
    if args.json:
        args.json.write_text(json.dumps({"config": args.config, "rounds": args.rounds, "outputs": outputs, "times": times}))
    print(f"| records ({args.config}) | records | base | A/A | this tree | this tree / base | speed-up |")
    print("| :--- | ---: | ---: | ---: | ---: | ---: | ---: |")
    for key in CALLS:
        old, control, this = (min(t[key]) for t in times)
        print(
            f"| {key} | {outputs[key][0]:,} | {fmt(old)} | {control / old:.3f} "
            f"| {fmt(this)} | {this / old:.3f} | {old / this:.2f}× |"
        )


if __name__ == "__main__":
    main()
