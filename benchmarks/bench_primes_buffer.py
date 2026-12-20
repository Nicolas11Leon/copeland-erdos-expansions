"""Time and peak memory of ``primes_up_to`` against ``primes_up_to_buffer`` (#352).

Each measurement runs in a fresh process: it imports ``ceexp``, reads the peak resident
set of the process (``ru_maxrss``), calls the function once, and reads the time and the
peak again; the growth of the peak is what the call added. The two functions alternate,
in one order and then in the other, for ``--rounds`` rounds; each keeps its best time and
its lowest peak. Both must find the same number of primes. Requires ``ceexp-core``
(``maturin develop --release --locked`` in ``rust/ceexp_py``) for the Rust path; set
``CEEXP_BACKEND=stdlib`` to time the pure-Python one.

    PYTHONPATH=src python3 benchmarks/bench_primes_buffer.py --limit 100000000
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys

CHILD = r"""
import json, resource, sys, time
import ceexp
from ceexp import _backend
fn = getattr(ceexp, sys.argv[1])
limit = int(sys.argv[2])
before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
start = time.perf_counter()
primes = fn(limit)
seconds = time.perf_counter() - start
after = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
print(json.dumps({"seconds": seconds, "peak_kib": after - before, "count": len(primes),
                  "native": _backend.native() is not None}))
"""

FUNCTIONS = ("primes_up_to", "primes_up_to_buffer")


def measure(name: str, limit: int) -> dict[str, float]:
    out = subprocess.run(
        [sys.executable, "-c", CHILD, name, str(limit)],
        check=True,
        capture_output=True,
        text=True,
        env=os.environ.copy(),
    ).stdout
    result: dict[str, float] = json.loads(out)
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--limit", type=int, default=10**8)
    parser.add_argument("--rounds", type=int, default=5)
    args = parser.parse_args()
    best: dict[str, dict[str, float]] = {}
    for round_ in range(args.rounds):
        order = FUNCTIONS if round_ % 2 == 0 else FUNCTIONS[::-1]
        for name in order:
            result = measure(name, args.limit)
            kept = best.setdefault(name, dict(result))
            kept["seconds"] = min(kept["seconds"], result["seconds"])
            kept["peak_kib"] = min(kept["peak_kib"], result["peak_kib"])
            if result["count"] != best[FUNCTIONS[0] if FUNCTIONS[0] in best else name]["count"]:
                raise SystemExit(f"{name} found {result['count']} primes")
    native = best[FUNCTIONS[0]]["native"]
    print(f"limit {args.limit}, best of {args.rounds} rounds in alternation, "
          f"{'Rust' if native else 'pure-Python'} path, {int(best[FUNCTIONS[0]]['count'])} primes\n")
    print("| function | time (s) | peak growth (MiB) |\n| :--- | ---: | ---: |")
    for name in FUNCTIONS:
        print(f"| `{name}` | {best[name]['seconds']:.4f} | {best[name]['peak_kib'] / 1024:.1f} |")
    first, second = (best[name] for name in FUNCTIONS)
    print(f"\ntime ratio {first['seconds'] / second['seconds']:.2f}x, "
          f"peak ratio {first['peak_kib'] / max(second['peak_kib'], 1):.2f}x")


if __name__ == "__main__":
    main()
