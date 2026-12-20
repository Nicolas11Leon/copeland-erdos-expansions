"""Time of ``_compute_terms_sha256`` with the decimal text of ``ceexp-core`` and without (#353).

The terms are those of ``certify_expansion(expansion, digits)`` on the first ``digits``
decimal digits of the Copeland–Erdős constant. Three columns alternate in one process
for ``--rounds`` rounds, each round in one order and the next in the other, and each
keeps its best time (protocol A5.2):
- the pure-Python join, the path of 4.0.0 (``force_stdlib()``);
- the native text (``terms_ascii``, contract version 12) under the Rust backend;
- the native text again, a control of the noise.
All three must give the same digest. Requires ``ceexp-core`` (``maturin develop
--release --locked`` in ``rust/ceexp_py``).

    PYTHONPATH=src python3 benchmarks/bench_terms_sha256.py --digits 100000 1000000
"""

from __future__ import annotations

import argparse
import time
from collections.abc import Callable

import ceexp
from ceexp import _backend
from ceexp.certificate import _compute_terms_sha256

COLUMNS: dict[str, Callable[[], object]] = {
    "Python join (4.0.0)": _backend.force_stdlib,
    "native text": lambda: _backend.force_backend("rust"),
    "native text, control": lambda: _backend.force_backend("rust"),
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--digits", type=int, nargs="+", default=[100_000, 1_000_000])
    parser.add_argument("--expansion", default="continued_fraction")
    parser.add_argument("--rounds", type=int, default=11)
    args = parser.parse_args()
    if not _backend.HAS_RUST:
        raise SystemExit("ceexp-core is not installed")
    print(f"`{args.expansion}` of the Copeland–Erdős constant, best of {args.rounds} rounds in alternation\n")
    print("| digits | terms | " + " | ".join(f"{name} (ms)" for name in COLUMNS) + " | speed-up | control |")
    print("| ---: | ---: | " + " | ".join("---:" for _ in COLUMNS) + " | ---: | ---: |")
    for digits in args.digits:
        with _backend.force_backend("rust"):
            terms = ceexp.certify_expansion(args.expansion, ceexp.copeland_erdos_digits(digits)).terms
        best = dict.fromkeys(COLUMNS, float("inf"))
        digests: set[str] = set()
        names = list(COLUMNS)
        for round_ in range(args.rounds):
            for name in names if round_ % 2 == 0 else names[::-1]:
                with COLUMNS[name]():  # type: ignore[attr-defined]
                    start = time.perf_counter()
                    digests.add(_compute_terms_sha256(terms))
                    best[name] = min(best[name], time.perf_counter() - start)
        if len(digests) != 1:
            raise SystemExit(f"the digests differ at {digits} digits")
        python, native, control = (best[name] * 1e3 for name in names)
        print(f"| {digits:,} | {len(terms):,} | {python:.3f} | {native:.3f} | {control:.3f} | "
              f"{python / native:.2f}× | {control / native:.3f} |")


if __name__ == "__main__":
    main()
