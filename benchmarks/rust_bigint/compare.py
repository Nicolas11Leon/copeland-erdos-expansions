"""Merge rust.tsv and py.tsv: check that every library got the same result, print tables."""

from __future__ import annotations

import collections
import pathlib
import sys

HERE = pathlib.Path(__file__).parent / "results"
LIBS = ("python-int", "gmpy2", "num-bigint", "dashu", "malachite")
OPS = ("mul", "divrem", "gcd", "isqrt", "from_dec", "to_dec", "conv", "e")


def fmt(t: float) -> str:
    if t < 1e-3:
        return f"{t * 1e6:.3g} µs"
    if t < 1:
        return f"{t * 1e3:.3g} ms"
    return f"{t:.3g} s"


def main() -> int:
    times: dict[tuple[str, int], dict[str, float | None]] = collections.defaultdict(dict)
    hashes: dict[tuple[str, int], dict[str, str]] = collections.defaultdict(dict)
    for name in ("rust.tsv", "py.tsv"):
        for line in (HERE / name).read_text().splitlines():
            op, digits, lib, sec, sha = line.split("\t")
            key = (op, int(digits))
            times[key][lib] = None if sec == "skip" else float(sec)
            if sha != "-":
                hashes[key][lib] = sha
    bad = 0
    for key, by_lib in sorted(hashes.items()):
        if len(set(by_lib.values())) != 1:
            bad += 1
            print("MISMATCH", key, by_lib)
    compared = sum(len(v) for v in hashes.values())
    print(f"results compared: {compared} over {len(hashes)} (op, size) cases; mismatches: {bad}\n")
    for op in OPS:
        print(f"### {op}\n")
        print("| digits | " + " | ".join(LIBS) + " | best Rust vs GMP |")
        print("|---" * (len(LIBS) + 2) + "|")
        for (o, digits), by_lib in sorted(times.items()):
            if o != op:
                continue
            cells = []
            for lib in LIBS:
                t = by_lib.get(lib)
                cells.append("—" if t is None else fmt(t))
            rust = [by_lib[k] for k in ("num-bigint", "dashu", "malachite") if by_lib.get(k) is not None]
            gmp = by_lib.get("gmpy2")
            ratio = f"{min(rust) / gmp:.2g}×" if rust and gmp else "—"
            print(f"| {digits:,} | " + " | ".join(cells) + f" | {ratio} |")
        print()
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
