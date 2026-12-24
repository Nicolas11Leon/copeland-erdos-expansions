"""``ScaledRationalBatch`` against a list of ``Fraction`` and a list of numerators (#445).

Three ways to keep the same exact rationals, at a common scale with 0, 1 and 10 % of exceptions
(values of another denominator, or whose numerator passes 64 bits):

- ``batch``: a ``ScaledRationalBatch`` (an ``array('q')`` of numerators, exceptions beside it);
- ``numerators``: the serious rival of the audit of 4.1.0, a Python ``list`` of the numerators
  of the scale, with a ``dict`` of the exceptions, the same rules done by hand;
- ``fractions``: a ``list`` of ``Fraction``, the exact way with no design.

The build and each reduction (the sum, the sums of the windows of ``--width`` rows and the
maximum with every index that holds it) run on the three in rounds whose order rotates and turns
around, in this process, with a second batch built the same way as a control of the noise (A/A');
the table gives the best and the median round, and checks that every way gives the same values.
With ``tracemalloc``, apart from the timed rounds: the bytes that each way keeps, the values made
inside the traced window, and the peak of the Python heap during the build and each reduction,
its result included.

    PYTHONPATH=src python3 benchmarks/bench_scaled_rational_batch.py --rows 1000000 --rounds 5
"""

from __future__ import annotations

import argparse
import gc
import random
import statistics
import time
import tracemalloc
from collections.abc import Callable
from fractions import Fraction
from itertools import accumulate, chain, islice
from operator import sub
from typing import Any

from ceexp.experimental import ScaledRationalBatch

SCALE = 10**6


def make_values(rows: int, share: float, seed: int) -> list[Fraction]:
    """Measurements with six decimals, and a share of exceptions: thirds and huge values."""
    rng = random.Random(seed)
    values = []
    for _ in range(rows):
        if rng.random() < share:
            if rng.random() < 0.5:
                values.append(Fraction(rng.randrange(-(10**9), 10**9), 3))
            else:
                values.append(Fraction(rng.randrange(1 << 64, 1 << 66), SCALE))
        else:
            values.append(Fraction(rng.randrange(-(10**12), 10**12), SCALE))
    return values


MARK = -(1 << 63)


class Numerators:
    """The rival: the rules of the batch done by hand on a list, a marker for each exception
    and a dict of them, so that only the container differs."""

    def __init__(self, values: list[Fraction]) -> None:
        self.nums: list[int] = []
        self.exceptions: dict[int, Fraction] = {}
        for i, q in enumerate(values):
            scaled, rest = divmod(q.numerator * SCALE, q.denominator)
            if rest or not MARK < scaled < 1 << 63:
                self.exceptions[i] = q
                self.nums.append(MARK)
            else:
                self.nums.append(scaled)

    def sum(self) -> Fraction:
        total = Fraction(sum(self.nums) - MARK * len(self.exceptions), SCALE)
        for q in self.exceptions.values():
            total += q
        return total

    def window_sums(self, width: int) -> tuple[list[int], dict[int, Fraction]]:
        """The numerators of the window sums, and the exact value of each window with an
        exception, as the batch computes them."""
        nums = self.nums
        if self.exceptions:
            nums = list(nums)
            for i in self.exceptions:
                nums[i] = 0
        ahead = islice(accumulate(nums), width - 1, None)
        sums = list(map(sub, ahead, chain((0,), accumulate(nums))))
        # The same algorithm as the batch: each window with an exception takes the running sum
        # of the exceptions inside it, which each exception enters and leaves once.
        special: dict[int, Fraction] = {}
        positions = list(self.exceptions)
        extra = Fraction(0)
        entered = left = first_free = 0
        for p in positions:
            for s in range(max(first_free, p - width + 1), min(p, len(sums) - 1) + 1):
                while entered < len(positions) and positions[entered] < s + width:
                    extra += self.exceptions[positions[entered]]
                    entered += 1
                while positions[left] < s:
                    extra -= self.exceptions[positions[left]]
                    left += 1
                special[s] = Fraction(sums[s], SCALE) + extra
            first_free = max(first_free, min(p, len(sums) - 1) + 1)
        return sums, special

    def maximum(self) -> tuple[Fraction, list[int]]:
        nums = self.nums
        best: Fraction | None = None
        indices: list[int] = []
        if len(self.exceptions) < len(nums):
            top = max(nums)
            best = Fraction(top, SCALE)
            i = nums.index(top)
            while True:
                indices.append(i)
                try:
                    i = nums.index(top, i + 1)
                except ValueError:
                    break
        for i, q in self.exceptions.items():
            if best is None or q > best:
                best, indices = q, [i]
            elif q == best:
                indices.append(i)
        assert best is not None
        return best, sorted(indices)


def as_fractions(result: Any) -> list[Fraction]:
    """The window sums of any way as ``Fraction`` objects, to compare them once, untimed."""
    if isinstance(result, ScaledRationalBatch):
        return list(result)
    if isinstance(result, tuple):
        sums, special = result
        return [special[i] if i in special else Fraction(s, SCALE) for i, s in enumerate(sums)]
    return list(result)


def fraction_window_sums(values: list[Fraction], width: int) -> list[Fraction]:
    total = sum(values[:width], Fraction(0))
    out = [total]
    for i in range(width, len(values)):
        total += values[i] - values[i - width]
        out.append(total)
    return out


def fraction_maximum(values: list[Fraction]) -> tuple[Fraction, list[int]]:
    best = max(values)
    return best, [i for i, q in enumerate(values) if q == best]


def kept_bytes(build: Callable[[], Any], rows: int, share: float, seed: int) -> float:
    """The bytes per row that ``build(values)`` keeps, the values made inside the window."""
    gc.collect()
    tracemalloc.start()
    before = tracemalloc.get_traced_memory()[0]
    values = make_values(rows, share, seed)
    kept_object = build(values)
    del values
    gc.collect()
    kept = tracemalloc.get_traced_memory()[0] - before
    tracemalloc.stop()
    del kept_object
    return kept / rows


def peak_bytes(fn: Callable[[], Any], rows: int) -> float:
    """The peak per row of the Python heap that ``fn()`` allocates, its result included."""
    gc.collect()
    tracemalloc.start()
    out = fn()
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    del out
    return peak / rows


def rotated(names: list[str], rnd: int) -> list[str]:
    order = names[rnd % len(names) :] + names[: rnd % len(names)]
    return order[::-1] if rnd % 2 else order


def operations(name: str, obj: Any, width: int) -> dict[str, Callable[[], Any]]:
    if name == "fractions":
        return {
            "sum": lambda: sum(obj, Fraction(0)),
            "windows": lambda: fraction_window_sums(obj, width),
            "maximum": lambda: fraction_maximum(obj),
        }
    return {"sum": obj.sum, "windows": lambda: obj.window_sums(width), "maximum": obj.maximum}


def timed(fn: Callable[[], Any]) -> tuple[float, Any]:
    start = time.perf_counter()
    out = fn()
    return time.perf_counter() - start, out


def fmt(seconds: float) -> str:
    return f"{seconds * 1e3:,.1f} ms" if seconds < 1 else f"{seconds:,.2f} s"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--rows", type=int, default=1_000_000)
    parser.add_argument("--width", type=int, default=1_000)
    parser.add_argument("--rounds", type=int, default=5)
    parser.add_argument("--seed", type=int, default=445)
    args = parser.parse_args()
    print(f"{args.rows:,} rows at the scale 10^6, windows of {args.width:,} rows, best / median of {args.rounds} rounds\n")
    print("| Exceptions | Way | Bytes kept per row | Build | Sum | Window sums | Maximum and its indices |")
    print("| ---: | :--- | ---: | ---: | ---: | ---: | ---: |")
    ops = ("sum", "windows", "maximum")
    controls: list[str] = []
    peaks: list[str] = []
    for share in (0.0, 0.01, 0.1):
        values = make_values(args.rows, share, args.seed)
        builders: dict[str, Callable[[], Any]] = {
            "batch": lambda: ScaledRationalBatch(SCALE, values),
            "batch, control": lambda: ScaledRationalBatch(SCALE, values),
            "numerators": lambda: Numerators(values),
            "fractions": lambda: list(values),
        }
        names = list(builders)
        built: dict[str, Any] = {}
        build_times: dict[str, list[float]] = {name: [] for name in names}
        for rnd in range(args.rounds):
            for name in rotated(names, rnd):
                t, built[name] = timed(builders[name])
                build_times[name].append(t)
        ways = {name: operations(name, built[name], args.width) for name in names}
        times: dict[str, dict[str, list[float]]] = {name: {op: [] for op in ops} for name in names}
        results: dict[str, Any] = {}
        for rnd in range(args.rounds):
            for op in ops:
                for name in rotated(names, rnd):
                    t, out = timed(ways[name][op])
                    times[name][op].append(t)
                    if rnd == 0:
                        value = as_fractions(out) if op == "windows" else out
                        if results.setdefault(op, value) != value:
                            raise SystemExit(f"{name} gives another {op}")
        per_row = {
            "batch": kept_bytes(lambda v: ScaledRationalBatch(SCALE, v), args.rows, share, args.seed),
            "numerators": kept_bytes(Numerators, args.rows, share, args.seed),
            "fractions": kept_bytes(list, args.rows, share, args.seed),
        }
        for name in names:
            cells = [f"{fmt(min(build_times[name]))} / {fmt(statistics.median(build_times[name]))}"]
            for op in ops:
                t = times[name][op]
                cells.append(f"{fmt(min(t))} / {fmt(statistics.median(t))}")
            kept = f"{per_row[name]:.2f}" if name in per_row else "—"
            print(f"| {share:.0%} | {name} | {kept} | " + " | ".join(cells) + " |", flush=True)
        ratios = [min(build_times["batch, control"]) / min(build_times["batch"])]
        ratios += [min(times["batch, control"][op]) / min(times["batch"][op]) for op in ops]
        controls.append(f"| {share:.0%} | " + " | ".join(f"{r:.3f}" for r in ratios) + " |")
        for name in ("batch", "numerators", "fractions"):
            cells = [f"{peak_bytes(builders[name], args.rows):.2f}"]
            cells += [f"{peak_bytes(ways[name][op], args.rows):.2f}" for op in ops]
            peaks.append(f"| {share:.0%} | {name} | " + " | ".join(cells) + " |")
        del built, ways
    print("\nA/A': the best round of the control batch over that of the batch\n")
    print("| Exceptions | Build | Sum | Window sums | Maximum and its indices |")
    print("| ---: | ---: | ---: | ---: | ---: |")
    print("\n".join(controls))
    print("\nPeak of the Python heap per row during each step, its result included (tracemalloc)\n")
    print("| Exceptions | Way | Build | Sum | Window sums | Maximum and its indices |")
    print("| ---: | :--- | ---: | ---: | ---: | ---: |")
    print("\n".join(peaks))

if __name__ == "__main__":
    main()
