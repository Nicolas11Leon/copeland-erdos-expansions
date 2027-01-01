"""Time of the elementary functions by size, and the crossovers of ``ceexp.compute._elementary`` (ADR-0017).

    PYTHONPATH=src python3 benchmarks/bench_elementary.py                     # every function, 16 to 65,536 bits
    PYTHONPATH=src python3 benchmarks/bench_elementary.py --against OLD/src   # beside the sources of another version
    PYTHONPATH=src python3 benchmarks/bench_elementary.py --peers             # beside the Rust kernels, MPFR and mpmath
    PYTHONPATH=src python3 benchmarks/bench_elementary.py --crossovers        # where one method overtakes another

The first two time the public functions at scale ``p`` on three seeded arguments between 1/2 and 1 with ``p + 32`` bits, each one
as a point and as an interval three units wide: the median of the three best times. ``sin_cos at pi`` takes pi, 2 pi and 3 pi
rounded to those bits instead. A call of 0.2 s or more is timed once, on one argument, and a function stops at the first size where
one takes over 0.5 s. ``x4 bits`` is the time over that of a quarter of the bits. Each version runs in a process of its own.

``--peers`` needs gmpy2, mpmath and cargo. It times MPFR through the contexts of gmpy2, whose call takes about 0.1 µs, and mpmath
on numbers of gmpy2, at the same points and at a precision of ``p`` bits, next to the kernels of ``ceexp-core`` without Python
around them, which ``rust/ceexp_core/examples/calibrate.rs`` times at points of its own. The last two columns divide the times of
both libraries by those of the kernels. Theirs is one rounded value, and ours the optimal enclosure.

``--crossovers`` times both methods of ``ln`` and ``atan`` around ``DIRECT``, with what one entry of their tables costs the first time,
both ways to sum the series of ``exp`` and ``cos`` around ``SPLIT``, with the share of the bits that ``SPLIT_REST`` leaves to each, and
those of ``e`` and ``ln 2`` around ``_splitting.DIVIDE_E`` and ``DIVIDE_ATANH``,
and with gmpy2 ``int`` against ``mpz`` around ``MPZ_BITS``. Repeat it on another kind of processor before changing either."""

from __future__ import annotations

import argparse
import json
import os
import platform
import random
import subprocess
import sys
import time
from collections.abc import Callable, Iterable
from contextlib import nullcontext
from pathlib import Path
from typing import Any
from unittest import mock

REPO = Path(__file__).resolve().parents[1]
SRC = REPO / "src"
SIZES = (16, 64, 256, 1024, 4096, 16384, 65536)
NAMES = ("exp", "ln", "sin_cos", "tan", "atan", "pow_real")
AT_PI = "sin_cos at pi"  # where the cosine is next to -1 or 1, and the ends of an interval of pi lie
PEERS = ("MPFR", "mpmath")
Cell = tuple[float, float]


def best(fn: Callable[[], Any], budget: float = 0.04) -> float:
    """Microseconds per call after a first one, which may compute constants: the best batch of about 0.2 ms or more within ``budget``
    seconds, or a single call of 0.2 s or more."""
    fn()
    start = time.perf_counter()
    fn()
    spent = time.perf_counter() - start
    if spent > 0.2:
        return spent * 1e6
    repeat, times, end = 1, [], time.perf_counter() + budget
    while True:
        start = time.perf_counter()
        for _ in range(repeat):
            fn()
        spent = time.perf_counter() - start
        if spent < 2e-4:
            repeat *= 2
            continue
        times.append(spent / repeat)
        if start > end:
            return min(times) * 1e6


def peer_calls(peer: str, p: int) -> tuple[Callable[[int], Any], dict[str, Callable[..., Any]]]:
    """The number ``n / 2**(p + 32)`` of another library, and its functions at ``p`` bits."""
    import gmpy2

    if peer == "MPFR":
        exact, at = gmpy2.context(precision=p + 32), gmpy2.context(precision=p)
        functions = (at.exp, at.log, at.sin_cos, at.tan, at.atan, at.pow)
        return lambda n: exact.div_2exp(gmpy2.mpfr(n, p + 32), p + 32), dict(zip(NAMES, functions))
    from mpmath import libmp

    functions = (libmp.mpf_exp, libmp.mpf_log, libmp.mpf_cos_sin, libmp.mpf_tan, libmp.mpf_atan, libmp.mpf_pow)
    rounded = {name: lambda *x, fn=fn: fn(*x, p) for name, fn in zip(NAMES, functions)}
    return lambda n: libmp.from_man_exp(n, -p - 32), rounded


def seeded(name: str, p: int) -> list[list[int]]:
    """Three arguments between 1/2 and 1, or next to a multiple of pi, over ``2**(p + 32)``."""
    if name == AT_PI:
        from ceexp.compute.constants import pi_interval

        return [[k * pi_interval(p + 50).lo >> 18] for k in (1, 2, 3)]
    rng = random.Random(p)
    count = 2 if name == "pow_real" else 1
    return [[rng.getrandbits(p + 32) | 1 << (p + 31) | 1 for _ in range(count)] for _ in range(3)]


def peer_worker(sizes: list[int], peer: str) -> None:
    """Prints a JSON line per function and size: the time at a point, twice."""
    for p in sizes:
        number, functions = peer_calls(peer, p)
        functions[AT_PI] = functions["sin_cos"]
        for name, fn in functions.items():
            times = []
            for lows in seeded(name, p):
                xs = [number(n) for n in lows]
                times.append(best(lambda: fn(*xs)))
            print(json.dumps([name, p, *[sorted(times)[1]] * 2]), flush=True)


def worker(sizes: list[int], backend: str) -> None:
    """Prints a JSON line per function and size: the time at a point and at an interval."""
    from ceexp import _backend
    from ceexp.compute import constants, transcendentals
    from ceexp.compute.interval_ops import BinInterval

    with _backend.force_backend(backend) if backend != "auto" else nullcontext():
        for name in (*NAMES, AT_PI):
            fn = getattr(constants if name == "exp" else transcendentals, f"{name.split()[0]}_interval")
            for p in sizes:
                rows = []
                for lows in seeded(name, p):
                    boxes = [[BinInterval(n, n + width, p + 32) for n in lows] for width in (0, 3)]
                    rows.append([best(lambda: fn(*box, p)) for box in boxes])
                    if rows[0][1] > 2e5:
                        break
                cell = [sorted(column)[len(rows) // 2] for column in zip(*rows)]
                print(json.dumps([name, p, *cell]), flush=True)
                if cell[1] > 5e5:
                    break


def measure(src: Path, sizes: list[int], backend: str) -> dict[tuple[str, int], Cell]:
    command = [sys.executable, __file__, "--worker", "--backend", backend, "--sizes", ",".join(map(str, sizes))]
    out = subprocess.run(command, env={**os.environ, "PYTHONPATH": str(src)}, stdout=subprocess.PIPE, text=True, check=True).stdout
    return {(name, p): (point, interval) for name, p, point, interval in map(json.loads, out.splitlines())}


def kernels(sizes: list[int]) -> dict[tuple[str, int], float]:
    """Microseconds of the kernels of ``ceexp-core`` at the sizes that are whole limbs."""
    command = "cargo run --quiet --release --locked -p ceexp_core --example calibrate --".split()
    limbs = ",".join(str(p // 64 + 1) for p in sizes if p % 64 == 0)
    times = {}
    for name in NAMES if limbs else ():
        out = subprocess.run([*command, name, limbs], cwd=REPO / "rust", stdout=subprocess.PIPE, text=True, check=True).stdout
        for row in map(json.loads, out.splitlines()):
            times[name, 64 * (row["size"] - 1)] = row["seconds"] * 1e6 / row["calls"]
    return times


def show(us: float) -> str:
    return f"{us:.2f} µs" if us < 10 else f"{us:.1f} µs" if us < 1000 else f"{us / 1000:.1f} ms" if us < 1e6 else f"{us / 1e6:.1f} s"


def table(head: Iterable[str], rows: Iterable[Iterable[str]]) -> None:
    head = list(head)
    print("| " + " | ".join(head) + " |\n| :--- |" + " ---: |" * (len(head) - 1))
    for row in rows:
        print("| " + " | ".join(row) + " |")
    print(flush=True)


def growth(sizes: list[int], backend: str, against: Path | None) -> None:
    new = measure(SRC, sizes, backend)
    old = measure(against, sizes, backend) if against else {}
    head = ["Function", "Bits", "Point", "Interval", "x4 bits"]
    if against:
        head += ["Interval before", "Point, times faster", "Interval, times faster"]
    rows = []
    for (name, p), (point, interval) in new.items():
        before = new.get((name, p // 4))
        row = [f"`{name}`", f"{p:,}", show(point), show(interval), f"{point / before[0]:.1f}" if before else "—"]
        if against:
            was = old.get((name, p))
            row += [show(was[1]), f"{was[0] / point:.1f}", f"{was[1] / interval:.1f}"] if was else ["—"] * 3
        rows.append(row)
    table(head, rows)


def peers(sizes: list[int], backend: str) -> None:
    import gmpy2
    import mpmath

    print(f"{gmpy2.mpfr_version()}, gmpy2 {gmpy2.version()}, mpmath {mpmath.__version__}\n", flush=True)
    ours, native = measure(SRC, sizes, backend), kernels(sizes)
    others = [measure(SRC, sizes, peer) for peer in PEERS]
    rows = []
    for name, p in ours:
        times = [other[name, p][0] for other in others]
        kernel = native.get((name, p))
        ratios = [f"{t / kernel:.2f}" for t in times] if kernel else ["—"] * len(times)
        cells = [show(ours[name, p][0]), show(kernel) if kernel else "—", *map(show, times), *ratios]
        rows.append([f"`{name}`", f"{p:,}", *cells])
    table(["Function", "Bits", "Public call", "Kernel", *PEERS, *(f"{peer} / kernel" for peer in PEERS)], rows)


def crossovers() -> None:
    from ceexp import _backend
    from ceexp.compute import _elementary as elementary
    from ceexp.compute import _splitting, constants

    def compare(
        name: str,
        sizes: Iterable[int],
        limits: tuple[Any, Any],
        head: list[str],
        calls: Callable[[int], list[Callable[[], Any]]],
        extra: Callable[[int], list[str]] = lambda w: [],
        module: Any = elementary,
    ) -> None:
        """Both sides of the crossover ``name``. A limit of 0 stands for the size less one: only the step at that size is a correction."""
        rows, wins = [], None
        for w in sizes:
            cells = []
            for limit in limits:
                with mock.patch.object(module, name, limit or w - 1):
                    cells.append(sum(best(call, 0.03) for call in calls(w)) / len(calls(w)))
            wins = None if cells[1] >= cells[0] else wins or w
            rows.append([f"{w:,}", *map(show, cells), f"{cells[0] / cells[1]:.2f}", *extra(w)])
        print(f"`{name}` = {getattr(module, name)}. Here the second way wins from {wins or '—'} bits on.\n")
        table(["Bits", *head], rows)

    def entry(name: str) -> Callable[[int], list[str]]:
        """The time to fill in one entry of a table, over eight of them."""

        def fill(w: int) -> list[str]:
            spent = 0.0
            for i in range(4, elementary.GRID, elementary.GRID // 8):
                elementary._kept.pop((name, i), None)
                start = time.perf_counter()
                elementary._constant(name, w, i)
                spent += time.perf_counter() - start
            return [show(spent * 1e6 / 8)]

        return fill

    def ln_calls(w: int) -> list[Callable[[], Any]]:
        rng = random.Random(w)
        return [lambda y=(1 << w) + rng.getrandbits(w): elementary._ln(y, w) for _ in range(6)]

    def angle_calls(w: int) -> list[Callable[[], Any]]:
        rng = random.Random(w)
        pairs = [((1 << w) - 1, rng.getrandbits(w))[:: 1 if i % 2 else -1] for i in range(6)]
        return [lambda pair=pair: elementary._angle(*pair, w) for pair in pairs]

    def every(w: int) -> list[Callable[[], Any]]:
        e = w + 32
        n = random.Random(w).getrandbits(e) | 1 << (e - 1) | 1
        functions = (elementary.exp, elementary.ln, elementary.atan, elementary.sin_cos, elementary.tan)
        return [lambda fn=fn: fn(n, n + 3, e, w) for fn in functions]

    def series(kernel: Callable[..., Any]) -> Callable[[int], list[Callable[[], Any]]]:
        def calls(w: int) -> list[Callable[[], Any]]:
            t = constants._number(random.Random(w).getrandbits(w) * 7 // 10, w)
            return [lambda: kernel(t, w, elementary._steps(w))]

        return calls

    def sums(sizes: tuple[tuple[int, ...], tuple[int, ...]], number: str) -> None:
        never, always = (10**9, 10**9), (1, 1)
        for name, kernel in (("exp", elementary._exp), ("cos", elementary._versin)):
            head = [f"`{name}`, `{number}`, one series", "First bits by splitting", "Times faster"]
            compare("SPLIT", sizes[0], (never, always), head, series(kernel))
        for name, limit, constant in (("e", "DIVIDE_E", constants.e_interval), ("ln 2", "DIVIDE_ATANH", constants.ln2_interval)):
            head = [f"{name}, `{number}`, by divisions", "By splitting", "Times faster"]
            compare(limit, sizes[1], (never, always), head, lambda w, f=constant: [lambda: f(w)], module=_splitting)
        shares, rows = (8, 16, 32, 64, 128), []
        for name, kernel in (("exp", elementary._exp), ("cos", elementary._versin)):
            for w in (sizes[0][-2], 2 * sizes[0][-1], 8 * sizes[0][-1]):
                times = []
                for share in shares:
                    with mock.patch.object(elementary, "SPLIT_REST", share):
                        times.append(best(series(kernel)(w)[0], 0.03))
                rows.append([f"`{name}`, {w:,}", *map(show, times)])
        print(f"`SPLIT_REST` = {elementary.SPLIT_REST}: the blocks start in the first bits, one in that many.\n")
        table([f"`{number}`, bits", *(f"1 in {share}" for share in shares)], rows)

    sizes = (256, 384, 512, 640, 768, 900, 1100, 1400)
    with _backend.force_stdlib():
        head = ["`{}`, table", "Correction", "Times faster", "One entry of the table"]
        compare("DIRECT", sizes, (10**9, 0), [head[0].format("ln"), *head[1:]], ln_calls, entry("ln"))
        compare("DIRECT", sizes, (10**9, 0), [head[0].format("atan"), *head[1:]], angle_calls, entry("atan"))
        sums(((1000, 1500, 2000, 2500, 3000, 4000, 8000), (300, 400, 500, 700, 900, 1200, 2000)), "int")
    if _backend.gmpy2 is None:
        print("`MPZ_BITS`: gmpy2 is not installed.")
        return
    with _backend.force_backend("gmpy2"):
        compare("MPZ_BITS", (200, 300, 400, 500, 640, 1000, 4000), (10**9, 1), ["All functions, `int`", "`mpz`", "Times faster"], every)
        sums(((4000, 6000, 8000, 10_000, 12_000, 16_000, 32_000), (800, 1200, 2000, 4000, 5000, 6000, 8000)), "mpz")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--against", type=Path, help="the src directory of another version, beside which to time this one")
    parser.add_argument("--backend", default="stdlib", choices=("stdlib", "gmpy2", "rust", "auto", *PEERS))
    parser.add_argument("--peers", action="store_true", help="beside the kernels in Rust, MPFR and mpmath")
    parser.add_argument("--crossovers", action="store_true")
    parser.add_argument("--sizes", type=lambda text: [int(p) for p in text.split(",")], default=list(SIZES))
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        (peer_worker if args.backend in PEERS else worker)(args.sizes, args.backend)
        return
    print(f"Python {platform.python_version()}, {platform.machine()}, backend `{args.backend}`\n", flush=True)
    if args.crossovers:
        crossovers()
    elif args.peers:
        peers(args.sizes, args.backend)
    else:
        growth(args.sizes, args.backend, args.against)


if __name__ == "__main__":
    main()
