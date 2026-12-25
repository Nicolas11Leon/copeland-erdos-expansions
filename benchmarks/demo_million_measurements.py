"""A million exact measurements in a ``ScaledRationalBatch`` (#445): windows, exact ties, a certificate.

Synthetic readings of a sensor with six decimal places, exact decimals and never ``float64``,
seeded so that every run is the same; one reading in ``--exception-every`` is an exact
correction that no decimal holds (a third of a reading, from a calibration), and the block of
the first window is planted again, reversed, so that two windows have the same exact mean.

Each stage is timed, on the batch and on the two rivals of ``bench_scaled_rational_batch.py``
(a list of ``Fraction``, and a list of the numerators of the scale with the corrections in a
``dict``):

1. **read** the readings into each container;
2. **compute** the exact total and mean, the mean of every window of ``--width`` readings, the
   largest window mean and every window that holds it, and each window mean rounded to the six
   places of the readings with ties to even, decided exactly;
3. **export** the exact mean as a certificate of its continued fraction in a ``.ceexp``
   container (``certify_rational_interval`` and ``to_ceexp``);
4. **verify** the container (``from_ceexp``, and ``scripts/verify_ceexp.py``, which reads it
   with the standard library alone) against the mean computed with ``Fraction``.

Every result of the batch is compared with the same result on ``Fraction``. The ``float64``
running means are computed only to show what they get wrong: they see one window where the
exact computation sees the tie, and rounded to six places they part from the exact rounding,
at its ties and beside them.

    PYTHONPATH=src python3 benchmarks/demo_million_measurements.py --rows 1000000
"""

from __future__ import annotations

import argparse
import random
import subprocess
import sys
import tempfile
import time
import tracemalloc
from fractions import Fraction
from pathlib import Path
from typing import Any

from ceexp.certificate import certify_rational_interval, from_ceexp, to_ceexp
from ceexp.experimental import ScaledRationalBatch

SCALE = 10**6
ROOT = Path(__file__).resolve().parents[1]


def readings(rows: int, width: int, exception_every: int, seed: int) -> list[Fraction]:
    """The readings: six decimal places, a correction of a third every ``exception_every``, and
    the block of the first window planted again, reversed, at the middle."""
    rng = random.Random(seed)
    values = [Fraction(rng.randrange(20_000_000, 30_000_000), SCALE) for _ in range(rows)]
    for i in range(exception_every // 2, rows, exception_every):
        values[i] = values[i] + Fraction(1, 3)
    middle = rows // 2
    values[middle : middle + width] = values[width - 1 :: -1]
    # Both windows are the largest: lift the first one and its copy by the same amount.
    for i in range(width):
        values[i] += Fraction(5, 1)
        values[middle + width - 1 - i] += Fraction(5, 1)
    return values


def round_half_even(q: Fraction, places: int) -> tuple[int, bool]:
    """``q * 10^places`` rounded to the nearest integer, ties to even, and whether it was a tie."""
    scaled = q * 10**places
    floor, rest = divmod(scaled.numerator, scaled.denominator)
    twice = 2 * rest
    if twice < scaled.denominator:
        return floor, False
    if twice > scaled.denominator:
        return floor + 1, False
    return floor + (floor & 1), True


def stage(name: str, times: dict[str, float], fn: Any) -> Any:
    start = time.perf_counter()
    out = fn()
    times[name] = time.perf_counter() - start
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--rows", type=int, default=1_000_000)
    parser.add_argument("--width", type=int, default=1_000)
    parser.add_argument("--exception-every", type=int, default=10_000)
    parser.add_argument("--seed", type=int, default=445)
    args = parser.parse_args()
    values = readings(args.rows, args.width, args.exception_every, args.seed)
    times: dict[str, float] = {}

    # 1. Read.
    tracemalloc.start()
    before = tracemalloc.get_traced_memory()[0]
    batch = stage("read: batch", times, lambda: ScaledRationalBatch(SCALE, values))
    batch_bytes = tracemalloc.get_traced_memory()[0] - before
    tracemalloc.stop()

    # 2. Compute, on the batch and on Fraction.
    total = stage("total: batch", times, batch.sum)
    exact_total = stage("total: Fraction", times, lambda: sum(values, Fraction(0)))
    assert total == exact_total
    mean = total / len(batch)
    means = stage("window means: batch", times, lambda: batch.window_means(args.width))
    best, where = stage("largest window mean: batch", times, means.maximum)

    def fraction_window_means() -> list[Fraction]:
        running = sum(values[: args.width], Fraction(0))
        out = [running / args.width]
        for i in range(args.width, len(values)):
            running += values[i] - values[i - args.width]
            out.append(running / args.width)
        return out

    exact_means = stage("window means: Fraction", times, fraction_window_means)
    assert list(means) == exact_means
    exact_best = max(exact_means)
    assert (best, where) == (exact_best, [i for i, m in enumerate(exact_means) if m == exact_best])
    rounded = stage("rounding to 6 places, ties to even: batch", times, lambda: [round_half_even(m, 6) for m in means])
    ties = sum(tie for _, tie in rounded)

    # The float64 running means, for contrast only.
    floats = [float(v) for v in values]
    running = sum(floats[: args.width])
    float_means = [running / args.width]
    for i in range(args.width, len(floats)):
        running += floats[i] - floats[i - args.width]
        float_means.append(running / args.width)
    float_best = max(float_means)
    float_where = [i for i, m in enumerate(float_means) if m == float_best]
    float_rounded = [round(m * 10**6) for m in float_means]
    float_wrong = sum(f != r for f, (r, _) in zip(float_rounded, rounded))
    float_wrong_at_ties = sum(f != r for f, (r, tie) in zip(float_rounded, rounded) if tie)

    # 3. Export the exact mean as a certificate of its continued fraction.
    cert = stage("export: certificate and .ceexp", times, lambda: certify_rational_interval("continued_fraction", mean, mean))
    container = to_ceexp(cert)

    # 4. Verify: read the container back, and with the standard-library verifier.
    back = stage("verify: from_ceexp", times, lambda: from_ceexp(container))
    assert back.terms == cert.terms
    lo, hi = Fraction(int(back.lo_num), int(back.den)), Fraction(int(back.hi_num), int(back.den))
    assert lo == hi == exact_total / len(values)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "mean.ceexp"
        path.write_bytes(container)
        verified = stage(
            "verify: scripts/verify_ceexp.py",
            times,
            lambda: subprocess.run([sys.executable, str(ROOT / "scripts" / "verify_ceexp.py"), str(path)], capture_output=True, text=True),
        )
    assert verified.returncode == 0, verified.stdout + verified.stderr

    print(f"{args.rows:,} readings at the scale 10^6, {batch.exception_count:,} exact corrections (thirds)")
    print(f"batch: {batch_bytes / args.rows:.3f} bytes a reading, {len(means):,} windows of {args.width:,}")
    print(f"exact mean: {mean.numerator}/{mean.denominator}")
    print(f"continued fraction ({len(cert.terms)} terms) in a {len(container):,}-byte .ceexp container, verified twice")
    print(f"largest window mean: {best} at windows {where} (exact tie of the planted block)")
    print(f"float64 sees the largest at windows {float_where}: {float_best!r}")
    print(f"window means rounded to 6 places: {ties:,} exact ties, decided to even")
    print(f"float64 rounds {float_wrong:,} window means otherwise, {float_wrong_at_ties:,} of them at an exact tie")
    print("\n| Stage | Time |")
    print("| :--- | ---: |")
    for name, seconds in times.items():
        print(f"| {name} | {seconds * 1e3:,.1f} ms |" if seconds < 1 else f"| {name} | {seconds:,.2f} s |")


if __name__ == "__main__":
    main()
