"""Calibration of the thresholds of the integer engine, the radical sieve (#309) and the
elementary functions (#555).

The integer engine, ``ceexp-bigint``, and ``ceexp_core`` read each threshold that this
script calibrates from a variable ``CEEXP_TUNE_<NAME>`` when they are compiled
(``rust/ceexp_bigint/src/tune.rs``); without it, the threshold keeps its default. For one
threshold at a time, in the order of ``STEPS``, the script builds the example ``calibrate``
once per candidate value, with the values already chosen for the thresholds before it, and
runs the builds in alternation, in a new random order each round, so that the drift of the
clock between rounds falls on all of them alike. Each run times the group of operations of
the threshold at the sizes it affects (best of five batches), with every thread, or with one
and then with every one where the step says so; a cell is the best of all rounds. Every build must give the same fingerprints of the results at each size, or the
script stops: a threshold changes the time, never a value. The score of a candidate is the
geometric mean, over those sizes, of its time divided by that of the current value, and the
lowest score wins, unless it is within ``--noise`` of 1, which keeps the current value.

The transforms are calibrated apart (``NTT``): one build never multiplies by transforms and
another always does from 4,096 points on (``CEEXP_TUNE_NTT_MODE``). Both are timed at sizes
through each band of sums that takes the same points, those whose limbs wrap among them, with
one thread for the table ``CROSSINGS`` of ``rust/ceexp_bigint/src/ntt.rs``, and with all of
them to confirm that from 8,192 points on the transforms are faster throughout. In each band,
the crossing is the least size from which the transforms are faster at every size measured; a
second pass refines it between the last two coarse sizes.

At the end, the unit tests of ``ceexp-bigint`` and ``ceexp_core`` run in release with the
chosen values (their sizes follow the thresholds), unless ``--no-tests``. ``--check-bounds``
runs them instead at the lowest value that ``tune.rs`` accepts for each threshold, one
threshold at a time, and then with every threshold at the highest.

    python3 benchmarks/calibrate_thresholds.py
    python3 benchmarks/calibrate_thresholds.py --only KARATSUBA_MUL TOOM3_MUL --rounds 3
    python3 benchmarks/calibrate_thresholds.py --out benchmarks/results/calibration_x86_64
    python3 benchmarks/calibrate_thresholds.py --new --out calibration/calibration_new
    python3 benchmarks/calibrate_thresholds.py --check-bounds

``--new`` calibrates only the thresholds without a result for this kind of processor in
``benchmarks/results/calibration_*.json``, and does nothing when every one has it: the job
``calibrate`` of the CI runs it on aarch64, so that a new threshold is measured there too.

Measure on a quiet machine, on mains power. The builds go to a target folder of their own
(``--target-dir``), so that the ordinary build stays as it is; with ``--offline``, cargo
uses no network.
"""

from __future__ import annotations

import argparse
import datetime
import json
import math
import os
import platform
import random
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
RUST = REPO / "rust"
RESULTS = REPO / "benchmarks" / "results"
EXE = ".exe" if os.name == "nt" else ""


@dataclass(frozen=True)
class Step:
    """A threshold: its variable, the engine's default, its candidates, and the group and
    sizes it affects."""

    name: str
    default: int
    candidates: tuple[int, ...]
    group: str
    sizes: tuple[int, ...]
    # Why the threshold keeps its value whatever its scores, when its workload does not
    # stand for every batch that it affects: the scores are reported with the reason.
    kept: str = ""
    # The engine's default on aarch64, where it differs.
    aarch64: int | None = None
    # The threads of each run (None: all of them). Where the method shares its work among
    # threads and the one before it does not, one thread has a say too: a batch gives each of
    # its calls one.
    threads: tuple[int | None, ...] = (None,)
    # Whether the code compares the size itself with the threshold, in no recursion. The
    # builds that agree at a size then run the same code there, and each takes the best of
    # their times, which lowers the noise.
    crossover: bool = False

    @property
    def current(self) -> int:
        """The engine's default on this machine, which the candidates are measured against."""
        arm = platform.machine().lower() in ("aarch64", "arm64")
        return self.default if self.aarch64 is None or not arm else self.aarch64


# In the order of calibration: each step builds with the values chosen before it. The
# sizes run from the least candidate to where the method's share of the time fades.
STEPS: tuple[Step, ...] = (
    Step("KARATSUBA_MUL", 32, (16, 20, 24, 28, 32, 40, 48, 64), "mul",
         (16, 20, 24, 28, 32, 40, 48, 56, 64, 80, 96, 112, 128, 192, 256, 384, 512),
         aarch64=24),
    Step("KARATSUBA_SQR", 48, (24, 32, 40, 48, 56, 64, 80, 96), "sqr",
         (24, 32, 40, 48, 56, 64, 80, 96, 112, 128, 160, 192, 256, 384, 512)),
    Step("TOOM3_MUL", 128, (64, 80, 96, 112, 128, 160, 192, 256), "mul",
         (64, 80, 96, 112, 128, 160, 192, 224, 256, 320, 384, 512, 768, 1024, 1536)),
    Step("TOOM3_SQR", 160, (96, 112, 128, 160, 192, 224, 256, 320), "sqr",
         (96, 112, 128, 160, 192, 224, 256, 320, 384, 512, 768, 1024, 1536)),
    Step("DIV_DC", 48, (16, 24, 32, 40, 48, 64, 80, 96, 128), "div",
         (16, 24, 32, 40, 48, 56, 64, 80, 96, 128, 192, 256, 384, 512, 1024)),
    Step("BDIV_DC", 320, (64, 128, 192, 256, 320, 384, 512, 768), "bdiv",
         (64, 96, 128, 192, 256, 320, 384, 512, 768, 1024, 1536, 2048)),
    Step("HGCD", 192, (64, 96, 120, 160, 192, 256, 320, 384), "gcd",
         (768, 1024, 1536, 2048, 3072, 4096, 8192)),
    Step("GCD_DC", 640, (320, 400, 512, 640, 800, 1024, 1280, 1600), "gcd",
         (320, 400, 512, 640, 800, 1024, 1280, 1536, 2048, 3072), aarch64=800),
    # Sixteenths of the points of a transform that the limbs beyond them may take: products of 1/32 to
    # 1/4 more limbs than 4,096, 8,192 and 16,384 points hold.
    Step("NTT_WRAP", 4, (0, 1, 2, 3, 4), "mul",
         (2112, 2176, 2240, 2304, 2432, 2560, 4224, 4352, 4480, 4608, 4864, 5120,
          8448, 8704, 8960, 9216, 9728, 10240)),
    # The entries of the first matrix of a continued fraction have about a quarter of the
    # limbs of its endpoints, and those of the later ones fewer: from four times the least
    # candidate to where the largest takes the first matrix.
    Step("NTT_MAT2", 512, (128, 192, 256, 384, 512, 768, 1024, 2048), "cf",
         (512, 768, 1024, 1536, 2048, 3072, 4096, 6144, 8192, 12288)),
    Step("RAD_SIEVE_MIN", 4, (2, 4, 8, 16, 24, 32, 48, 64), "rad",
         (2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128)),
    # The sieve goes over the span one window at a time (#348): this bound on the span per
    # value no longer bounds its memory. Its workload holds values near 10^9 alone.
    Step("RAD_SIEVE_SPREAD", 32, (8, 16, 32, 64, 128, 256, 512, 1024), "rad_spread",
         (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048),
         kept="32 was measured against 4.0.0 on every shape of batch of #348, in every "
              "order and from 1 to 2^47, while the workload of this step holds 4,096 "
              "values from 10^9 alone, which stand neither for short batches nor for other "
              "magnitudes"),
    # The elementary functions. A series halves its argument `value + sqrt(limbs)` times before it.
    Step("EXP_HALVINGS", 8, (4, 5, 6, 7, 8, 9, 10, 12, 16), "exp",
         (2, 3, 4, 6, 8, 12, 16, 20, 24, 32, 48, 64, 128, 256)),
    Step("COS_HALVINGS", 6, (2, 3, 4, 5, 6, 7, 8, 10, 14), "sin_cos",
         (2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 128, 256)),
    Step("EXP_SINH", 24, (12, 16, 20, 24, 28, 32, 40, 48), "exp",
         (12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 36, 40, 44, 48)),
    Step("LN_TABLE", 12, (4, 6, 8, 10, 12, 14, 16, 20, 24), "ln",
         (5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 22, 24)),
    Step("ATAN_TABLE", 20, (8, 12, 16, 18, 20, 22, 24, 28, 32), "atan",
         (9, 10, 12, 14, 16, 17, 18, 19, 20, 21, 22, 23, 24, 26, 28, 30, 32)),
    # Where the first bits of the argument go by binary splitting, and the place at which the series in
    # fixed point takes the rest: one in `value` of the bits, past the halvings that it would need.
    Step("SPLIT_REST", 512, (64, 128, 256, 512, 1024, 2048, 4096), "sin_cos",
         (600, 1024, 1536, 2048, 3000, 4096), threads=(1, None)),
    Step("SPLIT_EXP", 320, (192, 224, 256, 288, 320, 352, 384, 448, 512), "exp",
         (192, 224, 256, 288, 320, 352, 384, 448, 512), threads=(1, None), crossover=True),
    Step("SPLIT_COS", 576, (320, 384, 448, 512, 576, 640, 704, 832, 1024), "sin_cos",
         (320, 384, 448, 512, 576, 640, 704, 832, 1024), threads=(1, None), crossover=True),
)

# For --check-bounds: the lowest value that `tune.rs` accepts for each threshold, one at a
# time (with the lowest of the threshold below it in `ORDERED`), the ordered pairs as
# close as they may be, the two thresholds of the gcd at their lowest and in reverse
# order, then the highest of all at once.
BOUNDS: tuple[dict[str, int], ...] = (
    {"KARATSUBA_MUL": 8},
    {"KARATSUBA_SQR": 8},
    {"KARATSUBA_MUL": 8, "TOOM3_MUL": 16},
    {"KARATSUBA_SQR": 8, "TOOM3_SQR": 16},
    {"DIV_DC": 8},
    {"BDIV_DC": 16},
    {"HGCD": 12},
    {"GCD_DC": 24},
    {"HGCD": 12, "GCD_DC": 24},
    {"NTT_WRAP": 0},
    {"NTT_MAT2": 8},
    {"RAD_SIEVE_MIN": 1},
    {"RAD_SIEVE_SPREAD": 1},
    {"EXP_HALVINGS": 4},
    {"COS_HALVINGS": 2},
    {"EXP_SINH": 2},
    {"LN_TABLE": 4},
    {"ATAN_TABLE": 4},
    {"SPLIT_EXP": 128, "SPLIT_COS": 128},
    {"SPLIT_EXP": 128, "SPLIT_COS": 128, "SPLIT_REST": 16},
    {"KARATSUBA_MUL": 127, "TOOM3_MUL": 128},
    {"KARATSUBA_SQR": 159, "TOOM3_SQR": 160},
    {"HGCD": 8192, "GCD_DC": 24},
    {"KARATSUBA_MUL": 512, "KARATSUBA_SQR": 512, "TOOM3_MUL": 1024, "TOOM3_SQR": 1024,
     "DIV_DC": 2048, "BDIV_DC": 8192, "HGCD": 8192, "GCD_DC": 16384, "NTT_WRAP": 4,
     "NTT_MAT2": 65536,
     "RAD_SIEVE_MIN": 16384, "RAD_SIEVE_SPREAD": 4096, "EXP_HALVINGS": 32, "COS_HALVINGS": 32,
     "EXP_SINH": 1024, "LN_TABLE": 64, "ATAN_TABLE": 64, "SPLIT_EXP": 65536, "SPLIT_COS": 65536,
     "SPLIT_REST": 8192},
)

# Pairs that the engine keeps strictly ordered: Toom-3 above Karatsuba.
ORDERED: tuple[tuple[str, str], ...] = (
    ("KARATSUBA_MUL", "TOOM3_MUL"),
    ("KARATSUBA_SQR", "TOOM3_SQR"),
)

# Bands of points of the transforms, as powers of 2, with one thread and with all of them.
SEQUENTIAL_BANDS = (12, 13, 14, 15)
THREADED_BANDS = (13, 14)
FIRST_SUM = 3072  # the least sum that goes by transforms with NTT_MODE 2
PARALLEL_LEN = 8192  # the points from which the transforms run on threads
COARSE = 12  # sizes per band in the first pass
FINE = 8  # sizes between the last two coarse ones in the second pass


def cpu_model() -> str:
    """The processor name, from the operating system when it says it."""
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    for command in (["lscpu"], ["sysctl", "-n", "machdep.cpu.brand_string"]):
        if shutil.which(command[0]) is None:
            continue
        out = subprocess.run(command, capture_output=True, text=True, check=False)
        if out.returncode != 0:
            continue
        if command[0] == "sysctl" and out.stdout.strip():
            return out.stdout.strip()
        for line in out.stdout.splitlines():
            if line.startswith("Model name"):
                return line.split(":", 1)[1].strip()
    return platform.processor() or platform.machine()


class Builder:
    """Builds the example ``calibrate`` with given overrides and keeps each binary."""

    def __init__(self, target_dir: Path, offline: bool) -> None:
        self.target_dir = target_dir
        self.offline = offline
        self.bins = target_dir / "calibrate-bins"
        self.bins.mkdir(parents=True, exist_ok=True)

    def cargo(self, args: list[str], env: dict[str, str]) -> None:
        full = os.environ.copy()
        for key in list(full):
            if key.startswith("CEEXP_TUNE_"):
                del full[key]
        full.update({f"CEEXP_TUNE_{k}": v for k, v in env.items()})
        command = ["cargo", *args, "--target-dir", str(self.target_dir), "--locked"]
        if self.offline:
            command.append("--offline")
        print("  $", " ".join(f"CEEXP_TUNE_{k}={v}" for k, v in env.items()), *command,
              flush=True)
        subprocess.run(command, cwd=RUST, env=full, check=True)

    def build(self, label: str, env: dict[str, str]) -> Path:
        self.cargo(["build", "--release", "-p", "ceexp_core", "--example", "calibrate"], env)
        binary = self.bins / f"{label}{EXE}"
        shutil.copy2(self.target_dir / "release" / "examples" / f"calibrate{EXE}", binary)
        return binary

    def test(self, env: dict[str, str]) -> bool:
        """Whether the unit tests of both crates pass in release with ``env``."""
        try:
            self.cargo(["test", "--release", "-p", "ceexp-bigint", "-p", "ceexp_core", "--lib"],
                       env)
        except subprocess.CalledProcessError:
            return False
        return True


def run(binary: Path, group: str, sizes: list[int], threads: int | None) -> dict[int, tuple[float, str]]:
    """One run of a build: the time and fingerprint at each size."""
    env = os.environ.copy()
    if threads is not None:
        env["RAYON_NUM_THREADS"] = str(threads)
    out = subprocess.run([str(binary), group, ",".join(map(str, sizes))], env=env,
                         capture_output=True, text=True, check=True)
    cells = {}
    for line in out.stdout.splitlines():
        point = json.loads(line)
        cells[int(point["size"])] = (float(point["seconds"]), str(point["fingerprint"]))
    return cells


def alternate(bins: dict[str, Path], group: str, sizes: list[int], rounds: int,
              threads: int | None, seed: int) -> dict[str, dict[int, float]]:
    """The best time of each build at each size over ``rounds`` rounds in alternation."""
    best: dict[str, dict[int, float]] = {label: {} for label in bins}
    prints: dict[int, str] = {}
    rng = random.Random(seed)
    for r in range(rounds):
        order = list(bins)
        rng.shuffle(order)
        print(f"  round {r + 1}/{rounds}: {' '.join(order)}", flush=True)
        for label in order:
            for size, (seconds, fingerprint) in run(bins[label], group, sizes, threads).items():
                if prints.setdefault(size, fingerprint) != fingerprint:
                    sys.exit(f"{group} at {size}: build {label} gave another result")
                cell = best[label]
                cell[size] = min(cell.get(size, math.inf), seconds)
    return best


def share_times(best: dict[str, dict[int, float]]) -> None:
    """Gives each build of a step with ``crossover``, at each size, the best time of the builds
    whose threshold leaves that size on the same side."""
    for size in next(iter(best.values())):
        for side in (True, False):
            same = [label for label in best if (size >= int(label)) == side]
            for label in same:
                best[label][size] = min(best[other][size] for other in same)


def score(times: dict[str, float], reference: dict[str, float]) -> float:
    """The geometric mean of ``times / reference`` over their sizes."""
    logs = [math.log(times[s] / reference[s]) for s in reference]
    return math.exp(sum(logs) / len(logs))


def allowed(name: str, value: int, chosen: dict[str, int]) -> bool:
    """Whether ``value`` keeps the order of ``ORDERED`` with the values chosen so far."""
    for low, high in ORDERED:
        if name == low and value >= chosen[high]:
            return False
        if name == high and value <= chosen[low]:
            return False
    return True


def calibrate_step(step: Step, chosen: dict[str, int], builder: Builder, rounds: int,
                   noise: float, seed: int) -> dict[str, object]:
    current = chosen[step.name]
    values = sorted({current, *step.candidates})
    values = [v for v in values if v == current or allowed(step.name, v, chosen)]
    print(f"\n== {step.name}: {current} now; candidates {values}", flush=True)
    bins = {}
    for value in values:
        env = {k: str(v) for k, v in chosen.items()}
        env[step.name] = str(value)
        bins[str(value)] = builder.build(f"{step.name}-{value}", env)
    best: dict[str, dict[str, float]] = {label: {} for label in bins}
    for threads in step.threads:
        times = alternate(bins, step.group, list(step.sizes), rounds, threads, seed)
        if step.crossover:
            share_times(times)
        for label, cells in times.items():
            best[label] |= {str(s) if threads is None else f"{s} on {threads}": t for s, t in cells.items()}
    reference = best[str(current)]
    scores = {int(label): score(times, reference) for label, times in best.items()}
    winner = min(scores, key=lambda v: scores[v])
    if scores[winner] > 1 - noise or step.kept:
        winner = current
    chosen[step.name] = winner
    for binary in bins.values():
        binary.unlink()
    print(f"  scores: {', '.join(f'{v}: {s:.3f}' for v, s in sorted(scores.items()))}")
    print(f"  chosen: {winner}", flush=True)
    return {
        "name": step.name, "default": step.current, "previous": current, "chosen": winner,
        "kept": step.kept, "group": step.group, "sizes": list(step.sizes),
        "scores": {str(v): s for v, s in sorted(scores.items())},
        "seconds": best,
    }


def band_sums(band: int, threaded: bool) -> tuple[int, int]:
    """The first and the last sum ``an + bn`` that take ``2^band`` points, as ``points`` of
    ``ntt.rs`` chooses them: up to a quarter of the points wraps, and an eighth where twice as
    many points run on threads and these do not."""
    def last(n: int) -> int:
        return n + n // (8 if threaded and n < PARALLEL_LEN else 4)

    n = 2 ** band
    return max(FIRST_SUM, last(n // 2) + 1), last(n)


def band_sizes(band: int, count: int, threaded: bool) -> list[int]:
    """Operand sizes spread through a band: twice each is a sum of the band."""
    first, last = band_sums(band, threaded)
    low, high = (first + 1) // 2, last // 2
    return sorted({low + (high - low) * i // (count - 1) for i in range(count)})


def crossing(sizes: list[int], never: dict[int, float], always: dict[int, float]) -> int | None:
    """The least size from which the transforms are faster at every size measured, or None
    when they are not faster at the largest."""
    found = None
    for size in sorted(sizes, reverse=True):
        if always[size] < never[size]:
            found = size
        else:
            break
    return found


def calibrate_ntt(chosen: dict[str, int], builder: Builder, rounds: int, seed: int) -> dict[str, object]:
    print("\n== NTT: never against always from 4,096 points on", flush=True)
    env = {k: str(v) for k, v in chosen.items()}
    bins = {
        "never": builder.build("ntt-never", {**env, "NTT_MODE": "1"}),
        "always": builder.build("ntt-always", {**env, "NTT_MODE": "2"}),
    }
    tables: dict[str, object] = {}
    for table, bands, threads in (("sequential", SEQUENTIAL_BANDS, 1),
                                  ("threaded", THREADED_BANDS, None)):
        rows = []
        for band in bands:
            row: dict[str, object] = {"points": 2 ** band,
                                      "sums": band_sums(band, threads is None)}
            for group in ("mul", "sqr"):
                sizes = band_sizes(band, COARSE, threads is None)
                best = alternate(bins, group, sizes, rounds, threads, seed + band)
                found = crossing(sizes, best["never"], best["always"])
                if found is not None and found != sizes[0]:
                    # Refine between the coarse size below the crossing and the crossing.
                    below = sizes[sizes.index(found) - 1]
                    fine = sorted({below + (found - below) * i // (FINE + 1)
                                   for i in range(1, FINE + 1)} | {found})
                    fine_best = alternate(bins, group, fine, rounds, threads, seed + 7 * band)
                    found = crossing(fine, fine_best["never"], fine_best["always"]) or found
                    for label in best:
                        best[label].update(fine_best[label])
                row[group] = None if found is None else 2 * found
                row[f"{group}_seconds"] = {label: {str(s): t for s, t in sorted(times.items())}
                                           for label, times in best.items()}
                print(f"  {table} 2^{band} {group}: crossing at an + bn = {row[group]}",
                      flush=True)
            rows.append(row)
        tables[table] = rows
    for binary in bins.values():
        binary.unlink()
    return tables


def measured() -> set[str]:
    """The thresholds with a committed result for this kind of processor. The results of the
    transforms before their limbs wrapped do not name the sums of each band, and do not count."""
    names = set()
    for path in RESULTS.glob("calibration_*.json"):
        result = json.loads(path.read_text(encoding="utf-8"))
        if result["machine"]["machine"] == platform.machine():
            names |= {step["name"] for step in result["thresholds"]}
            if any("sums" in row for rows in result.get("ntt", {}).values() for row in rows):
                names.add("NTT")
    return names


def machine() -> dict[str, object]:
    rustc = subprocess.run(["rustc", "--version"], capture_output=True, text=True, check=False)
    return {
        "cpu": cpu_model(),
        "logical_cpus": os.cpu_count(),
        "system": platform.platform(),
        "machine": platform.machine(),
        "rustc": rustc.stdout.strip(),
        "date": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
    }


def render(result: dict[str, object]) -> str:
    """The results as Markdown."""
    m = result["machine"]
    assert isinstance(m, dict)
    lines = [
        f"# Calibration of the thresholds ({m['machine']})",
        "",
        f"{m['cpu']}, {m['logical_cpus']} logical CPUs, {m['system']}, {m['rustc']}; "
        f"{result['rounds']} rounds in alternation, {m['date']}. Produced by "
        "`benchmarks/calibrate_thresholds.py`.",
        "",
        "A score is the geometric mean, over the sizes of the threshold, of the time with the "
        "candidate divided by the time with the value before the step; the chosen value is "
        "in bold. A threshold marked *kept* keeps its value whatever its scores, for the "
        "reason given below the table.",
        "",
        "| Threshold | Before | Chosen | Scores |",
        "| :--- | ---: | ---: | :--- |",
    ]
    steps = result.get("thresholds", [])
    assert isinstance(steps, list)
    for step in steps:
        scores = ", ".join(
            (f"**{v}: {s:.3f}**" if int(v) == step["chosen"] else f"{v}: {s:.3f}")
            for v, s in step["scores"].items()
        )
        mark = " (*kept*)" if step.get("kept") else ""
        lines.append(f"| `{step['name']}`{mark} | {step['previous']} | {step['chosen']} | "
                     f"{scores} |")
    reasons = [f"- `{step['name']}` keeps its value: {step['kept']}." for step in steps
               if step.get("kept")]
    if reasons:
        lines += ["", *reasons]
    ntt = result.get("ntt")
    if isinstance(ntt, dict):
        lines += ["", "Least `an + bn` from which the transforms are faster than Toom-3 at "
                  "every size measured, per band of points (none: never in the band). Where it is "
                  "the first sum of the band, the transforms are faster throughout:", "",
                  "| Table | Points | Sums of the band | Products | Squares |",
                  "| :--- | ---: | ---: | ---: | ---: |"]
        for table, rows in ntt.items():
            for row in rows:
                lines.append(f"| {table} | {row['points']:,} | {row['sums'][0]:,} to "
                             f"{row['sums'][1]:,} | {row['mul'] or 'none'} | "
                             f"{row['sqr'] or 'none'} |")
    return "\n".join(lines) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--only", nargs="+", metavar="NAME",
                        help="thresholds to calibrate (names of STEPS, or NTT)")
    parser.add_argument("--new", action="store_true",
                        help="only the thresholds without a committed result for this kind of processor")
    parser.add_argument("--rounds", type=int, default=5)
    parser.add_argument("--noise", type=float, default=0.01,
                        help="a best score above 1 - NOISE keeps the current value")
    parser.add_argument("--seed", type=int, default=309)
    parser.add_argument("--target-dir", type=Path, default=RUST / "target" / "calibrate")
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--out", type=Path, help="write OUT.json and OUT.md")
    parser.add_argument("--no-tests", action="store_true")
    parser.add_argument("--check-bounds", action="store_true")
    args = parser.parse_args()

    builder = Builder(args.target_dir, args.offline)
    if args.check_bounds:
        failed = []
        for bounds in BOUNDS:
            print(f"\n== unit tests with {bounds}", flush=True)
            if not builder.test({k: str(v) for k, v in bounds.items()}):
                failed.append(bounds)
        print(f"\n== {len(BOUNDS) - len(failed)} of {len(BOUNDS)} configurations pass")
        if failed:
            sys.exit(f"failed: {failed}")
        return

    names = {s.name for s in STEPS} | {"NTT"}
    only = set(args.only or names)
    if only - names:
        parser.error(f"unknown: {', '.join(sorted(only - names))}")
    if args.new:
        only -= measured()
        if not only:
            print(f"every threshold has a result for {platform.machine()}")
            return
    chosen = {s.name: s.current for s in STEPS}
    result: dict[str, object] = {"machine": machine(), "rounds": args.rounds, "thresholds": []}
    steps = result["thresholds"]
    assert isinstance(steps, list)
    for step in STEPS:
        if step.name in only:
            steps.append(calibrate_step(step, chosen, builder, args.rounds, args.noise,
                                        args.seed))
    if "NTT" in only:
        result["ntt"] = calibrate_ntt(chosen, builder, args.rounds, args.seed)
    result["chosen"] = chosen

    print("\n" + render(result))
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.with_suffix(".json").write_text(json.dumps(result, indent=1) + "\n")
        args.out.with_suffix(".md").write_text(render(result))
    if not args.no_tests:
        changed = {k: str(v) for k, v in chosen.items()
                   if v != next(s.current for s in STEPS if s.name == k)}
        print(f"\n== unit tests with {changed or 'the defaults'}", flush=True)
        if not builder.test(changed):
            sys.exit("the unit tests fail with the chosen values")


if __name__ == "__main__":
    main()
