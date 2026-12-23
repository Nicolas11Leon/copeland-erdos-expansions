#!/usr/bin/env python3
"""Partitioned, resumable sweep of the primitive Euler bricks of R^{2,1} (#449, section 8).

Paper 20 (``LP26i``, Section 5) studies boxes ``(a, b, c i)`` of R^{2,1} with ``a < b``
real edges and the imaginary edge ``c``, whose face diagonals are integers:
``a^2 + b^2 = f^2``, ``|a^2 - c^2| = u^2`` and ``|b^2 - c^2| = v^2``; the space diagonal is
``d^2 = a^2 + b^2 - c^2``, and the box is a perfect cuboid when ``|d^2|`` is a square too.
A brick has one of four regimes, ``c < a < b``, ``a < c < b``, ``b < c < f`` and ``c > f``;
``c = f`` (``d = 0``, every Pythagorean triple) and ``c = a`` (impossible, Fermat) are not
bricks. A brick is primitive when ``gcd(a, b, c) = 1``.

The sweep finds every brick by its largest edge ``M``, so that each is found once:

* ``M = b``, ``c < b``: ``c`` is a leg of the hypotenuse ``M`` (``M^2 - c^2 = v^2``), ``a < M``
  a leg partner of ``M`` (``a^2 + M^2 = f^2``), and ``|a^2 - c^2|`` must be a square;
* ``M = c``: ``a < b`` are two legs of the hypotenuse ``M`` and ``a^2 + b^2`` a square.

The legs of ``M`` come from its Gaussian factorization, the leg partners from the divisors
``d`` of ``M^2`` in ``(M (sqrt 2 - 1), M)``; both need a prime ``p = 1 (mod 4)`` dividing ``M``
for the first case and the second. Paper 20 reports 38 primitive bricks with every edge at most
4,000 (20, 3, 11 and 4 in the four regimes), the anchor of the tests.

The range of ``M`` is cut into contiguous partitions, each recorded in the manifest with its
bricks, the values of ``M`` it scanned, its time and a SHA-256 digest; the manifest is written
after every partition, and a run that resumes keeps the partitions whose digests match.

    PYTHONPATH=src python3 scripts/sweep_r21_bricks.py --bound 1000000 --partitions 4 \\
        --out docs/campaigns/r21_euler_bricks
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from collections.abc import Iterator, Sequence
from bisect import bisect_right
from math import gcd, isqrt
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import ceexp  # noqa: E402
from ceexp.generators.rings import _factor  # noqa: E402

SCHEMA = "ceexp.sweep.r21-euler-bricks.v1"
PREFIX = b"ceexp:sweep:r21-euler-bricks:v1:"
REGIMES = ("c<a<b", "a<c<b", "b<c<f", "c>f")
# Brick = (a, b, c, u, v, f, d2, regime index, perfect)
Brick = tuple[int, int, int, int, int, int, int, int, bool]

_GAUSSIAN: dict[int, tuple[int, int]] = {}


def gaussian_prime(p: int) -> tuple[int, int]:
    """``(x, y)`` with ``x^2 + y^2 = p`` for a prime ``p = 1 (mod 4)`` (Hermite-Serret)."""
    known = _GAUSSIAN.get(p)
    if known is not None:
        return known
    c = 2
    while pow(c, (p - 1) // 2, p) != p - 1:
        c += 1
    a, b, r = p, pow(c, (p - 1) // 4, p), isqrt(p)
    while b > r:
        a, b = b, a % b
    out = (b, isqrt(p - b * b))
    if p < 1 << 20:
        _GAUSSIAN[p] = out
    return out


def legs(m: int, factors: dict[int, int]) -> list[int]:
    """The legs ``0 < x < m`` of the right triangles with hypotenuse ``m``, sorted."""
    scale, gaussians = 1, [(1, 0)]
    for p, e in factors.items():
        if p % 4 != 1:
            scale *= p**e
            continue
        x, y = gaussian_prime(p)
        powers = [(1, 0)]
        for _ in range(2 * e):
            a, b = powers[-1]
            powers.append((a * x - b * y, a * y + b * x))
        grown = []
        for j in range(2 * e + 1):  # pi^j * conj(pi)^(2e - j)
            a1, b1 = powers[j]
            a2, b2 = powers[2 * e - j]
            g0, g1 = a1 * a2 + b1 * b2, b1 * a2 - a1 * b2
            for a, b in gaussians:
                grown.append((a * g0 - b * g1, a * g1 + b * g0))
        gaussians = grown
    out = set()
    for a, b in gaussians:
        if a and b:
            out.add(scale * abs(a))
            out.add(scale * abs(b))
    return sorted(out)


def _divisors_below(factors: dict[int, int], bound: int) -> list[int]:
    """The divisors ``d < bound`` of ``prod p^e``, by pruned products."""
    divisors = [1]
    for p, e in factors.items():
        grown = []
        for d in divisors:
            for _ in range(e + 1):
                if d >= bound:
                    break
                grown.append(d)
                d *= p
        divisors = grown
    return divisors


def leg_partners(m: int, factors: dict[int, int]) -> list[int]:
    """The ``0 < a < m`` with ``a^2 + m^2`` a square: ``a = (m^2 / d - d) / 2`` for the divisors
    ``d`` of ``m^2`` in ``(m (sqrt 2 - 1), m)`` with ``d = m^2 / d (mod 2)``."""
    square = m * m
    low = isqrt(2 * square) - m  # floor(m (sqrt 2 - 1)): d > m (sqrt 2 - 1) iff d > low
    doubled = {p: 2 * e for p, e in factors.items()}
    count = 1
    for e in doubled.values():
        count *= e + 1
    if count <= 96:
        window = [d for d in _divisors_below(doubled, m) if d > low]
    else:  # meet in the middle: d = x * y with x, y divisors of two halves of the primes
        items = sorted(doubled.items())
        half: list[tuple[int, int]] = []
        size = 1
        for p, e in items:
            if size * (e + 1) > isqrt(count) + 1 and half:
                break
            half.append((p, e))
            size *= e + 1
        rest = dict(items[len(half) :])
        left = _divisors_below(dict(half), m)
        right = sorted(_divisors_below(rest, m))
        window = []
        for x in left:
            i = bisect_right(right, low // x)  # x * y > low iff y > low // x
            limit = (m - 1) // x  # x * y < m iff y <= (m - 1) // x
            while i < len(right) and right[i] <= limit:
                window.append(x * right[i])
                i += 1
    out = []
    for d in window:
        e = square // d
        if (e - d) % 2 == 0:
            out.append((e - d) // 2)
    return out


def bricks_with_largest_edge(m: int, factors: dict[int, int] | None = None, primitive: bool = True) -> list[Brick]:
    """Every brick whose largest edge is ``m`` (only the primitive ones by default)."""
    if m < 5:
        return []
    if factors is None:
        factors = _factor(m)
    if not any(p % 4 == 1 for p in factors):
        return []
    hyp_legs = legs(m, factors)
    out: list[Brick] = []
    square = m * m
    # M = b: c a leg of M, a a leg partner of M; for primitive bricks, gcd(a, M) and gcd(c, M)
    # must be coprime, tested once per pair of groups.
    by_gcd: dict[int, list[tuple[int, int]]] = {}
    for c in hyp_legs:
        by_gcd.setdefault(gcd(c, m) if primitive else 1, []).append((c, c * c))
    partners_by_gcd: dict[int, list[int]] = {}
    for a in leg_partners(m, factors):
        partners_by_gcd.setdefault(gcd(a, m) if primitive else 1, []).append(a)
    for ga, group_a in partners_by_gcd.items():
        for gc, group_c in by_gcd.items():
            if gcd(ga, gc) != 1:
                continue
            for a in group_a:
                a2 = a * a
                for c, c2 in group_c:
                    t = a2 - c2 if a2 > c2 else c2 - a2
                    u = isqrt(t)
                    if u * u == t and t:
                        d2 = a2 + square - c2
                        r = isqrt(d2)
                        out.append((a, m, c, u, isqrt(square - c2), isqrt(a2 + square), d2, 0 if c < a else 1, r * r == d2))
    # M = c: two legs a < b of M with a^2 + b^2 a square.
    for i, a in enumerate(hyp_legs):
        a2 = a * a
        for b in hyp_legs[i + 1 :]:
            if primitive and gcd(gcd(a, b), m) != 1:
                continue
            s = a2 + b * b
            f = isqrt(s)
            if f * f == s and f != m:
                d2 = s - square
                r = isqrt(-d2) if d2 < 0 else isqrt(d2)
                out.append((a, b, m, isqrt(square - a2), isqrt(square - b * b), f, d2, 2 if m < f else 3, r * r == abs(d2)))
    if primitive:
        out = [x for x in out if gcd(gcd(x[0], x[1]), x[2]) == 1]
    return sorted(out)


def sweep(lo: int, hi: int) -> Iterator[Brick]:
    """The primitive bricks with largest edge in ``(lo, hi]``, by largest edge."""
    for m in range(max(lo + 1, 5), hi + 1):
        yield from bricks_with_largest_edge(m)


def _digest(kind: str, payload: object) -> str:
    text = json.dumps(payload, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(PREFIX + kind.encode() + b":" + text.encode()).hexdigest()


def plan(bound: int, block: int) -> list[tuple[int, int]]:
    """Contiguous ranges ``(lo, hi]`` of width ``block`` (the last one shorter) covering
    ``(0, bound]``: a larger bound keeps the earlier blocks."""
    if bound < 1 or block < 1:
        raise ValueError("need bound >= 1 and block >= 1")
    edges = list(range(0, bound, block)) + [bound]
    return list(zip(edges, edges[1:]))


def _body(record: dict[str, Any]) -> dict[str, Any]:
    return {key: record[key] for key in ("lo", "hi", "bricks", "scanned")}


def partition_record(lo: int, hi: int) -> dict[str, Any]:
    """Sweep ``(lo, hi]``; the time is recorded beside the digest, not in it."""
    start = time.perf_counter()
    bricks = [list(x) for x in sweep(lo, hi)]
    body = {"lo": lo, "hi": hi, "bricks": bricks, "scanned": hi - lo}
    return {**body, "sha256": _digest("partition", body), "seconds": round(time.perf_counter() - start, 3)}


def check_partitions(records: Sequence[dict[str, Any]], bound: int) -> None:
    """Raise ``ValueError`` unless the records cover ``(0, bound]`` in order, with no gap or
    overlap, each digest matches its content and each brick lies in its partition."""
    expected_lo = 0
    for record in records:
        if record["lo"] != expected_lo or record["hi"] <= record["lo"]:
            raise ValueError(f"partition ({record['lo']}, {record['hi']}] leaves a gap or overlap")
        if record["sha256"] != _digest("partition", _body(record)):
            raise ValueError(f"partition ({record['lo']}, {record['hi']}] does not match its digest")
        if any(not record["lo"] < max(x[1], x[2]) <= record["hi"] for x in record["bricks"]):
            raise ValueError(f"partition ({record['lo']}, {record['hi']}] holds a brick outside it")
        expected_lo = record["hi"]
    if expected_lo != bound:
        raise ValueError(f"the partitions stop at {expected_lo}, below {bound}")


def bricks_digest(bound: int, bricks: Sequence[Sequence[Any]]) -> str:
    """The digest of the sweep itself, the same for any partitions."""
    return _digest("bricks", {"bound": bound, "bricks": [list(x) for x in bricks]})


def dumps(payload: dict[str, Any]) -> str:
    """JSON with one line per element of each top-level list (partitions, bricks, levels)."""
    keys = sorted(payload)
    lines = ["{"]
    for i, key in enumerate(keys):
        value, comma = payload[key], "," if i < len(keys) - 1 else ""
        if isinstance(value, list) and value:
            items = [json.dumps(v, sort_keys=True, separators=(",", ":")) for v in value]
            lines.append(f" {json.dumps(key)}: [")
            lines += [f"  {item}," for item in items[:-1]] + [f"  {items[-1]}", f" ]{comma}"]
        else:
            lines.append(f" {json.dumps(key)}: {json.dumps(value, sort_keys=True)}{comma}")
    return "\n".join(lines + ["}"]) + "\n"


def write_atomically(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(dumps(payload), encoding="utf-8")
    os.replace(temporary, path)


def finish(manifest: dict[str, Any]) -> dict[str, Any]:
    """Fill the bricks, their counts and digest, the cost per million and the manifest digest."""
    bound = manifest["bound"]
    check_partitions(manifest["partitions"], bound)
    bricks = sorted((x for r in manifest["partitions"] for x in r["bricks"]), key=lambda x: (max(x[1], x[2]), x))
    manifest["bricks"] = bricks
    manifest["scanned"] = sum(r["scanned"] for r in manifest["partitions"])
    manifest["by_regime"] = {name: sum(1 for x in bricks if x[7] == i) for i, name in enumerate(REGIMES)}
    manifest["perfect"] = [x for x in bricks if x[8]]
    manifest["bricks_sha256"] = bricks_digest(bound, bricks)
    # Timings and the version of ceexp are recorded beside the sweep, outside its digest.
    manifest["seconds_per_million"] = [
        [r["lo"], r["hi"], round(r["seconds"] * 1_000_000 / r["scanned"], 1)] for r in manifest["partitions"] if r.get("seconds")
    ]
    manifest.pop("sha256", None)
    volatile = {"ceexp_version", "seconds_per_million", "workers"}
    manifest["sha256"] = _digest("manifest", {k: v for k, v in manifest.items() if k not in volatile and k != "partitions"} | {
        "partitions": [_body(r) | {"sha256": r["sha256"]} for r in manifest["partitions"]]
    })
    return manifest


def stored(manifest: dict[str, Any]) -> dict[str, Any]:
    """The manifest as written: the bricks stay in their partitions only, and ``finish``
    rebuilds the sorted list (its digest already covers it)."""
    return {key: value for key, value in manifest.items() if key != "bricks"}


def run_sweep(bound: int, block: int, manifest_path: Path | None = None, workers: int = 1) -> dict[str, Any]:
    """Run (or resume) the sweep of ``(0, bound]`` in blocks of ``block``, with ``workers``
    processes; with ``manifest_path`` the manifest is written after every partition, and the
    partitions of an earlier run whose digests match are kept."""
    ranges = plan(bound, block)
    done: dict[tuple[int, int], dict[str, Any]] = {}
    if manifest_path is not None and manifest_path.is_file():
        old = json.loads(manifest_path.read_text(encoding="utf-8"))
        if old.get("schema") == SCHEMA:
            for record in old.get("partitions", []):
                if record.get("sha256") == _digest("partition", _body(record)):
                    done[(record["lo"], record["hi"])] = record
    manifest: dict[str, Any] = {"schema": SCHEMA, "bound": bound, "block": block, "partitions": [], "ceexp_version": ceexp.__version__}
    pending = [r for r in ranges if r not in done]

    def save() -> None:
        manifest["partitions"] = [done[r] for r in ranges if r in done]
        if manifest_path is not None:
            write_atomically(manifest_path, manifest)

    if workers <= 1:
        for lo, hi in pending:
            done[(lo, hi)] = partition_record(lo, hi)
            print(f"({lo}, {hi}]: {len(done[(lo, hi)]['bricks'])} bricks, {done[(lo, hi)]['seconds']} s", flush=True)
            save()
    else:
        from concurrent.futures import ProcessPoolExecutor, as_completed

        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(partition_record, lo, hi): (lo, hi) for lo, hi in pending}
            for future in as_completed(futures):
                lo, hi = futures[future]
                done[(lo, hi)] = future.result()
                print(f"({lo}, {hi}]: {len(done[(lo, hi)]['bricks'])} bricks, {done[(lo, hi)]['seconds']} s", flush=True)
                save()
    manifest["partitions"] = [done[r] for r in ranges]
    manifest["workers"] = workers
    return finish(manifest)


def render_report(manifest: dict[str, Any]) -> str:
    """The Markdown report of a finished manifest."""
    bound, bricks = manifest["bound"], manifest["bricks"]
    lines = [
        "# Primitive Euler bricks of R^{2,1} by largest edge (#449, section 8)",
        "",
        f"Every primitive box `(a, b, c i)` of R^{{2,1}} with integer face diagonals and every edge at most "
        f"{bound:,}, found by its largest edge `M` with `scripts/sweep_r21_bricks.py` (ceexp "
        f"{manifest.get('ceexp_version', '?')}). Edges `a < b` are real, `c` imaginary; `u, v, f` are the face "
        "diagonals and `d^2 = a^2 + b^2 - c^2` the squared space diagonal; a perfect cuboid would have `|d^2|` "
        "a square.",
        "",
        "| Regime | Bricks |",
        "| :--- | ---: |",
    ]
    lines += [f"| `{name}` | {manifest['by_regime'][name]:,} |" for name in REGIMES]
    lines += [
        f"| **Total** | **{len(bricks):,}** |",
        "",
        f"Perfect cuboids (`|d^2|` a square): **{len(manifest['perfect'])}**.",
        "",
        "Paper 20 reports 38 primitive bricks for `b <= 4,000` (20, 11, 3 and 4 in the regimes `c < a < b`, "
        "`b < c < f`, `a < c < b` and `c > f`); the sweep finds "
        f"{sum(1 for x in bricks if max(x[1], x[2]) <= 4000)} with every edge at most 4,000, "
        + ", ".join(f"{sum(1 for x in bricks if max(x[1], x[2]) <= 4000 and x[7] == i)} `{name}`" for i, name in enumerate(REGIMES))
        + ". With `b <= 4,000` and `c` free there are two more, both `c > f` with `c > 4,000`: "
        "`(215, 912, 23113 i)` and `(720, 2652, 25925 i)`.",
        "",
        f"- Values of `M` scanned: {manifest['scanned']:,}, in {len(manifest['partitions'])} partitions of "
        f"{manifest['block']:,}.",
        f"- Digest of the bricks: `{manifest['bricks_sha256']}`.",
        f"- Digest of the manifest: `{manifest['sha256']}`.",
        "",
        "## Bricks by decade of the largest edge",
        "",
        "| Largest edge | " + " | ".join(f"`{name}`" for name in REGIMES) + " | Total |",
        "| :--- | " + " | ".join("---:" for _ in REGIMES) + " | ---: |",
    ]
    low = 0
    while low < bound:
        high = min(bound, 10 * low if low else 10)
        group = [x for x in bricks if low < max(x[1], x[2]) <= high]
        counts = [sum(1 for x in group if x[7] == i) for i in range(len(REGIMES))]
        lines.append(f"| ({low:,}, {high:,}] | " + " | ".join(f"{c:,}" for c in counts) + f" | {len(group):,} |")
        low = high
    lines += [
        "",
        "## Cost per million values of M",
        "",
        "| Partition | Seconds per million |",
        "| :--- | ---: |",
    ]
    lines += [f"| ({lo:,}, {hi:,}] | {spm:,} |" for lo, hi, spm in manifest["seconds_per_million"]]
    lines += ["", "## Smallest bricks", "", "| a | b | c | u | v | f | d^2 | Regime |", "| ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |"]
    lines += [f"| {x[0]:,} | {x[1]:,} | {x[2]:,} | {x[3]:,} | {x[4]:,} | {x[5]:,} | {x[6]:,} | `{REGIMES[x[7]]}` |" for x in bricks[:40]]
    return "\n".join(lines) + "\n"


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--bound", type=int, help="largest edge")
    parser.add_argument("--block", type=int, default=10_000_000, help="width of a partition")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--out", type=Path, help="directory of manifest.json and report.md")
    parser.add_argument("--check", type=Path, help="recompute a manifest and compare every field")
    args = parser.parse_args(argv)
    if args.check is not None:
        old = finish(json.loads(args.check.read_text(encoding="utf-8")))  # rebuilds the bricks of its partitions
        new = run_sweep(old["bound"], old["block"], workers=args.workers)
        fields = ("bound", "block", "bricks", "bricks_sha256", "by_regime", "perfect", "scanned", "sha256")
        bad = [key for key in fields if old.get(key) != new.get(key)]
        bad += [str(i) for i, (a, b) in enumerate(zip(old["partitions"], new["partitions"])) if _body(a) != _body(b)]
        print("check: " + ("OK" if not bad else "MISMATCH " + ", ".join(bad)))
        raise SystemExit(1 if bad else 0)
    if args.bound is None:
        parser.error("give --bound or --check")
    manifest_path = args.out / "manifest.json" if args.out else None
    manifest = run_sweep(args.bound, args.block, manifest_path, args.workers)
    if args.out is not None:
        write_atomically(manifest_path, stored(manifest))  # type: ignore[arg-type]
        (args.out / "report.md").write_text(render_report(manifest), encoding="utf-8")
    print(f"{len(manifest['bricks'])} primitive bricks, {manifest['by_regime']}, perfect {len(manifest['perfect'])}")


if __name__ == "__main__":
    main()
