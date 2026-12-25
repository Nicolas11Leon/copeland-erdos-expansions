"""Partitioned, resumable census of the semiprime zeros of ``g_2`` (Phase 2 of #363, #448).

Paper 19 (``LP26s``) studies ``g_b = mu * f_b`` with ``f_b(n) = b^n mod n``. For odd primes
``2 < p < q``, Fermat gives ``f_2(p) = 2`` and ``f_2(q) = 2``, so ``g_2(pq) = (2^(pq) mod pq) - 4``
and ``g_2(pq) = 0`` exactly when ``2^(pq) = 4 (mod pq)``. Modulo ``p`` that reads
``2^(q - 2) = 1``, modulo ``q`` it reads ``2^(p - 2) = 1``: ``ord_p(2)`` divides ``q - 2``
and ``ord_q(2)`` divides ``p - 2``. Both orders are then odd, ``q = 2 (mod ord_p(2))``, and
``q = +-1 (mod 8)`` (2 is a square modulo ``q``).

The census enumerates, for every odd prime ``p`` of odd order with ``p^2 < N``, the primes ``q``
of ``(p, N / p]`` that divide ``2^(p - 2) - 1``, by their order ``d = ord_q(2)``, a divisor
``d > 1`` of ``p - 2``: for ``d <= 64`` they are the prime factors of ``2^d - 1``, factored once;
for ``d > 64``, every such ``q`` is ``1 (mod 2d)``, so the classes ``q = 1 (mod d)``,
``q = 2 (mod ord_p(2))`` and ``q = +-1 (mod 8)`` are scanned, ``2^d = 1 (mod q)`` tested, and
the survivors tested for primality. Every zero is then checked as ``2^(pq) mod pq == 4``. Up to
``10^10`` this scans 173,839 candidates, where the walk of ``q = 2 (mod ord_p(2))`` of Paper 19
tests 163,272,121.

The range ``(0, N]`` of ``n = pq`` is cut into contiguous partitions, each recorded in the
manifest with its zeros, the candidates it scanned and a SHA-256 digest; the manifest is written
again after every partition, and a run that resumes keeps the partitions whose digests still
match. The zeros and their digest do not depend on the partitions. An independent segment checks
``2^(pq) mod pq == 4`` for every semiprime below a bound, with none of the arithmetic above.

    PYTHONPATH=src python3 scripts/census_semiprime_zeros.py --bound 100000000000000 \\
        --partitions 16 --independent 100000000 --out docs/campaigns/semiprime_zeros_base2
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from array import array
from collections.abc import Sequence
from dataclasses import asdict
from fractions import Fraction
from math import isqrt
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "src"))

import ceexp  # noqa: E402
from ceexp import multiplicative_order, primes_up_to_buffer  # noqa: E402
from ceexp.residue import _is_prime_mr, _prime_factors  # noqa: E402
from fdr_sieve import HypothesisRecord, run_two_phase_sieve  # noqa: E402

SCHEMA = "ceexp.census.semiprime-zeros.v1"
FACTORED_ORDERS = 64  # 2^d - 1 is factored for d <= 64, below 2^64
PREFIX = b"ceexp:census:semiprime-zeros:v1:"

Zero = tuple[int, int, int]


def _digest(kind: str, payload: object) -> str:
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(PREFIX + kind.encode() + b":" + canonical).hexdigest()


def odd_order_primes(limit: int) -> tuple[array[int], array[int]]:
    """The odd primes ``p <= limit`` whose order of 2 is odd, and those orders."""
    primes, orders = array("Q"), array("Q")
    for p in primes_up_to_buffer(limit):
        if p > 2:
            t = multiplicative_order(2, p)
            if t % 2:
                primes.append(p)
                orders.append(t)
    return primes, orders


def _divisors(n: int) -> list[int]:
    divisors = [1]
    rest = n
    for p in sorted(_prime_factors(n)):
        e = 0
        while rest % p == 0:
            rest //= p
            e += 1
        divisors = [d * p**i for d in divisors for i in range(e + 1)]
    return sorted(divisors)


def _class(d: int, t: int, r8: int) -> tuple[int, int]:
    """The class of ``q = 1 (mod d)``, ``q = 2 (mod t)``, ``q = r8 (mod 8)`` (pairwise coprime)."""
    modulus = 8 * d * t
    c = 0
    for r, m in ((1, d), (2 % t, t), (r8, 8)):
        rest = modulus // m
        c += r * rest * pow(rest, -1, m)
    return c % modulus, modulus


def census_range(
    lo: int,
    hi: int,
    primes: Sequence[int],
    orders: Sequence[int],
    factor_cache: dict[int, list[int]],
) -> tuple[list[Zero], int]:
    """The zeros ``n = pq`` of ``g_2`` with ``lo < n <= hi`` and ``2 < p < q``, sorted by ``n``,
    and the number of candidates the scans tested. ``primes`` and ``orders`` must hold every
    odd-order prime ``p`` with ``p^2 < hi``, in increasing order."""
    zeros: list[Zero] = []
    scanned = 0
    for p, t in zip(primes, orders, strict=True):
        if p * p >= hi:
            break
        low_q, high_q = max(p, lo // p), hi // p  # q in (low_q, high_q]
        if high_q <= low_q:
            continue
        found: set[int] = set()
        for d in _divisors(p - 2)[1:]:
            if d <= FACTORED_ORDERS:
                factors = factor_cache.get(d)
                if factors is None:
                    factors = factor_cache[d] = sorted(_prime_factors((1 << d) - 1))
                found.update(q for q in factors if low_q < q <= high_q and q % t == 2 % t and q % 8 in (1, 7))
                continue
            for r8 in (1, 7):
                c, modulus = _class(d, t, r8)
                q = c if c > low_q else c + ((low_q - c) // modulus + 1) * modulus
                while q <= high_q:
                    scanned += 1
                    if pow(2, d, q) == 1:
                        found.add(q)
                    q += modulus
        for q in sorted(found):
            if _is_prime_mr(q) and pow(2, p * q, p * q) == 4:
                zeros.append((p, q, p * q))
    zeros.sort(key=lambda z: z[2])
    return zeros, scanned


def independent_zeros(bound: int) -> tuple[list[Zero], int]:
    """The zeros ``n = pq <= bound`` (``2 < p < q``) found by testing ``2^(pq) mod pq == 4`` on
    every semiprime, and the number of semiprimes tested: no order, divisor or congruence."""
    zeros: list[Zero] = []
    tested = 0
    primes = primes_up_to_buffer(bound // 3)
    for i, p in enumerate(primes):
        if p == 2:
            continue
        if p * p >= bound:
            break
        for q in primes[i + 1 :]:
            n = p * q
            if n > bound:
                break
            tested += 1
            if pow(2, n, n) == 4:
                zeros.append((p, q, n))
    zeros.sort(key=lambda z: z[2])
    return zeros, tested


def plan(bound: int, partitions: int) -> list[tuple[int, int]]:
    """``partitions`` contiguous ranges ``(lo, hi]`` covering ``(0, bound]``."""
    if bound < 1 or partitions < 1 or partitions > bound:
        raise ValueError("need 1 <= partitions <= bound")
    edges = [bound * i // partitions for i in range(partitions + 1)]
    return list(zip(edges, edges[1:]))


def partition_record(lo: int, hi: int, zeros: list[Zero], scanned: int) -> dict[str, Any]:
    body = {"lo": lo, "hi": hi, "zeros": [list(z) for z in zeros], "scanned": scanned}
    return {**body, "sha256": _digest("partition", body)}


def check_partitions(records: Sequence[dict[str, Any]], bound: int) -> None:
    """Raise ``ValueError`` unless the records cover ``(0, bound]`` in order, with no gap or
    overlap, and each digest matches its content."""
    expected_lo = 0
    for record in records:
        if record["lo"] != expected_lo or record["hi"] <= record["lo"]:
            raise ValueError(f"partition ({record['lo']}, {record['hi']}] leaves a gap or overlap")
        body = {key: record[key] for key in ("lo", "hi", "zeros", "scanned")}
        if record["sha256"] != _digest("partition", body):
            raise ValueError(f"partition ({record['lo']}, {record['hi']}] does not match its digest")
        if any(not record["lo"] < z[2] <= record["hi"] for z in record["zeros"]):
            raise ValueError(f"partition ({record['lo']}, {record['hi']}] holds a zero outside it")
        expected_lo = record["hi"]
    if expected_lo != bound:
        raise ValueError(f"the partitions stop at {expected_lo}, below {bound}")


def zeros_digest(bound: int, zeros: Sequence[Sequence[int]]) -> str:
    """The digest of the census itself, the same for any partitions."""
    return _digest("zeros", {"base": 2, "bound": bound, "zeros": [list(z) for z in zeros]})


def sieve_section(bound: int, zeros: Sequence[Sequence[int]], digest: str) -> dict[str, Any]:
    """The census through the two-phase sieve of ``scripts/fdr_sieve.py``: a proved record, the
    exhaustive enumeration, whose reference is the digest of its zeros."""
    record = HypothesisRecord(
        "P19-CENSUS-BASE2",
        f"Exactly {len(zeros)} semiprime zeros g_2(pq) = 0 with 2 < p < q and pq <= {bound}: "
        + ", ".join(f"{z[2]} = {z[0]} * {z[1]}" for z in zeros),
        Fraction(0),
        Fraction(0),
        deterministic_proof=True,
        proof_ref=f"census_semiprime_zeros.py exhaustive enumeration, zeros sha256 {digest}",
    )
    verdicts, sieve_digest = run_two_phase_sieve([record])
    return {"verdicts": [asdict(v) for v in verdicts], "sieve_sha256": sieve_digest}


def write_atomically(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(temporary, path)


def finish(manifest: dict[str, Any]) -> dict[str, Any]:
    """Fill the census, its digest, the sieve and the digest of the whole manifest."""
    bound = manifest["bound"]
    check_partitions(manifest["partitions"], bound)
    zeros = sorted((z for r in manifest["partitions"] for z in r["zeros"]), key=lambda z: z[2])
    manifest["zeros"] = zeros
    manifest["scanned"] = sum(r["scanned"] for r in manifest["partitions"])
    manifest["zeros_sha256"] = zeros_digest(bound, zeros)
    manifest["sieve"] = sieve_section(bound, zeros, manifest["zeros_sha256"])
    if manifest.get("independent"):
        segment = manifest["independent"]
        segment["agrees"] = segment["zeros"] == [z for z in zeros if z[2] <= segment["bound"]]
    # The version of ceexp that ran the census is recorded beside it, outside its digest.
    manifest.pop("sha256", None)
    manifest["sha256"] = _digest("manifest", {k: v for k, v in manifest.items() if k != "ceexp_version"})
    return manifest


def run_census(
    bound: int,
    partitions: int,
    manifest_path: Path | None = None,
    independent: int = 0,
) -> dict[str, Any]:
    """Run (or resume) the census of ``(0, bound]`` in ``partitions`` ranges; with
    ``manifest_path`` the manifest is written after every partition, and the partitions of an
    earlier run of the same plan whose digests match are kept."""
    ranges = plan(bound, partitions)
    manifest: dict[str, Any] = {"schema": SCHEMA, "base": 2, "bound": bound, "partitions": []}
    done: dict[tuple[int, int], dict[str, Any]] = {}
    if manifest_path is not None and manifest_path.is_file():
        old = json.loads(manifest_path.read_text(encoding="utf-8"))
        if old.get("schema") == SCHEMA and old.get("bound") == bound:
            for record in old.get("partitions", []):
                body = {key: record.get(key) for key in ("lo", "hi", "zeros", "scanned")}
                if record.get("sha256") == _digest("partition", body):
                    done[(record["lo"], record["hi"])] = record
            if old.get("independent", {}).get("bound") == independent:
                manifest["independent"] = old["independent"]
    primes, orders = odd_order_primes(isqrt(bound))
    cache: dict[int, list[int]] = {}
    for lo, hi in ranges:
        if (lo, hi) in done:
            manifest["partitions"].append(done[(lo, hi)])
            continue
        started = time.perf_counter()
        zeros, scanned = census_range(lo, hi, primes, orders, cache)
        manifest["partitions"].append(partition_record(lo, hi, zeros, scanned))
        print(f"({lo}, {hi}]: {len(zeros)} zeros, {scanned} candidates, {time.perf_counter() - started:.1f} s", flush=True)
        if manifest_path is not None:
            write_atomically(manifest_path, {**manifest, "complete": False})
    if independent and "independent" not in manifest:
        started = time.perf_counter()
        segment, tested = independent_zeros(independent)
        manifest["independent"] = {"bound": independent, "semiprimes": tested, "zeros": [list(z) for z in segment]}
        print(f"independent segment to {independent}: {tested} semiprimes, {time.perf_counter() - started:.1f} s", flush=True)
    manifest["complete"] = True
    manifest["ceexp_version"] = ceexp.__version__
    finish(manifest)
    if manifest_path is not None:
        write_atomically(manifest_path, manifest)
    return manifest


def render_report(manifest: dict[str, Any]) -> str:
    """The report of a complete manifest, from its content alone (no timing), so that it can be
    checked against the manifest."""
    bound, zeros = manifest["bound"], manifest["zeros"]
    lines = [
        "# Census of the semiprime zeros of g_2 (Phase 2 of #363, #448)",
        "",
        f"Every squarefree semiprime `n = pq` with `2 < p < q` and `n <= {bound:,}` with `g_2(n) = 0`, where",
        "`g_b = mu * f_b` and `f_b(n) = b^n mod n` (Paper 19, `LP26s`), found by",
        "`scripts/census_semiprime_zeros.py`, whose docstring proves the enumeration exhaustive:",
        "`g_2(pq) = 0` exactly when `2^(pq) = 4 (mod pq)`, that is when `ord_p(2)` divides `q - 2` and",
        "`ord_q(2)` divides `p - 2`, and every such `q` is enumerated by its order `d`, a divisor of",
        "`p - 2`: from the prime factors of `2^d - 1` up to `d = 64`, and by a scan of the classes",
        "`q = 1 (mod 2d)`, `q = 2 (mod ord_p(2))`, `q = +-1 (mod 8)` above.",
        "",
        f"## {len(zeros)} zeros",
        "",
        "| n | p | q | ord_p(2) | ord_q(2) |",
        "| ---: | ---: | ---: | ---: | ---: |",
    ]
    for p, q, n in zeros:
        lines.append(f"| {n:,} | {p:,} | {q:,} | {multiplicative_order(2, p):,} | {multiplicative_order(2, q):,} |")
    lines += [
        "",
        f"The census scanned {manifest['scanned']:,} candidates. Its zeros up to `10^10` are the three of",
        "Paper 19 (Theorem 4.1, an exhaustive enumeration of 163,272,121 candidates).",
        "",
        "## Partitions",
        "",
        "Contiguous ranges of `n`, each with its zeros, its candidates and the SHA-256 digest of its record:",
        "",
        "| lo < n | n <= hi | zeros | candidates | digest |",
        "| ---: | ---: | ---: | ---: | :--- |",
    ]
    for record in manifest["partitions"]:
        lines.append(
            f"| {record['lo']:,} | {record['hi']:,} | {len(record['zeros'])} | {record['scanned']:,} | `{record['sha256'][:16]}` |"
        )
    segment = manifest.get("independent")
    if segment:
        lines += [
            "",
            "## Independent segment",
            "",
            f"`2^(pq) mod pq == 4` tested on every one of the {segment['semiprimes']:,} semiprimes `pq <= {segment['bound']:,}`",
            "(`2 < p < q`), with no order, divisor or congruence: zeros "
            + ", ".join(f"{z[2]:,}" for z in segment["zeros"])
            + f"; {'the same as' if segment['agrees'] else 'NOT the same as'} the census below that bound.",
        ]
    verdict = manifest["sieve"]["verdicts"][0]
    lines += [
        "",
        "## Digests",
        "",
        f"- Zeros (the same for any partitions): `{manifest['zeros_sha256']}`",
        f"- Manifest: `{manifest['sha256']}`",
        f"- Two-phase sieve (`scripts/fdr_sieve.py`): `{verdict['hypothesis_id']}` is `{verdict['classification']}`,"
        f" sieve digest `{manifest['sieve']['sieve_sha256']}`",
        "",
        "## Reproduce",
        "",
        "```bash",
        f"PYTHONPATH=src python3 scripts/census_semiprime_zeros.py --bound {bound} --partitions"
        f" {len(manifest['partitions'])}" + (f" --independent {segment['bound']}" if segment else "") + " --out <folder>",
        "PYTHONPATH=src python3 scripts/census_semiprime_zeros.py --check --out docs/campaigns/semiprime_zeros_base2",
        "```",
        "",
    ]
    return "\n".join(lines)


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--bound", type=int, help="census of pq <= bound (not with --check)")
    parser.add_argument("--partitions", type=int, default=1)
    parser.add_argument("--independent", type=int, default=0, help="also test every semiprime up to this bound")
    parser.add_argument("--out", type=Path, help="folder of manifest.json, written after every partition")
    parser.add_argument("--check", action="store_true", help="recompute every partition of the manifest in --out")
    parser.add_argument("--render", action="store_true", help="write report.md again from the manifest in --out")
    args = parser.parse_args(argv)
    path = args.out / "manifest.json" if args.out else None
    if args.render:
        if path is None or not path.is_file():
            raise SystemExit("--render needs the manifest in --out")
        stored = json.loads(path.read_text(encoding="utf-8"))
        (args.out / "report.md").write_text(render_report(stored), encoding="utf-8")
        return
    if args.check:
        if path is None or not path.is_file():
            raise SystemExit("--check needs the manifest in --out")
        stored = json.loads(path.read_text(encoding="utf-8"))
        fresh = run_census(stored["bound"], len(stored["partitions"]), None, stored.get("independent", {}).get("bound", 0))
        # Every field, through JSON as the manifest was, but the version of ceexp that ran it.
        fresh = json.loads(json.dumps(fresh))
        if any(fresh.get(key) != stored.get(key) for key in set(fresh) | set(stored) if key != "ceexp_version"):
            raise SystemExit("the manifest does not match a fresh census")
        report = args.out / "report.md"
        if not report.is_file() or report.read_text(encoding="utf-8") != render_report(stored):
            raise SystemExit(f"{report} does not match the manifest")
        print(f"OK: {path} matches a fresh census ({len(stored['zeros'])} zeros up to {stored['bound']})")
        return
    if args.bound is None:
        parser.error("--bound is required without --check")
    manifest = run_census(args.bound, args.partitions, path, args.independent)
    if args.out is not None:
        (args.out / "report.md").write_text(render_report(manifest), encoding="utf-8")
    print(f"{len(manifest['zeros'])} zeros up to {args.bound}: {manifest['zeros']}")
    print(f"zeros sha256 {manifest['zeros_sha256']}")


if __name__ == "__main__":
    main()
