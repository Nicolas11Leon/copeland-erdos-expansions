"""Time and memory of the codecs of ``.ceexp`` v3 bodies, with the bridge of ``ceexp-core`` and without (B3.1 part 2, #356).

The terms are those of ``certify_expansion(expansion, digits, max_terms=...)`` on the first
``digits`` decimal digits of the Copeland–Erdős constant; the codec is the one that
``to_ceexp`` chooses for them. The columns alternate in one process for ``--rounds``
rounds, each round in one order and the next in the other, and each keeps its best time
(protocol A5.2). All of them must write the same bytes and read back the same terms.

By default the script times ``_encode_ceexp_terms`` and ``_decode_ceexp_terms`` for each
expansion and size, in three columns:
- ``pure Python``: the codecs of ``ceexp.certificate`` under ``force_stdlib()``, the only
  ones before contract version 13 and the ones that run without ``ceexp-core``;
- ``bridge``: ``encode_ceexp_terms`` and ``decode_ceexp_terms`` (contract version 13) under
  the Rust backend;
- ``bridge, control``: the same again, a control of the noise.

``--containers`` times instead the calls of the public API on one certificate:
``to_ceexp`` and ``from_ceexp`` with one body and with one body per block of
``--block-sizes``, then ``CeexpReader.verify_block`` and ``verify_ceexp_block`` on
``--samples`` blocks drawn at random, each block keeping its best time over the rounds
(the loop of ``bench_ceexp_block_latency.py``). Those calls also use the other kernels of
``ceexp-core``, such as the digest text of contract version 12, so a fourth column
isolates the codecs: ``qa``, the Rust backend with the pure-Python codecs, the path of the
Rust backend before contract version 13.

``--rss`` measures memory, each call in a fresh process: ``_encode_ceexp_terms`` and
``_decode_ceexp_terms`` in pure Python and with the bridge, and ``to_ceexp`` and
``from_ceexp`` in the columns of ``--containers``. Each process resets its peak resident
set (``/proc/self/clear_refs``, Linux only), runs the call and reports how far the peak
rose above the resident set before the call.

``--containers`` and ``--rss`` take their certificate, and its container, from a pickle
that ``--cache`` names, written on the first run. Requires ``ceexp-core``.

    PYTHONPATH=src python3 benchmarks/bench_ceexp_codec.py --digits 10000 100000 1000000
    PYTHONPATH=src python3 benchmarks/bench_ceexp_codec.py --expansion continued_fraction \\
        --digits 10500000 --max-terms 10000000 --rounds 5 --cache /dev/shm/cf1e7.pickle
    PYTHONPATH=src python3 benchmarks/bench_ceexp_codec.py --expansion continued_fraction \\
        --digits 10500000 --max-terms 10000000 --rounds 3 --containers --cache /dev/shm/cf1e7.pickle
    PYTHONPATH=src python3 benchmarks/bench_ceexp_codec.py --expansion continued_fraction \\
        --digits 10500000 --max-terms 10000000 --rss --cache /dev/shm/cf1e7.pickle
"""

from __future__ import annotations

import argparse
import gc
import json
import os
import pickle
import platform
import random
import subprocess
import sys
import time
from collections.abc import Callable, Iterator
from contextlib import AbstractContextManager, contextmanager
from pathlib import Path
from typing import Any

import ceexp
from ceexp import _backend, certificate
from ceexp.certificate import _select_ceexp_codec

ENCODE = certificate._encode_ceexp_terms
DECODE = certificate._decode_ceexp_terms


@contextmanager
def python_codecs() -> Iterator[None]:
    """The Rust backend with the pure-Python codecs: the path of qa before contract version 13."""

    def encode(terms: Any, codec: str) -> bytes:
        with _backend.force_stdlib():
            return ENCODE(terms, codec)

    def decode(body: Any, count: int, codec: str) -> list[int]:
        with _backend.force_stdlib():
            return DECODE(body, count, codec)

    with _backend.force_backend("rust"):
        certificate._encode_ceexp_terms, certificate._decode_ceexp_terms = encode, decode
        try:
            yield
        finally:
            certificate._encode_ceexp_terms, certificate._decode_ceexp_terms = ENCODE, DECODE


Columns = dict[str, Callable[[], AbstractContextManager[Any]]]
CODEC_COLUMNS: Columns = {
    "pure Python": _backend.force_stdlib,
    "bridge": lambda: _backend.force_backend("rust"),
    "bridge, control": lambda: _backend.force_backend("rust"),
}
CONTAINER_COLUMNS: Columns = {
    "pure Python": _backend.force_stdlib,
    "qa": python_codecs,
    "bridge": lambda: _backend.force_backend("rust"),
    "bridge, control": lambda: _backend.force_backend("rust"),
}


def certify(expansion: str, digits: int, max_terms: int | None) -> ceexp.ExpansionCertificate:
    with _backend.force_backend("rust"):
        return ceexp.certify_expansion(expansion, ceexp.copeland_erdos_digits(digits), max_terms=max_terms)


def cached(cache: str, expansion: str, digits: int, max_terms: int | None) -> tuple[Any, bytes]:
    """The certificate and its container from the pickle ``cache``, written on the first run."""
    if not os.path.exists(cache):
        cert = certify(expansion, digits, max_terms)
        with open(cache, "wb") as handle:
            pickle.dump((cert, ceexp.to_ceexp(cert)), handle, protocol=pickle.HIGHEST_PROTOCOL)
    with open(cache, "rb") as handle:
        cert, payload = pickle.load(handle)
    if cert.algorithm != expansion:
        raise SystemExit(f"{cache} holds a {cert.algorithm} certificate, not {expansion}")
    return cert, payload


def alternated(columns: Columns, rounds: int) -> Iterator[str]:
    """The columns of each round, in one order and then in the other."""
    names = list(columns)
    for round_ in range(rounds):
        yield from names if round_ % 2 == 0 else names[::-1]


def time_codecs(terms: tuple[int, ...], codec: str, rounds: int) -> tuple[dict[tuple[str, str], float], int]:
    """The best time of each operation and column, and the length of the body."""
    best = {(op, name): float("inf") for op in ("encode", "decode") for name in CODEC_COLUMNS}
    expected = list(terms)
    reference: bytes | None = None
    for name in alternated(CODEC_COLUMNS, rounds):
        with CODEC_COLUMNS[name]():
            start = time.perf_counter()
            body = ENCODE(terms, codec)
            middle = time.perf_counter()
            decoded = DECODE(body, len(terms), codec)
            end = time.perf_counter()
        best["encode", name] = min(best["encode", name], middle - start)
        best["decode", name] = min(best["decode", name], end - middle)
        if reference is None:
            reference = body
        if body != reference or decoded != expected:
            raise SystemExit(f"{name} differs from the reference ({codec}, {len(terms):,} terms)")
        del body, decoded
    assert reference is not None
    return best, len(reference)


def codecs(args: argparse.Namespace) -> None:
    if args.cache and (len(args.expansion) > 1 or len(args.digits) > 1):
        raise SystemExit("--cache holds one certificate: give one expansion and one size")
    rows: list[tuple[str, int, int, str, int, dict[tuple[str, str], float]]] = []
    for expansion in args.expansion:
        for digits in args.digits:
            if args.cache:
                terms = cached(args.cache, expansion, digits, args.max_terms)[0].terms
            else:
                terms = certify(expansion, digits, args.max_terms).terms
            codec = _select_ceexp_codec(expansion, terms)
            best, size = time_codecs(terms, codec, args.rounds)
            rows.append((expansion, digits, len(terms), codec, size, best))
    python, bridge, _ = CODEC_COLUMNS
    for op in ("encode", "decode"):
        print(f"\n`_{op}_ceexp_terms`\n")
        print(f"| expansion | digits | terms | codec | body (bytes) | {python} (ms) | {bridge} (ms) | speed-up | control |")
        print("| :--- | ---: | ---: | :--- | ---: | ---: | ---: | ---: | ---: |")
        for expansion, digits, count, codec, size, best in rows:
            t_py, t_br, t_ctl = (best[op, name] * 1e3 for name in CODEC_COLUMNS)
            print(f"| `{expansion}` | {digits:,} | {count:,} | `{codec}` | {size:,} | {t_py:.3f} | {t_br:.3f} | "
                  f"{t_py / t_br:.2f}× | {t_ctl / t_br:.3f} |")


def containers(args: argparse.Namespace) -> None:
    if args.cache is None or len(args.expansion) > 1 or len(args.digits) > 1:
        raise SystemExit("--containers needs --cache, one expansion and one size")
    cert, _ = cached(args.cache, args.expansion[0], args.digits[0], args.max_terms)
    print(f"`{cert.algorithm}`, {len(cert.terms):,} terms; times in s\n")
    print("| call | blocks | pure Python | qa | bridge | speed-up over qa | over pure Python | control |")
    print("| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for block_size in (None, *args.block_sizes):
        kwargs = {} if block_size is None else {"block_size": block_size}
        best = {(op, name): float("inf") for op in ("to_ceexp", "from_ceexp") for name in CONTAINER_COLUMNS}
        reference: bytes | None = None
        for name in alternated(CONTAINER_COLUMNS, args.rounds):
            with CONTAINER_COLUMNS[name]():
                start = time.perf_counter()
                blob = ceexp.to_ceexp(cert, **kwargs)
                middle = time.perf_counter()
                back = ceexp.from_ceexp(blob)
                end = time.perf_counter()
            best["to_ceexp", name] = min(best["to_ceexp", name], middle - start)
            best["from_ceexp", name] = min(best["from_ceexp", name], end - middle)
            reference = blob if reference is None else reference
            if blob != reference or back != cert:
                raise SystemExit(f"{name} differs from the reference (block size {block_size})")
            del blob, back
        blocks = "1" if block_size is None else f"{-(-len(cert.terms) // block_size):,} of {block_size:,} terms"
        for op in ("to_ceexp", "from_ceexp"):
            t_py, t_qa, t_br, t_ctl = (best[op, name] for name in CONTAINER_COLUMNS)
            print(f"| `{op}` | {blocks} | {t_py:.2f} | {t_qa:.2f} | {t_br:.2f} | {t_qa / t_br:.2f}× | "
                  f"{t_py / t_br:.2f}× | {t_ctl / t_br:.3f} |")

    rng = random.Random(args.seed)
    print(f"\nLatency of one block in ms, {args.samples} blocks drawn at random, best of {args.rounds} rounds per block\n")
    print("| call | block size | column | p50 | p95 | max |")
    print("| :--- | ---: | :--- | ---: | ---: | ---: |")
    for block_size in args.block_sizes:
        with _backend.force_backend("rust"):
            blob = ceexp.to_ceexp(cert, block_size=block_size)
        reader = ceexp.CeexpReader(blob)
        root = reader.merkle_root_sha256
        indices = [rng.randrange(reader.block_count) for _ in range(args.samples)]
        calls: dict[str, Callable[[int], Any]] = {
            "`CeexpReader.verify_block`": reader.verify_block,
            "`verify_ceexp_block`": lambda i: ceexp.verify_ceexp_block(blob, i, expected_merkle_root=root),
        }
        best_ms = {(call, name): [float("inf")] * len(indices) for call in calls for name in CONTAINER_COLUMNS}
        for name in alternated(CONTAINER_COLUMNS, args.rounds):
            with CONTAINER_COLUMNS[name]():
                for j, index in enumerate(indices):
                    for call, verify in calls.items():
                        start = time.perf_counter()
                        result = verify(index)
                        elapsed = (time.perf_counter() - start) * 1e3
                        if not result.ok:
                            raise SystemExit(f"{call} of block {index} failed under {name}: {result.detail}")
                        slot = best_ms[call, name]
                        slot[j] = min(slot[j], elapsed)
        for call in calls:
            for name in CONTAINER_COLUMNS:
                times = sorted(best_ms[call, name])
                p50 = times[len(times) // 2]
                p95 = times[min(len(times) - 1, round(0.95 * (len(times) - 1)))]
                print(f"| {call} | {block_size:,} | {name} | {p50:.2f} | {p95:.2f} | {times[-1]:.2f} |")


def _status_kib(field: str) -> int:
    for line in Path("/proc/self/status").read_text().splitlines():
        if line.startswith(field + ":"):
            return int(line.split()[1])
    raise RuntimeError(f"{field} is not in /proc/self/status")


RSS_CALLS = {
    "_encode_ceexp_terms": ("pure Python", "bridge"),
    "_decode_ceexp_terms": ("pure Python", "bridge"),
    "to_ceexp": ("pure Python", "qa", "bridge"),
    "from_ceexp": ("pure Python", "qa", "bridge"),
}


def rss_child(call: str, column: str, cache: str) -> None:
    """One call in this process: the rise of the peak resident set above the set before it."""
    with open(cache, "rb") as handle:
        cert, payload = pickle.load(handle)
    codec = _select_ceexp_codec(cert.algorithm, cert.terms)
    body = ENCODE(cert.terms, codec) if call == "_decode_ceexp_terms" else b""
    gc.collect()
    with CONTAINER_COLUMNS[column]():
        Path("/proc/self/clear_refs").write_text("5")  # the peak resident set restarts here
        before = _status_kib("VmRSS")
        start = time.perf_counter()
        if call == "_encode_ceexp_terms":
            result: Any = ENCODE(cert.terms, codec)
            ok = bool(result)
        elif call == "_decode_ceexp_terms":
            result = DECODE(body, len(cert.terms), codec)
            ok = len(result) == len(cert.terms)
        elif call == "to_ceexp":
            result = ceexp.to_ceexp(cert)
            ok = result == payload
        else:
            result = ceexp.from_ceexp(payload)
            ok = result == cert
        elapsed = time.perf_counter() - start
        peak = _status_kib("VmHWM")
    print(json.dumps({"ok": ok, "before_kib": before, "peak_kib": peak, "seconds": elapsed}))


def rss(args: argparse.Namespace) -> None:
    if args.cache is None or len(args.expansion) > 1 or len(args.digits) > 1:
        raise SystemExit("--rss needs --cache, one expansion and one size")
    cert, payload = cached(args.cache, args.expansion[0], args.digits[0], args.max_terms)
    print(f"`{cert.algorithm}`, {len(cert.terms):,} terms, container of {len(payload):,} bytes; "
          f"median of {args.runs} fresh processes per cell\n")
    print("| call | column | rise of the peak resident set (MiB) | time (s) |")
    print("| :--- | :--- | ---: | ---: |")
    for call, columns in RSS_CALLS.items():
        for column in columns:
            rises, seconds = [], []
            for _ in range(args.runs):
                done = subprocess.run(
                    [sys.executable, __file__, "--rss-child", call, column, args.cache],
                    capture_output=True, text=True, check=True,
                )
                run = json.loads(done.stdout)
                if not run["ok"]:
                    raise SystemExit(f"{call} under {column} returned another result")
                rises.append((run["peak_kib"] - run["before_kib"]) / 1024)
                seconds.append(run["seconds"])
            rise, elapsed = sorted(rises)[len(rises) // 2], sorted(seconds)[len(seconds) // 2]
            print(f"| `{call}` | {column} | {rise:.1f} | {elapsed:.2f} |")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--digits", type=int, nargs="+", default=[10_000, 100_000, 1_000_000])
    parser.add_argument("--expansion", nargs="+", default=["continued_fraction", "luroth", "engel"])
    parser.add_argument("--max-terms", type=int, default=None)
    parser.add_argument("--rounds", type=int, default=11)
    parser.add_argument("--cache", help="pickle of one certificate and its container")
    parser.add_argument("--containers", action="store_true", help="time to_ceexp, from_ceexp and one block")
    parser.add_argument("--block-sizes", type=int, nargs="+", default=[50_000, 100_000])
    parser.add_argument("--samples", type=int, default=64, help="blocks drawn at random for --containers")
    parser.add_argument("--seed", type=int, default=20261219)
    parser.add_argument("--rss", action="store_true", help="measure the peak memory of each call")
    parser.add_argument("--runs", type=int, default=3, help="fresh processes per cell of --rss")
    parser.add_argument("--rss-child", nargs=3, metavar=("CALL", "COLUMN", "CACHE"), help=argparse.SUPPRESS)
    args = parser.parse_args()
    if not _backend.HAS_RUST:
        raise SystemExit("ceexp-core is not installed")
    if args.rss_child:
        rss_child(*args.rss_child)
        return
    print(f"ceexp {ceexp.__version__}, Python {platform.python_version()}, {platform.machine()}")
    if args.rss:
        rss(args)
        return
    print(f"Best of {args.rounds} rounds in alternation\n")
    if args.containers:
        containers(args)
    else:
        codecs(args)


if __name__ == "__main__":
    main()
