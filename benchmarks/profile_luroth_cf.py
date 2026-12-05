"""Profiling script for stdlib CF (100k digits) and GMP Luroth/CF (1M digits).

Run with stdlib only:
    PYTHONPATH=src python3 benchmarks/profile_luroth_cf.py

Run with gmpy2:
    PYTHONPATH=src uv run --no-project --with gmpy2 python3 benchmarks/profile_luroth_cf.py
"""
from __future__ import annotations

import cProfile
import gc
import io
import pstats
import resource
import sys
import time
import tracemalloc
from typing import Any

import ceexp
import ceexp.expansions as _exp


def _rss_mib() -> float:
    # On Linux, ru_maxrss is reported in KiB.
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def _profile_call(fn: Any, *args: Any, **kwargs: Any) -> tuple[Any, float, str]:
    pr = cProfile.Profile()
    t0 = time.perf_counter()
    pr.enable()
    result = fn(*args, **kwargs)
    pr.disable()
    elapsed = time.perf_counter() - t0
    buf = io.StringIO()
    ps = pstats.Stats(pr, stream=buf).sort_stats("tottime")
    ps.print_stats(15)
    return result, elapsed, buf.getvalue()


def profile_stdlib_cf_100k() -> None:
    print("=== 1. Stdlib Continued Fractions at 100,000 digits ===")
    digits = ceexp.copeland_erdos_digits(100_000)
    saved_gmpy2 = _exp.gmpy2
    try:
        _exp.gmpy2 = None
        # Breakdown: digit parsing + power of 10 vs recursive certification
        t0 = time.perf_counter()
        lo = _exp._digits_to_mpz_or_int(digits)
        t_parse = time.perf_counter() - t0
        t0 = time.perf_counter()
        d = 10 ** len(digits)
        t_pow10 = time.perf_counter() - t0
        del lo, d

        terms, elapsed, stats_txt = _profile_call(
            ceexp.certified_interval, ceexp.continued_fraction, digits
        )
        print(f"Terms certified : {len(terms)}")
        print(f"Total elapsed   : {elapsed:.3f} s")
        print(f"  parse digits  : {t_parse:.4f} s ({100.0 * t_parse / elapsed:.1f}%)")
        print(f"  10**100000    : {t_pow10:.4f} s ({100.0 * t_pow10 / elapsed:.1f}%)")
        print("cProfile top 15 by tottime:")
        print(stats_txt)
    finally:
        _exp.gmpy2 = saved_gmpy2


def profile_gmp_1m() -> None:
    if _exp.gmpy2 is None:
        print("=== 2. GMP 1,000,000-digit profile skipped (gmpy2 not installed) ===")
        return

    print("=== 2. GMP 1,000,000-digit Luroth & CF Profile ===")
    t0 = time.perf_counter()
    digits_1m = ceexp.copeland_erdos_digits(1_000_000)
    t_gen = time.perf_counter() - t0
    print(f"Generated 1,000,000 CE digits in {t_gen:.3f} s (RSS={_rss_mib():.1f} MiB)")

    # 20-term fast-path vs full prefix
    for name, fn in (("luroth", ceexp.luroth), ("continued_fraction", ceexp.continued_fraction)):
        t0 = time.perf_counter()
        t20 = ceexp.certified_interval(fn, digits_1m, max_terms=20)
        e20 = (time.perf_counter() - t0) * 1000.0
        print(f"  {name:18s} max_terms=20 : {e20:.3f} ms (got {len(t20)} terms)")

    # Full CF at 1M digits
    t0 = time.perf_counter()
    cf_full = ceexp.certified_interval(ceexp.continued_fraction, digits_1m)
    e_cf = time.perf_counter() - t0
    print(f"  continued_fraction full         : {e_cf:.3f} s ({len(cf_full)} terms)")
    del cf_full
    gc.collect()

    # Full Luroth at 1M digits with tracemalloc + RSS + cProfile
    t0 = time.perf_counter()
    lo_mpz = _exp._digits_to_mpz_or_int(digits_1m)
    t_parse = time.perf_counter() - t0
    t0 = time.perf_counter()
    d_mpz = _exp.gmpy2.mpz(10) ** len(digits_1m)
    t_pow10 = time.perf_counter() - t0
    del lo_mpz, d_mpz

    # Clean untainted wall-clock run (no tracemalloc, no cProfile)
    gc.collect()
    t0 = time.perf_counter()
    luroth_terms = ceexp.certified_interval(ceexp.luroth, digits_1m)
    e_luroth = time.perf_counter() - t0
    n_terms = len(luroth_terms)
    list_ptr_mib = sys.getsizeof(luroth_terms) / (1024 * 1024)
    # Count how many terms exceed CPython small-int cache (-5..256)
    non_cached = sum(1 for t in luroth_terms if t > 256)
    est_int_objs_mib = (non_cached * 28) / (1024 * 1024)

    # Separate tracemalloc + RSS run
    del luroth_terms
    gc.collect()
    rss_before = _rss_mib()
    tracemalloc.start()
    luroth_terms = ceexp.certified_interval(ceexp.luroth, digits_1m)
    tm_cur, tm_peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    rss_after = _rss_mib()

    print(f"\n  luroth full (unprofiled)        : {e_luroth:.3f} s ({n_terms:,} terms)")
    print(f"    parse mpz(digits, 10)         : {t_parse:.4f} s")
    print(f"    mpz(10)**1_000_000            : {t_pow10:.4f} s")
    print(f"    tracemalloc current / peak    : {tm_cur / (1024**2):.2f} MiB / {tm_peak / (1024**2):.2f} MiB")
    print(f"    RSS before / peak after       : {rss_before:.1f} MiB / {rss_after:.1f} MiB")
    print(
        f"    output list[int] footprint    : list={list_ptr_mib:.2f} MiB, "
        f"non-cached ints (>256)={non_cached:,} (~{est_int_objs_mib:.2f} MiB)"
    )

    # Isolate Python list allocation/append/extend overhead for n_terms integers
    # (1) pure list.append of n_terms ints
    t0 = time.perf_counter()
    sink: list[int] = []
    append = sink.append
    for i in range(n_terms):
        append(i & 511)
    t_list_append = time.perf_counter() - t0
    del sink

    # (2) int(mpz) conversion + chunked list.append + parent list.extend (matching recursion)
    mpz_vals = [_exp.gmpy2.mpz(t) for t in luroth_terms[:4096]]
    chunks = n_terms // 4096
    t0 = time.perf_counter()
    root_out: list[int] = []
    for _ in range(chunks):
        blk: list[int] = []
        b_app = blk.append
        for mv in mpz_vals:
            b_app(int(mv))
        root_out.extend(blk)
    t_mpz_to_int_and_list = time.perf_counter() - t0
    del root_out

    print(f"    isolated list.append({n_terms:,})          : {t_list_append:.4f} s ({100.0 * t_list_append / e_luroth:.1f}%)")
    print(
        f"    isolated int(mpz)+blk.append+extend     : {t_mpz_to_int_and_list:.4f} s "
        f"({100.0 * t_mpz_to_int_and_list / e_luroth:.1f}%)"
    )
    print(
        f"    residual pure arithmetic + recursion    : ~{max(0.0, e_luroth - t_mpz_to_int_and_list):.3f} s "
        f"(~{100.0 * max(0.0, e_luroth - t_mpz_to_int_and_list) / e_luroth:.1f}%)"
    )

    # Detailed cProfile breakdown of Luroth 1M
    del luroth_terms
    gc.collect()
    _, e_prof, stats_txt = _profile_call(ceexp.certified_interval, ceexp.luroth, digits_1m)
    print(f"\n  luroth full (under cProfile)    : {e_prof:.3f} s")
    print("cProfile top 15 by tottime:")
    print(stats_txt)


if __name__ == "__main__":
    profile_stdlib_cf_100k()
    profile_gmp_1m()
