"""Speed of the residue, root-chain, Laurent and polynomial kernels of ``ceexp-core``
(contract version 6).

Five measurements back the dispatch policy of ``ceexp.residue``,
``ceexp.experimental.rootchains``, ``ceexp.laurent`` and ``ceexp.algebraic`` and the
figures in ``docs/native/contract.md``:

* ``residue``: ``residues(n)`` (cumulative digit counts and residues of the first ``n``
  primes), ``multiplicative_order(10, p)`` and ``legendre(10, p)`` over the primes
  below a bound, and ``_is_prime_mr`` over blocks of consecutive odd integers below and
  above ``2^64``.
* ``rootchains``: ``certified_root_chain`` on the first ``n`` primes (Model B in bases 2
  and 10, and Model A) with square and cube roots, and the loop ``_run_quad_map`` of
  ``quadratic_unit_expansions(3, steps)`` for each of its five expansions.
* ``laurent``: ``_ls_mul`` and ``_ls_inv`` on the generating series of the primes
  truncated to ``n`` terms, and the formal Pierce, Engel and Lüroth trees of that
  series (80 terms).
* ``algebraic``: ``refine_root`` on ``x^d - 2`` (``d`` = 2, 5, 12) at several
  precisions, ``isolate_roots`` on the Wilkinson-type product ``prod (7x - k)``,
  ``sturm_sequence`` on dense polynomials with large coefficients, and the single
  operations that stay in Python (``pseudo_rem``, ``exact_div``,
  ``sturm_variations_at``) against their kernels called directly.
* ``thresholds``: the kernels against ``gmpy2`` only, best of seven rounds, around
  the sizes above which the ``auto`` backend keeps ``gmpy2``: root chains against
  ``m * P̄`` (root order times the mean working precision of the chain: constant in
  Model A, the mean of the first and last steps in Model B, whose precision falls
  linearly), and the polynomial evaluation loops of ``refine_root`` and
  ``isolate_roots`` against their size estimate (degree times the bits of the
  evaluation points, plus the bits of the coefficients).

Each call runs on three paths: the Rust kernel (explicit ``rust`` backend,
conversions included), the ``gmpy2`` path and the pure-Python path; every path must
return the same value. The paths run in alternation, one call each per round (or a
batch of about 50 ms for calls under 10 ms), so that a change of clock speed affects
them alike; each point is the best of three rounds (``--runs`` changes this). The
``gmpy2`` column, and the ``thresholds`` part, need ``gmpy2``. Requires ``ceexp-core``
(``maturin develop --release --locked`` in ``rust/ceexp_py``):

    PYTHONPATH=src python3 benchmarks/bench_native_algebraic.py
    PYTHONPATH=src python3 benchmarks/bench_native_algebraic.py --part thresholds
"""

from __future__ import annotations

import argparse
import platform
import random
import sys
import time
import timeit
from collections.abc import Callable
from fractions import Fraction
from typing import Any

from ceexp import _backend
from ceexp import algebraic as al
from ceexp import laurent as la
from ceexp import residue as rs
from ceexp.constant import first_primes, primes_up_to
from ceexp.experimental import rootchains as rc


def _cpu() -> str:
    try:
        with open("/proc/cpuinfo", encoding="utf-8") as cpuinfo:
            for line in cpuinfo:
                if line.startswith("model name"):
                    return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or platform.machine()


def _timer(fn: Callable[[], Any]) -> tuple[Any, float, Callable[[], float]]:
    """The value of ``fn()``, the time of that first call, and a function that times
    ``fn`` again: one call, or a batch of about 50 ms for calls under 10 ms."""
    start = time.perf_counter()
    value = fn()
    once = time.perf_counter() - start
    if once < 0.01:
        number = max(1, int(0.05 / max(once, 1e-7)))
        return value, float("inf"), lambda: timeit.timeit(fn, number=number) / number

    def single() -> float:
        start = time.perf_counter()
        fn()
        return time.perf_counter() - start

    return value, once, single


def _cell(seconds: float | None) -> str:
    if seconds is None:
        return "—"
    if seconds < 1e-3:
        return f"{seconds * 1e6:.3g} µs"
    return f"{seconds * 1e3:.3g} ms" if seconds < 1 else f"{seconds:.3g} s"


def _ratio(slow: float | None, fast: float) -> str:
    return "—" if slow is None else f"{slow / fast:.2f}×"


def _path(name: str) -> Any:
    """The backend context of a path: ``rust``, ``gmpy2`` or ``stdlib``."""
    return _backend.force_stdlib() if name == "stdlib" else _backend.force_backend(name)


def _paths(
    call: Callable[[], Any] | dict[str, Callable[[], Any]], runs: int, label: str, names: list[str]
) -> dict[str, float]:
    """Times of ``call()`` on each path of ``names``, in alternation; all must agree.
    ``call`` may also map each path to its own function."""
    best: dict[str, float] = {}
    timers: dict[str, Callable[[], float]] = {}
    reference: Any = None
    for name in names:
        with _path(name):
            value, best[name], timers[name] = _timer(call[name] if isinstance(call, dict) else call)
        if name == "rust":
            reference = value
        elif value != reference:
            raise AssertionError(f"{label}: the kernel and the {name} path disagree")
    for round_ in range(runs):
        for name in names:
            if round_ == runs - 1 and best[name] != float("inf"):
                continue  # the first call already counted as a round
            with _path(name):
                best[name] = min(best[name], timers[name]())
    return best


def _row(label: str, size: str, call: Callable[[], Any] | dict[str, Callable[[], Any]], runs: int) -> None:
    names = ["rust"] + (["gmpy2"] if _backend.HAS_GMPY2 else []) + ["stdlib"]
    best = _paths(call, runs, f"{label} ({size})", names)
    rust_time, gmpy2_time, python_time = best["rust"], best.get("gmpy2"), best["stdlib"]
    print(
        f"| {label} | {size} | {_cell(rust_time)} | {_cell(gmpy2_time)} | {_cell(python_time)} "
        f"| {_ratio(gmpy2_time, rust_time)} | {_ratio(python_time, rust_time)} |",
        flush=True,
    )


def _header(title: str) -> None:
    print(f"\n### {title}\n")
    print("| Call | Size | Rust | gmpy2 | Pure Python | gmpy2 / Rust | Python / Rust |")
    print("| :--- | :--- | ---: | ---: | ---: | ---: | ---: |")


def bench_residue(runs: int) -> None:
    _header("Residues, orders, Legendre symbols and primality (ceexp.residue)")
    for n in (1_000, 10_000, 100_000):
        _row("residues(n, 10)", f"n = {n:,}", lambda n=n: rs.residues(n, 10), runs)
    for bound in (10_000, 200_000):
        primes = [p for p in primes_up_to(bound) if p > 5]
        _row("multiplicative_order(10, p)", f"p < {bound:,}", lambda ps=primes: [rs.multiplicative_order(10, p) for p in ps], runs)
        _row("legendre(10, p)", f"p < {bound:,}", lambda ps=primes: [rs.legendre(10, p) for p in ps], runs)
    for start in (10**9 + 1, 2**61 + 1, 2**64 + 1, 2**200 + 1):
        block = range(start, start + 20_000, 2)
        _row("_is_prime_mr", f"10,000 odd n from {start.bit_length()} bits", lambda b=block: [rs._is_prime_mr(n) for n in b], runs)


# Steps of _run_quad_map for t^2 - 3t + 1 = 0: the Engel and greedy Egyptian terms grow
# like 2^k bits, the Pierce terms like 3^(k/2) bits (in pairs D_k - 1, D_k + 1), and the
# continued-fraction and Lüroth terms stay small.
QUAD_STEPS = {
    "continued_fraction": (1_000, 10_000),
    "engel": (12, 16, 18),
    "pierce": (16, 20, 24),
    "luroth": (16,),
    "greedy_egyptian": (12, 16, 18),
}


def bench_rootchains(lengths: list[int], runs: int) -> None:
    _header("Root carry chains and quadratic-unit expansions (ceexp.experimental.rootchains)")
    for n in lengths:
        values = first_primes(n)
        for base in (2, 10):
            for m in (2, 3):
                _row(
                    f"certified_root_chain(B, b = {base}, m = {m})",
                    f"{n:,} primes",
                    lambda v=values, b=base, m=m: rc.certified_root_chain(v, b, model="B", root_order=m),
                    runs,
                )
    values = first_primes(2_000)
    for m in (2, 3):
        _row(
            f"certified_root_chain(A, m = {m})",
            "2,000 primes",
            lambda m=m: rc.certified_root_chain(values, 1, model="A", root_order=m),
            runs,
        )
    # The public quadratic_unit_expansions also computes the Engel and Pierce trace
    # recurrences in Python; beyond about 12 steps the Pierce traces, whose k-th term has
    # about 1.6 * 3^k bits, take most of its time on every path.
    for mode, steps_list in QUAD_STEPS.items():
        for steps in steps_list:
            _row(
                f"_run_quad_map({mode})",
                f"C = 3, {steps:,} steps",
                lambda mode=mode, s=steps: rc._run_quad_map(mode, 3, -1, 2, 5, s),
                runs,
            )


def bench_laurent(lengths: list[int], runs: int) -> None:
    _header("Laurent-series coefficient loops and formal trees (ceexp.laurent)")
    for n in lengths:
        series = [Fraction(p) for p in first_primes(n)]
        inverse = la._ls_inv(1, series, n)[1]
        _row("_ls_mul(primes, 1/primes)", f"{n:,} terms", lambda s=series, i=inverse, n=n: la._ls_mul(1, s, -1, i, n), runs)
        _row("_ls_inv(primes)", f"{n:,} terms", lambda s=series, n=n: la._ls_inv(1, s, n), runs)
    primes = first_primes(80)
    for kind, steps in (("pierce", 4), ("engel", 4), ("luroth", 6)):
        tree = getattr(la, f"formal_{kind}_tree")
        _row(f"formal_{kind}_tree(primes)", f"80 terms, {steps} steps", lambda t=tree, s=steps: t(primes, steps=s), runs)


def _power_minus_two(degree: int) -> al.IntPolynomial:
    return al.IntPolynomial([-2] + [0] * (degree - 1) + [1])


def bench_algebraic(precisions: list[int], runs: int) -> None:
    _header("Root refinement, isolation and Sturm sequences (ceexp.algebraic)")
    for degree in (2, 5, 12):
        poly = _power_minus_two(degree)
        # Each bisection step evaluates the polynomial at a point with one more bit, so the
        # pure-Python time grows quickly with the degree: degree 12 stops at 4,096 bits.
        for bits in (b for b in precisions if degree < 12 or b <= 4_096):
            _row(
                f"refine_root(x^{degree} - 2, [1, 2])",
                f"{bits:,} bits",
                lambda p=poly, b=bits: al.refine_root(p, 1, 2, precision_bits=b),
                runs,
            )
    for count in (8, 16, 24):
        poly = al.IntPolynomial([1])
        for k in range(1, count + 1):
            poly = poly * al.IntPolynomial([-k, 7])
        _row("isolate_roots(prod (7x - k))", f"degree {count}", lambda p=poly: al.isolate_roots(p), runs)
    rng = random.Random(6)
    for degree, coeff_bits in ((10, 64), (20, 64), (20, 512), (40, 64)):
        poly = al.IntPolynomial([rng.getrandbits(coeff_bits) - (1 << (coeff_bits - 1)) for _ in range(degree)] + [1])
        _row("sturm_sequence(dense)", f"degree {degree}, {coeff_bits}-bit", lambda p=poly: al.sturm_sequence(p), runs)
    bench_single_operations(runs)


def _dense(rng: random.Random, degree: int, bits: int) -> al.IntPolynomial:
    return al.IntPolynomial([rng.getrandbits(bits) - (1 << (bits - 1)) for _ in range(degree)] + [rng.getrandbits(bits) | 1])


def bench_single_operations(runs: int) -> None:
    """The single operations that ``ceexp.algebraic`` does not forward: the Rust column
    calls the kernel directly, conversions included, as a forwarded call would."""
    _header("Single operations that stay in Python (ceexp.algebraic; Rust column: direct kernel calls)")
    with _backend.force_backend("rust"):
        native = _backend.native()
    rng = random.Random(5)
    for bits, deg_a, deg_b in ((64, 12, 11), (64, 40, 39), (512, 12, 11), (512, 40, 20), (4_096, 12, 11)):
        a, b = _dense(rng, deg_a, bits), _dense(rng, deg_b, bits)
        product = _dense(rng, deg_a - deg_b, bits) * b
        size = f"degrees {deg_a} and {deg_b}, {bits:,}-bit"
        _row(
            "IntPolynomial.pseudo_rem",
            size,
            {
                "rust": lambda a=a, b=b: al.IntPolynomial(native.poly_pseudo_rem(a.coeffs, b.coeffs, True)),
                "gmpy2": lambda a=a, b=b: a.pseudo_rem(b),
                "stdlib": lambda a=a, b=b: a.pseudo_rem(b),
            },
            runs,
        )
        _row(
            "IntPolynomial.exact_div",
            size,
            {
                "rust": lambda p=product, b=b: al.IntPolynomial(native.poly_exact_div(p.coeffs, b.coeffs)),
                "gmpy2": lambda p=product, b=b: p.exact_div(b),
                "stdlib": lambda p=product, b=b: p.exact_div(b),
            },
            runs,
        )
    for degree, point_bits in ((5, 64), (12, 64), (12, 4_096), (20, 512)):
        seq = al.sturm_sequence(_dense(rng, degree, 64))
        x = Fraction((1 << (point_bits - 1)) + rng.getrandbits(point_bits - 2), (1 << (point_bits - 1)) + 1)
        _row(
            "sturm_variations_at",
            f"degree {degree} (64-bit), {point_bits:,}-bit point",
            {
                "rust": lambda s=seq, x=x: native.sturm_variations([p.coeffs for p in s], (x.numerator, x.denominator)),
                "gmpy2": lambda s=seq, x=x: al.sturm_variations_at(s, x),
                "stdlib": lambda s=seq, x=x: al.sturm_variations_at(s, x),
            },
            runs,
        )


def _model_b_precision(n: int, base: int, guard: int) -> int:
    """The largest working precision of a Model B chain of ``n`` values, as
    ``certified_root_chain`` computes it."""
    if base & (base - 1) == 0:
        return (n - 1) * (base.bit_length() - 1) + guard
    return ((n - 1) * (base**64).bit_length() + 63) // 64 + guard


def _threshold_row(label: str, size: str, call: Callable[[], Any]) -> None:
    best = _paths(call, 7, f"{label} ({size})", ["rust", "gmpy2"])
    print(
        f"| {label} | {size} | {_cell(best['rust'])} | {_cell(best['gmpy2'])} "
        f"| {_ratio(best['gmpy2'], best['rust'])} |",
        flush=True,
    )


def _threshold_header(title: str) -> None:
    print(f"\n### {title}\n")
    print("| Call | Size | Rust | gmpy2 | gmpy2 / Rust |")
    print("| :--- | :--- | ---: | ---: | ---: |")


def bench_thresholds() -> None:
    if not _backend.HAS_GMPY2:
        print("\nThe thresholds compare the kernels with gmpy2, which is not installed.")
        return
    _root_chain_thresholds()
    _evaluation_thresholds()
    _isolation_thresholds()


def _root_chain_thresholds() -> None:
    _threshold_header("Root chains around the thresholds: m · P̄, P̄ the mean working precision")
    guard = 96
    for m in (2, 3, 4, 5, 7, 8):
        # Square roots (m a power of two) are measured from 2^12 to 2^15, Newton's
        # iteration (other m) from 2^9 to 2^12.
        sizes = (1 << 12, 1 << 13, 1 << 14, 1 << 15) if m & (m - 1) == 0 else (1 << 9, 1 << 10, 1 << 11, 1 << 12)
        for size in sizes:
            # Model B falls linearly from P_0 to the guard, so P̄ = size / m when
            # P_0 = 2 size / m - guard; the longest chain whose P_0 does not exceed that.
            first_target = 2 * size // m - guard
            for base in (2, 10):
                n = 2
                if _model_b_precision(n, base, guard) > first_target:
                    continue
                while _model_b_precision(n + 1, base, guard) <= first_target:
                    n += 1
                values = first_primes(n)
                twice = m * (_model_b_precision(n, base, guard) + guard)
                _threshold_row(
                    f"certified_root_chain(B, b = {base}, m = {m})",
                    f"{n:,} primes, m·P̄ = {twice // 2:,}{'.5' if twice % 2 else ''}",
                    lambda v=values, b=base, m=m: rc.certified_root_chain(v, b, model="B", root_order=m),
                )
            precision = size // m
            if precision >= 128:
                values = first_primes(2_000)
                _threshold_row(
                    f"certified_root_chain(A, m = {m})",
                    f"2,000 primes, m·P̄ = {m * precision:,}",
                    lambda v=values, g=precision, m=m: rc.certified_root_chain(v, 1, model="A", guard_bits=g, root_order=m),
                )


def _evaluation_thresholds() -> None:
    _threshold_header("Polynomial evaluation loops around the threshold: size estimate in bits")
    for degree in (2, 5, 12):
        poly = _power_minus_two(degree)
        for size in (1 << 12, 1 << 13, 1 << 14, 1 << 15, 1 << 16, 1 << 17):
            bits = (size - 2) // degree - 1  # the estimate is degree * (1 + bits) + 2
            _threshold_row(
                f"refine_root(x^{degree} - 2, [1, 2])",
                f"{bits:,} bits, estimate {degree * (1 + bits) + 2:,}",
                lambda p=poly, b=bits: al.refine_root(p, 1, 2, precision_bits=b),
            )
    _isolation_thresholds()


def _isolation_thresholds() -> None:
    _threshold_header("Root isolation around the threshold: size estimate in bits")
    # Eight roots k / a, 1 / a apart: the bisection goes about log2(a) levels deep for each.
    # The size estimate is that of isolate_roots, from the integer Cauchy bounds of the
    # square-free part: 8 * 64 + the bits of its largest coefficient, about 8 log2(a).
    for exponent in (64, 256, 1_024, 1_982, 1_986, 3_982):
        a = (1 << exponent) + 1
        poly = al.IntPolynomial([1])
        for k in range(1, 9):
            poly = poly * al.IntPolynomial([-k, a])
        p_sf = poly.square_free_part()
        estimate = p_sf.degree * 64 + max(abs(c).bit_length() for c in p_sf.coeffs)
        _threshold_row(
            "isolate_roots(prod (a x - k), k = 1..8)",
            f"a = 2^{exponent:,} + 1, estimate {estimate:,}",
            lambda p=poly: al.isolate_roots(p),
        )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--part", choices=("all", "residue", "rootchains", "laurent", "algebraic", "thresholds"), default="all"
    )
    parser.add_argument("--chain-lengths", type=int, nargs="+", default=[100, 1_000, 4_096])
    parser.add_argument("--series-lengths", type=int, nargs="+", default=[50, 200, 800])
    parser.add_argument("--precisions", type=int, nargs="+", default=[128, 1_024, 4_096, 16_384])
    parser.add_argument("--runs", type=int, default=3)
    args = parser.parse_args()
    with _backend.force_backend("rust"):
        native = _backend.native()
    if native is None:
        print(f"ceexp-core is not available: {_backend.RUST_UNAVAILABLE_REASON}", file=sys.stderr)
        return 1
    gmpy2_version = _backend.gmpy2.version() if _backend.gmpy2 is not None else "not installed"
    print(
        f"CPU: {_cpu()}; {platform.system()}; CPython {platform.python_version()}; "
        f"ceexp-core {native.__version__}; gmpy2 {gmpy2_version}"
    )
    if args.part in ("all", "residue"):
        bench_residue(args.runs)
    if args.part in ("all", "rootchains"):
        bench_rootchains(args.chain_lengths, args.runs)
    if args.part in ("all", "laurent"):
        bench_laurent(args.series_lengths, args.runs)
    if args.part in ("all", "algebraic"):
        bench_algebraic(args.precisions, args.runs)
    if args.part == "thresholds":
        bench_thresholds()
    return 0


if __name__ == "__main__":
    sys.exit(main())
