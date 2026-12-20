"""Phase 2 harness of the certified-integration spike (B4.3, #361).

It provides the data for deciding whether the two directions of the spike graduate to a
public API (phase gate G-E4).

``quad``
    The four integrals of the ``tanh-sinh`` spike on [0, 1] (``4 / (1 + x^2)``, ``e^x``,
    ``1 / sqrt(x)`` and ``ln x``), at the two working precisions of the spike, 128 and 256
    bits. The tools are:

    - mpmath ``quad``: ``tanh-sinh`` with a heuristic error estimate;
    - python-flint ``acb.integral``: Arb's rigorous Gauss-Legendre with bisection;
    - SciPy ``quad``: QUADPACK in float64.

    The ``Ball`` quadrature of the spike runs separately:
    ``cargo run --release -p ceexp_core --example bench_quadrature_spike``.

``qmc``
    The six integrand families of Genz (1984), in dimensions 2 to 32, with 2^10 to 2^16
    points. The point sets are:

    - the Kronecker sequence quantized by root remainder-and-carry chains (Paper 9,
      ``b = 1``), deterministic and with random shifts;
    - Halton, unscrambled and scrambled;
    - scrambled Sobol';
    - pseudo-random Monte Carlo.

``quad`` needs mpmath, python-flint and SciPy; ``qmc`` needs numpy, SciPy and mpmath
(``pip install numpy scipy mpmath python-flint``). The
functions that define the integrands, their parameters, their exact integrals and the
Kronecker points need only the standard library and mpmath, so that
``tests/test_integration_harness.py`` runs without numpy.

    PYTHONPATH=src python benchmarks/bench_integration_harness.py quad
    PYTHONPATH=src python benchmarks/bench_integration_harness.py qmc
"""

from __future__ import annotations

import argparse
from collections.abc import Callable, Sequence
import math
from pathlib import Path
import platform
import random
import sys
import time
from typing import Any

import ceexp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bench_qmc_rootchains import _validate_root_chain_inputs  # noqa: E402

SEED = 20261220
DIMENSIONS = (2, 4, 8, 16, 32)
LOG2_SIZES = (10, 12, 14, 16)
REPLICATES = 16
Q_BITS = 53

# ||a||_1 of each family, the same in every dimension. Genz (1984) sets the difficulty of a
# family by ||a||_1; these values are this harness's own.
DIFFICULTY = {
    "oscillatory": 4.5,
    "product_peak": 7.5,
    "corner_peak": 2.0,
    "gaussian": 7.0,
    "continuous": 20.0,
    "discontinuous": 4.5,
}
FAMILIES = tuple(DIFFICULTY)


def genz_parameters(family: str, dim: int, seed: int = SEED) -> tuple[list[float], list[float]]:
    """The shape ``a`` and the shift ``u`` of ``family`` in ``dim`` dimensions.

    Each ``u_i`` is uniform on [0, 1). ``a`` has uniform entries on (0, 1], scaled to
    ``||a||_1 = DIFFICULTY[family]``. In the oscillatory family, ``u_1`` makes the phase
    ``2 pi u_1 + ||a||_1 / 2`` a multiple of ``2 pi``, so that the integral equals its
    amplitude: a random ``u_1`` can bring the integral arbitrarily close to zero, where a
    relative error means nothing.
    """
    if family not in DIFFICULTY:
        raise ValueError(f"unknown Genz family {family!r}")
    if type(dim) is not int or dim < 2:
        raise ValueError(f"dim must be an int >= 2, got {dim!r}")
    rng = random.Random(f"{seed}:{family}:{dim}")
    raw = [1.0 - rng.random() for _ in range(dim)]
    total = math.fsum(raw)
    a = [DIFFICULTY[family] * r / total for r in raw]
    u = [rng.random() for _ in range(dim)]
    if family == "oscillatory":
        u[0] = (-math.fsum(a) / (4.0 * math.pi)) % 1.0
    return a, u


def genz_value(family: str, x: Sequence[float], a: Sequence[float], u: Sequence[float]) -> float:
    """``f(x)`` for one point ``x`` of the unit cube."""
    if family == "oscillatory":
        return math.cos(2.0 * math.pi * u[0] + math.fsum(ai * xi for ai, xi in zip(a, x)))
    if family == "product_peak":
        value = 1.0
        for ai, xi, ui in zip(a, x, u):
            value /= ai**-2 + (xi - ui) ** 2
        return value
    if family == "corner_peak":
        return (1.0 + math.fsum(ai * xi for ai, xi in zip(a, x))) ** (-(len(x) + 1))
    if family == "gaussian":
        return math.exp(-math.fsum((ai * (xi - ui)) ** 2 for ai, xi, ui in zip(a, x, u)))
    if family == "continuous":
        return math.exp(-math.fsum(ai * abs(xi - ui) for ai, xi, ui in zip(a, x, u)))
    if family == "discontinuous":
        if x[0] > u[0] or x[1] > u[1]:
            return 0.0
        return math.exp(math.fsum(ai * xi for ai, xi in zip(a, x)))
    raise ValueError(f"unknown Genz family {family!r}")


def genz_values(family: str, points: Any, a: Sequence[float], u: Sequence[float]) -> Any:
    """[`genz_value`] on the rows of the numpy array ``points``, of shape ``(n, dim)``."""
    import numpy as np

    av = np.asarray(a, dtype=float)
    uv = np.asarray(u, dtype=float)
    if family == "oscillatory":
        return np.cos(2.0 * np.pi * uv[0] + points @ av)
    if family == "product_peak":
        return np.prod(1.0 / (av**-2 + (points - uv) ** 2), axis=1)
    if family == "corner_peak":
        return (1.0 + points @ av) ** (-(points.shape[1] + 1))
    if family == "gaussian":
        return np.exp(-(((points - uv) * av) ** 2).sum(axis=1))
    if family == "continuous":
        return np.exp(-(np.abs(points - uv) @ av))
    if family == "discontinuous":
        inside = (points[:, 0] <= uv[0]) & (points[:, 1] <= uv[1])
        return np.where(inside, np.exp(points @ av), 0.0)
    raise ValueError(f"unknown Genz family {family!r}")


def genz_exact(family: str, a: Sequence[float], u: Sequence[float], dps: int = 40) -> float:
    """The integral of ``family`` over the unit cube, in closed form, evaluated with mpmath.

    The corner peak has no product form. It uses
    ``(1 + s)^-(d+1) = (1/d!) int_0^inf t^d e^-t e^(-t s) dt``, which turns its integral into
    ``(1/d!) int_0^inf t^d e^-t prod_j (1 - e^(-a_j t)) / (a_j t) dt``.
    """
    import mpmath

    ctx = mpmath.MPContext()
    ctx.dps = dps
    av = [ctx.mpf(x) for x in a]
    uv = [ctx.mpf(x) for x in u]
    dim = len(av)
    if family == "oscillatory":
        amplitude = ctx.fprod((ctx.expj(ai) - 1) / ctx.mpc(0, ai) for ai in av)
        return float(ctx.re(ctx.expjpi(2 * uv[0]) * amplitude))
    if family == "product_peak":
        return float(
            ctx.fprod(ai * (ctx.atan(ai * (1 - ui)) + ctx.atan(ai * ui)) for ai, ui in zip(av, uv))
        )
    if family == "corner_peak":

        def integrand(t: Any) -> Any:
            if t == 0:
                return ctx.zero
            factors = ctx.fprod(-ctx.expm1(-ai * t) / (ai * t) for ai in av)
            return t**dim * ctx.exp(-t) * factors

        total = ctx.quad(integrand, [0, ctx.inf])
        return float(total / ctx.factorial(dim))
    if family == "gaussian":
        return float(
            ctx.fprod(
                ctx.sqrt(ctx.pi) / (2 * ai) * (ctx.erf(ai * (1 - ui)) + ctx.erf(ai * ui))
                for ai, ui in zip(av, uv)
            )
        )
    if family == "continuous":
        return float(
            ctx.fprod((2 - ctx.exp(-ai * ui) - ctx.exp(-ai * (1 - ui))) / ai for ai, ui in zip(av, uv))
        )
    if family == "discontinuous":
        value = ctx.expm1(av[0] * uv[0]) / av[0] * (ctx.expm1(av[1] * uv[1]) / av[1])
        for ai in av[2:]:
            value *= ctx.expm1(ai) / ai
        return float(value)
    raise ValueError(f"unknown Genz family {family!r}")


def kronecker_rootchain(
    dim: int, n: int, radicands: Sequence[int], q_bits: int = Q_BITS
) -> list[list[float]]:
    """The coordinates of the Kronecker points ``({k sqrt(p_1)}, ..., {k sqrt(p_d)})``, ``k = 1..n``.

    Returns one list per dimension. Each coordinate is ``(isqrt(k^2 p Q^2) mod Q) / Q`` with
    ``Q = 2^q_bits``: Paper 9's root remainder-and-carry chain with ``b = 1``, which is
    ``floor(Q {k sqrt(p)}) / Q`` computed exactly in integers. With ``q_bits <= 53`` every
    coordinate is an exact float.
    """
    if type(q_bits) is not int or not 1 <= q_bits <= 53:
        raise ValueError(f"q_bits must be an int from 1 to 53, got {q_bits!r}")
    scale = 1 << q_bits
    _validate_root_chain_inputs(dim, n, radicands, scale)
    scale_sq = scale * scale
    inv = 1.0 / scale
    columns: list[list[float]] = []
    for p in radicands[:dim]:
        pq2 = p * scale_sq
        columns.append([(math.isqrt(k * k * pq2) % scale) * inv for k in range(1, n + 1)])
    return columns


def relative_rmse(estimates: Sequence[float], exact: float) -> float:
    """``sqrt(mean((Q_r - I)^2)) / |I|`` over the estimates ``Q_r``."""
    if not estimates:
        raise ValueError("no estimates")
    if exact == 0.0:
        raise ValueError("relative error of a zero integral")
    return math.sqrt(math.fsum((q - exact) ** 2 for q in estimates) / len(estimates)) / abs(exact)


def _best_time(fn: Callable[[], object], rounds: int) -> tuple[float, object]:
    best = math.inf
    value: object = None
    for _ in range(rounds):
        start = time.perf_counter()
        value = fn()
        best = min(best, time.perf_counter() - start)
    return best, value


def _cpu_model() -> str:
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or platform.machine()


def _environment() -> str:
    import mpmath

    parts = [
        f"Python {platform.python_version()}",
        f"mpmath {mpmath.__version__} (backend {mpmath.libmp.BACKEND})",
    ]
    for name in ("numpy", "scipy", "flint"):
        try:
            module = __import__(name)
        except ImportError:
            continue
        label = "python-flint" if name == "flint" else name
        parts.append(f"{label} {module.__version__}")
    load = ""
    try:
        load = Path("/proc/loadavg").read_text().split()[0]
    except OSError:
        pass
    return f"{_cpu_model()}, {platform.system()}; " + ", ".join(parts) + (f"; load average {load}" if load else "")


# ---------------------------------------------------------------------------------------
# Part `quad`: the four integrals of the tanh-sinh spike.
# ---------------------------------------------------------------------------------------

QUAD_CASES = ("4/(1+x^2)", "e^x", "1/sqrt(x)", "ln(x)")


def _mp_integrand(case: str, ctx: Any) -> Callable[[Any], Any]:
    if case == "4/(1+x^2)":
        return lambda x: 4 / (1 + x * x)
    if case == "e^x":
        return ctx.exp
    if case == "1/sqrt(x)":
        return lambda x: 1 / ctx.sqrt(x)
    if case == "ln(x)":
        return ctx.log
    raise ValueError(case)


def _mp_exact(case: str, ctx: Any) -> Any:
    return {"4/(1+x^2)": ctx.pi, "e^x": ctx.e - 1, "1/sqrt(x)": ctx.mpf(2), "ln(x)": ctx.mpf(-1)}[case]


def _arb_integrand(case: str) -> Callable[[Any, bool], Any]:
    if case == "4/(1+x^2)":
        return lambda x, analytic: 4 / (1 + x * x)
    if case == "e^x":
        return lambda x, analytic: x.exp()
    if case == "1/sqrt(x)":
        return lambda x, analytic: x.rsqrt(analytic=analytic)
    if case == "ln(x)":
        return lambda x, analytic: x.log(analytic=analytic)
    raise ValueError(case)


def _arb_tail(case: str, a: Any) -> Any:
    """The exact integral over ``[0, a]``, as an Arb ball: what the split leaves out."""
    if case == "1/sqrt(x)":
        return 2 * a.sqrt()
    if case == "ln(x)":
        return a * a.log() - a
    raise ValueError(case)


def _scipy_integrand(case: str) -> Callable[[float], float]:
    return {
        "4/(1+x^2)": lambda x: 4.0 / (1.0 + x * x),
        "e^x": math.exp,
        "1/sqrt(x)": lambda x: 1.0 / math.sqrt(x),
        "ln(x)": math.log,
    }[case]


def _digits(value: Any, case: str, prec: int) -> float:
    """``-log10`` of the relative error of ``value``, computed at four times the precision.

    ``value`` is a number that mpmath converts exactly, or a pair ``(m, e)`` for ``m 2^e``.
    """
    import mpmath

    hi = mpmath.MPContext()
    hi.prec = 4 * prec
    exact = _mp_exact(case, hi)
    if isinstance(value, tuple):
        man, exp = value
        value = hi.ldexp(hi.mpf(man), exp)
    err = abs(hi.mpf(value) - exact) / abs(exact)
    return math.inf if err == 0 else float(-hi.log10(err))


def quad_experiment(precisions: Sequence[int] = (128, 256), rounds: int = 5) -> list[dict[str, Any]]:
    """One row per integral, precision and tool."""
    import mpmath
    from flint import acb, arb
    from flint import ctx as flint_ctx
    from scipy.integrate import quad as scipy_quad

    rows: list[dict[str, Any]] = []
    for prec in precisions:
        for case in QUAD_CASES:
            # mpmath: the first call of a new context computes the nodes, the next ones reuse them.
            ctx = mpmath.MPContext()
            ctx.prec = prec
            f = _mp_integrand(case, ctx)
            start = time.perf_counter()
            value, estimate = ctx.quad(f, [0, 1], error=True)
            first = time.perf_counter() - start
            warm, _ = _best_time(lambda: ctx.quad(f, [0, 1]), rounds)
            rows.append(
                {
                    "case": case,
                    "prec": prec,
                    "tool": "mpmath tanh-sinh",
                    "first": first,
                    "warm": warm,
                    "digits": _digits(value, case, prec),
                    "certified": None,
                    "note": f"estimate {mpmath.nstr(estimate, 2)}",
                }
            )

            # Arb: rigorous on [0, 1]; when the integrand is unbounded at 0, on [a, 1] plus the
            # exact integral over [0, a], with a = 2^-(2 prec + 8).
            flint_ctx.prec = prec
            g = _arb_integrand(case)
            start = time.perf_counter()
            whole = acb.integral(g, 0, 1)
            first = time.perf_counter() - start
            finite = whole.rad().is_finite() and whole.real.mid().is_finite()
            if finite:
                warm, result = _best_time(lambda: acb.integral(g, 0, 1), rounds)
                note = "on [0, 1]"
            else:
                rows.append(
                    {
                        "case": case,
                        "prec": prec,
                        "tool": "Arb acb.integral",
                        "first": first,
                        "warm": None,
                        "digits": None,
                        "certified": None,
                        "note": "on [0, 1]: no finite enclosure (nan +/- inf)",
                    }
                )
                a = arb(2) ** (-(2 * prec + 8))

                def split(case: str = case, a: Any = a, g: Any = g) -> Any:
                    return acb.integral(g, a, 1) + _arb_tail(case, a)

                start = time.perf_counter()
                split()
                first = time.perf_counter() - start
                warm, result = _best_time(split, rounds)
                note = f"on [2^-{2 * prec + 8}, 1] plus the exact integral over [0, 2^-{2 * prec + 8}]"
            real = result.real  # type: ignore[attr-defined]
            mid = real.mid()
            rad = real.rad()
            certified = -math.log10(float(rad) / abs(float(mid))) if rad != 0 else math.inf
            rows.append(
                {
                    "case": case,
                    "prec": prec,
                    "tool": "Arb acb.integral",
                    "first": first,
                    "warm": warm,
                    "digits": _digits(tuple(int(v) for v in mid.man_exp()), case, prec),
                    "certified": certified,
                    "note": note,
                }
            )

            # SciPy: float64 only, so the precision cannot be matched.
            h = _scipy_integrand(case)
            start = time.perf_counter()
            value64, estimate64 = scipy_quad(h, 0.0, 1.0, epsabs=0.0, epsrel=1e-13, limit=200)
            first = time.perf_counter() - start
            warm, _ = _best_time(lambda: scipy_quad(h, 0.0, 1.0, epsabs=0.0, epsrel=1e-13, limit=200), rounds)
            rows.append(
                {
                    "case": case,
                    "prec": prec,
                    "tool": "SciPy quad (float64)",
                    "first": first,
                    "warm": warm,
                    "digits": _digits(value64, case, 53),
                    "certified": None,
                    "note": f"estimate {estimate64:.1e}",
                }
            )
    return rows


def _duration(seconds: float | None) -> str:
    if seconds is None:
        return "—"
    if seconds < 1e-3:
        return f"{1e6 * seconds:.0f} µs"
    return f"{1e3 * seconds:.2f} ms"


def print_quad(rows: Sequence[dict[str, Any]]) -> None:
    print("| Integral on [0, 1] | Bits | Tool | First call | Best of the next | Correct digits | Certified digits | Note |")
    print("| :--- | ---: | :--- | ---: | ---: | ---: | ---: | :--- |")
    for r in rows:
        digits = "—" if r["digits"] is None else ("exact" if r["digits"] == math.inf else f"{r['digits']:.1f}")
        cert = "—" if r["certified"] is None else f"{r['certified']:.1f}"
        print(
            f"| `{r['case']}` | {r['prec']} | {r['tool']} | {_duration(r['first'])} | {_duration(r['warm'])} "
            f"| {digits} | {cert} | {r['note']} |"
        )


# ---------------------------------------------------------------------------------------
# Part `qmc`: the six Genz families.
# ---------------------------------------------------------------------------------------

METHODS = (
    "Kronecker (root chains)",
    "Kronecker + random shift",
    "Halton",
    "Halton scrambled",
    "Sobol' scrambled",
    "Monte Carlo",
)
RANDOMIZED = {
    "Kronecker + random shift",
    "Halton scrambled",
    "Sobol' scrambled",
    "Monte Carlo",
}


def qmc_experiment(
    dims: Sequence[int] = DIMENSIONS,
    log2_sizes: Sequence[int] = LOG2_SIZES,
    replicates: int = REPLICATES,
    seed: int = SEED,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """The relative errors of every method, and the time to generate each point set.

    A deterministic method reports ``|Q - I| / |I|``. A randomized one reports
    ``relative_rmse`` over ``replicates`` independent randomizations. Every size is a prefix
    of the largest point set, which keeps the Sobol' prefixes balanced, since each size is a
    power of 2.
    """
    import numpy as np
    from scipy.stats import qmc

    n_max = 1 << max(log2_sizes)
    radicands = ceexp.first_primes(max(dims))
    rows: list[dict[str, Any]] = []
    timings: list[dict[str, Any]] = []
    for dim in dims:
        params = {family: genz_parameters(family, dim, seed) for family in FAMILIES}
        exact = {family: genz_exact(family, *params[family]) for family in FAMILIES}

        def estimates(points: Any) -> dict[tuple[str, int], float]:
            out = {}
            for family in FAMILIES:
                values = genz_values(family, points, *params[family]).tolist()
                for m in log2_sizes:
                    n = 1 << m
                    out[(family, m)] = math.fsum(values[:n]) / n
            return out

        start = time.perf_counter()
        kronecker = np.array(kronecker_rootchain(dim, n_max, radicands), dtype=float).T
        t_chain = time.perf_counter() - start
        start = time.perf_counter()
        ks = np.arange(1, n_max + 1, dtype=float)[:, None]
        kronecker64 = (ks * np.sqrt(np.array(radicands[:dim], dtype=float))[None, :]) % 1.0
        t_float = time.perf_counter() - start
        gap = np.abs(kronecker64 - kronecker)
        drift = float(np.minimum(gap, 1.0 - gap).max())
        start = time.perf_counter()
        halton = qmc.Halton(dim, scramble=False)
        halton.fast_forward(1)
        halton_points = halton.random(n_max)
        t_halton = time.perf_counter() - start

        errors: dict[str, dict[tuple[str, int], list[float]]] = {m: {} for m in METHODS}
        for method, points in (("Kronecker (root chains)", kronecker), ("Halton", halton_points)):
            for key, q in estimates(points).items():
                errors[method][key] = [q]
        t_sobol = t_scrambled = t_mc = math.inf
        for r in range(replicates):
            shift = np.random.default_rng([seed, dim, r, 1]).random(dim)
            for key, q in estimates((kronecker + shift) % 1.0).items():
                errors["Kronecker + random shift"].setdefault(key, []).append(q)
            start = time.perf_counter()
            sobol = qmc.Sobol(dim, scramble=True, seed=np.random.default_rng([seed, dim, r, 2]))
            points = sobol.random_base2(max(log2_sizes))
            t_sobol = min(t_sobol, time.perf_counter() - start)
            for key, q in estimates(points).items():
                errors["Sobol' scrambled"].setdefault(key, []).append(q)
            start = time.perf_counter()
            points = qmc.Halton(dim, scramble=True, seed=np.random.default_rng([seed, dim, r, 3])).random(n_max)
            t_scrambled = min(t_scrambled, time.perf_counter() - start)
            for key, q in estimates(points).items():
                errors["Halton scrambled"].setdefault(key, []).append(q)
            start = time.perf_counter()
            points = np.random.default_rng([seed, dim, r, 4]).random((n_max, dim))
            t_mc = min(t_mc, time.perf_counter() - start)
            for key, q in estimates(points).items():
                errors["Monte Carlo"].setdefault(key, []).append(q)

        timings.append(
            {
                "dim": dim,
                "n": n_max,
                "Kronecker (root chains)": t_chain,
                "Kronecker (float64)": t_float,
                "float64 drift": drift,
                "Halton": t_halton,
                "Halton scrambled": t_scrambled,
                "Sobol' scrambled": t_sobol,
                "Monte Carlo": t_mc,
            }
        )
        for family in FAMILIES:
            for m in log2_sizes:
                row: dict[str, Any] = {"family": family, "dim": dim, "log2_n": m, "exact": exact[family]}
                for method in METHODS:
                    qs = errors[method][(family, m)]
                    if method in RANDOMIZED:
                        row[method] = relative_rmse(qs, exact[family])
                    else:
                        row[method] = abs(qs[0] - exact[family]) / abs(exact[family])
                rows.append(row)
    return rows, timings


def print_qmc(rows: Sequence[dict[str, Any]], timings: Sequence[dict[str, Any]]) -> None:
    for family in FAMILIES:
        print(f"\n#### {family.replace('_', ' ')} (||a||_1 = {DIFFICULTY[family]})\n")
        print("| d | N | " + " | ".join(METHODS) + " |")
        print("| ---: | ---: | " + " | ".join("---:" for _ in METHODS) + " |")
        for r in rows:
            if r["family"] != family:
                continue
            best = min(r[m] for m in METHODS)
            cells = []
            for m in METHODS:
                cell = f"{r[m]:.2e}"
                cells.append(f"**{cell}**" if r[m] == best else cell)
            print(f"| {r['dim']} | 2^{r['log2_n']} | " + " | ".join(cells) + " |")
    print("\n#### Time to generate the point sets\n")
    keys = (
        "Kronecker (root chains)",
        "Kronecker (float64)",
        "Halton",
        "Halton scrambled",
        "Sobol' scrambled",
        "Monte Carlo",
    )
    print("| d | N | " + " | ".join(keys) + " | float64 drift |")
    print("| ---: | ---: | " + " | ".join("---:" for _ in keys) + " | ---: |")
    for t in timings:
        cells = " | ".join(f"{1e3 * t[k]:.1f} ms" for k in keys)
        print(f"| {t['dim']} | {t['n']} | {cells} | {t['float64 drift']:.1e} |")


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("part", choices=("quad", "qmc"))
    parser.add_argument("--rounds", type=int, default=5, help="timed calls after the first (quad)")
    parser.add_argument("--replicates", type=int, default=REPLICATES, help="randomizations per method (qmc)")
    parser.add_argument("--dims", type=int, nargs="+", default=list(DIMENSIONS), help="dimensions (qmc)")
    parser.add_argument(
        "--log2-sizes", type=int, nargs="+", default=list(LOG2_SIZES), help="log2 of the numbers of points (qmc)"
    )
    args = parser.parse_args(argv)
    print(f"Environment: {_environment()}\n")
    if args.part == "quad":
        print_quad(quad_experiment(rounds=args.rounds))
    else:
        rows, timings = qmc_experiment(args.dims, args.log2_sizes, args.replicates)
        print_qmc(rows, timings)


if __name__ == "__main__":
    main()
