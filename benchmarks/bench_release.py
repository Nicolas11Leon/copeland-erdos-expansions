"""Time and peak memory of ceexp 3.0 against v2.5.0, through the public API (#264).

Every workload is one call of the public API, measured in a fresh interpreter (cold
caches) under six configurations:

* ``2.5.0`` and ``2.5.0+gmpy2``: the sources of the tag ``v2.5.0`` (extracted with
  ``git archive``, or given with ``--baseline-src``), on pure Python and with ``gmpy2``;
* ``3.0.0``, ``3.0.0+gmpy2``, ``3.0.0+rust`` and ``3.0.0+rust+gmpy2``: the ``src`` tree of
  this checkout, on pure Python, with ``gmpy2``, with ``ceexp-core`` (the ``rust`` extra)
  and with both.

All configurations run on the interpreter of this script, which needs ``gmpy2`` and
``ceexp-core`` installed (a configuration whose package is missing is skipped). A
configuration without one of them hides it with an entry ``None`` in ``sys.modules``, so
that importing it fails as if it were not installed; each run reports which backends
``ceexp`` found, and a run that found other backends than its configuration stops the
script. Each run also prints the SHA-256 of its result, and every configuration of a
workload must give the same digest: 3.0 returns what 2.5.0 returned.

The time is that of the call alone. The memory is the peak resident set of the process
(``ru_maxrss``), imports included. The growth during the call alone would favour 2.5.0,
whose imports hold more memory than those of 3.0: a call that stays under the peak of
the imports shows no growth. ``ru_maxrss`` exists only on Linux and macOS, where the
script runs. Each cell is the median of ``--runs`` fresh processes (3 by default), run
in rounds of one process per configuration. ``--json`` writes every run to a file, with
the peak after the imports and the growth during the call:

    python3 benchmarks/bench_release.py
    python3 benchmarks/bench_release.py --runs 1 --only digits zeta
"""

from __future__ import annotations

import argparse
import importlib.metadata
import importlib.util
import io
import json
import os
import platform
import statistics
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent

# Each workload is an expression evaluated in the child, with ``ceexp`` and its packages
# ``analyzers``, ``compute``, ``generators`` and ``operators`` in scope, and an expression
# that turns its result ``r`` into the text whose SHA-256 is compared across configurations.
# The text leaves out what legitimately changes between versions and backends: the
# ``ceexp_version`` and ``engine`` fields of certificates.
INTS = '",".join(map(str, r))'
WORKLOADS: dict[str, tuple[str, str]] = {
    "digits": ("ceexp.copeland_erdos_digits(2_000_000)", "r"),
    "expansions": (
        "ceexp.certify_decimal_maps(ceexp.copeland_erdos_digits(100_000))",
        "repr(sorted((name, c.terms, c.terms_sha256, c.interval_sha256) for name, c in r.items()))",
    ),
    "pi": ("compute.pi.digits(100_000)", "r"),
    "ln": ("compute.ln(3).digits(3_000)", "r"),
    "zeta": ("ceexp.zeta_interval(3, digits=1_000)", "repr((r.lo, r.hi))"),
    "algebraic": (
        "ceexp.certify_algebraic([-2, 0, 0, 1], target_terms=3_000)",
        "repr((r.lo, r.hi, r.certificate.terms, r.exact_rational, r.bisection_steps))",
    ),
    "primes": ("list(generators.iter_primes(limit=10_000_000))", INTS),
    "semiprimes": ("list(generators.iter_semiprimes(limit=2_000_000))", INTS),
    # Records of tau_2, the highly semiprime-divisible numbers (antisemiprimos).
    "records": ("list(generators.iter_tau_r_records(2, limit=10**800))", "repr(r)"),
    # Irreducibles of Z[1/b] (primos nicolianos, for b = 10).
    "z_inv_b_primes": ("list(generators.iter_z_inv_b_primes(10, limit=5_000_000))", INTS),
    "radicals": ("list(operators.rad_sequence(range(1, 300_001)))", INTS),
    "concatenation": ("operators.concat_digits(range(1, 300_001))", "r"),
    # The positional zero-padding operator M1 (pad_const) (estiramiento).
    "padding": ("operators.pad_const(range(1, 300_001))", "r"),
    # The carry-free radical embedding Phi_b(n) (escala de Copeland–Erdős radical).
    "radical_embedding": ("[operators.radical_embed_digits(n) for n in range(2, 5_001)]", '"|".join(r)'),
    # The modular power residue operator f_b(n) = b^n mod n (Operador Nicoliano (de residuo
    # modular)).
    "thermometer": ("analyzers.analyze_modular_thermometer(range(1, 200_001), base=10)", "repr(r)"),
    "patterns": ("analyzers.detect_patterns(list(range(1, 200_001)))", "repr(r)"),
}

# (name, tree, packages hidden from ceexp)
CONFIGURATIONS = (
    ("2.5.0", "baseline", ("gmpy2", "ceexp_core")),
    ("2.5.0+gmpy2", "baseline", ("ceexp_core",)),
    ("3.0.0", "current", ("gmpy2", "ceexp_core")),
    ("3.0.0+gmpy2", "current", ("ceexp_core",)),
    ("3.0.0+rust", "current", ("gmpy2",)),
    ("3.0.0+rust+gmpy2", "current", ()),
)

# The child: hide packages, import ceexp, time one call, measure the resident set, hash.
CHILD = r"""
import hashlib, resource, sys, time
call, canonical, hidden = sys.argv[1:4]
for name in filter(None, hidden.split(",")):
    sys.modules[name] = None
import ceexp
from ceexp import _backend, analyzers, compute, generators, operators
scope = {"ceexp": ceexp, "analyzers": analyzers, "compute": compute,
         "generators": generators, "operators": operators}
code = compile(call, "<workload>", "eval")
before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
start = time.perf_counter()
r = eval(code, scope)
elapsed = time.perf_counter() - start
peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
sys.set_int_max_str_digits(0)  # after the call: results may hold integers of any size
text = eval(canonical, {**scope, "r": r})
print(elapsed, before, peak, hashlib.sha256(text.encode()).hexdigest(),
      int(bool(getattr(_backend, "HAS_RUST", False))), int(bool(_backend.HAS_GMPY2)))
"""

# ru_maxrss is in kibibytes on Linux and in bytes on macOS.
RSS_UNIT = 1 if sys.platform == "darwin" else 1024
MIB = 1024 * 1024


def _baseline_tree(tag: str, destination: Path) -> Path:
    archive = subprocess.run(
        ["git", "-C", str(REPO), "archive", "--format=tar", tag, "src/ceexp"],
        capture_output=True,
        check=True,
    ).stdout
    with tarfile.open(fileobj=io.BytesIO(archive)) as tar:
        tar.extractall(destination, filter="data")
    return destination / "src"


def _run(src: Path, call: str, canonical: str, hidden: tuple[str, ...]) -> dict[str, object]:
    env = {key: value for key, value in os.environ.items() if key not in ("CEEXP_BACKEND", "PYTHONPATH")}
    env["PYTHONPATH"] = str(src)
    done = subprocess.run(
        [sys.executable, "-c", CHILD, call, canonical, ",".join(hidden)],
        env=env,
        capture_output=True,
        text=True,
        encoding="utf-8",
        check=False,
    )
    if done.returncode != 0:
        raise RuntimeError(f"{call!r} failed:\n{done.stderr}")
    elapsed, before, peak, digest, has_rust, has_gmpy2 = done.stdout.split()
    return {
        "seconds": float(elapsed),
        "imports_mib": int(before) * RSS_UNIT / MIB,
        "peak_mib": int(peak) * RSS_UNIT / MIB,
        "growth_mib": (int(peak) - int(before)) * RSS_UNIT / MIB,
        "sha256": digest,
        "rust": has_rust == "1",
        "gmpy2": has_gmpy2 == "1",
    }


def _cpu() -> str:
    try:
        with open("/proc/cpuinfo", encoding="utf-8") as cpuinfo:
            for line in cpuinfo:
                if line.startswith("model name"):
                    return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or platform.machine()


def _version(package: str) -> str:
    try:
        return importlib.metadata.version(package)
    except importlib.metadata.PackageNotFoundError:
        return "missing"


def _table(title: str, header: list[str], rows: list[list[str]]) -> str:
    lines = [f"### {title}", "", "| " + " | ".join(header) + " |", "| :--- |" + " ---: |" * (len(header) - 1)]
    lines += ["| " + " | ".join(row) + " |" for row in rows]
    return "\n".join(lines) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n", 1)[0])
    parser.add_argument("--runs", type=int, default=3, help="fresh processes per cell (default 3)")
    parser.add_argument("--only", nargs="+", choices=sorted(WORKLOADS), help="workloads to run")
    parser.add_argument("--baseline", default="v2.5.0", help="git tag of the baseline (default v2.5.0)")
    parser.add_argument("--baseline-src", type=Path, help="src directory of the baseline instead of the tag")
    parser.add_argument("--json", type=Path, help="write every run to this file")
    args = parser.parse_args()

    available = {name: importlib.util.find_spec(name) is not None for name in ("gmpy2", "ceexp_core")}
    configurations = [c for c in CONFIGURATIONS if all(available[p] or p in c[2] for p in available)]
    workloads = args.only or list(WORKLOADS)

    with tempfile.TemporaryDirectory() as scratch:
        trees = {
            "current": REPO / "src",
            "baseline": args.baseline_src or _baseline_tree(args.baseline, Path(scratch)),
        }
        print(
            f"Machine: {_cpu()}, {os.cpu_count()} logical CPUs, {platform.system()}, Python "
            f"{platform.python_version()}, gmpy2 {_version('gmpy2')}, ceexp-core {_version('ceexp-core')}; "
            f"median of {args.runs} fresh processes per cell.\n",
            flush=True,
        )
        runs: dict[str, dict[str, list[dict[str, object]]]] = {}
        for workload in workloads:
            call, canonical = WORKLOADS[workload]
            runs[workload] = {name: [] for name, _, _ in configurations}
            # One run of every configuration per round, so that a passing load of the machine
            # slows all of them alike instead of the cells of one configuration.
            for _ in range(args.runs):
                for name, tree, hidden in configurations:
                    result = _run(trees[tree], call, canonical, hidden)
                    if result["rust"] != ("ceexp_core" not in hidden and tree == "current"):
                        raise SystemExit(f"{workload} under {name}: ceexp-core loaded = {result['rust']}")
                    if result["gmpy2"] != ("gmpy2" not in hidden):
                        raise SystemExit(f"{workload} under {name}: gmpy2 loaded = {result['gmpy2']}")
                    runs[workload][name].append(result)
            for name, results in runs[workload].items():
                seconds = statistics.median(float(str(r["seconds"])) for r in results)
                print(f"  {workload:>18} {name:>17} {seconds:9.3f} s", flush=True)
            digests = {str(r["sha256"]) for per_config in runs[workload].values() for r in per_config}
            if len(digests) != 1:
                raise SystemExit(f"{workload}: the configurations returned different results: {digests}")

    names = [c[0] for c in configurations]

    def median(workload: str, name: str, key: str) -> float:
        return statistics.median(float(str(r[key])) for r in runs[workload][name])

    time_rows = [[w] + [f"{median(w, n, 'seconds'):.3f}" for n in names] for w in workloads]
    pairs = [
        (later, earlier)
        for later, earlier in (
            ("3.0.0", "2.5.0"),
            ("3.0.0+gmpy2", "2.5.0+gmpy2"),
            ("3.0.0+rust", "2.5.0"),
            ("3.0.0+rust+gmpy2", "2.5.0+gmpy2"),
        )
        if later in names and earlier in names
    ]
    speed_rows = [
        [w] + [f"{median(w, earlier, 'seconds') / median(w, later, 'seconds'):.2f}×" for later, earlier in pairs]
        for w in workloads
    ]
    memory_rows = [[w] + [f"{median(w, n, 'peak_mib'):.1f}" for n in names] for w in workloads]
    import_row = [["after the imports"] + [f"{statistics.median(median(w, n, 'imports_mib') for w in workloads):.1f}" for n in names]]
    print()
    print(_table("Time of the call (s)", ["Workload", *names], time_rows))
    print(_table("Speed-up against v2.5.0", ["Workload", *[f"{a} / {b}" for a, b in pairs]], speed_rows))
    print(_table("Peak resident set of the process, imports included (MiB)", ["Workload", *names], memory_rows))
    print(_table("Peak resident set after the imports (MiB)", ["", *names], import_row))
    if args.json:
        args.json.write_text(json.dumps(runs, indent=1), encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
