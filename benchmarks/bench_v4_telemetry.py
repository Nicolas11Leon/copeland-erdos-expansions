"""Telemetry of the v4.0 cycle: each hot call split into kernel time and boundary time (#290).

The v4.0 backlog (``docs/plans/BACKLOG_V4_0_MOTOR_PROPIO_ASM.md``) sets speed targets for
seven calls of ``ceexp`` 3.0.1 with the Rust backend. A call costs more than its Rust
kernel: the arguments cross from Python into Rust, the result crosses back (a list of
5.76 million primes is 5.76 million new Python ``int`` objects), and some calls keep part
of their work in Python. No change to a kernel can remove that second part, so this
script measures both:

* **public** -- the call through ``ceexp`` or ``ceexp_core``, in a fresh interpreter
  with ``CEEXP_BACKEND=rust``. ``first`` is the first call of the process (cold caches,
  thread pool not yet built); ``best`` is the fastest of the following calls.
* **kernel** -- the same work in Rust alone, measured by the example
  ``rust/ceexp_core/examples/telemetry.rs`` (``cargo run --release``), which also times
  the big-integer operations behind ``ceexp_core::bigint::Int`` at 10^3 to 10^6 digits.
* **boundary** = ``best - kernel``: what remains for the crossing and the Python side.

Every public call also prints the SHA-256 of its result, so two runs (before and after a
change of engine) show at once whether the results stayed identical. The interpreter of
this script must have ``ceexp-core`` installed (``pip install ceexp-core`` or a wheel
built with ``maturin``); ``cargo`` is needed for the kernel part:

    python3 benchmarks/bench_v4_telemetry.py
    python3 benchmarks/bench_v4_telemetry.py --runs 5 --json telemetry.json
    python3 benchmarks/bench_v4_telemetry.py --only primes_up_to rad_window --no-rust
    python3 benchmarks/bench_v4_telemetry.py --rust-json kernels.json
    python3 benchmarks/bench_v4_telemetry.py --render benchmarks/results/telemetry_v3.0.1.json

Times depend on the machine, its load and its temperature: on a laptop, differences
below about 20 % between two runs are noise. Compare runs made on the same machine.
"""

from __future__ import annotations

import argparse
import datetime
import importlib.metadata
import json
import os
import platform
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
RUST = REPO / "rust"

# Each workload: the setup and the call evaluated in the child, with ``ceexp`` and
# ``N`` (the ``ceexp_core`` package) in scope; an expression turning the result ``r``
# into the text whose SHA-256 is printed; and the point of the Rust example that does
# the same work. The numbers are those of the v4.0 backlog table.
WORKLOADS: dict[str, tuple[str, str, str, str]] = {
    "zeta_interval": (
        "",
        "ceexp.zeta_interval(3, digits=3000)",
        "repr((r.lo, r.hi))",
        "zeta_em_warm",
    ),
    "rad_window": (
        "seq = range(1, 2_000_001)",
        "N.rad_window(seq, 0, 2_000_000)",
        '",".join(map(str, r))',
        "rad_batch",
    ),
    "modular_thermometer": (
        "seq = range(10**12 + 1, 10**12 + 200_001)",
        "N.modular_thermometer(seq, 2)",
        "repr(r)",
        "modular_thermometer",
    ),
    "primes_up_to": (
        "",
        "N.primes_up_to(100_000_000)",
        '",".join(map(str, r))',
        "primes_up_to",
    ),
    "pi_interval": (
        "",
        "N.pi_interval(1_000_000)",
        "repr(r)",
        "pi_interval",
    ),
    "certify_cf_ce100k": (
        "from fractions import Fraction\n"
        "d = ceexp.copeland_erdos_digits(100_000)\n"
        "lo = Fraction(int(d), 10**100_000)\n"
        "hi = lo + Fraction(1, 10**100_000)",
        'ceexp.certify_rational_interval("cf", lo, hi)',
        "repr((r.terms, r.terms_sha256, r.interval_sha256))",
        "certify_rec_cf",
    ),
    "power_residue_window": (
        "seq = range(10**12 + 1, 10**12 + 500_001)",
        "N.power_residue_window(seq, 0, 500_000, 2)",
        '",".join(map(str, r))',
        "power_residue_batch",
    ),
}

CHILD = """
import hashlib, json, os, sys, time
sys.set_int_max_str_digits(0)
sys.path.insert(0, {src!r})
import ceexp
import ceexp_core as N
from ceexp import _backend
if _backend.native() is None:
    raise SystemExit("ceexp did not load ceexp-core: install it in this interpreter")
{setup}
times = []
for _ in range({runs}):
    t0 = time.perf_counter()
    r = {call}
    times.append(time.perf_counter() - t0)
digest = hashlib.sha256(({digest}).encode()).hexdigest()
print(json.dumps({{"times": times, "sha256": digest}}))
"""


def run_public(name: str, runs: int) -> dict[str, list[float] | str]:
    """Run one workload ``runs`` times in a fresh interpreter: its times and digest."""
    setup, call, digest, _ = WORKLOADS[name]
    code = CHILD.format(src=str(REPO / "src"), setup=setup, runs=runs, call=call, digest=digest)
    env = dict(os.environ, CEEXP_BACKEND="rust")
    out = subprocess.run(
        [sys.executable, "-I", "-c", code], env=env, capture_output=True, text=True, check=False
    )
    if out.returncode != 0:
        raise SystemExit(f"{name}: the child failed\n{out.stderr}")
    data = json.loads(out.stdout.strip().splitlines()[-1])
    return {"times": [float(t) for t in data["times"]], "sha256": str(data["sha256"])}


def run_rust(groups: str) -> dict[str, object]:
    """Build and run the Rust example; ``groups`` is ``all`` or ``kernels``."""
    cargo = shutil.which("cargo")
    if cargo is None:
        raise SystemExit("cargo not found: pass --no-rust, or --rust-json with a saved run")
    cmd = [cargo, "run", "--quiet", "--release", "--locked", "-p", "ceexp_core"]
    cmd += ["--example", "telemetry", "--", "--json"]
    if groups == "kernels":
        cmd += ["--only", "kernels"]
    out = subprocess.run(cmd, cwd=RUST, capture_output=True, text=True, check=False)
    if out.returncode != 0:
        raise SystemExit(f"the Rust example failed\n{out.stderr}")
    data: dict[str, object] = json.loads(out.stdout)
    return data


def cpu_model() -> str:
    """The processor name, from the operating system when it says it."""
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    if sys.platform == "darwin":
        out = subprocess.run(
            ["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True, check=False
        )
        if out.returncode == 0 and out.stdout.strip():
            return out.stdout.strip()
    return platform.processor() or platform.machine()


def git_commit() -> str | None:
    """The commit of this checkout, with ``+dirty`` when it has local changes."""
    git = shutil.which("git")
    if git is None:
        return None
    head = subprocess.run(
        [git, "rev-parse", "--short=12", "HEAD"], cwd=REPO, capture_output=True, text=True, check=False
    )
    if head.returncode != 0:
        return None
    dirty = subprocess.run(
        [git, "status", "--porcelain", "--untracked-files=no"],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=False,
    )
    return head.stdout.strip() + ("+dirty" if dirty.stdout.strip() else "")


def environment() -> dict[str, object]:
    """What a reader needs to repeat the measurement."""

    def version(dist: str) -> str | None:
        try:
            return importlib.metadata.version(dist)
        except importlib.metadata.PackageNotFoundError:
            return None

    return {
        "date": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "commit": git_commit(),
        "python": platform.python_version(),
        "implementation": platform.python_implementation(),
        "platform": platform.platform(),
        "machine": platform.machine(),
        "cpu": cpu_model(),
        "cpu_count": os.cpu_count(),
        "ceexp_core": version("ceexp-core"),
        "gmpy2": version("gmpy2"),
    }


def seconds(value: object) -> str:
    return f"{value:.4f}" if isinstance(value, float) else "—"


def render(report: dict[str, object]) -> None:
    """Print the Markdown summary of a report, measured now or read back from ``--json``."""
    env = report["environment"]
    assert isinstance(env, dict)
    public = report["public"]
    assert isinstance(public, dict)
    rust = report.get("rust")
    points: list[dict[str, object]] = list(rust["points"]) if isinstance(rust, dict) else []
    kernel = {str(p["name"]): float(str(p["seconds"])) for p in points if p["group"] == "kernel"}

    print(f"ceexp-core {env['ceexp_core']} on {env['cpu']}, commit {env['commit']}")
    print(f"Python {env['python']}, {report['runs']} calls per workload, {env['date']}")
    asm = rust.get("asm") if isinstance(rust, dict) else None
    if isinstance(asm, dict):
        features = ", ".join(str(f) for f in rust.get("cpu_features", [])) if isinstance(rust, dict) else ""
        print(f"Limb kernels at level {asm['level']} of {asm['max_level']} (mode {asm['mode']}; CPU: {features or 'none'})")
    print()
    print("| workload | first (s) | best (s) | kernel (s) | boundary (s) | SHA-256 |")
    print("| :--- | ---: | ---: | ---: | ---: | :--- |")
    for name, data in public.items():
        times = [float(t) for t in data["times"]]
        first = times[0]
        best = min(times[1:]) if len(times) > 1 else first
        k = kernel.get(WORKLOADS[name][3]) if name in WORKLOADS else None
        boundary = best - k if k is not None else None
        digest = str(data["sha256"])[:16]
        print(f"| `{name}` | {seconds(first)} | {seconds(best)} | {seconds(k)} | {seconds(boundary)} | `{digest}` |")
    ints = [p for p in points if p["group"] == "int"]
    if ints:
        print("\n| `Int` operation | digits | ms | fingerprint |")
        print("| :--- | ---: | ---: | :--- |")
        for p in ints:
            ms = float(str(p["seconds"])) * 1e3
            print(f"| `{p['name']}` | {int(str(p['size'])):,} | {ms:.4f} | `{p['fingerprint']}` |")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--runs", type=int, default=3, help="calls per workload (default 3)")
    parser.add_argument("--only", nargs="+", choices=sorted(WORKLOADS), help="run these workloads")
    parser.add_argument("--json", type=Path, help="write every measurement to this file")
    parser.add_argument("--render", type=Path, help="print the summary of a saved --json file and exit")
    rust = parser.add_mutually_exclusive_group()
    rust.add_argument("--no-rust", action="store_true", help="skip the Rust example")
    rust.add_argument("--rust-json", type=Path, help="read the Rust example's output from a file")
    parser.add_argument(
        "--rust-groups",
        choices=("all", "kernels"),
        default="all",
        help="run the Int operations too (all, the default) or the kernels only",
    )
    args = parser.parse_args()
    if args.render is not None:
        render(json.loads(args.render.read_text()))
        return
    if args.runs < 1:
        parser.error("--runs must be at least 1")

    report: dict[str, object] = {"schema": 1, "environment": environment(), "runs": args.runs}
    public: dict[str, dict[str, list[float] | str]] = {}
    for name in args.only or list(WORKLOADS):
        print(f"public  {name} ...", file=sys.stderr, flush=True)
        public[name] = run_public(name, args.runs)
    report["public"] = public
    if not args.no_rust:
        print("rust    telemetry example ...", file=sys.stderr, flush=True)
        if args.rust_json is not None:
            report["rust"] = json.loads(args.rust_json.read_text())
        else:
            report["rust"] = run_rust(args.rust_groups)
    if args.json is not None:
        args.json.write_text(json.dumps(report, indent=2) + "\n")
        print(f"wrote {args.json}", file=sys.stderr)
    render(report)


if __name__ == "__main__":
    main()
