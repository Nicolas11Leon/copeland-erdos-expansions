"""10,000,000-digit stress benchmark (with memory tracking) and wheel end-to-end verification.

Run with gmpy2:
    PYTHONPATH=src uv run --no-project --with gmpy2 python3 benchmarks/stress_10m_and_wheel.py

Run with stdlib only (add --skip-10m-full to skip 10M full Engel/Pierce):
    PYTHONPATH=src python3 benchmarks/stress_10m_and_wheel.py --skip-10m-full
"""
from __future__ import annotations

import argparse
import gc
import hashlib
import json
import os
import resource
import shutil
import subprocess
import sys
import tempfile
import time
import tracemalloc
import zipfile
from pathlib import Path
from typing import Any

import ceexp
import ceexp.expansions as _exp
from ceexp.constant import int_to_digits

REPO_ROOT = Path(__file__).resolve().parents[1]
ALL_FIVE_BUILTINS = ("engel", "pierce", "luroth", "continued_fraction", "greedy_egyptian")


def _rss_mib() -> float:
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def _sha256_terms(terms: list[int] | tuple[int, ...]) -> str:
    h = hashlib.sha256()
    for term in terms:
        h.update(int_to_digits(int(term)).encode("ascii"))
        h.update(b"\n")
    return h.hexdigest()


def _measure_call(fn: Any, *args: Any, **kwargs: Any) -> tuple[Any, float, float, float, float]:
    """Return (result, wall_s, tm_cur_mib, tm_peak_mib, rss_after_mib).

    Measures unprofiled wall-clock latency first, then runs a separate
    ``tracemalloc`` pass so allocator tracing overhead does not skew timings.
    """
    gc.collect()
    t0 = time.perf_counter()
    res = fn(*args, **kwargs)
    wall_s = time.perf_counter() - t0

    gc.collect()
    tracemalloc.start()
    _ = fn(*args, **kwargs)
    tm_cur, tm_peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    del _
    return res, wall_s, tm_cur / (1024**2), tm_peak / (1024**2), _rss_mib()


def run_10m_stress(*, skip_10m_full: bool = False) -> dict[str, Any]:
    engine = "gmpy2" if _exp.gmpy2 is not None else "stdlib"
    print(f"=== 1. 10,000,000-digit Copeland-Erdos Stress Benchmark (engine={engine}) ===")
    digits_10m, t_gen, _, tm_gen_peak, rss_gen = _measure_call(ceexp.copeland_erdos_digits, 10_000_000)
    print(
        f"  copeland_erdos_digits(10_000_000): {t_gen:.3f} s | "
        f"tm_peak={tm_gen_peak:.2f} MiB | ru_maxrss={rss_gen:.1f} MiB"
    )

    report: dict[str, Any] = {
        "engine": engine,
        "digit_gen_10m_s": round(t_gen, 3),
        "digit_gen_10m_tm_peak_mib": round(tm_gen_peak, 2),
        "digit_gen_10m_rss_mib": round(rss_gen, 1),
        "runs": {},
    }

    configs: list[tuple[str, int | None, str]] = [
        ("engel", 20, "20_terms"),
        ("pierce", 20, "20_terms"),
        ("continued_fraction", 20, "20_terms"),
        ("luroth", 20, "20_terms"),
        ("engel", 500, "medium_500"),
        ("pierce", 500, "medium_500"),
        ("continued_fraction", 2000, "medium_2000"),
        ("luroth", 2000, "medium_2000"),
    ]
    if not skip_10m_full and _exp.gmpy2 is not None:
        configs.extend([("engel", None, "full_10m"), ("pierce", None, "full_10m")])

    for algo, max_terms, label in configs:
        fn = getattr(ceexp, algo)
        terms, wall_s, _, tm_peak, rss_after = _measure_call(
            ceexp.certified_interval, fn, digits_10m, max_terms=max_terms
        )
        digest = _sha256_terms(terms)
        print(
            f"  {algo:18s} [{label:11s}] : {wall_s:7.3f} s | "
            f"terms={len(terms):6,d} | tm_peak={tm_peak:6.2f} MiB | "
            f"ru_maxrss={rss_after:6.1f} MiB | sha256={digest[:16]}"
        )
        report["runs"][f"{algo}:{label}"] = {
            "wall_s": round(wall_s, 4),
            "terms": len(terms),
            "tm_peak_mib": round(tm_peak, 2),
            "ru_maxrss_mib": round(rss_after, 1),
            "sha256": digest,
        }

    del digits_10m
    gc.collect()
    return report


def run_1m_gmp_check() -> dict[str, Any]:
    if _exp.gmpy2 is None:
        print("\n=== 2. 1,000,000-digit GMP Luroth & CF check skipped (gmpy2 not installed) ===")
        return {"skipped": True}

    print("\n=== 2. 1,000,000-digit GMP Luroth & CF Timing Check ===")
    digits_1m = ceexp.copeland_erdos_digits(1_000_000)
    out: dict[str, Any] = {}
    for algo in ("luroth", "continued_fraction"):
        fn = getattr(ceexp, algo)
        terms, wall_s, _, tm_peak, rss_after = _measure_call(ceexp.certified_interval, fn, digits_1m)
        digest = _sha256_terms(terms)
        print(
            f"  {algo:18s} [full_1m] : {wall_s:6.3f} s | "
            f"terms={len(terms):7,d} | tm_peak={tm_peak:6.2f} MiB | "
            f"ru_maxrss={rss_after:6.1f} MiB | sha256={digest[:16]}"
        )
        out[algo] = {
            "wall_s": round(wall_s, 3),
            "terms": len(terms),
            "tm_peak_mib": round(tm_peak, 2),
            "ru_maxrss_mib": round(rss_after, 1),
            "sha256": digest,
        }
    return out


_WHEEL_PROBE_CODE = r"""
import json
import sys

if "--stdlib" in sys.argv:
    sys.modules["gmpy2"] = None  # Force real ImportError path on module import

import ceexp
import ceexp.expansions as _exp

digits = ceexp.copeland_erdos_digits(300)
algos = ("engel", "pierce", "luroth", "continued_fraction", "greedy_egyptian")

out = {"engine": "gmpy2" if _exp.gmpy2 is not None else "stdlib", "builtins": {}, "boundaries": {}}
for algo in algos:
    cert = ceexp.certify_expansion(algo, digits)
    res = ceexp.verify_certificate(cert)
    assert res.ok, (algo, res)
    out["builtins"][algo] = {
        "count": len(cert.terms),
        "terms_sha256": cert.terms_sha256,
        "interval_sha256": cert.interval_sha256,
    }

# 2. Boundary inputs, max_terms, and empty certified prefix
boundary_cases = [
    ("empty", "engel", "", None, ()),
    ("zeros", "engel", "0000", None, ()),
    ("pierce_hi", "pierce", "9999", None, ()),
    ("pierce_half_empty", "pierce", "5000", None, ()),
    ("luroth_hi", "luroth", "99", None, (2, 2, 2, 2, 2, 2)),
    ("cap_zero", "luroth", digits, 0, ()),
    ("cap_five", "continued_fraction", digits, 5, None),
]
for label, algo, dig, mt, expected_terms in boundary_cases:
    c = ceexp.certify_expansion(algo, dig, max_terms=mt)
    v = ceexp.verify_certificate(c)
    assert v.ok, (label, v)
    if expected_terms is not None:
        assert c.terms == expected_terms, (label, c.terms, expected_terms)
    else:
        assert len(c.terms) == 5, (label, c.terms)
    restored = ceexp.ExpansionCertificate.from_json(c.to_json())
    assert restored == c and ceexp.verify_certificate(restored).ok
    out["boundaries"][label] = c.terms_sha256

print(json.dumps(out, sort_keys=True))
"""


def _build_wheel(out_dir: Path) -> Path:
    uv_bin = shutil.which("uv") or str(Path.home() / ".gemini/antigravity/bin/uv")
    if Path(uv_bin).exists():
        subprocess.run(
            [uv_bin, "build", "--wheel", "--out-dir", str(out_dir)],
            cwd=REPO_ROOT,
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
    else:
        subprocess.run(
            [sys.executable, "-P", "-m", "build", "--wheel", "--no-isolation", "--outdir", str(out_dir)],
            cwd=REPO_ROOT,
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
    wheels = list(out_dir.glob("ceexp-*.whl"))
    if not wheels:
        raise RuntimeError(f"No wheel found in {out_dir}")
    return wheels[0]


def run_wheel_verification() -> dict[str, Any]:
    print("\n=== 3. Wheel End-to-End Build & Hash Parity Verification ===")
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        wheel_dir = tmp_path / "wheelhouse"
        unpack_dir = tmp_path / "unpacked"
        wheel_dir.mkdir()
        unpack_dir.mkdir()

        whl = _build_wheel(wheel_dir)
        with zipfile.ZipFile(whl) as zf:
            zf.extractall(unpack_dir)
        print(f"  Built & unpacked wheel: {whl.name}")

        env_std = os.environ.copy()
        env_std["PYTHONPATH"] = str(unpack_dir)
        res_std = subprocess.run(
            [sys.executable, "-P", "-c", _WHEEL_PROBE_CODE, "--stdlib"],
            cwd=tmp_path,
            env=env_std,
            check=True,
            capture_output=True,
            text=True,
        )
        data_std = json.loads(res_std.stdout)
        assert data_std["engine"] == "stdlib", data_std

        # Also test unpacked wheel inside current sys.path (which may include gmpy2 if uv run --with gmpy2)
        env_cur = os.environ.copy()
        py_paths = [str(unpack_dir)] + [p for p in sys.path if p and Path(p) != REPO_ROOT / "src"]
        env_cur["PYTHONPATH"] = os.pathsep.join(py_paths)
        res_cur = subprocess.run(
            [sys.executable, "-P", "-c", _WHEEL_PROBE_CODE],
            cwd=tmp_path,
            env=env_cur,
            check=True,
            capture_output=True,
            text=True,
        )
        data_cur = json.loads(res_cur.stdout)

        for algo in ALL_FIVE_BUILTINS:
            assert data_std["builtins"][algo] == data_cur["builtins"][algo], algo
        assert data_std["boundaries"] == data_cur["boundaries"]
        print(
            f"  Wheel parity PASS (engines tested: {data_std['engine']}, {data_cur['engine']}) | "
            f"all 5 built-ins + 7 boundary cases verified."
        )
        return {"wheel": whl.name, "stdlib": data_std, "active": data_cur}


def main() -> None:
    parser = argparse.ArgumentParser(description="10M-digit stress benchmark and wheel verification.")
    parser.add_argument(
        "--skip-10m-full",
        action="store_true",
        help="Skip full certified Engel/Pierce runs at 10^7 digits.",
    )
    args = parser.parse_args()
    run_10m_stress(skip_10m_full=args.skip_10m_full)
    run_1m_gmp_check()
    run_wheel_verification()


if __name__ == "__main__":
    main()
