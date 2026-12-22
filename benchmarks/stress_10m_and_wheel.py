"""10,000,000-digit stress benchmark (isolated per-algorithm RSS) and wheel end-to-end verification.

Run with gmpy2 (Engel + Pierce full 10M + 1M CF/Luroth + wheel check):
    PYTHONPATH=src uv run --no-project --with gmpy2 python3 benchmarks/stress_10m_and_wheel.py

Reproduce all 4 full-prefix columns at 10,000,000 digits with count & SHA-256 verification:
    PYTHONPATH=src uv run --no-project --with gmpy2 python3 benchmarks/stress_10m_and_wheel.py --full-all

Run with stdlib only (add --skip-10m-full to skip 10M full Engel/Pierce):
    PYTHONPATH=src python3 benchmarks/stress_10m_and_wheel.py --skip-10m-full
"""
from __future__ import annotations

import argparse
import gc
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile
from pathlib import Path
from typing import Any

import ceexp
import ceexp.expansions as _exp
from ceexp.constant import int_to_digits

import rss

REPO_ROOT = Path(__file__).resolve().parents[1]
ALL_FIVE_BUILTINS = ("engel", "pierce", "luroth", "continued_fraction", "greedy_egyptian")

EXPECTED_10M_DIGITS_SHA256 = "41ab39b5073aef10ab2f60282696ae0f0cf7648cd2338800474adadd387e3833"
EXPECTED_10M_FULL_COUNTS: dict[str, int] = {
    "engel": 6799,
    "pierce": 6787,
    "continued_fraction": 9701394,
    "luroth": 11254679,
}
EXPECTED_10M_FULL_SHA256: dict[str, str] = {
    "engel": "464c409c12070f55fc57b4b9c66771296176c891cd88cf27a23fec5966f5cb77",
    "pierce": "16a877e292317dcf85786f81ad257a669cbf5a0a188d265b48fccc38b723833e",
    "continued_fraction": "8a789c05e64177c4ce0317a73197c2a3b82abb46809fd4804a2d9ebb525af840",
    "luroth": "198f36130a81d3a0435c35a4d34d0a8957c218695c7f9fc22931f1afc84cc692",
}


def _rss_mib() -> float:
    """The peak resident set of this process in MiB (``benchmarks/rss.py``)."""
    return (rss.peak_rss_kib() or 0) / 1024.0


def _sha256_terms(terms: list[int] | tuple[int, ...]) -> str:
    h = hashlib.sha256()
    limit = sys.get_int_max_str_digits()
    safe_bits = 0 if limit == 0 else max(1, int((limit - 1) * 3.321928) - 2)
    for raw_term in terms:
        term = int(raw_term)
        s = str(term) if (limit == 0 or term.bit_length() <= safe_bits) else int_to_digits(term)
        h.update(s.encode("ascii"))
        h.update(b"\n")
    return h.hexdigest()


def _worker_gen(n_digits: int, out_path: Path) -> None:
    gc.collect()
    t0 = time.perf_counter()
    digits = ceexp.copeland_erdos_digits(n_digits)
    wall_s = time.perf_counter() - t0
    rss_mib = _rss_mib()
    sha = hashlib.sha256(digits.encode("ascii")).hexdigest()
    out_path.write_text(digits, encoding="ascii")
    print(json.dumps({"wall_s": wall_s, "rss_mib": rss_mib, "sha256": sha}))


def _worker_algo(algo: str, digits_path: Path, max_terms_raw: str) -> None:
    digits = digits_path.read_text(encoding="ascii")
    fn = getattr(ceexp, algo)
    max_terms = None if max_terms_raw == "none" else int(max_terms_raw)
    gc.collect()
    t0 = time.perf_counter()
    terms = ceexp.certified_interval(fn, digits, max_terms=max_terms)
    wall_s = time.perf_counter() - t0
    rss_mib = _rss_mib()
    digest = _sha256_terms(terms)
    print(json.dumps({"wall_s": wall_s, "terms": len(terms), "rss_mib": rss_mib, "sha256": digest}))


def _run_worker(args: list[str]) -> dict[str, Any]:
    env = os.environ.copy()
    src_dir = str(REPO_ROOT / "src")
    existing_pp = env.get("PYTHONPATH", "")
    pp_parts = [p for p in existing_pp.split(os.pathsep) if p] if existing_pp else []
    if src_dir not in pp_parts:
        env["PYTHONPATH"] = os.pathsep.join([src_dir, *pp_parts])
    proc = subprocess.run(
        [sys.executable, str(Path(__file__).resolve()), *args],
        cwd=REPO_ROOT,
        env=env,
        check=True,
        capture_output=True,
        text=True,
    )
    return json.loads(proc.stdout)


def run_10m_stress(*, skip_10m_full: bool = False, full_all: bool = False) -> dict[str, Any]:
    if skip_10m_full and full_all:
        raise ValueError("cannot combine --skip-10m-full and --full-all")
    engine = "gmpy2" if _exp.gmpy2 is not None else "stdlib"
    print(f"=== 1. 10,000,000-digit Copeland-Erdos Stress Benchmark (engine={engine}) ===")
    with tempfile.TemporaryDirectory() as tmp:
        digits_path = Path(tmp) / "ce_10m.txt"
        gen_res = _run_worker(["--_worker-gen", "10000000", str(digits_path)])
        t_gen = float(gen_res["wall_s"])
        rss_gen = float(gen_res["rss_mib"])
        digits_10m_sha = str(gen_res["sha256"])
        assert digits_10m_sha == EXPECTED_10M_DIGITS_SHA256, (
            f"10M digits SHA-256 mismatch: {digits_10m_sha} != {EXPECTED_10M_DIGITS_SHA256}"
        )
        print(
            f"  copeland_erdos_digits(10_000_000): {t_gen:.3f} s | "
            f"peak_rss={rss_gen:.1f} MiB | sha256={digits_10m_sha[:16]}"
        )

        report: dict[str, Any] = {
            "engine": engine,
            "digits_10m_sha256": digits_10m_sha,
            "digit_gen_10m_s": round(t_gen, 3),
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
        if full_all:
            configs.extend(
                [
                    ("engel", None, "full_10m"),
                    ("pierce", None, "full_10m"),
                    ("continued_fraction", None, "full_10m"),
                    ("luroth", None, "full_10m"),
                ]
            )
        elif not skip_10m_full and _exp.gmpy2 is not None:
            configs.extend([("engel", None, "full_10m"), ("pierce", None, "full_10m")])

        verified_full: list[str] = []
        for algo, max_terms, label in configs:
            mt_arg = "none" if max_terms is None else str(max_terms)
            res = _run_worker(["--_worker-algo", algo, str(digits_path), mt_arg])
            wall_s = float(res["wall_s"])
            n_terms = int(res["terms"])
            rss_after = float(res["rss_mib"])
            digest = str(res["sha256"])
            verified_tag = ""
            if label == "full_10m":
                exp_cnt = EXPECTED_10M_FULL_COUNTS[algo]
                exp_sha = EXPECTED_10M_FULL_SHA256[algo]
                assert n_terms == exp_cnt, f"{algo} 10M count {n_terms} != {exp_cnt}"
                assert digest == exp_sha, f"{algo} 10M sha256 {digest} != {exp_sha}"
                verified_tag = " [VERIFIED]"
                verified_full.append(f"{algo}={n_terms}")
            print(
                f"  {algo:18s} [{label:11s}] : {wall_s:7.3f} s | "
                f"terms={n_terms:10,d} | peak_rss={rss_after:6.1f} MiB | "
                f"sha256={digest[:16]}{verified_tag}"
            )
            report["runs"][f"{algo}:{label}"] = {
                "wall_s": round(wall_s, 4),
                "terms": n_terms,
                "peak_rss_mib": round(rss_after, 1),
                "sha256": digest,
            }

        if verified_full:
            print(f"  10M full-prefix count & SHA-256 verification PASS ({', '.join(verified_full)})")
    return report


def run_1m_gmp_check() -> dict[str, Any]:
    if _exp.gmpy2 is None:
        print("\n=== 2. 1,000,000-digit GMP Luroth & CF check skipped (gmpy2 not installed) ===")
        return {"skipped": True}

    print("\n=== 2. 1,000,000-digit GMP Luroth & CF Timing Check ===")
    with tempfile.TemporaryDirectory() as tmp:
        digits_path = Path(tmp) / "ce_1m.txt"
        _run_worker(["--_worker-gen", "1000000", str(digits_path)])
        out: dict[str, Any] = {}
        for algo in ("luroth", "continued_fraction"):
            res = _run_worker(["--_worker-algo", algo, str(digits_path), "none"])
            wall_s = float(res["wall_s"])
            n_terms = int(res["terms"])
            rss_after = float(res["rss_mib"])
            digest = str(res["sha256"])
            print(
                f"  {algo:18s} [full_1m] : {wall_s:6.3f} s | "
                f"terms={n_terms:7,d} | peak_rss={rss_after:6.1f} MiB | sha256={digest[:16]}"
            )
            out[algo] = {
                "wall_s": round(wall_s, 3),
                "terms": n_terms,
                "peak_rss_mib": round(rss_after, 1),
                "sha256": digest,
            }
        return out


_WHEEL_PROBE_CODE = r"""
import functools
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
    assert cert.schema_version == 2, cert.schema_version
    res = ceexp.verify_certificate(cert)
    assert res.ok, (algo, res)
    out["builtins"][algo] = {
        "count": len(cert.terms),
        "terms_sha256": cert.terms_sha256,
        "interval_sha256": cert.interval_sha256,
    }

# Partial guard fidelity inside built wheel
c_guard45 = ceexp.certify_expansion(functools.partial(ceexp.engel, guard=45), digits)
assert c_guard45.guard == 45 and c_guard45.schema_version == 2
assert ceexp.verify_certificate(ceexp.ExpansionCertificate.from_json(c_guard45.to_json())).ok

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
    parser.add_argument(
        "--full-all",
        action="store_true",
        help=(
            "Run and verify all 4 full-prefix columns (engel=6799, pierce=6787, "
            "continued_fraction=9701394, luroth=11254679) and SHA-256 digests at 10^7 digits."
        ),
    )
    parser.add_argument("--_worker-gen", nargs=2, metavar=("N_DIGITS", "OUT_PATH"), help=argparse.SUPPRESS)
    parser.add_argument(
        "--_worker-algo", nargs=3, metavar=("ALGO", "DIGITS_PATH", "MAX_TERMS"), help=argparse.SUPPRESS
    )
    args = parser.parse_args()
    if args._worker_gen is not None:
        _worker_gen(int(args._worker_gen[0]), Path(args._worker_gen[1]))
        return
    if args._worker_algo is not None:
        _worker_algo(args._worker_algo[0], Path(args._worker_algo[1]), args._worker_algo[2])
        return
    if args.skip_10m_full and args.full_all:
        parser.error("--skip-10m-full cannot be combined with --full-all")
    run_10m_stress(skip_10m_full=args.skip_10m_full, full_all=args.full_all)
    run_1m_gmp_check()
    run_wheel_verification()


if __name__ == "__main__":
    main()
