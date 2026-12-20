"""Boundary telemetry for `Int <-> PyLong` conversion under `abi3-py311` (B2.3, #354).

Measures under paired alternated A/A controls (A5.2):
1. Multi-word `int.from_bytes` / `int.to_bytes` boundary cost in `pi_interval` (100k..2M digits),
   full `zeta_interval(3)` (1k..5k digits), isolated 4-integer `pi_interval`-sized rational endpoints
   at 100k and 1M decimal digits, and `certify_rec_cf` (100k..1M digits).
2. The irreducible CPython `abi3-py311` `list[int]` boxing floor (`array('q').tolist()`, calling
   `PyList_New` + `PyLong_FromLongLong`) for the `i64` partial-quotient output of `certify_rec_cf`.
3. With ``--probe-pyo3-output``, builds an isolated temporary instrumented copy of `ceexp_py`
   (reusing `rust/target`, without modifying repository files or the native contract) to measure
   in-process `(extract_ns, kernel_ns, output_ns)` for `certify_rec_cf` with bit-for-bit output
   verification and alternated A/A controls.
"""

from __future__ import annotations

import argparse
import array
from collections.abc import Callable, Sequence
import importlib.util
import os
from pathlib import Path
import platform
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
import tomllib
from typing import Any, TypeVar

import ceexp
from ceexp import _backend

T = TypeVar("T")

_I64_MIN = -(1 << 63)
_I64_MAX = (1 << 63) - 1


def _fits_i64(n: int) -> bool:
    """Return True iff exact integer ``n`` fits in a signed 64-bit integer ``i64``."""
    if type(n) is not int:
        raise TypeError(f"expected exact int, got {type(n).__name__}")
    return _I64_MIN <= n <= _I64_MAX


def _to_le_bytes(n: int) -> bytes:
    """Encode ``|n|`` in minimal little-endian unsigned bytes (matching ``BigInt::extract``)."""
    if type(n) is not int:
        raise TypeError(f"expected exact int, got {type(n).__name__}")
    mag = -n if n < 0 else n
    nbytes = max(1, (mag.bit_length() + 7) // 8)
    return mag.to_bytes(nbytes, "little")


def _share_pct(part_ms: float, total_ms: float) -> float:
    """Return ``100 * part_ms / total_ms`` with strict positivity checks."""
    if part_ms < 0.0:
        raise ValueError(f"part_ms must be non-negative, got {part_ms!r}")
    if total_ms <= 0.0:
        raise ValueError(f"total_ms must be positive, got {total_ms!r}")
    return (part_ms / total_ms) * 100.0


def _best_alternated(
    fn_a: Callable[[], T],
    fn_b: Callable[[], T],
    rounds: int = 11,
    clock: Callable[[], float] = time.perf_counter,
) -> tuple[float, float, float, T]:
    """Run ``rounds`` alternated calls of ``fn_a`` and ``fn_b`` (reversing order on odd rounds).

    Returns ``(best_a_ms, best_b_ms, best_a_ms / best_b_ms, last_a)``.
    Passing the same callable for ``fn_a`` and ``fn_b`` yields an A/A control ratio.
    """
    if isinstance(rounds, bool) or not isinstance(rounds, int) or rounds <= 0:
        raise ValueError(f"rounds must be a positive int, got {rounds!r}")
    best_a = float("inf")
    best_b = float("inf")
    last_a: T | None = None
    for r in range(rounds):
        if r % 2 == 0:
            t0 = clock()
            last_a = fn_a()
            dt_a = (clock() - t0) * 1e3
            t1 = clock()
            fn_b()
            dt_b = (clock() - t1) * 1e3
        else:
            t1 = clock()
            fn_b()
            dt_b = (clock() - t1) * 1e3
            t0 = clock()
            last_a = fn_a()
            dt_a = (clock() - t0) * 1e3
        if dt_a < best_a:
            best_a = dt_a
        if dt_b < best_b:
            best_b = dt_b
    assert last_a is not None
    ratio = best_a / best_b if best_b > 0.0 else float("inf")
    return best_a, best_b, ratio, last_a


_PROBE_RUST_FN = r"""
#[pyfunction]
#[pyo3(signature = (lo_n, lo_d, hi_n, hi_d, max_terms, base_bits, /))]
fn _probe_certify_rec_cf_split<'py>(
    py: Python<'py>,
    lo_n: &Bound<'py, PyAny>,
    lo_d: &Bound<'py, PyAny>,
    hi_n: &Bound<'py, PyAny>,
    hi_d: &Bound<'py, PyAny>,
    max_terms: Option<usize>,
    base_bits: Option<u64>,
) -> PyResult<(Bound<'py, PyAny>, u64, u64, u64)> {
    let t0 = std::time::Instant::now();
    let lo_n: BigInt = lo_n.extract()?;
    let lo_d: BigInt = lo_d.extract()?;
    let hi_n: BigInt = hi_n.extract()?;
    let hi_d: BigInt = hi_d.extract()?;
    let extract_ns = t0.elapsed().as_nanos() as u64;

    let t1 = std::time::Instant::now();
    let raw = py
        .detach(|| expansions::certify_rec_cf(&lo_n.0, &lo_d.0, &hi_n.0, &hi_d.0, max_terms, base_bits))
        .map_err(to_py_err)?;
    let kernel_ns = t1.elapsed().as_nanos() as u64;

    let t2 = std::time::Instant::now();
    let py_list = terms_list(raw).into_pyobject(py)?.into_any();
    let output_ns = t2.elapsed().as_nanos() as u64;
    Ok((py_list, extract_ns, kernel_ns, output_ns))
}
"""


def _extract_probe_cargo_toml(rust_dir: Path) -> str:
    """Build standalone probe `Cargo.toml` reading workspace and `pyo3` metadata dynamically."""
    root_meta = tomllib.loads((rust_dir / "Cargo.toml").read_text(encoding="utf-8"))
    py_meta = tomllib.loads((rust_dir / "ceexp_py" / "Cargo.toml").read_text(encoding="utf-8"))
    ws_pkg = root_meta["workspace"]["package"]
    pyo3_dep = py_meta["dependencies"]["pyo3"]
    pyo3_version = pyo3_dep["version"] if isinstance(pyo3_dep, dict) else str(pyo3_dep)
    pyo3_features = pyo3_dep.get("features", ["abi3-py311"]) if isinstance(pyo3_dep, dict) else ["abi3-py311"]
    features_str = ", ".join(f'"{f}"' for f in pyo3_features)
    core_path = (rust_dir / "ceexp_core").resolve().as_posix()
    return (
        "[package]\n"
        'name = "ceexp_py_probe"\n'
        f'version = "{ws_pkg["version"]}"\n'
        f'edition = "{ws_pkg["edition"]}"\n'
        f'rust-version = "{ws_pkg["rust-version"]}"\n'
        "publish = false\n\n"
        "[lib]\n"
        'name = "_native_probe"\n'
        'crate-type = ["cdylib"]\n\n'
        "[features]\n"
        'default = ["parallel", "asm"]\n'
        'parallel = ["ceexp_core/parallel"]\n'
        'asm = ["ceexp_core/asm"]\n\n'
        "[dependencies]\n"
        f'ceexp_core = {{ path = "{core_path}", default-features = false }}\n'
        f"pyo3 = {{ version = \"{pyo3_version}\", features = [{features_str}] }}\n"
    )


def _build_and_load_pyo3_probe(repo_root: Path) -> tuple[Any, tempfile.TemporaryDirectory[str]]:
    """Build an isolated instrumented `ceexp_py` probe reusing `rust/target`."""
    rust_dir = repo_root / "rust"
    src_lib = (rust_dir / "ceexp_py" / "src" / "lib.rs").read_text(encoding="utf-8")
    anchor = "m.add_function(wrap_pyfunction!(certify_rec_cf, m)?)?;"
    if anchor not in src_lib:
        raise RuntimeError("certify_rec_cf registration anchor not found in rust/ceexp_py/src/lib.rs")
    patched_lib = src_lib.replace(
        anchor,
        anchor + "\n    m.add_function(wrap_pyfunction!(_probe_certify_rec_cf_split, m)?)?;",
        1,
    ) + "\n" + _PROBE_RUST_FN

    td = tempfile.TemporaryDirectory(prefix="ceexp_pyo3_probe_")
    probe_dir = Path(td.name)
    (probe_dir / "src").mkdir()
    (probe_dir / "src" / "lib.rs").write_text(patched_lib, encoding="utf-8")
    (probe_dir / "Cargo.toml").write_text(_extract_probe_cargo_toml(rust_dir), encoding="utf-8")
    shutil.copy2(rust_dir / "Cargo.lock", probe_dir / "Cargo.lock")

    env = os.environ.copy()
    target_dir = Path(env.get("CARGO_TARGET_DIR", str(rust_dir / "target"))).resolve()
    env["CARGO_TARGET_DIR"] = str(target_dir)
    subprocess.run(
        [
            "cargo",
            "build",
            "--offline",
            "--release",
            "--manifest-path",
            str(probe_dir / "Cargo.toml"),
            "--features",
            "pyo3/extension-module",
        ],
        env=env,
        check=True,
    )
    so_src = target_dir / "release" / "lib_native_probe.so"
    if not so_src.exists():
        raise RuntimeError(f"Expected built probe library at {so_src}")
    so_dst = probe_dir / "_native.abi3.so"
    shutil.copy2(so_src, so_dst)
    spec = importlib.util.spec_from_file_location("_native", so_dst)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Unable to load probe extension from {so_dst}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod, td


def _run_pyo3_output_probe(nat: Any, series: int = 2, rounds: int = 13) -> None:
    """Measure exact in-process `(extract, kernel, output)` split for `certify_rec_cf`."""
    repo_root = Path(__file__).resolve().parents[1]
    probe_mod, td = _build_and_load_pyo3_probe(repo_root)
    try:
        print("## 4. Direct PyO3 instrumentation (`certify_rec_cf` extract / kernel / output split)")
        print(
            "| Precision | Series | Terms | Extract med (ms) | Kernel med (ms) | Output med (ms) | "
            "Output share | Boundary share (extract+output) | A/A |"
        )
        print("| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
        for label, bits in [("100k digits", 332_193), ("1M digits", 3_321_928)]:
            lo, hi, b = nat.pi_interval(bits)
            denom = 1 << b
            ref_terms = nat.certify_rec_cf(lo, denom, hi, denom, 10_000_000, 1024)
            p_terms, _, _, _ = probe_mod._probe_certify_rec_cf_split(
                lo, denom, hi, denom, 10_000_000, 1024
            )
            if p_terms != ref_terms:
                raise RuntimeError(f"Probe output mismatch at {label}!")

            for s_idx in range(1, series + 1):
                ext_ms: list[float] = []
                ker_ms: list[float] = []
                out_ms: list[float] = []
                tot_shares_out: list[float] = []
                tot_shares_bnd: list[float] = []

                def _call_probe() -> list[int]:
                    res_p = probe_mod._probe_certify_rec_cf_split(
                        lo, denom, hi, denom, 10_000_000, 1024
                    )
                    if len(res_p[0]) != len(ref_terms):
                        raise RuntimeError("Length mismatch during alternated probe")
                    e_ms = res_p[1] / 1e6
                    k_ms = res_p[2] / 1e6
                    o_ms = res_p[3] / 1e6
                    total_i = e_ms + k_ms + o_ms
                    ext_ms.append(e_ms)
                    ker_ms.append(k_ms)
                    out_ms.append(o_ms)
                    tot_shares_out.append(_share_pct(o_ms, total_i))
                    tot_shares_bnd.append(_share_pct(e_ms + o_ms, total_i))
                    return res_p[0]

                def _call_ref() -> list[int]:
                    res_r = nat.certify_rec_cf(lo, denom, hi, denom, 10_000_000, 1024)
                    if len(res_r) != len(ref_terms):
                        raise RuntimeError("Reference length mismatch during alternated probe")
                    return res_r

                _, _, aa, _ = _best_alternated(_call_probe, _call_ref, rounds=rounds)
                status = "valid" if 0.99 <= aa <= 1.01 else "noisy"
                print(
                    f"| {label} | {s_idx} | {len(ref_terms):,} | "
                    f"{statistics.median(ext_ms):.3f} | {statistics.median(ker_ms):.2f} | "
                    f"{statistics.median(out_ms):.3f} | {statistics.median(tot_shares_out):.3f} % | "
                    f"{statistics.median(tot_shares_bnd):.3f} % | {aa:.4f} ({status}) |"
                )
    finally:
        td.cleanup()


def main(
    argv: Sequence[str] | None = None,
    *,
    pi_cases: Sequence[tuple[str, int, int]] = (
        ("100k digits", 332_193, 11),
        ("1M digits", 3_321_928, 7),
        ("2M digits", 6_643_856, 5),
    ),
    zeta_cases: Sequence[tuple[int, int]] = ((1_000, 11), (3_000, 7), (5_000, 5)),
    isolated_cases: Sequence[tuple[str, int]] = (
        ("100k digits", 332_193),
        ("1M digits", 3_321_928),
    ),
    cf_cases: Sequence[tuple[str, int, int]] = (
        ("100k digits", 332_193, 11),
        ("300k digits", 996_579, 7),
        ("1M digits", 3_321_928, 5),
    ),
    proxy_rounds: int = 11,
) -> None:
    parser = argparse.ArgumentParser(description="Int <-> PyLong boundary crossing telemetry (B2.3, #354)")
    parser.add_argument(
        "--probe-pyo3-output",
        action="store_true",
        help="Also build an isolated temporary PyO3 probe to measure extract/kernel/output split.",
    )
    parser.add_argument(
        "--probe-only",
        action="store_true",
        help="Run only the isolated temporary PyO3 extract/kernel/output probe.",
    )
    args = parser.parse_args(argv)

    nat = _backend._NATIVE
    if nat is None:
        raise RuntimeError("Native Rust backend (ceexp_core) is not installed.")

    print(f"Python: {sys.version.split()[0]} ({platform.machine()}, {platform.system()})")
    print(f"ceexp: {ceexp.__version__} | backend: {_backend.current_backend()}")
    print()

    if args.probe_only:
        _run_pyo3_output_probe(nat)
        return

    print("## 1. `pi_interval` (Chudnovsky, output `BigInt` x 2 via `int.from_bytes`)")
    print("| Precision | Bits | Total (ms) | A/A | `from_bytes` x2 (ms) | Multi-word share |")
    print("| :--- | ---: | ---: | ---: | ---: | ---: |")
    for label, bits, rounds in pi_cases:
        fn = lambda bits=bits: nat.pi_interval(bits)  # noqa: E731
        tot_ms, _, aa, (lo, hi, _b) = _best_alternated(fn, fn, rounds)
        b_lo = _to_le_bytes(lo)
        b_hi = _to_le_bytes(hi)
        fb_fn = lambda b_lo=b_lo, b_hi=b_hi: (  # noqa: E731
            int.from_bytes(b_lo, "little"),
            int.from_bytes(b_hi, "little"),
        )
        fb_ms, _, _, _ = _best_alternated(fb_fn, fb_fn, proxy_rounds)
        print(
            f"| {label} | {bits:,} | {tot_ms:.2f} | {aa:.4f} | "
            f"{fb_ms:.3f} | {_share_pct(fb_ms, tot_ms):.3f} % |"
        )
    print()

    print("## 2a. `zeta_interval(3)` end-to-end (Euler-Maclaurin, output `BigInt` x 4)")
    print("| Digits | Max bits | Cold (ms) | Warm (ms) | A/A | `from_bytes` x4 (ms) | Share (warm) |")
    print("| :--- | ---: | ---: | ---: | ---: | ---: | ---: |")
    for digits, rounds in zeta_cases:
        nat.zeta_clear_cache()
        t0 = time.perf_counter()
        iv = ceexp.zeta_interval(3, digits)
        cold_ms = (time.perf_counter() - t0) * 1e3
        zfn = lambda digits=digits: ceexp.zeta_interval(3, digits)  # noqa: E731
        warm_ms, _, aa, iv = _best_alternated(zfn, zfn, rounds)
        nums = [iv.lo.numerator, iv.lo.denominator, iv.hi.numerator, iv.hi.denominator]
        bs = [_to_le_bytes(x) for x in nums]
        fb_fn = lambda bs=bs: [int.from_bytes(x, "little") for x in bs]  # noqa: E731
        fb_ms, _, _, _ = _best_alternated(fb_fn, fb_fn, proxy_rounds)
        max_bits = max(x.bit_length() for x in nums)
        print(
            f"| {digits:,} | {max_bits:,} | {cold_ms:.2f} | {warm_ms:.2f} | {aa:.4f} | "
            f"{fb_ms:.4f} | {_share_pct(fb_ms, warm_ms):.4f} % |"
        )
    print()

    print("## 2b. Isolated 4-integer `pi_interval`-sized rational endpoints at 100k and 1M decimal digits")
    print("| Digits | Bits/int | `from_bytes` x4 (ms) | A/A | `to_bytes` x4 (ms) | A/A |")
    print("| :--- | ---: | ---: | ---: | ---: | ---: |")
    for label, bits in isolated_cases:
        lo, hi, b = nat.pi_interval(bits)
        den = 1 << b
        nums = [lo, den, hi, den]
        bs = [_to_le_bytes(x) for x in nums]
        fb_fn = lambda bs=bs: [int.from_bytes(x, "little") for x in bs]  # noqa: E731
        tb_fn = lambda nums=nums: [_to_le_bytes(x) for x in nums]  # noqa: E731
        fb_ms, _, aa_fb, _ = _best_alternated(fb_fn, fb_fn, proxy_rounds)
        tb_ms, _, aa_tb, _ = _best_alternated(tb_fn, tb_fn, proxy_rounds)
        print(
            f"| {label} | {bits:,} | {fb_ms:.3f} | {aa_fb:.4f} | {tb_ms:.3f} | {aa_tb:.4f} |"
        )
    print()

    print("## 3. `certify_rec_cf` (input `BigInt` x 4 + output `list[int]` boxing floor)")
    print(
        "| Precision | Terms | Non-i64 | Total (ms) | A/A | `to_bytes` x4 (ms) | "
        "Input share | `array('q').tolist()` (ms) | C boxing floor |"
    )
    print("| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for label, bits, rounds in cf_cases:
        lo, hi, b = nat.pi_interval(bits)
        denom = 1 << b
        cf_fn = lambda lo=lo, hi=hi, denom=denom: nat.certify_rec_cf(  # noqa: E731
            lo, denom, hi, denom, 10_000_000, 1024
        )
        tot_ms, _, aa, terms = _best_alternated(cf_fn, cf_fn, rounds)
        nums = [lo, denom, hi, denom]
        tb_fn = lambda nums=nums: [_to_le_bytes(x) for x in nums]  # noqa: E731
        tb_ms, _, _, _ = _best_alternated(tb_fn, tb_fn, proxy_rounds)
        non_i64 = sum(1 for t in terms if not _fits_i64(t))
        arr = array.array("q", terms) if non_i64 == 0 else None
        if arr is not None:
            box_fn = lambda arr=arr: arr.tolist()  # noqa: E731
            box_ms, _, _, _ = _best_alternated(box_fn, box_fn, proxy_rounds)
            box_str = f"{box_ms:.3f}"
            box_share = f"{_share_pct(box_ms, tot_ms):.3f} %"
        else:
            box_str = "N/A"
            box_share = "N/A"
        print(
            f"| {label} | {len(terms):,} | {non_i64} | {tot_ms:.2f} | {aa:.4f} | "
            f"{tb_ms:.3f} | {_share_pct(tb_ms, tot_ms):.3f} % | {box_str} | {box_share} |"
        )
    if args.probe_pyo3_output:
        print()
        _run_pyo3_output_probe(nat)


if __name__ == "__main__":
    main()
