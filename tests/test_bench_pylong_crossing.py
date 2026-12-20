"""Unit tests for the B2.3 PyLong crossing telemetry harness (`benchmarks/bench_pylong_crossing.py`)."""

from __future__ import annotations

import contextlib
import io
from pathlib import Path
import sys
import unittest
from unittest import mock

BENCH_DIR = Path(__file__).resolve().parents[1] / "benchmarks"
if not (BENCH_DIR / "bench_pylong_crossing.py").exists():
    raise unittest.SkipTest("benchmarks/bench_pylong_crossing.py is not packaged in sdist")
if str(BENCH_DIR) not in sys.path:
    sys.path.insert(0, str(BENCH_DIR))

import bench_pylong_crossing as bpc  # noqa: E402


class TestBenchPylongCrossing(unittest.TestCase):
    def test_fits_i64_exact_boundaries(self) -> None:
        # Kills `bit_length() >= 63` bug on 2**62 and off-by-one boundary mutations.
        for inside in (0, 1, -1, 1 << 62, -(1 << 62), (1 << 63) - 1, -(1 << 63)):
            self.assertTrue(bpc._fits_i64(inside), f"expected {inside} to fit in i64")
        for outside in (1 << 63, -(1 << 63) - 1, 1 << 64, -(1 << 100)):
            self.assertFalse(bpc._fits_i64(outside), f"expected {outside} outside i64")
        class _IntSub(int):
            pass

        with self.assertRaises(TypeError):
            bpc._fits_i64(True)
        with self.assertRaises(TypeError):
            bpc._fits_i64(_IntSub(7))

    def test_to_le_bytes_roundtrip_including_negatives_and_giants(self) -> None:
        class _IntSub(int):
            pass

        giant = (10**4500) + 7
        for val in (0, 1, -1, 255, 256, -255, -256, (1 << 63) - 1, -(1 << 63), 1 << 64, giant, -giant):
            raw = bpc._to_le_bytes(val)
            expected_len = max(1, (abs(val).bit_length() + 7) // 8)
            self.assertEqual(
                len(raw), expected_len, f"non-minimal byte length for bit_length={val.bit_length()}"
            )
            self.assertEqual(int.from_bytes(raw, "little"), abs(val))
        with self.assertRaises(TypeError):
            bpc._to_le_bytes(False)
        with self.assertRaises(TypeError):
            bpc._to_le_bytes(_IntSub(42))

    def test_best_alternated_picks_minimum_and_computes_ratio(self) -> None:
        # Deterministic synthetic clock: round 0 (a=0.05s, b=0.04s), round 1 (b=0.02s, a=0.01s),
        # round 2 (a=0.03s, b=0.06s) -> best_a = 10 ms, best_b = 20 ms, ratio = 0.5.
        ticks = iter([0.0, 0.05, 0.05, 0.09, 0.10, 0.12, 0.12, 0.13, 0.20, 0.23, 0.23, 0.29])
        calls: list[str] = []

        def fn_a() -> str:
            calls.append("a")
            return "res_a"

        def fn_b() -> str:
            calls.append("b")
            return "res_b"

        best_a, best_b, ratio, last = bpc._best_alternated(
            fn_a, fn_b, rounds=3, clock=lambda: next(ticks)
        )
        self.assertEqual(calls, ["a", "b", "b", "a", "a", "b"])
        self.assertAlmostEqual(best_a, 10.0, places=9)
        self.assertAlmostEqual(best_b, 20.0, places=9)
        self.assertAlmostEqual(ratio, 0.5, places=9)
        self.assertEqual(last, "res_a")

        with self.assertRaises(ValueError):
            bpc._best_alternated(fn_a, fn_b, rounds=0)
        with self.assertRaises(ValueError):
            bpc._best_alternated(fn_a, fn_b, rounds=True)

    def test_share_pct_exact_and_validation(self) -> None:
        self.assertAlmostEqual(bpc._share_pct(1.5, 60.0), 2.5, places=12)
        self.assertAlmostEqual(bpc._share_pct(0.0, 10.0), 0.0, places=12)
        with self.assertRaises(ValueError):
            bpc._share_pct(-0.1, 10.0)
        with self.assertRaises(ValueError):
            bpc._share_pct(1.0, 0.0)
        with self.assertRaises(ValueError):
            bpc._share_pct(1.0, -5.0)

    def test_pyo3_probe_anchor_matches_rust_bridge(self) -> None:
        rust_dir = Path(__file__).resolve().parents[1] / "rust"
        rust_lib = rust_dir / "ceexp_py" / "src" / "lib.rs"
        if not rust_lib.exists():
            self.skipTest("rust/ceexp_py/src/lib.rs is not packaged in sdist")
        src = rust_lib.read_text(encoding="utf-8")
        self.assertIn("m.add_function(wrap_pyfunction!(certify_rec_cf, m)?)?;", src)
        self.assertIn("_probe_certify_rec_cf_split", bpc._PROBE_RUST_FN)
        probe_toml = bpc._extract_probe_cargo_toml(rust_dir)
        self.assertIn('abi3-py311', probe_toml)
        self.assertIn('ceexp_core', probe_toml)

    def test_main_smoke_and_non_i64_counting(self) -> None:
        # Smoke-tests main() end-to-end with minimal sizes and kills F5 (inverted non-i64 count).
        class _FakeNat:
            def pi_interval(self, bits: int) -> tuple[int, int, int]:
                lo = (3 << bits) + (1 << max(0, bits - 3))
                return lo, lo + 1, bits

            def zeta_clear_cache(self) -> None:
                return None

            def certify_rec_cf(
                self,
                lo_n: int,
                lo_d: int,
                hi_n: int,
                hi_d: int,
                max_terms: int,
                base_bits: int,
            ) -> list[int]:
                # 3 terms inside i64, 1 term outside i64 (2**70).
                if lo_n.bit_length() > 100:
                    return [3, 7, 15, 1 << 70]
                return [3, 7, 15, 1]

        buf = io.StringIO()
        with (
            mock.patch.object(bpc._backend, "_NATIVE", _FakeNat()),
            contextlib.redirect_stdout(buf),
        ):
            bpc.main(
                argv=[],
                pi_cases=[("tiny", 64, 2)],
                zeta_cases=[(20, 2)],
                isolated_cases=[("tiny", 64)],
                cf_cases=[("all-i64", 64, 2), ("one-big", 128, 2)],
                proxy_rounds=2,
            )
        out = buf.getvalue()
        self.assertIn("| all-i64 | 4 | 0 |", out)
        self.assertIn("| one-big | 4 | 1 |", out)
        self.assertIn("| N/A | N/A |", out)


if __name__ == "__main__":
    unittest.main()
