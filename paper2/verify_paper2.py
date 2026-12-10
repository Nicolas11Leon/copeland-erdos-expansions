#!/usr/bin/env python3
"""Verification driver for Paper 2: "Luroth perturbation, m-bonacci Pierce
remainder chains, and Laurent theory for concatenation constants".

Runs the exact-arithmetic theorem checks of ``tests/test_paper2_theorems.py``
(General Luroth perturbation theorem, Table 1, m-bonacci Pierce chains and the
universal CE_b thresholds) under the active backend (gmpy2 if installed, else
stdlib) and again under ``ceexp._backend.force_stdlib()``.  Exits with a
non-zero status if any check fails.

Run via:
    PYTHONPATH=src python3 paper2/verify_paper2.py
"""
from __future__ import annotations

import sys
import time
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
TESTS_DIR = REPO_ROOT / "tests"
for _p in (str(SRC_DIR), str(TESTS_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from ceexp import _backend  # noqa: E402


def _run_suite(label: str) -> bool:
    import test_paper2_theorems as mod

    suite = unittest.defaultTestLoader.loadTestsFromModule(mod)
    t0 = time.perf_counter()
    result = unittest.TextTestRunner(verbosity=0, stream=sys.stdout).run(suite)
    ok = result.wasSuccessful()
    print(
        f"[{label}] {result.testsRun} checks, "
        f"{len(result.failures)} failures, {len(result.errors)} errors "
        f"in {time.perf_counter() - t0:.2f}s -> {'OK' if ok else 'FAIL'}"
    )
    return ok


def main() -> int:
    active = "gmpy2" if _backend.HAS_GMPY2 else "stdlib"
    ok = _run_suite(f"default backend: {active}")
    with _backend.force_stdlib():
        ok = _run_suite("force_stdlib()") and ok
    if ok:
        print("ALL PAPER 2 VERIFICATIONS PASSED WITH 0 ERRORS.")
        return 0
    print("PAPER 2 VERIFICATION FAILED.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
