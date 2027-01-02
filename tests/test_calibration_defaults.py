"""``benchmarks/calibrate_thresholds.py`` measures each candidate against the default of the Rust sources.

The defaults live in the Rust sources, some with a value of their own on aarch64. The script
repeats them, and a stale copy would score the candidates against a threshold that no build
uses (V421-5.1, #515).
"""

from __future__ import annotations

import re
import sys
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "benchmarks" / "calibrate_thresholds.py"
SOURCES = [
    ROOT / "rust" / name
    for name in (
        "ceexp_bigint/src/mul.rs",
        "ceexp_bigint/src/div.rs",
        "ceexp_bigint/src/gcd.rs",
        "ceexp_bigint/src/ntt.rs",
        "ceexp_core/src/operators.rs",
        "ceexp_core/src/elementary/fixed.rs",
    )
]
if not all(path.exists() for path in (SCRIPT, *SOURCES)):
    raise unittest.SkipTest("the calibration script and the Rust sources are not packaged together")
if str(SCRIPT.parent) not in sys.path:
    sys.path.insert(0, str(SCRIPT.parent))

import calibrate_thresholds  # noqa: E402

TUNED = re.compile(
    r'tuned\(\s*option_env!\("CEEXP_TUNE_(\w+)"\),\s*'
    r'(?:(\d+)|if cfg!\(target_arch = "aarch64"\) \{\s*(\d+)\s*\} else \{\s*(\d+)\s*\})'
)


def engine_defaults() -> dict[str, tuple[int, int]]:
    """Name -> the default on aarch64 and the one elsewhere, from the Rust sources."""
    found = {}
    for path in SOURCES:
        for name, both, arm, other in TUNED.findall(path.read_text(encoding="utf-8")):
            found[name] = (int(both or arm), int(both or other))
    del found["NTT_MODE"]  # the switch of the calibration of the transforms, not a threshold
    return found


class TestCalibrationDefaults(unittest.TestCase):
    def test_the_script_and_the_engine_agree_on_each_architecture(self) -> None:
        defaults = engine_defaults()
        self.assertEqual({step.name for step in calibrate_thresholds.STEPS}, set(defaults))
        for column, machine in enumerate(("aarch64", "x86_64")):
            with mock.patch.object(calibrate_thresholds.platform, "machine", return_value=machine):
                for step in calibrate_thresholds.STEPS:
                    with self.subTest(threshold=step.name, machine=machine):
                        self.assertEqual(step.current, defaults[step.name][column])


if __name__ == "__main__":
    unittest.main()
