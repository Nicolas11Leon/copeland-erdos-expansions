"""Differential tests comparing recursive affine block certification against the reference kernel."""

import random
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import ceexp  # noqa: E402
from ceexp.benchmark import _champernowne_digits  # noqa: E402
from ceexp.expansions import (  # noqa: E402
    _certified_block_recursive,
    _certified_single_pass_reference,
)
from ceexp.verify import verify_bfile  # noqa: E402


class TestBlockCertification(unittest.TestCase):
    def test_differential_against_reference_across_constants_and_modes(self) -> None:
        # Compare new recursive block kernel == single-pass reference across all 3 modes,
        # 3 constant families (Copeland-Erdos, Champernowne, random digits), and multiple N.
        rng = random.Random(20261202)
        for n_digits in (300, 1500, 5000, 15000):
            constants = {
                "copeland_erdos": ceexp.copeland_erdos_digits(n_digits),
                "champernowne": "".join(str(d) for d in _champernowne_digits(n_digits, 10)),
                "random": "".join(str(rng.randrange(10)) for _ in range(n_digits)),
            }
            for name, digits in constants.items():
                if digits[0] == "0":
                    digits = "1" + digits[1:]
                for mode in ("engel", "pierce", "luroth"):
                    ref = _certified_single_pass_reference(mode, digits)
                    got = _certified_block_recursive(mode, digits, base_bits=1024)
                    self.assertEqual(
                        got,
                        ref,
                        f"mismatch for mode={mode}, constant={name}, N={n_digits}",
                    )

    def test_differential_with_max_terms_caps_and_edge_cases(self) -> None:
        digits = ceexp.copeland_erdos_digits(6000)
        for mode in ("engel", "pierce", "luroth"):
            for cap in (0, 1, 7, 50):
                ref = _certified_single_pass_reference(mode, digits, max_terms=cap)
                got = _certified_block_recursive(mode, digits, max_terms=cap, base_bits=512)
                self.assertEqual(got, ref, f"cap mismatch for mode={mode}, cap={cap}")
        # Near-boundary digits (very close to 0 and very close to 1)
        for edge in ("0" * 1500 + "123456", "9" * 1500 + "876543"):
            for mode in ("engel", "pierce", "luroth"):
                ref = _certified_single_pass_reference(mode, edge)
                got = _certified_block_recursive(mode, edge, base_bits=512)
                self.assertEqual(got, ref, f"edge mismatch for mode={mode}")

    @unittest.skipUnless(
        (ROOT / "data" / "b_engel_copeland_erdos_1000.txt").exists(),
        "requires full repository checkout (data/)",
    )
    def test_bfile_verification_with_recursive_block_kernel(self) -> None:
        bfile = ROOT / "data" / "b_engel_copeland_erdos_1000.txt"
        digits = ceexp.copeland_erdos_digits(250_000)
        res = verify_bfile(bfile, ceexp.engel, digits)
        self.assertEqual(res.status, "OK", res.detail)


if __name__ == "__main__":
    unittest.main()
