"""The findings of the 2026-12-25 audit of ceexp 4.2.0, as the behaviour the 4.2.1 tickets must reach.

Each test states the correct behaviour of one reproduction of the audit (areas S03, S04, S05, S07,
S08, S11, S12, S13 and S16 of ``docs/plans/BACKLOG_V4_2_1.md``), or of a finding of the 4.2.1 cycle
(``V421-2.5`` and ``V421-2.6``), and fails on 4.2.0, so it carries ``unittest.expectedFailure`` until its ticket
lands. The ticket removes the decorator in the same
change: an unexpected success makes the suite fail, so a fix cannot land without turning its
reproduction into an ordinary test. ``tests/test_frozen_v4_2_0.py`` checks the same areas on
wider grids, and lets a known failure change only into the oracle's answer.

The four reproductions that do not end on 4.2.0 run under a guard: the self-extension of a batch
stops after 64 rows, and the elementary functions on wide initial enclosures, the verification
of certificates of rational intervals far above 1, and the exact points of greedy Egyptian and
Lüroth run in a child process with a time limit. The batches of a million rows and the thermometer
of 200,000 terms, which end in ``MemoryError`` on 4.2.0 under the audit's budget of address space,
run in a child process under such a limit.
"""

from __future__ import annotations

import dataclasses
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
from collections.abc import Callable, Sequence
from fractions import Fraction
from pathlib import Path
from typing import Any

from ceexp.certificate import CeexpBlockWriter, ExpansionCertificate
from ceexp.compute.interval_ops import BinInterval
from ceexp.compute.real import NLPReal
from ceexp.engine.runner import ExperimentMatrix
from ceexp.experimental.batch import ScaledRationalBatch
from ceexp.generators.rings import PrimePurityCertificate, certify_prime_purity_thresholds
from ceexp.operators.positional import concat_digits

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATES = ROOT / "tests" / "fixtures" / "certificates_v4_0_0.json"


class _SevenBytes(io.RawIOBase):
    """A destination that takes at most seven bytes a call, like a pipe or a socket can."""

    def __init__(self) -> None:
        self.data = bytearray()

    def writable(self) -> bool:
        return True

    def write(self, b: Any) -> int:
        chunk = bytes(memoryview(b)[:7])
        self.data += chunk
        return len(chunk)


class _Guarded(ScaledRationalBatch):
    """A batch that refuses a 65th appended row, so that a runaway extension stops."""

    __slots__ = ("calls",)

    def __init__(self, scale: int, values: Sequence[int] = ()) -> None:
        self.calls = 0
        super().__init__(scale, values)

    def append(self, value: Any) -> None:
        self.calls += 1
        if self.calls > 64:
            raise RuntimeError("the extension kept reading the rows it was adding")
        super().append(value)


def _writer(block_size: int) -> CeexpBlockWriter:
    text = next(iter(json.loads(CERTIFICATES.read_text(encoding="utf-8"))["certificates"].values()))
    cert = ExpansionCertificate.from_json(text)
    writer = CeexpBlockWriter(
        algorithm=cert.algorithm,
        lo_num=cert.lo_num,
        hi_num=cert.hi_num,
        den=cert.den,
        digits=cert.digits,
        block_size=block_size,
        ceexp_version="4.2.0",
        engine="stdlib",
    )
    writer.write(cert.terms)
    return writer


def _digits(seq: Sequence[int]) -> str:
    return concat_digits(seq, max_digits=40)


class TestAuditV421(unittest.TestCase):
    # --- S07, V421-1.2 (#498) ----------------------------------------------------------------

    def test_finish_into_delivers_every_byte_to_a_destination_that_takes_seven_a_call(self) -> None:
        expected = _writer(4).finish()
        sink = _SevenBytes()
        length = _writer(4).finish_into(sink)
        self.assertEqual(bytes(sink.data), expected)
        self.assertEqual(length, len(expected))

    # --- S08 and S12, V421-1.3 (#499) --------------------------------------------------------

    def test_a_batch_extended_by_itself_doubles(self) -> None:
        b = _Guarded(1, [1, 2])
        b.extend(b)
        self.assertEqual(list(b), [1, 2, 1, 2])

    def test_a_batch_extended_by_an_iterator_over_itself_doubles(self) -> None:
        b = _Guarded(1, [1, 2])
        b.extend(iter(b))
        self.assertEqual(list(b), [1, 2, 1, 2])

    def test_concatenation_reads_no_term_it_does_not_use(self) -> None:
        it = iter([1, 2, 3, 4])
        self.assertEqual(concat_digits(it, max_terms=0), "")
        self.assertEqual(list(it), [1, 2, 3, 4])
        it = iter([1, 2, 3, 4])
        self.assertEqual(concat_digits(it, max_terms=2), "12")
        self.assertEqual(list(it), [3, 4])
        it = iter([1, 2, 3])
        self.assertEqual(concat_digits(it, max_digits=0), "")
        self.assertEqual(list(it), [1, 2, 3])

    # --- S16, V421-1.4 (#500) ----------------------------------------------------------------

    def _matrix(self, cache: str, family: str, operator: str) -> ExperimentMatrix:
        return ExperimentMatrix({family: [2, 3, 5, 7, 11, 13]}, {operator: _digits}, cache_dir=cache)

    def test_the_cache_keeps_apart_names_that_only_differ_by_where_a_nul_falls(self) -> None:
        with tempfile.TemporaryDirectory() as cache:
            self._matrix(cache, "A\0B", "C").run()
            cell = self._matrix(cache, "A", "B\0C").run().cells[0]
            self.assertEqual((cell.family, cell.operator), ("A", "B\0C"))

    def test_a_tampered_cache_entry_is_computed_again(self) -> None:
        with tempfile.TemporaryDirectory() as cache:
            fresh = self._matrix(cache, "primes", "concat").run().cells[0]
            (entry,) = Path(cache).glob("*.json")
            data = json.loads(entry.read_text(encoding="utf-8"))
            data["max_cf_term"] = -7
            entry.write_text(json.dumps(data), encoding="utf-8")
            self.assertEqual(self._matrix(cache, "primes", "concat").run().cells[0], fresh)

    def test_a_truncated_cache_entry_is_computed_again(self) -> None:
        with tempfile.TemporaryDirectory() as cache:
            fresh = self._matrix(cache, "primes", "concat").run().cells[0]
            (entry,) = Path(cache).glob("*.json")
            text = entry.read_text(encoding="utf-8")
            entry.write_text(text[: len(text) // 2], encoding="utf-8")
            self.assertEqual(self._matrix(cache, "primes", "concat").run().cells[0], fresh)

    # --- S05, V421-2.1 (#502) ----------------------------------------------------------------

    def test_the_expansions_of_one_third(self) -> None:
        third = NLPReal(Fraction(1, 3))
        self.assertEqual(third.engel(1, max_digits=200), [3])
        self.assertEqual(third.pierce(1, max_digits=200), [3])
        self.assertEqual(third.luroth(1, max_digits=200), [3])
        self.assertEqual(third.cf(2, max_digits=200), [0, 3])

    # --- S04, V421-2.2 (#503) ----------------------------------------------------------------

    def test_a_real_power_of_a_tiny_positive_base_on_a_fresh_object(self) -> None:
        # (2**-128)**2 = 2**-256 > 0: the base is positive, whatever its first enclosure.
        x = NLPReal(Fraction(1, 1 << 128)) ** NLPReal(2)
        self.assertEqual(x.digits(10, rounding="nearest"), "0.0000000000")
        self.assertEqual((NLPReal(Fraction(1, 1 << 128)) ** NLPReal(2)).digits(10, rounding="ceil"), "0.0000000001")

    def test_a_quotient_by_a_tiny_divisor_on_a_fresh_object(self) -> None:
        one = NLPReal(lambda bits: BinInterval(1 << bits, 1 << bits, bits))
        quotient = one / NLPReal(Fraction(1, 1 << 5000))
        self.assertEqual(quotient.digits(0, rounding="floor"), str(2**5000))

    # --- S03, V421-2.3 (#504) ----------------------------------------------------------------

    def test_atan_and_ln_of_values_whose_first_enclosures_are_wide(self) -> None:
        # The oracles give [-1, 1] and [1, 2**200] below 150 bits, then the points 0 and 1. 4.2.0
        # does not return within minutes, so the queries run in a child process with a limit.
        code = (
            "from ceexp.compute.interval_ops import BinInterval\n"
            "from ceexp.compute.real import NLPReal, atan, ln\n"
            "def wide_zero(b):\n"
            "    return BinInterval(-(1 << b), 1 << b, b) if b < 150 else BinInterval(0, 0, b)\n"
            "def wide_one(b):\n"
            "    return BinInterval(1 << b, 1 << (b + 200), b) if b < 150 else BinInterval(1 << b, 1 << b, b)\n"
            "print(atan(NLPReal(wide_zero)).digits(10, rounding='nearest'))\n"
            "print(ln(NLPReal(wide_one)).digits(10, rounding='nearest'))\n"
        )
        try:
            out = subprocess.run(
                [sys.executable, "-c", code], capture_output=True, text=True, timeout=5, env=dict(os.environ)
            )
        except subprocess.TimeoutExpired:
            self.fail("atan and ln of the wide enclosures did not return within 5 seconds")
        self.assertEqual(out.stdout.split(), ["0.0000000000", "0.0000000000"], out.stderr[-2000:])

    # --- S11, V421-3.5 (#510) ----------------------------------------------------------------

    def test_tampered_witness_certificates_are_refused(self) -> None:
        tampered: dict[str, Callable[[PrimePurityCertificate], PrimePurityCertificate]] = {
            "base as float": lambda c: dataclasses.replace(c, base=float(c.base)),
            "lower_threshold as float": lambda c: dataclasses.replace(c, lower_threshold=float(c.lower_threshold)),
            "lower_witness over zero": lambda c: dataclasses.replace(c, lower_witness=(c.lower_witness[0], 0)),
            "lower_window as float": lambda c: dataclasses.replace(c, lower_window=float(c.lower_window)),
            "upper_threshold as text": lambda c: dataclasses.replace(c, upper_threshold=str(c.upper_threshold)),
            "upper_witness as floats": lambda c: dataclasses.replace(c, upper_witness=tuple(map(float, c.upper_witness))),
            "upper_window as None": lambda c: dataclasses.replace(c, upper_window=None),
        }
        cert = certify_prime_purity_thresholds(10)
        self.assertTrue(cert.verify())
        outcomes = {}
        for label, tamper in tampered.items():
            try:
                outcomes[label] = tamper(cert).verify()
            except Exception as exc:  # a verifier answers False; it does not raise on bad data
                outcomes[label] = type(exc).__name__
        self.assertEqual(outcomes, dict.fromkeys(tampered, False))


    # --- V421-2.5 (#535) ----------------------------------------------------------------------

    def test_certificates_of_rational_intervals_far_above_one_get_a_verdict(self) -> None:
        # Engel and greedy Egyptian take a term 1 and lo - den per step from an interval above 1,
        # and 4.2.0 keeps each term in a list: with a numerator of 31 digits, about 8.3e28 steps,
        # it never returns. The verdict is the one of the definition: 8.3e28 terms 1, then
        # [5/12, 6/12], whose first terms differ. The child has a time limit, and a memory limit
        # where the platform allows one.
        code = (
            "import dataclasses\n"
            "import re\n"
            "from fractions import Fraction\n"
            "try:\n"
            "    import resource\n"
            "    resource.setrlimit(resource.RLIMIT_AS, (2 << 30, 2 << 30))\n"
            "except (ImportError, ValueError, OSError):\n"
            "    pass\n"
            "from ceexp.certificate import (_compute_interval_sha256, _compute_terms_sha256,\n"
            "    certify_rational_interval, verify_certificate)\n"
            "lo, hi, den = '1' + '0' * 29 + '1', '1' + '0' * 29 + '2', '12'\n"
            "for algo in ('engel', 'greedy_egyptian'):\n"
            "    c = certify_rational_interval(algo, Fraction(1, 3), Fraction(1, 2))\n"
            "    c = dataclasses.replace(c, lo_num=lo, hi_num=hi, den=den, terms=(),\n"
            "        terms_sha256=_compute_terms_sha256(()), interval_sha256=_compute_interval_sha256(\n"
            "        c.algorithm, c.base, lo, hi, den, c.max_terms, c.guarantee_level, c.guard))\n"
            "    for strict in (False, True):\n"
            "        r = verify_certificate(c, strict_maximal=strict)\n"
            "        print(r.status, re.search(r'[0-9]{10,}', r.detail).group())\n"
            "    try:\n"
            "        certify_rational_interval(algo, Fraction(int(lo), 12), Fraction(int(hi), 12))\n"
            "    except MemoryError:\n"
            "        print('MemoryError')\n"
        )
        try:
            out = subprocess.run(
                [sys.executable, "-c", code], capture_output=True, text=True, timeout=10, env=dict(os.environ)
            )
        except subprocess.TimeoutExpired:
            self.fail("the certificates far above 1 got no verdict within 10 seconds")
        n = "83333333333333333333333333333"
        expected = [f"OK_PREFIX_CERTIFIED {n}", f"NON_MAXIMAL_PREFIX {n}", "MemoryError"]
        self.assertEqual(out.stdout.splitlines(), expected * 2, out.stderr[-2000:])

    # --- V421-2.6 (#537) ----------------------------------------------------------------------

    def test_exact_points_of_greedy_egyptian_and_luroth_get_an_answer(self) -> None:
        # The greedy Egyptian expansion of a point of 128 bits doubles the bits of its remainder's
        # denominator at each term; 4.2.0 computes towards 64 terms and never returns. The Luroth
        # orbit of a point of 64 bits takes about 2**32 terms to end or repeat, and 4.2.0 keeps each
        # one in a set; 2/5 repeats at once, [3, 3, ...], and 4.2.0's verifier raises instead of
        # answering. Each certificate of the point with no term is a prefix of its expansion, and
        # each certification is refused with a ValueError that names max_terms. The child has a time
        # limit, and a memory limit where the platform allows one.
        code = (
            "import dataclasses\n"
            "from fractions import Fraction\n"
            "try:\n"
            "    import resource\n"
            "    resource.setrlimit(resource.RLIMIT_AS, (2 << 30, 2 << 30))\n"
            "except (ImportError, ValueError, OSError):\n"
            "    pass\n"
            "from ceexp.certificate import (_compute_interval_sha256, _compute_terms_sha256,\n"
            "    certify_rational_interval, verify_certificate)\n"
            "points = [\n"
            "    ('greedy_egyptian', Fraction(164423711883070252373636637511082207263,\n"
            "                                 308181085338712342929907631926888764129), (False, True)),\n"
            "    ('luroth', Fraction(2**63 + 12345, 2**64 - 59), (False,)),\n"
            "    ('luroth', Fraction(2, 5), (False, True)),\n"
            "]\n"
            "for algo, x, stricts in points:\n"
            "    c = certify_rational_interval(algo, Fraction(1, 3), Fraction(1, 2))\n"
            "    lo, den = str(x.numerator), str(x.denominator)\n"
            "    c = dataclasses.replace(c, lo_num=lo, hi_num=lo, den=den, terms=(),\n"
            "        terms_sha256=_compute_terms_sha256(()), interval_sha256=_compute_interval_sha256(\n"
            "        c.algorithm, c.base, lo, lo, den, c.max_terms, c.guarantee_level, c.guard))\n"
            "    for strict in stricts:\n"
            "        print(algo, verify_certificate(c, strict_maximal=strict).status)\n"
            "    try:\n"
            "        certify_rational_interval(algo, x, x)\n"
            "    except ValueError as exc:\n"
            "        print(algo, 'ValueError', 'max_terms=' in str(exc))\n"
        )
        try:
            out = subprocess.run(
                [sys.executable, "-c", code], capture_output=True, text=True, timeout=60, env=dict(os.environ)
            )
        except subprocess.TimeoutExpired:
            self.fail("the exact points of greedy Egyptian and Luroth got no answer within 60 seconds")
        expected = [
            "greedy_egyptian OK_PREFIX_CERTIFIED",
            "greedy_egyptian NON_MAXIMAL_PREFIX",
            "greedy_egyptian ValueError True",
            "luroth OK_PREFIX_CERTIFIED",
            "luroth ValueError True",
            "luroth OK_PREFIX_CERTIFIED",
            "luroth NON_MAXIMAL_PREFIX",
            "luroth ValueError True",
        ]
        self.assertEqual(out.stdout.splitlines(), expected, out.stderr[-2000:])

    # --- V421-4.1 (#512) ----------------------------------------------------------------------

    @unittest.skipUnless(sys.platform.startswith("linux"), "RLIMIT_AS and /proc/self/status are Linux's")
    def test_a_million_rows_and_the_thermometer_fit_in_28_mib_of_address_space(self) -> None:
        # 4.2.0 read a range or a generator into a list before it packed the numerators, about
        # 46 MiB for a million rows, and its thermometer kept every pair beside a level of the
        # product tree, 43 MiB at 200,000 terms: under the audit's 64 MiB of address space, of
        # which the imports took 35.5, the three ended in MemoryError. The child keeps 28 MiB above
        # what it holds after the imports and the sample; the thermometer runs its Python loop, as
        # the kernels do not read a list subclass.
        code = (
            "import resource\n"
            "from fractions import Fraction\n"
            "from pathlib import Path\n"
            "from ceexp.analyzers.modular_stats import analyze_modular_thermometer\n"
            "from ceexp.experimental.batch import ScaledRationalBatch\n"
            "class Terms(list):\n"
            "    pass\n"
            "terms = Terms(range(1, 200_001))\n"
            "n = 10**6\n"
            "status = Path('/proc/self/status').read_text().splitlines()\n"
            "limit = (next(int(line.split()[1]) for line in status if line.startswith('VmSize:')) << 10) + (28 << 20)\n"
            "resource.setrlimit(resource.RLIMIT_AS, (limit, limit))\n"
            "for kind, source in (('range', range(n)), ('generator', (i for i in range(n)))):\n"
            "    b = ScaledRationalBatch.from_numerators(100, source)\n"
            "    print(kind, len(b), b.sum() == Fraction(n * (n - 1), 200))\n"
            "    del b\n"
            "r = analyze_modular_thermometer(terms, base=10)\n"
            "print('thermometer', r.sample_size, r.extinction_count)\n"
        )
        try:
            out = subprocess.run(
                [sys.executable, "-c", code], capture_output=True, text=True, timeout=120, env=dict(os.environ)
            )
        except subprocess.TimeoutExpired:
            self.fail("the batches and the thermometer did not end within 120 seconds")
        # The extinct terms of base 10 are those that divide a power of 10.
        extinct = len({2**a * 5**b for a in range(18) for b in range(8) if 2**a * 5**b <= 200_000})
        expected = ["range 1000000 True", "generator 1000000 True", f"thermometer 200000 {extinct}"]
        self.assertEqual(out.stdout.splitlines(), expected, out.stderr[-2000:])


if __name__ == "__main__":
    unittest.main()
