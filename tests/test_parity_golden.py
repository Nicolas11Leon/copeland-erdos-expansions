"""Golden bit-parity corpus for the certified kernels.

``tests/fixtures/parity_golden.json`` records, for a fixed set of inputs, the number of
certified terms and the engine-independent ``terms_sha256`` and ``interval_sha256``
digests of the reference implementation, together with root-chain carry digests and
exact zeta enclosures.  Every optimisation of the Python kernels, and any future native
backend, must reproduce these values bit for bit on every available backend: the default
one, ``rust`` and ``gmpy2`` when installed, and ``force_stdlib()``.

Regenerate the fixture only when an output change is intended and reviewed::

    PYTHONPATH=src python3 tests/test_parity_golden.py --write
"""

from __future__ import annotations

import argparse
import hashlib
import json
import random
import time
import unittest
from collections.abc import Callable
from fractions import Fraction
from pathlib import Path
from typing import Any

import ceexp
from ceexp import _backend

FIXTURE = Path(__file__).resolve().parent / "fixtures" / "parity_golden.json"
ALGOS = ("engel", "pierce", "luroth", "continued_fraction", "greedy_egyptian")
Case = Callable[[], dict[str, Any]]


def _sha(payload: Any) -> str:
    raw = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def _cert(cert: ceexp.ExpansionCertificate) -> dict[str, Any]:
    return {
        "terms": len(cert.terms),
        "terms_sha256": cert.terms_sha256,
        "interval_sha256": cert.interval_sha256,
    }


def _interval(lo: Fraction, hi: Fraction) -> dict[str, Any]:
    # Hexadecimal is exact and avoids the int-to-str digit limit.
    return {"sha256": _sha([hex(lo.numerator), hex(lo.denominator), hex(hi.numerator), hex(hi.denominator)])}


def _expansion_case(algo: str, digits: str | list[int], **kw: Any) -> Case:
    return lambda: _cert(ceexp.certify_expansion(algo, digits, **kw))


def _rational_case(algo: str, lo: Fraction, hi: Fraction) -> Case:
    return lambda: _cert(ceexp.certify_rational_interval(algo, lo, hi))


def _root_chain_case(values: list[int], order: int) -> Case:
    def run() -> dict[str, Any]:
        res = ceexp.certified_root_chain(values, 2, root_order=order)
        return {"length": res.length, "carries_sha256": _sha(list(res.carries))}

    return run


def _zeta_case(s: Fraction, digits: int) -> Case:
    def run() -> dict[str, Any]:
        iv = ceexp.zeta_interval(s, digits)
        return _interval(iv.lo, iv.hi)

    return run


def build_cases() -> dict[str, Case]:
    """The corpus: decimal and base-b concatenations, rational intervals, carries, zeta."""
    cases: dict[str, Case] = {}
    ce10 = {n: ceexp.copeland_erdos_digits(n) for n in (600, 6_000, 60_000)}
    champernowne = "".join(map(str, ceexp.champernowne_digits(30_000)))
    for algo in ALGOS:
        for n, digits in ce10.items():
            cases[f"ce10/{n}/{algo}"] = _expansion_case(algo, digits)
        cases[f"ce10/60000/{algo}/max_terms=40"] = _expansion_case(algo, ce10[60_000], max_terms=40)
        cases[f"champernowne10/30000/{algo}"] = _expansion_case(algo, champernowne)
    for base, n in ((2, 40_000), (3, 20_000), (16, 6_000)):
        digits_b = ceexp.concatenation_digits(n, base)
        for algo in ALGOS:
            cases[f"ce{base}/{n}/{algo}"] = _expansion_case(algo, digits_b, base=base)
    rng = random.Random(20261211)
    for bits in (3_000, 30_000):
        lo = Fraction(rng.getrandbits(bits) | 1, 2**bits)
        hi = lo + Fraction(1, 2 ** (bits - 12))
        for algo in ALGOS:
            cases[f"rational/{bits}bits/{algo}"] = _rational_case(algo, lo, hi)
    primes = ceexp.first_primes(400)
    for order in (2, 3):
        cases[f"root_chain/400primes/order={order}"] = _root_chain_case(primes, order)
    cases["zeta/s=3/digits=120"] = _zeta_case(Fraction(3), 120)
    cases["zeta/s=1/2/digits=60"] = _zeta_case(Fraction(1, 2), 60)
    return cases


def compute_all(timings: dict[str, float] | None = None) -> dict[str, dict[str, Any]]:
    out: dict[str, dict[str, Any]] = {}
    for name, run in build_cases().items():
        t0 = time.perf_counter()
        out[name] = run()
        if timings is not None:
            timings[name] = time.perf_counter() - t0
    return out


@unittest.skipUnless(FIXTURE.is_file(), "golden parity fixture missing")
class TestParityGolden(unittest.TestCase):
    golden: dict[str, dict[str, Any]]

    @classmethod
    def setUpClass(cls) -> None:
        cls.golden = json.loads(FIXTURE.read_text(encoding="utf-8"))["cases"]

    def _check(self) -> None:
        cases = build_cases()
        self.assertEqual(set(cases), set(self.golden), "parity corpus and fixture list different cases")
        for name, run in cases.items():
            with self.subTest(case=name):
                self.assertEqual(run(), self.golden[name])

    def test_default_backend_matches_golden(self) -> None:
        self._check()

    def test_stdlib_backend_matches_golden(self) -> None:
        with _backend.force_stdlib():
            self._check()

    @unittest.skipUnless(_backend.HAS_GMPY2, "gmpy2 is not available")
    def test_gmpy2_backend_matches_golden(self) -> None:
        with _backend.force_backend("gmpy2"):
            self._check()

    @unittest.skipUnless(_backend.HAS_RUST, "ceexp-core is not installed")
    def test_rust_backend_matches_golden(self) -> None:
        with _backend.force_backend("rust"):
            self._check()


def main() -> None:
    parser = argparse.ArgumentParser(description="Check or regenerate the golden parity corpus.")
    parser.add_argument("--write", action="store_true", help="rewrite tests/fixtures/parity_golden.json")
    args = parser.parse_args()
    timings: dict[str, float] = {}
    default = compute_all(timings)
    with _backend.force_stdlib():
        stdlib = compute_all()
    assert default == stdlib, "default and stdlib backends disagree"
    for name in sorted(timings, key=timings.__getitem__, reverse=True)[:8]:
        print(f"{timings[name]:8.3f}s  {name}")
    print(f"total {sum(timings.values()):.2f}s for {len(timings)} cases (gmpy2={_backend.HAS_GMPY2})")
    if args.write:
        payload = {"schema_version": 1, "cases": default}
        FIXTURE.write_text(json.dumps(payload, indent=1, sort_keys=True) + "\n", encoding="utf-8")
        print(f"wrote {FIXTURE}")
    else:
        golden = json.loads(FIXTURE.read_text(encoding="utf-8"))["cases"]
        assert default == golden, "outputs differ from the golden fixture"
        print("golden parity OK")


if __name__ == "__main__":
    main()
