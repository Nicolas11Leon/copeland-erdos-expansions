"""Golden regression corpus for the whole public API of ``ceexp``.

Each case runs one public function, method or operator on fixed inputs, and a canonical,
type-tagged serialisation of the result must match ``tests/fixtures/api_golden.json`` on every
available backend: the default one, ``rust`` and ``gmpy2`` when installed, and ``force_stdlib()``. The inputs straddle the sizes at which the
implementation switches code paths (2048-, 4096- and 13000-bit integers, 4096-digit strings,
600-digit JSON integers, 24th roots, ...), so an optimisation that changes any result, or
leaks a ``gmpy2.mpz`` into one, fails here. ``test_every_public_name_is_covered`` fails when
a public name of the library has no case, so new API cannot slip past the net.

Exact values (int, Fraction, Decimal, str, bool) are compared bit for bit. Floats appear only
in heuristic statistics and are compared to ``FLOAT_DIGITS`` significant digits, since a
native port may sum them in another order. The provenance fields
``ExpansionCertificate.ceexp_version`` and ``engine`` are left out. Inputs are built here
from seeded generators, independently of the library. Large-scale kernel parity is checked
separately by ``test_parity_golden.py``.

Check both backends (prints the slowest cases)::

    PYTHONPATH=src python3 tests/test_api_golden.py

Regenerate only when an output change is intended and reviewed::

    PYTHONPATH=src python3 tests/test_api_golden.py --write
"""

from __future__ import annotations

import argparse
import dataclasses
import functools
import hashlib
import importlib.util
import inspect
import io
import json
import math
import operator
import random
import re
import sys
import tempfile
import time
import unittest
import warnings
from collections.abc import Callable
from decimal import Decimal
from fractions import Fraction as F
from functools import partial
from pathlib import Path
from types import ModuleType
from typing import Any

import ceexp
from ceexp import (
    _backend,
    algebraic,
    certificate,
    constant,
    expansions,
    intervals,
    laurent,
    oppenheim,
    residue,
    series,
    verify,
    zeta,
)
from ceexp.experimental import batch, modular_residues, rootchains

FIXTURE = Path(__file__).resolve().parent / "fixtures" / "api_golden.json"
SCHEMA_VERSION = 1
FLOAT_DIGITS = 10  # significant digits kept for (heuristic) float outputs
INLINE_CHARS = 300  # canonical forms up to this size are stored verbatim, larger ones hashed

# Modules whose public names form the API under test (``cli`` and ``benchmark`` are I/O and
# timing front ends, covered by their own tests).
MODULES: tuple[ModuleType, ...] = (
    ceexp,
    algebraic,
    certificate,
    constant,
    expansions,
    intervals,
    laurent,
    oppenheim,
    residue,
    series,
    verify,
    zeta,
    modular_residues,
    rootchains,
    batch,
)
OPERATORS = frozenset(
    {
        "__abs__",
        "__add__",
        "__contains__",
        "__mul__",
        "__neg__",
        "__pow__",
        "__radd__",
        "__rmul__",
        "__rsub__",
        "__rtruediv__",
        "__sub__",
        "__truediv__",
    }
)
# Public names deliberately without a case, and why.
EXEMPT = {
    "__version__": "changes with every release",
    "unlimited_int_digits": "deprecated context manager that only lifts a process-global limit",
}
# Provenance that legitimately differs between releases and backends.
SKIPPED_FIELDS = {"ExpansionCertificate": frozenset({"ceexp_version", "engine"})}
# Exact values that live behind private dataclass fields.
EXTRA_PROPERTIES = {"SeriesTerm": ("u_exact",)}
ALGOS = ("engel", "pierce", "luroth", "continued_fraction", "greedy_egyptian")


# ---------------------------------------------------------------------------------------
# Canonical form
# ---------------------------------------------------------------------------------------


def canon(x: Any) -> Any:
    """Exact, type-tagged, JSON-ready form of an API result."""
    if x is None or type(x) is bool:
        return x
    t = type(x)
    if t is int:
        return hex(x)  # exact, and free of the int-to-str digit limit
    if t is str:
        return "s:" + x
    if t is float:
        return "f:" + (format(x, f".{FLOAT_DIGITS - 1}e") if math.isfinite(x) else repr(x))
    if t is F:
        return ["Fraction", hex(x.numerator), hex(x.denominator)]
    if t is Decimal:
        return "D:" + str(x)
    if t is list or t is tuple:
        return [t.__name__, *map(canon, x)]
    if t is set or t is frozenset:
        return [t.__name__, *sorted(map(canon, x), key=_text)]
    if t is dict:
        return ["dict", *sorted(([canon(k), canon(v)] for k, v in x.items()), key=_text)]
    if dataclasses.is_dataclass(x) and not isinstance(x, type):
        name = t.__name__
        skip = SKIPPED_FIELDS.get(name, frozenset())
        out: list[Any] = ["dataclass", name]
        out += [
            [f.name, canon(getattr(x, f.name))]
            for f in dataclasses.fields(x)
            if not f.name.startswith("_") and f.name not in skip
        ]
        out += [[p, canon(getattr(x, p))] for p in EXTRA_PROPERTIES.get(name, ())]
        return out
    raise TypeError(f"no canonical form for {t.__module__}.{t.__qualname__}")


def _text(value: Any) -> str:
    return json.dumps(value, separators=(",", ":"))


def record(value: Any) -> dict[str, Any]:
    """Fixture entry: the canonical form itself when small, else its SHA-256 and a preview."""
    form = canon(value)
    text = _text(form)
    if len(text) <= INLINE_CHARS:
        return {"value": form}
    return {"sha256": hashlib.sha256(text.encode()).hexdigest(), "chars": len(text), "head": text[:100]}


def run_case(name: str, fn: Callable[[], Any]) -> Any:
    """Run one case; for ``raises/...`` cases the exception class is the result."""
    if not name.startswith("raises/"):
        return fn()
    try:
        fn()
    except Exception as exc:  # the exception class is what the case records
        return ["raises", type(exc).__name__]
    return ["returned"]


def _quiet(fn: Callable[[], Any]) -> Callable[[], Any]:
    """Run a deprecated entry point without its DeprecationWarning."""

    def run() -> Any:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", DeprecationWarning)
            return fn()

    return run


# ---------------------------------------------------------------------------------------
# Independent inputs
# ---------------------------------------------------------------------------------------


def _primes(limit: int) -> list[int]:
    sieve = bytearray([1]) * (limit + 1)
    sieve[:2] = b"\0\0"
    for i in range(2, math.isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = bytes(len(range(i * i, limit + 1, i)))
    return [i for i in range(limit + 1) if sieve[i]]


PRIMES = _primes(30_000)
CE_DIGITS = "".join(map(str, PRIMES))  # decimal Copeland-Erdos digits, about 15000 of them


def _digits(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return str(rng.randrange(1, 10)) + "".join(rng.choice("0123456789") for _ in range(n - 1))


def _base_digits(n: int, base: int, seed: int) -> list[int]:
    rng = random.Random(seed)
    return [rng.randrange(1, base)] + [rng.randrange(base) for _ in range(n - 1)]


def _unit_fraction(bits: int, seed: int) -> F:
    rng = random.Random(seed)
    return F(rng.getrandbits(bits) | 1, rng.getrandbits(bits) | (1 << bits))


def _engel_oracle(digits: str, count: int) -> list[int]:
    x = F(int(digits), 10 ** len(digits))
    out: list[int] = []
    while x and len(out) < count:
        a = -(-x.denominator // x.numerator)
        out.append(a)
        x = a * x - 1
    return out


def _e_minus_two_partial(n: int) -> F:
    return sum((F(1, math.factorial(k)) for k in range(2, n + 1)), F(0))


def _e_tail(n: int) -> F:
    return F(2, math.factorial(n + 1))


def _e_tail_directed(n: int) -> tuple[F, F]:
    return F(0), F(2, math.factorial(n + 1))


def _e_minus_two_bracket(n: int) -> tuple[F, F]:
    s = _e_minus_two_partial(n)
    return s, s + _e_tail(n)


def _h_cantor(a: int) -> F:
    return F(a - 1, 2)


def _g_cantor(a: int) -> F:
    return F(a + 1, 3)


def _h_shifted(a: int) -> int:
    return a - 1


def _g_shifted(a: int) -> int:
    return a + 2


def _json_text(cert: ceexp.ExpansionCertificate, **kw: Any) -> str:
    """``cert.to_json(**kw)`` with the provenance values blanked out."""
    return re.sub(r'"(ceexp_version|engine)": *"[^"]*"', r'"\1": "*"', cert.to_json(**kw))


def _dict_without_provenance(cert: ceexp.ExpansionCertificate) -> dict[str, Any]:
    return {k: v for k, v in cert.to_dict().items() if k not in SKIPPED_FIELDS["ExpansionCertificate"]}


# ---------------------------------------------------------------------------------------
# The corpus
# ---------------------------------------------------------------------------------------

Case = tuple[frozenset[str], Callable[[], Any]]


class Corpus:
    def __init__(self) -> None:
        self.cases: dict[str, Case] = {}

    def add(self, name: str, covers: str | tuple[str, ...], fn: Callable[[], Any]) -> None:
        if name in self.cases:
            raise ValueError(f"duplicate case name {name!r}")
        self.cases[name] = (frozenset((covers,) if isinstance(covers, str) else covers), fn)


def _primes_buffer(limit: int) -> tuple[str, int, bool, list[int]]:
    """``primes_up_to_buffer`` as its format, item size, read-only flag and primes."""
    view = ceexp.primes_up_to_buffer(limit)
    return view.format, view.itemsize, view.readonly, view.tolist()


def _constant_cases(c: Corpus) -> None:
    for n in (1, 10, 4_300, 20_000):
        c.add(f"constant/copeland_erdos_digits/{n}", "copeland_erdos_digits", partial(ceexp.copeland_erdos_digits, n))
    for n, base in ((1, 10), (50, 2), (500, 3), (5_000, 10), (3_000, 16), (400, 36)):
        c.add(f"constant/concatenation_digits/{n}/base={base}", "concatenation_digits", partial(ceexp.concatenation_digits, n, base))
        c.add(f"constant/champernowne_digits/{n}/base={base}", "champernowne_digits", partial(ceexp.champernowne_digits, n, base))
    for count in (0, 1, 10, 5_000):
        c.add(f"constant/first_primes/{count}", "first_primes", partial(ceexp.first_primes, count))
    for limit in (0, 1, 2, 3, 100, 100_000):
        c.add(f"constant/primes_up_to/{limit}", "primes_up_to", partial(ceexp.primes_up_to, limit))
        c.add(f"constant/primes_up_to_buffer/{limit}", "primes_up_to_buffer", partial(_primes_buffer, limit))
    for base in (2, 10, 16):
        c.add(f"constant/cumulative_digit_counts/base={base}", "cumulative_digit_counts", partial(ceexp.cumulative_digit_counts, PRIMES[:300], base))
    for label, n, base in (
        ("1", 1, 10),
        ("255", 255, 16),
        ("3^20000+1", 3**20_000 + 1, 3),
        ("7^9000", 7**9_000, 10),
        ("2^50000-1", 2**50_000 - 1, 2),
        ("10^4400-1", 10**4_400 - 1, 10),
        ("20-digit", 12_345_678_901_234_567_890, 36),
    ):
        c.add(f"constant/digits_in_base/{label}/base={base}", "digits_in_base", partial(ceexp.digits_in_base, n, base))
    for label, n in (
        ("0", 0),
        ("1", 1),
        ("10^4299", 10**4_299),
        ("10^4300", 10**4_300),
        ("3^30000", 3**30_000),
        ("7^60000+5", 7**60_000 + 5),
    ):
        c.add(f"constant/int_to_digits/{label}", "int_to_digits", partial(ceexp.int_to_digits, n))
    for label, s in (
        ("0", "0"),
        ("leading-zeros", "000123"),
        ("4096", _digits(4_096, 1)),
        ("4097", _digits(4_097, 2)),
        ("50000", _digits(50_000, 3)),
    ):
        c.add(f"constant/int_from_digits/{label}", "int_from_digits", partial(ceexp.int_from_digits, s))
    for n, base in ((3, 2), (40_000, 2), (5_000, 3), (3_000, 16), (2_000, 10), (500, 255)):
        digits = _base_digits(n, base, n + base)
        c.add(f"constant/int_from_base_digits/{n}/base={base}", "int_from_base_digits", partial(ceexp.int_from_base_digits, digits, base))


def _expansion_cases(c: Corpus) -> None:
    big = _unit_fraction(4_000, 7)
    for algo in ALGOS:
        fn = getattr(ceexp, algo)
        c.add(f"expansions/{algo}/3/7", algo, partial(fn, 3, 7))
        c.add(f"expansions/{algo}/big4000", algo, partial(fn, big.numerator, big.denominator))
        c.add(f"expansions/{algo}/big4000/max_terms=7", algo, partial(fn, big.numerator, big.denominator, max_terms=7))
        c.add(f"expansions/{algo}/big4000/guard=0", algo, partial(fn, big.numerator, big.denominator, guard=0))
    for algo in ("engel", "luroth", "continued_fraction"):
        c.add(f"expansions/{algo}/1/1", algo, partial(getattr(ceexp, algo), 1, 1))
    c.add("expansions/continued_fraction/355/113", "continued_fraction", partial(ceexp.continued_fraction, 355, 113))
    c.add("expansions/continued_fraction/-22/7", "continued_fraction", partial(ceexp.continued_fraction, -22, 7))

    d300 = _digits(300, 11)
    c.add("expansions/certified/engel", "certified", _quiet(partial(ceexp.certified, ceexp.engel, d300)))
    for algo in ALGOS:
        c.add(f"expansions/certified_interval/{algo}", "certified_interval", partial(ceexp.certified_interval, getattr(ceexp, algo), d300))
    c.add(
        "expansions/certified_interval/engel/assume_cylinders",
        "certified_interval",
        partial(ceexp.certified_interval, ceexp.engel, d300, assume_interval_cylinders=True),
    )
    c.add(
        "expansions/certified_interval/interval_certifier/sylvester",
        "certified_interval",
        partial(ceexp.certified_interval, None, d300, interval_certifier=oppenheim.make_oppenheim_certifier(oppenheim.SYLVESTER)),
    )
    for algo, base, n in (("engel", 3, 400), ("continued_fraction", 2, 1_000), ("luroth", 16, 200)):
        digits = _base_digits(n, base, 12 + base)
        c.add(
            f"expansions/certified_base_interval/{algo}/base={base}",
            "certified_base_interval",
            partial(ceexp.certified_base_interval, getattr(ceexp, algo), digits, base),
        )
    c.add(
        "expansions/common_prefix",
        "common_prefix",
        lambda: (expansions.common_prefix([1, 2, 3, 4], [1, 2, 5]), expansions.common_prefix([], [1]), expansions.common_prefix([7, 7], [7, 7])),
    )
    runs = [1, 1, 1, 2, 3, 3, 4, 4, 4, 4, 5]
    echoes = [1, 2] * 5 + [5] + [3, 4, 5] * 4 + [9]
    rng = random.Random(13)
    noisy = [rng.choice((1, 1, 2, 3)) for _ in range(500)]
    c.add(
        "expansions/detect_constant_runs",
        "detect_constant_runs",
        lambda: (ceexp.detect_constant_runs(runs), ceexp.detect_constant_runs(runs, 3), ceexp.detect_constant_runs(noisy, 4)),
    )
    c.add(
        "expansions/detect_periodic_echoes",
        "detect_periodic_echoes",
        lambda: (
            ceexp.detect_periodic_echoes(echoes),
            ceexp.detect_periodic_echoes(echoes, min_repeats=2, max_period=4),
            ceexp.detect_periodic_echoes(noisy, min_repeats=3),
        ),
    )


def _certificate_cases(c: Corpus) -> None:
    for n in (40, 600, 1_500, 5_000):
        for algo in ALGOS:
            c.add(
                f"certificate/certify_expansion/ce10/{n}/{algo}",
                ("certify_expansion", "ExpansionCertificate"),
                partial(ceexp.certify_expansion, algo, CE_DIGITS[:n]),
            )
    for base, n in ((2, 4_000), (3, 2_500), (16, 1_200), (7, 300)):
        digits_b = _base_digits(n, base, 100 + base)
        for algo in ALGOS:
            c.add(
                f"certificate/certify_expansion/base={base}/{n}/{algo}",
                "certify_expansion",
                partial(ceexp.certify_expansion, algo, digits_b, base=base),
            )
    d1500 = _digits(1_500, 21)
    for algo in ALGOS:
        for mt in (1, 25, 10**6):
            c.add(
                f"certificate/certify_expansion/rand1500/{algo}/max_terms={mt}",
                "certify_expansion",
                partial(ceexp.certify_expansion, algo, d1500, max_terms=mt),
            )
        c.add(f"certificate/certify_expansion/rand1500/{algo}/guard=8", "certify_expansion", partial(ceexp.certify_expansion, algo, d1500, guard=8))
    d600 = _digits(600, 22)
    c.add("certificate/certify_expansion/callable/engel", "certify_expansion", partial(ceexp.certify_expansion, ceexp.engel, d600))
    c.add(
        "certificate/certify_expansion/callable/luroth/assume_cylinders",
        "certify_expansion",
        partial(ceexp.certify_expansion, ceexp.luroth, d600, assume_interval_cylinders=True),
    )
    c.add(
        "certificate/certify_expansion/interval_certifier/sylvester",
        "certify_expansion",
        partial(ceexp.certify_expansion, None, d600, interval_certifier=oppenheim.make_oppenheim_certifier(oppenheim.SYLVESTER)),
    )

    eps = F(1, 10**50)
    third = F(1, 3)
    x5000 = _unit_fraction(5_000, 23)
    for label, lo, hi in (
        ("point-3/7", F(3, 7), F(3, 7)),
        ("lo-on-1/3", third, third + eps),
        ("hi-on-1/3", third - eps, third),
        ("hi-on-1", 1 - eps, F(1)),
        ("wide-1/3-1/2", third, F(1, 2)),
        ("rand5000", x5000, x5000 + F(1, 2**4_900)),
    ):
        for algo in ALGOS:
            c.add(
                f"certificate/certify_rational_interval/{label}/{algo}",
                "certify_rational_interval",
                partial(ceexp.certify_rational_interval, algo, lo, hi),
            )
    for algo in ALGOS:
        c.add(
            f"certificate/certify_rational_interval/rand5000/{algo}/max_terms=50",
            "certify_rational_interval",
            partial(ceexp.certify_rational_interval, algo, x5000, x5000 + F(1, 2**4_900), max_terms=50),
        )
    c.add(
        "certificate/certify_rational_interval/cf-355/113",
        "certify_rational_interval",
        partial(ceexp.certify_rational_interval, "continued_fraction", F(355, 113) - eps, F(355, 113) + eps),
    )
    c.add(
        "raises/certificate/certify_rational_interval/cf-negative",
        "certify_rational_interval",
        partial(ceexp.certify_rational_interval, "continued_fraction", F(-22, 7) - eps, F(-22, 7) + eps),
    )

    c.add("certificate/certify_decimal_maps/all", "certify_decimal_maps", partial(ceexp.certify_decimal_maps, d600))
    c.add(
        "certificate/certify_decimal_maps/engel+luroth/max_terms=20",
        "certify_decimal_maps",
        partial(ceexp.certify_decimal_maps, d600, ["engel", "luroth"], max_terms=20),
    )
    c.add("raises/certificate/certify_decimal_maps/str-digits-base=8", "certify_decimal_maps", partial(ceexp.certify_decimal_maps, "1234567012345670", base=8))
    d200 = _digits(200, 24)
    c.add(
        "certificate/certify_batch/two",
        "certify_batch",
        partial(ceexp.certify_batch, [("engel", d200), ("continued_fraction", d200)], max_workers=1),
    )
    c.add("certificate/certify_batch/empty", "certify_batch", partial(ceexp.certify_batch, []))

    def verify_fresh(algo: str, **kw: Any) -> Callable[[], Any]:
        return lambda: ceexp.verify_certificate(ceexp.certify_expansion(algo, d600), **kw)

    for algo in ALGOS:
        c.add(f"certificate/verify_certificate/{algo}", ("verify_certificate", "CertificateVerification"), verify_fresh(algo))
    c.add("certificate/verify_certificate/engel/no_recompute", "verify_certificate", verify_fresh("engel", recompute=False))
    c.add("certificate/verify_certificate/luroth/strict_maximal", "verify_certificate", verify_fresh("luroth", strict_maximal=True))

    def verify_tampered() -> Any:
        cert = ceexp.certify_expansion("continued_fraction", d600)
        return ceexp.verify_certificate(dataclasses.replace(cert, terms=cert.terms[:-1]))

    c.add("certificate/verify_certificate/tampered", "verify_certificate", verify_tampered)

    ce600 = CE_DIGITS[:600]
    ce5000 = CE_DIGITS[:5_000]  # its greedy terms reach 1607 digits, past the 600-digit JSON cutoff
    c.add(
        "certificate/ExpansionCertificate/to_json/greedy-portable-ints",
        "ExpansionCertificate.to_json",
        lambda: _json_text(ceexp.certify_expansion("greedy_egyptian", ce5000)),
    )
    c.add(
        "certificate/ExpansionCertificate/to_json/indent=2",
        "ExpansionCertificate.to_json",
        lambda: _json_text(ceexp.certify_expansion("continued_fraction", CE_DIGITS[:40]), indent=2),
    )
    c.add(
        "certificate/ExpansionCertificate/from_json",
        "ExpansionCertificate.from_json",
        lambda: ceexp.ExpansionCertificate.from_json(ceexp.certify_expansion("greedy_egyptian", ce5000).to_json()),
    )
    c.add(
        "certificate/ExpansionCertificate/to_ceexp/luroth",
        "ExpansionCertificate.to_ceexp",
        lambda: dataclasses.replace(
            ceexp.certify_expansion("luroth", ce600), ceexp_version="*", engine="*"
        ).to_ceexp().hex(),
    )
    c.add(
        "certificate/ExpansionCertificate/from_ceexp/luroth",
        "ExpansionCertificate.from_ceexp",
        lambda: ceexp.ExpansionCertificate.from_ceexp(ceexp.certify_expansion("luroth", ce600).to_ceexp()),
    )
    c.add(
        "certificate/to_ceexp/cf",
        "to_ceexp",
        lambda: ceexp.to_ceexp(
            dataclasses.replace(
                ceexp.certify_expansion("continued_fraction", ce600), ceexp_version="*", engine="*"
            )
        ).hex(),
    )
    c.add(
        "certificate/from_ceexp/cf",
        "from_ceexp",
        lambda: ceexp.from_ceexp(ceexp.to_ceexp(ceexp.certify_expansion("continued_fraction", ce600))),
    )
    c.add(
        "certificate/verify_ceexp_block/luroth",
        "verify_ceexp_block",
        lambda: ceexp.verify_ceexp_block(
            ceexp.to_ceexp(ceexp.certify_expansion("luroth", ce600), block_size=100), 1
        ),
    )
    c.add(
        "certificate/BlockVerification/bool",
        "BlockVerification",
        lambda: bool(
            ceexp.verify_ceexp_block(
                ceexp.to_ceexp(ceexp.certify_expansion("luroth", ce600), block_size=100), 0
            )
        ),
    )
    c.add(
        "certificate/CeexpReader/verify_block",
        "CeexpReader",
        lambda: ceexp.CeexpReader(
            ceexp.to_ceexp(ceexp.certify_expansion("luroth", ce600), block_size=100)
        ).verify_block(1),
    )
    c.add(
        "certificate/CeexpReader/block_count",
        "CeexpReader.block_count",
        lambda: ceexp.CeexpReader(
            ceexp.to_ceexp(ceexp.certify_expansion("luroth", ce600), block_size=100)
        ).block_count,
    )
    c.add(
        "certificate/CeexpReader/merkle_root_sha256",
        "CeexpReader.merkle_root_sha256",
        lambda: ceexp.CeexpReader(
            ceexp.to_ceexp(ceexp.certify_expansion("luroth", ce600), block_size=100)
        ).merkle_root_sha256,
    )
    c.add(
        "certificate/CeexpReader/verify_block_method",
        "CeexpReader.verify_block",
        lambda: ceexp.CeexpReader(
            ceexp.to_ceexp(ceexp.certify_expansion("luroth", ce600), block_size=100)
        ).verify_block(0).ok,
    )
    c.add(
        "certificate/CeexpReader/term_count",
        "CeexpReader.term_count",
        lambda: ceexp.CeexpReader(
            ceexp.to_ceexp(ceexp.certify_expansion("luroth", ce600), block_size=100)
        ).term_count,
    )
    c.add(
        "certificate/CeexpReader/block_size",
        "CeexpReader.block_size",
        lambda: ceexp.CeexpReader(
            ceexp.to_ceexp(ceexp.certify_expansion("luroth", ce600), block_size=100)
        ).block_size,
    )
    for start, stop in ((0, 5), (95, 105), (100, 100), (199, 201), (700, None)):
        c.add(
            f"certificate/CeexpReader/read_terms/{start}-{stop}",
            "CeexpReader.read_terms",
            partial(
                lambda a, b: ceexp.CeexpReader(
                    ceexp.to_ceexp(ceexp.certify_expansion("luroth", ce600), block_size=100)
                ).read_terms(a, b),
                start,
                stop,
            ),
        )
    c.add(
        "raises/certificate/CeexpReader/read_terms/past_the_last_term",
        "CeexpReader.read_terms",
        lambda: ceexp.CeexpReader(
            ceexp.to_ceexp(ceexp.certify_expansion("luroth", ce600), block_size=100)
        ).read_terms(700, 705),
    )
    c.add(
        "certificate/CeexpReader/iter_blocks",
        "CeexpReader.iter_blocks",
        lambda: [
            (b.ok, b.start_index, b.term_count, len(b.terms))
            for b in ceexp.CeexpReader(
                ceexp.to_ceexp(ceexp.certify_expansion("luroth", ce600), block_size=100)
            ).iter_blocks()
        ],
    )

    def block_writer(expansion: str, block_size: int) -> ceexp.CeexpBlockWriter:
        cert = ceexp.certify_expansion(expansion, ce600)
        return ceexp.CeexpBlockWriter(
            algorithm=cert.algorithm,
            lo_num=cert.lo_num,
            hi_num=cert.hi_num,
            den=cert.den,
            digits=cert.digits,
            max_terms=cert.max_terms,
            guard=cert.guard,
            guarantee_level=cert.guarantee_level,
            block_size=block_size,
            ceexp_version="*",
            engine="*",
        )

    def written(expansion: str, block_size: int) -> bytes:
        writer = block_writer(expansion, block_size)
        terms = ceexp.certify_expansion(expansion, ce600).terms
        writer.write(terms[:150])
        writer.write(iter(terms[150:]))
        return writer.finish()

    c.add(
        "certificate/CeexpBlockWriter/continued_fraction",
        "CeexpBlockWriter",
        lambda: written("continued_fraction", 100).hex(),
    )
    c.add(
        "certificate/CeexpBlockWriter/write",
        "CeexpBlockWriter.write",
        lambda: ceexp.from_ceexp(written("engel", 64)).terms,
    )
    c.add(
        "certificate/CeexpBlockWriter/finish",
        "CeexpBlockWriter.finish",
        lambda: written("luroth", 100)
        == ceexp.to_ceexp(
            dataclasses.replace(ceexp.certify_expansion("luroth", ce600), ceexp_version="*", engine="*"),
            block_size=100,
        ),
    )

    def written_into(expansion: str) -> tuple[int, str]:
        writer = block_writer(expansion, 100)
        writer.write(ceexp.certify_expansion(expansion, ce600).terms)
        sink = io.BytesIO()
        return writer.finish_into(sink), hashlib.sha256(sink.getvalue()).hexdigest()

    c.add("certificate/CeexpBlockWriter/finish_into", "CeexpBlockWriter.finish_into", lambda: written_into("pierce"))

    def writer_state() -> tuple[int, str, int]:
        writer = block_writer("continued_fraction", 64)
        writer.write(ceexp.certify_expansion("continued_fraction", ce600).terms[:100])
        return writer.block_size, writer.codec, writer.term_count

    c.add("certificate/CeexpBlockWriter/block_size", "CeexpBlockWriter.block_size", lambda: writer_state()[0])
    c.add("certificate/CeexpBlockWriter/codec", "CeexpBlockWriter.codec", lambda: writer_state()[1])
    c.add("certificate/CeexpBlockWriter/term_count", "CeexpBlockWriter.term_count", lambda: writer_state()[2])
    c.add(
        "certificate/ExpansionCertificate/to_dict",
        "ExpansionCertificate.to_dict",
        lambda: _dict_without_provenance(ceexp.certify_expansion("luroth", ce600)),
    )
    c.add(
        "certificate/ExpansionCertificate/from_dict",
        "ExpansionCertificate.from_dict",
        lambda: ceexp.ExpansionCertificate.from_dict(ceexp.certify_expansion("pierce", ce600).to_dict()),
    )
    c.add(
        "certificate/ExpansionCertificate/interval",
        "ExpansionCertificate.interval",
        lambda: ceexp.certify_expansion("engel", ce600).interval,
    )


def _interval_cases(c: Corpus) -> None:
    exact = ceexp.ExactInterval
    a = exact(F(1, 3), F(1, 2))
    b = exact(F(-2, 5), F(3, 7))  # spans zero
    p = exact.point(F(5, 4))
    d600 = _digits(600, 31)
    ops: dict[str, tuple[str | tuple[str, ...], Callable[[], Any]]] = {
        "point": ("ExactInterval.point", lambda: exact.point(F(1, 3))),
        "from_bounds": (("ExactInterval", "ExactInterval.from_bounds"), lambda: (exact.from_bounds(1, 2), exact.from_bounds(F(-1, 2), 0))),
        "from_decimal_digits": ("ExactInterval.from_decimal_digits", lambda: (exact.from_decimal_digits("25"), exact.from_decimal_digits(d600))),
        "width": ("ExactInterval.width", lambda: (a.width, p.width)),
        "midpoint": ("ExactInterval.midpoint", lambda: (a.midpoint, b.midpoint)),
        "is_point": ("ExactInterval.is_point", lambda: (a.is_point, p.is_point)),
        "contains": ("ExactInterval.contains", lambda: (a.contains(F(2, 5)), a.contains(F(3, 5)), a.contains(exact(F(2, 5), F(9, 20))), a.contains(b))),
        "in": ("ExactInterval.__contains__", lambda: (F(2, 5) in a, 0 in b, 1 in b, p in exact(1, 2))),
        "overlaps": ("ExactInterval.overlaps", lambda: (a.overlaps(b), a.overlaps(p), b.overlaps(exact(F(3, 7), 1)))),
        "intersect": ("ExactInterval.intersect", lambda: (a.intersect(b), b.intersect(exact(0, 1)))),
        "hull": ("ExactInterval.hull", lambda: (a.hull(p), b.hull(a))),
        "shift": ("ExactInterval.shift", lambda: (a.shift(F(-1, 6)), b.shift(2))),
        "reciprocal": ("ExactInterval.reciprocal", lambda: (a.reciprocal(), (-a).reciprocal(), p.reciprocal())),
        "neg-abs": (("ExactInterval.__neg__", "ExactInterval.__abs__"), lambda: (-b, abs(b), abs(-a))),
        "add": (("ExactInterval.__add__", "ExactInterval.__radd__"), lambda: (a + b, a + F(1, 7), 2 + a)),
        "sub": (("ExactInterval.__sub__", "ExactInterval.__rsub__"), lambda: (a - b, a - 1, 1 - a)),
        "mul": (("ExactInterval.__mul__", "ExactInterval.__rmul__"), lambda: (a * b, b * b, a * F(-3, 2), -2 * b)),
        "truediv": (("ExactInterval.__truediv__", "ExactInterval.__rtruediv__"), lambda: (b / a, a / 3, 1 / a)),
        "pow": ("ExactInterval.__pow__", lambda: (a**3, b**2, b**3, a**0)),
        "certify": ("ExactInterval.certify", lambda: exact.from_decimal_digits(d600).certify("continued_fraction")),
    }
    for label, (covers, fn) in ops.items():
        c.add(f"intervals/ExactInterval/{label}", covers, fn)
    c.add("raises/intervals/ExactInterval/reciprocal-spanning-zero", "ExactInterval.reciprocal", b.reciprocal)

    for n in (8, 32, 200):
        c.add(f"intervals/e_interval/{n}", "e_interval", partial(intervals.e_interval, n))
        c.add(f"intervals/ln2_interval/{n}", "ln2_interval", partial(intervals.ln2_interval, n))
        c.add(f"intervals/pi_interval/{n}", "pi_interval", partial(intervals.pi_interval, n))
    for prime, base in ((1093, 2), (3511, 2), (1097, 2), (11, 3), (5, 7)):
        c.add(f"intervals/is_wieferich_prime/{prime}/base={base}", "is_wieferich_prime", partial(intervals.is_wieferich_prime, prime, base))
    c.add("intervals/mobius/1..200", "mobius", lambda: [intervals.mobius(n) for n in range(1, 201)])
    for b_ in (2, 3, 10):
        c.add(
            f"intervals/mobius_residue_antisequence/b={b_}",
            "mobius_residue_antisequence",
            lambda b_=b_: [intervals.mobius_residue_antisequence(b_, n) for n in range(1, 41)],
        )
    for b_, prime, k in ((2, 5, 20), (3, 7, 40), (10, 13, 10)):
        c.add(f"intervals/teichmuller_digits/{b_}/{prime}/{k}", "teichmuller_digits", partial(intervals.teichmuller_digits, b_, prime, k))
    for b_, prime, k in ((2, 5, 30), (3, 7, 100), (10, 11, 500)):
        c.add(f"intervals/teichmuller_lift/{b_}/{prime}/{k}", "teichmuller_lift", partial(intervals.teichmuller_lift, b_, prime, k))
    for base, prime, prec in ((2, 5, 64), (3, 7, 32)):
        c.add(
            f"intervals/teichmuller_real_interval/{base}/{prime}/{prec}",
            "teichmuller_real_interval",
            partial(intervals.teichmuller_real_interval, base, prime, prec),
        )
    for n, base, guard in ((16, 2, 96), (64, 2, 96), (40, 3, 96), (32, 2, 128)):
        c.add(
            f"intervals/leonian_primes_interval/{n}/base={base}/guard={guard}",
            "leonian_primes_interval",
            partial(intervals.leonian_primes_interval, n, base=base, guard_bits=guard),
        )
    c.add("intervals/BUILTIN_CONSTANTS", "BUILTIN_CONSTANTS", lambda: intervals.BUILTIN_CONSTANTS)

    for algo, name, mt in (
        ("continued_fraction", "e", 40),
        ("engel", "pi", 20),
        ("luroth", "ln2", 20),
        ("continued_fraction", "leonian_primes_base2", 10),
        ("continued_fraction", "teichmuller_real", 10),
    ):
        c.add(f"intervals/certify_constant/{name}/{algo}/{mt}", "certify_constant", partial(ceexp.certify_constant, algo, name, max_terms=mt))
    eps = F(1, 10**30)
    c.add(
        "intervals/certify_constant/bracket-tuple",
        "certify_constant",
        partial(ceexp.certify_constant, "continued_fraction", (F(355, 113) - eps, F(355, 113) + eps)),
    )
    c.add(
        "intervals/certify_constant/bracket-ExactInterval",
        "certify_constant",
        partial(ceexp.certify_constant, "engel", exact(*_e_minus_two_bracket(40))),
    )
    c.add(
        "intervals/certify_constant/bracket-callable",
        "certify_constant",
        partial(ceexp.certify_constant, "continued_fraction", _e_minus_two_bracket, max_terms=12),
    )
    c.add(
        "intervals/certify_constant/series+tail",
        "certify_constant",
        partial(ceexp.certify_constant, "engel", _e_minus_two_partial, tail_bound=_e_tail, max_terms=10),
    )
    c.add(
        "intervals/certify_constant/series+directed-tail/steps",
        "certify_constant",
        partial(
            ceexp.certify_constant,
            "luroth",
            _e_minus_two_partial,
            tail_bound=_e_tail_directed,
            precision_steps=(8, 16, 32, 64),
            max_terms=15,
        ),
    )


def _zeta_cases(c: Corpus) -> None:
    for s, digits in (
        (2, 30),
        (3, 50),
        (3, 120),
        (3, 700),
        (4, 60),
        (F(1, 2), 40),
        (F(3, 2), 40),
        (F(7, 3), 30),
        (F(-1, 2), 30),
        (-3, 20),
        (-2, 20),
        (0, 20),
        (F(5, 24), 20),
        (F(7, 25), 20),
        (70, 30),
    ):
        c.add(f"zeta/zeta_interval/s={s}/digits={digits}", "zeta_interval", partial(ceexp.zeta_interval, s, digits))
    c.add("zeta/zeta_interval/s=3/digits=40/n_cut=50/m_terms=30", "zeta_interval", partial(ceexp.zeta_interval, 3, 40, n_cut=50, m_terms=30))
    c.add("raises/zeta/zeta_interval/s=1", "zeta_interval", partial(ceexp.zeta_interval, 1, 20))
    c.add("raises/zeta/zeta_interval/max_digits", "zeta_interval", partial(ceexp.zeta_interval, 3, 200, max_digits=100))
    for s, digits in ((3, 50), (F(1, 2), 30), (-1, 20)):
        c.add(
            f"zeta/decimal_zeta_interval/s={s}/digits={digits}",
            ("decimal_zeta_interval", "DecimalInterval"),
            partial(ceexp.decimal_zeta_interval, s, digits),
        )

    dec = ceexp.DecimalInterval
    x = dec.from_fraction(F(1, 3), 40)
    y = dec.from_fraction(F(-2, 7), 40)
    ops: dict[str, tuple[str | tuple[str, ...], Callable[[], Any]]] = {
        "point": ("DecimalInterval.point", lambda: (dec.point(3, 40), dec.point(Decimal("2.5"), 20))),
        "from_int": ("DecimalInterval.from_int", lambda: (dec.from_int(10**60 + 7, 40), dec.from_int(3**30_000, 50))),
        "from_fraction": ("DecimalInterval.from_fraction", lambda: (dec.from_fraction(F(1, 3), 40), dec.from_fraction(F(-22, 7), 1_300))),
        "from_exact_interval": (
            "DecimalInterval.from_exact_interval",
            lambda: dec.from_exact_interval(ceexp.ExactInterval(F(1, 3), F(1, 2)), 30),
        ),
        "to_exact_interval": ("DecimalInterval.to_exact_interval", lambda: x.to_exact_interval()),
        "certify": ("DecimalInterval.certify", lambda: dec.from_fraction(F(1, 7), 60).certify("continued_fraction")),
        "neg-abs": (("DecimalInterval.__neg__", "DecimalInterval.__abs__"), lambda: (-y, abs(y), abs(x))),
        "add": (("DecimalInterval.__add__", "DecimalInterval.__radd__"), lambda: (x + y, x + 1, F(1, 2) + x)),
        "sub": (("DecimalInterval.__sub__", "DecimalInterval.__rsub__"), lambda: (x - y, x - 1, 1 - x)),
        "mul": (("DecimalInterval.__mul__", "DecimalInterval.__rmul__"), lambda: (x * y, y * y, 3 * x)),
        "reciprocal": ("DecimalInterval.reciprocal", lambda: (x.reciprocal(), y.reciprocal())),
        "truediv": (("DecimalInterval.__truediv__", "DecimalInterval.__rtruediv__"), lambda: (x / y, x / 3, 1 / x)),
        "pow_int": (
            "DecimalInterval.pow_int",
            lambda: (x.pow_int(0), x.pow_int(5), y.pow_int(3), y.pow_int(-2), dec.from_int(3, 50).pow_int(20_000)),
        ),
        "pow": ("DecimalInterval.__pow__", lambda: (x**4, y**2)),
        "root_int": (
            "DecimalInterval.root_int",
            lambda: (
                dec.from_int(2, 40).root_int(3),
                dec.from_int(5, 40).root_int(24),
                dec.from_int(5, 40).root_int(25),
                dec.from_int(2, 5_000).root_int(2),
            ),
        ),
        "sqrt": ("DecimalInterval.sqrt", lambda: (dec.from_int(2, 60).sqrt(), x.sqrt())),
        "width": (
            ("DecimalInterval.width", "DecimalInterval.half_width", "DecimalInterval.midpoint"),
            lambda: (x.width(), x.half_width(), y.midpoint()),
        ),
        "overlaps": ("DecimalInterval.overlaps", lambda: (x.overlaps(y), x.overlaps(x + 0))),
        "contains": (
            ("DecimalInterval.contains", "DecimalInterval.__contains__"),
            lambda: (x.contains(F(1, 3)), x.contains(Decimal("0.5")), x.contains(x), F(1, 3) in x, 1 in x),
        ),
    }
    for label, (covers, fn) in ops.items():
        c.add(f"zeta/DecimalInterval/{label}", covers, fn)


def _laurent_cases(c: Corpus) -> None:
    coeffs = PRIMES[:6]
    for fn in (laurent.formal_engel_tree, laurent.formal_luroth_tree, laurent.formal_pierce_tree):
        covers = (fn.__name__, "LaurentBranch")
        c.add(f"laurent/{fn.__name__}/primes6/steps=3", covers, partial(fn, coeffs, 3))
        c.add(f"laurent/{fn.__name__}/primes6/steps=4/exact", covers, partial(fn, coeffs, 4, exact=True))
        steps = 2 if fn is laurent.formal_pierce_tree else 3  # the Pierce tree of this series branches past 4096 at step 3
        c.add(f"laurent/{fn.__name__}/fractions/steps={steps}", covers, partial(fn, [F(1, 2), 3, F(-5, 3), 7, F(2, 9), 11, 13, F(1, 4), 17, 19], steps))
    for kind in ("pierce", "engel", "luroth"):
        c.add(f"laurent/formal_rational_tree/{kind}", "formal_rational_tree", partial(laurent.formal_rational_tree, [0, 1], [1, -2, 1], kind, 3))
        c.add(
            f"laurent/trace_formal_branch/{kind}/residue=0",
            ("trace_formal_branch", "FormalStep"),
            partial(laurent.trace_formal_branch, PRIMES[:40], kind, 8, residue=0),
        )
        c.add(
            f"laurent/trace_formal_branch/{kind}/residue=1/exact",
            "trace_formal_branch",
            partial(laurent.trace_formal_branch, PRIMES[:40], kind, 6, residue=1, exact=True),
        )
    c.add("laurent/eval_poly", "eval_poly", partial(laurent.eval_poly, [F(1), F(-3, 2), F(5)], 10))

    def evaluate_branches() -> list[list[int]]:
        return [branch.evaluate(branch.residue + 50 * branch.modulus) for branch in laurent.formal_engel_tree(coeffs, 3)[:6]]

    c.add("laurent/LaurentBranch.evaluate", "LaurentBranch.evaluate", evaluate_branches)


def _oppenheim_cases(c: Corpus) -> None:
    schemes = {
        "ENGEL": oppenheim.ENGEL,
        "LUROTH": oppenheim.LUROTH,
        "SYLVESTER": oppenheim.SYLVESTER,
        "CANTOR_PRODUCT": oppenheim.CANTOR_PRODUCT,
    }
    eps = F(1, 10**40)
    big = _unit_fraction(3_000, 41)
    big_hi = big + F(1, 2**2_900)
    points = (F(1), F(1, 2), F(2, 5), F(5, 9), F(7, 11))
    for label, scheme in schemes.items():
        covers = (label, "certify_oppenheim")
        c.add(f"oppenheim/certify_oppenheim/{label}/2/5+-eps", covers, partial(ceexp.certify_oppenheim, F(2, 5) - eps, F(2, 5) + eps, scheme))
        c.add(f"oppenheim/certify_oppenheim/{label}/point-5/9", covers, partial(ceexp.certify_oppenheim, F(5, 9), None, scheme))
        c.add(f"oppenheim/certify_oppenheim/{label}/rand3000", covers, partial(ceexp.certify_oppenheim, big, big_hi, scheme))
        c.add(
            f"oppenheim/certify_oppenheim/{label}/rand3000/max_terms=12",
            covers,
            partial(ceexp.certify_oppenheim, big, big_hi, scheme, max_terms=12),
        )
        c.add(
            f"oppenheim/oppenheim_expansion/{label}",
            "oppenheim_expansion",
            lambda scheme=scheme: [oppenheim.oppenheim_expansion(x, scheme, max_terms=8) for x in points],
        )
    custom = (
        oppenheim.OppenheimScheme(name="cantor_rational", h=_h_cantor, g=_g_cantor, unit_term=2),
        oppenheim.OppenheimScheme(name="shifted_luroth", h=_h_shifted, g=_g_shifted, unit_term=1),
    )
    for scheme in custom:
        c.add(
            f"oppenheim/oppenheim_expansion/custom/{scheme.name}",
            ("oppenheim_expansion", "OppenheimScheme"),
            lambda scheme=scheme: [oppenheim.oppenheim_expansion(x, scheme, max_terms=8) for x in points],
        )
        c.add(
            f"oppenheim/reconstruct_oppenheim/custom/{scheme.name}",
            "reconstruct_oppenheim",
            lambda scheme=scheme: [oppenheim.reconstruct_oppenheim(oppenheim.oppenheim_expansion(x, scheme, max_terms=6), scheme) for x in points],
        )
    c.add(
        "oppenheim/reconstruct_oppenheim/SYLVESTER",
        "reconstruct_oppenheim",
        partial(oppenheim.reconstruct_oppenheim, [2, 3, 7, 43], oppenheim.SYLVESTER),
    )
    c.add(
        "oppenheim/make_oppenheim_certifier/SYLVESTER",
        "make_oppenheim_certifier",
        lambda: oppenheim.make_oppenheim_certifier(oppenheim.SYLVESTER)(F(2, 7) - eps, F(2, 7) + eps, None),
    )
    c.add(
        "oppenheim/oppenheim_interval_certifier/LUROTH",
        "oppenheim_interval_certifier",
        lambda: oppenheim.oppenheim_interval_certifier(big, big_hi, 20, scheme=oppenheim.LUROTH),
    )
    c.add(
        "oppenheim/OppenheimScheme.interval_certifier/CANTOR_PRODUCT",
        "OppenheimScheme.interval_certifier",
        lambda: oppenheim.CANTOR_PRODUCT.interval_certifier()(F(3, 5) - eps, F(3, 5) + eps, 10),
    )


def _residue_and_series_cases(c: Corpus) -> None:
    odd_primes = [q for q in PRIMES[:60] if q not in (2, 5)]
    c.add(
        "residue/legendre",
        "legendre",
        lambda: [[ceexp.legendre(a, q) for a in range(-5, 30)] for q in (3, 5, 7, 11, 13, 10_007)],
    )
    for a, q in ((10, 7), (2, 1_000_003), (10, 999_983), (3, 2**61 - 1), (7, 2**89 - 1)):
        c.add(f"residue/multiplicative_order/{a}/{q}", "multiplicative_order", partial(ceexp.multiplicative_order, a, q))
    for n, base in ((50, 10), (40, 2), (30, 16)):
        c.add(f"residue/residues/{n}/base={base}", "residues", partial(ceexp.residues, n, base))
    c.add(
        "residue/rounding_identity_holds",
        "rounding_identity_holds",
        lambda: [[ceexp.rounding_identity_holds(q, d) for d in range(1, 6)] for q in odd_primes[1:25]],
    )
    c.add("residue/ten_is_square_mod", "ten_is_square_mod", lambda: [ceexp.ten_is_square_mod(q) for q in odd_primes[1:]])

    for rule in ceexp.BLOCK_RULES:
        for base in (10, 3 if rule == "digital_root" else 2):
            c.add(f"series/blocks/{rule}/base={base}", "blocks", partial(ceexp.blocks, PRIMES[:60], rule, base))
    for carry in ceexp.CARRY_MODES:
        c.add(
            f"series/blockwise_series/prime/carry={carry}",
            ("blockwise_series", "SeriesTerm", "SeriesTerm.u_exact"),
            lambda carry=carry: ceexp.blockwise_series(ceexp.blocks(PRIMES[:40], "prime"), 10, carry),
        )
    for n, rule, base, carry in ((30, "prime", 10, "ceil"), (25, "digit", 2, "signed"), (20, "mod_base", 16, "none"), (20, "digital_root", 10, "ceil")):
        c.add(
            f"series/prime_blockwise_series/{n}/{rule}/base={base}/{carry}",
            "prime_blockwise_series",
            partial(ceexp.prime_blockwise_series, n, rule, base, carry),
        )
    c.add("series/nico_leon_series/20", "nico_leon_series", _quiet(partial(ceexp.nico_leon_series, 20)))
    c.add("series/BLOCK_RULES+CARRY_MODES", ("BLOCK_RULES", "CARRY_MODES"), lambda: (ceexp.BLOCK_RULES, ceexp.CARRY_MODES))


def _algebraic_cases(c: Corpus) -> None:
    poly = ceexp.IntPolynomial
    x2m2 = poly.from_descending([1, 0, -2])  # x^2 - 2
    half = poly.from_descending([2, 0, -1])  # 2x^2 - 1, root 1/sqrt(2) in (0, 1)
    cubic = poly.from_descending([1, 0, 1, -1])  # x^3 + x - 1, root in (0, 1)
    quintic = poly.from_descending([1, 0, 0, 0, -1, -1])  # x^5 - x - 1
    rep = poly.from_descending([1, -2, -3, 8, -4])  # (x - 1)^2 (x - 2) (x + 2)
    wilk = functools.reduce(operator.mul, [poly.from_descending([1, -k]) for k in range(1, 9)])
    c.add(
        "algebraic/IntPolynomial/construct",
        ("IntPolynomial", "IntPolynomial.from_descending", "IntPolynomial.degree", "IntPolynomial.is_zero", "IntPolynomial.leading_coeff"),
        lambda: (poly.from_descending([3, 0, -2]), poly((1, 2, 3)), x2m2.degree, wilk.degree, poly((0,)).is_zero, x2m2.is_zero, quintic.leading_coeff),
    )
    c.add(
        "algebraic/IntPolynomial/arithmetic",
        (
            "IntPolynomial.__neg__",
            "IntPolynomial.__add__",
            "IntPolynomial.__radd__",
            "IntPolynomial.__sub__",
            "IntPolynomial.__rsub__",
            "IntPolynomial.__mul__",
            "IntPolynomial.__rmul__",
        ),
        lambda: (-x2m2, x2m2 + cubic, x2m2 + 5, 5 + x2m2, cubic - x2m2, cubic - 1, 1 - cubic, x2m2 * cubic, x2m2 * 3, 3 * x2m2, wilk),
    )
    c.add(
        "algebraic/IntPolynomial/eval-sign",
        ("IntPolynomial.eval", "IntPolynomial.sign_at"),
        lambda: (quintic.eval(F(3, 2)), quintic.eval(-2), x2m2.sign_at(F(7, 5)), x2m2.sign_at(F(3, 2)), rep.sign_at(1)),
    )
    c.add(
        "algebraic/IntPolynomial/derivative-content",
        ("IntPolynomial.derivative", "IntPolynomial.content", "IntPolynomial.primitive_part"),
        lambda: (
            quintic.derivative(),
            poly((6, -4, 2)).content(),
            poly((-6, 4, -2)).primitive_part(),
            poly((-6, 4, -2)).primitive_part(normalize_sign=True),
        ),
    )
    c.add(
        "algebraic/IntPolynomial/division",
        (
            "IntPolynomial.pseudo_rem",
            "IntPolynomial.exact_div",
            "IntPolynomial.gcd",
            "IntPolynomial.square_free_part",
            "IntPolynomial.cauchy_bound",
        ),
        lambda: (
            quintic.pseudo_rem(x2m2),
            quintic.pseudo_rem(poly.from_descending([3, 1]), preserve_sign=False),
            rep.exact_div(poly.from_descending([1, -1])),
            rep.gcd(rep.derivative()),
            rep.square_free_part(),
            quintic.cauchy_bound(),
            wilk.cauchy_bound(),
        ),
    )
    c.add("algebraic/poly_content", "poly_content", lambda: (algebraic.poly_content([6, -4, 2]), algebraic.poly_content(wilk)))
    c.add("algebraic/poly_derivative", "poly_derivative", lambda: (algebraic.poly_derivative([1, 2, 3]), algebraic.poly_derivative(wilk)))
    c.add("algebraic/poly_eval", "poly_eval", lambda: (algebraic.poly_eval([-2, 0, 1], F(3, 2)), algebraic.poly_eval(wilk, F(9, 2))))
    c.add("algebraic/poly_gcd", "poly_gcd", lambda: (algebraic.poly_gcd([-1, 0, 1], [1, 1]), algebraic.poly_gcd(rep, wilk)))
    c.add(
        "algebraic/poly_primitive_part",
        "poly_primitive_part",
        lambda: (algebraic.poly_primitive_part([-6, 4, -2]), algebraic.poly_primitive_part([-6, 4, -2], normalize_sign=True)),
    )
    c.add(
        "algebraic/poly_pseudo_rem",
        "poly_pseudo_rem",
        lambda: (algebraic.poly_pseudo_rem(quintic, x2m2), algebraic.poly_pseudo_rem(wilk, rep, preserve_sign=False)),
    )
    c.add("algebraic/poly_sign", "poly_sign", lambda: [algebraic.poly_sign(rep, F(k, 2)) for k in range(-6, 7)])
    c.add("algebraic/poly_square_free_part", "poly_square_free_part", lambda: (algebraic.poly_square_free_part(rep), algebraic.poly_square_free_part(wilk)))
    for label, pol in (("x^2-2", x2m2), ("x^5-x-1", quintic), ("rep", rep), ("wilkinson8", wilk)):
        c.add(f"algebraic/sturm_sequence/{label}", "sturm_sequence", partial(algebraic.sturm_sequence, pol))
        c.add(f"algebraic/isolate_roots/{label}", "isolate_roots", partial(algebraic.isolate_roots, pol))
        c.add(
            f"algebraic/count_real_roots/{label}",
            "count_real_roots",
            lambda pol=pol: (
                algebraic.count_real_roots(pol),
                algebraic.count_real_roots(pol, 0, 2),
                algebraic.count_real_roots(pol, 1, 2, closed_lo=False),
                algebraic.count_real_roots(pol, -2, 1, closed_hi=False),
            ),
        )

        def variations(pol: ceexp.IntPolynomial = pol) -> Any:
            seq = algebraic.sturm_sequence(pol)
            return (
                [algebraic.sturm_variations_at(seq, F(k, 2)) for k in range(-6, 7)],
                algebraic.sturm_variations_at_inf(seq),
                algebraic.sturm_variations_at_inf(seq, positive=False),
            )

        c.add(f"algebraic/sturm_variations/{label}", ("sturm_variations_at", "sturm_variations_at_inf"), variations)
    c.add("algebraic/sturm_sequence/rep/not-square-free", "sturm_sequence", partial(algebraic.sturm_sequence, rep, square_free=False))
    c.add("algebraic/refine_root/x^2-2/128", "refine_root", partial(algebraic.refine_root, x2m2, 1, 2))
    c.add("algebraic/refine_root/x^2-2/1024", "refine_root", partial(algebraic.refine_root, x2m2, 1, 2, precision_bits=1_024))
    c.add(
        "algebraic/refine_root/x^5-x-1/tol",
        "refine_root",
        partial(algebraic.refine_root, quintic, 1, 2, precision_bits=None, tol=F(1, 10**30)),
    )
    for label, args, kw in (
        ("x^2-2/continued_fraction/15", (x2m2, 1, 2), {"expansion": "continued_fraction", "max_terms": 15}),
        ("2x^2-1/engel/10", (half, 0, 1), {"expansion": "engel", "max_terms": 10}),
        ("x^3+x-1/luroth/target=20", (cubic, 0, 1), {"expansion": "luroth", "target_terms": 20}),
        ("x^3+x-1/pierce/tol", (cubic, 0, 1), {"expansion": "pierce", "tol": F(1, 2**200)}),
        ("2x^2-1/greedy_egyptian/6", (half, 0, 1), {"expansion": "greedy_egyptian", "max_terms": 6}),
        ("x^5-x-1/root_index=0", (quintic,), {"root_index": 0, "max_terms": 12}),
        ("wilkinson8/root_index=4", (wilk,), {"root_index": 4}),
        ("2x-1/rational", ([-1, 2],), {"expansion": "continued_fraction"}),
        ("x^2-2/precision_bits=512", (x2m2, 1, 2), {"precision_bits": 512}),
    ):
        c.add(f"algebraic/certify_algebraic/{label}", "certify_algebraic", partial(algebraic.certify_algebraic, *args, **kw))

    def certification_properties() -> Any:
        res = algebraic.certify_algebraic(x2m2, 1, 2, max_terms=10)
        return res.bounds, res.terms, res.width

    c.add(
        "algebraic/AlgebraicCertification/properties",
        ("AlgebraicCertification", "AlgebraicCertification.bounds", "AlgebraicCertification.terms", "AlgebraicCertification.width"),
        certification_properties,
    )


def _verify_cases(c: Corpus) -> None:
    d200 = _digits(200, 51)
    c.add("verify/engel_decimal", "engel_decimal", partial(verify.engel_decimal, d200, 15))
    c.add("verify/pierce_decimal", "pierce_decimal", partial(verify.pierce_decimal, d200, 15))
    c.add("verify/reconstruct/engel", "reconstruct", partial(verify.reconstruct, [2, 3, 7, 13, 32, 59, 101], False, 20))
    c.add("verify/reconstruct/pierce", "reconstruct", partial(verify.reconstruct, [2, 5, 9, 14, 30], True, 12))
    c.add("verify/reconstruct_luroth", "reconstruct_luroth", partial(verify.reconstruct_luroth, [3, 4, 2, 7, 15], 20))
    c.add(
        "verify/matching_digits",
        "matching_digits",
        lambda: (verify.matching_digits("31415926", "31415999"), verify.matching_digits("", "1"), verify.matching_digits("123", "123")),
    )
    terms = _engel_oracle(d200, 10)
    good = [f"{i} {t}" for i, t in enumerate(terms, 1)]
    bad = list(good)
    bad[5] = f"6 {terms[5] + 1}"

    def bfile(lines: list[str], expected_offset: int | None = None, parse_only: bool = False) -> Callable[[], Any]:
        def run() -> Any:
            with tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp) / "b.txt"
                path.write_text("\n".join(lines) + "\n", encoding="utf-8")
                if parse_only:
                    return verify.parse_bfile(path)
                return verify.verify_bfile(path, ceexp.engel, d200, expected_offset)

        return run

    c.add("verify/parse_bfile", "parse_bfile", bfile(["# a comment", "1 2", "2 3", "", "3 7"], parse_only=True))
    c.add("verify/verify_bfile/ok", ("verify_bfile", "BFileVerification"), bfile(good))
    c.add("verify/verify_bfile/mismatch", "verify_bfile", bfile(bad))
    c.add("verify/verify_bfile/offset=1", "verify_bfile", bfile(good, expected_offset=1))
    c.add("verify/verify_bfile/offset=0", "verify_bfile", bfile(good, expected_offset=0))
    c.add("raises/verify/parse_bfile/malformed", ("parse_bfile", "BFileFormatError"), bfile(["1 2", "x y"], parse_only=True))

    def integer_bfile(lines: list[str], term: Any, offset: int = 1) -> Callable[[], Any]:
        def run() -> Any:
            with tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp) / "b.txt"
                path.write_text("\n".join(lines) + "\n", encoding="utf-8")
                return verify.verify_integer_bfile(path, term, offset)

        return run

    squares = [f"{n} {n * n}" for n in range(1, 8)]
    c.add("verify/verify_integer_bfile/ok", "verify_integer_bfile", integer_bfile(squares, lambda n: n * n))
    c.add("verify/verify_integer_bfile/list", "verify_integer_bfile", integer_bfile(squares, [n * n for n in range(1, 8)]))
    c.add("verify/verify_integer_bfile/partial", "verify_integer_bfile", integer_bfile(squares, [1, 4, 9]))
    c.add("verify/verify_integer_bfile/mismatch", "verify_integer_bfile", integer_bfile([*squares[:3], "4 15"], lambda n: n * n))
    c.add("verify/verify_integer_bfile/offset", "verify_integer_bfile", integer_bfile(squares, lambda n: n * n, offset=0))


def _experimental_cases(c: Corpus) -> None:
    mr = modular_residues
    rc = rootchains
    c.add("experimental/bivariate_residue", "bivariate_residue", lambda: (mr.bivariate_residue(7), mr.bivariate_residue(11, 2, 5, F(1, 3), F(2, 3))))
    c.add(
        "experimental/fractional_linear_residue",
        "fractional_linear_residue",
        lambda: (mr.fractional_linear_residue(13), mr.fractional_linear_residue(17, 3, F(2, 5))),
    )
    c.add(
        "experimental/fractional_modular_residue",
        "fractional_modular_residue",
        lambda: (mr.fractional_modular_residue(2, 3, 25), mr.fractional_modular_residue(10, 2, 99)),
    )
    c.add("experimental/half_modular_residue", "half_modular_residue", lambda: [mr.half_modular_residue(2, n) for n in range(2, 41)])
    c.add("experimental/inverse_modular_residue", "inverse_modular_residue", lambda: [mr.inverse_modular_residue(2, n) for n in range(3, 42, 2)])
    c.add(
        "experimental/iterated_inverse_residue",
        "iterated_inverse_residue",
        lambda: (mr.iterated_inverse_residue(13), mr.iterated_inverse_residue(29, 3, 8)),
    )
    c.add(
        "experimental/kth_power_modular_residue",
        "kth_power_modular_residue",
        lambda: (mr.kth_power_modular_residue(2, 2, 15), mr.kth_power_modular_residue(3, 3, 20)),
    )
    c.add(
        "experimental/matrix_residue_gl2",
        "matrix_residue_gl2",
        lambda: (mr.matrix_residue_gl2((1, 1, 1, 0), 11, F(1)), mr.matrix_residue_gl2((2, 1, 1, 1), 13, F(1, 2), use_p_plus_1=True)),
    )
    c.add("experimental/modular_residue_operator", "modular_residue_operator", lambda: [mr.modular_residue_operator(10, n) for n in range(1, 41)])
    c.add(
        "experimental/partial_modular_residue",
        "partial_modular_residue",
        lambda: (
            [mr.partial_modular_residue((2, 3, 5), 7, mode=mode, k=2, x=3) for mode in ("standard", "inverse", "kth_power", "half", "fractional")],
            mr.partial_modular_residue((2, 3), 5),
            mr.partial_modular_residue((2, 3, 5), 11, active_axes=(0, 2)),
        ),
    )
    c.add("experimental/power_residue", "power_residue", lambda: (mr.power_residue(10), mr.power_residue(12, 3, F(5, 2))))
    c.add("experimental/certify_legendre_constant/2/16", "certify_legendre_constant", partial(mr.certify_legendre_constant, 2, 16))
    c.add(
        "experimental/certify_legendre_constant/3/64/engel",
        "certify_legendre_constant",
        partial(mr.certify_legendre_constant, 3, 64, "engel"),
    )
    c.add(
        "experimental/discriminant_bridge",
        ("discriminant_bridge", "DiscriminantBridgeResult"),
        lambda: [mr.discriminant_bridge(cc, q) for cc, q in ((3, 7), (5, 11), (4, 13), (6, 17))],
    )
    c.add("experimental/hypercube_corner_rank", "hypercube_corner_rank", lambda: [mr.hypercube_corner_rank(b) for b in ((2, 3, 5), (2, 3, 6), (2, 8))])
    c.add("experimental/is_full_product_lattice", "is_full_product_lattice", lambda: [mr.is_full_product_lattice(b) for b in ((2, 3), (2, 8), (3, 5, 7))])
    c.add("experimental/legendre_bitstream", "legendre_bitstream", lambda: (mr.legendre_bitstream(2, 10), mr.legendre_bitstream(3, 64)))

    c.add(
        "experimental/certified_root_chain/60primes/base=2",
        ("certified_root_chain", "RootChainResult"),
        partial(ceexp.certified_root_chain, PRIMES[:60], 2),
    )
    c.add(
        "experimental/certified_root_chain/40primes/base=1/A",
        "certified_root_chain",
        partial(ceexp.certified_root_chain, PRIMES[:40], 1, model="A"),
    )
    c.add(
        "experimental/certified_root_chain/30primes/order=3",
        "certified_root_chain",
        partial(ceexp.certified_root_chain, PRIMES[:30], 2, root_order=3),
    )
    c.add("experimental/nth_root_chain/m=3", "nth_root_chain", partial(rc.nth_root_chain, PRIMES[:50], 3, 2))
    c.add("experimental/nth_root_chain/m=2/base=1/A", "nth_root_chain", partial(rc.nth_root_chain, PRIMES[:30], 2, 1, model="A"))
    c.add(
        "experimental/fibonacci_triple_residual",
        ("fibonacci_triple_residual", "FibonacciTripleResidual"),
        lambda: [rc.fibonacci_triple_residual(n) for n in (1, 10, 100)],
    )
    c.add("experimental/fibonacci_triple_residual/prec=1024", "fibonacci_triple_residual", partial(rc.fibonacci_triple_residual, 60, prec_bits=1_024))
    c.add("experimental/lucas_sequence", "lucas_sequence", lambda: (rc.lucas_sequence(0), rc.lucas_sequence(1), rc.lucas_sequence(50)))
    c.add(
        "experimental/quad_rational_interval",
        "quad_rational_interval",
        lambda: (rc.quad_rational_interval(1, 1, 2, 5), rc.quad_rational_interval(3, -2, 7, 13, prec_bits=512)),
    )
    c.add(
        "experimental/quadratic_unit_expansions",
        ("quadratic_unit_expansions", "QuadraticUnitExpansions"),
        lambda: [rc.quadratic_unit_expansions(cc) for cc in (3, 4, 5)] + [rc.quadratic_unit_expansions(7, 12)],
    )


def _batch(scale: int, values: list[Any]) -> batch.ScaledRationalBatch:
    return batch.ScaledRationalBatch(scale, values)


def _batch_appended() -> tuple[list[F], int]:
    b = batch.ScaledRationalBatch(8, [F(1, 8)])
    b.append(F(1, 3))
    b.extend([2, F(-5, 8), (1 << 63) - 1])
    return list(b), b.exception_count


def _batch_cases(c: Corpus) -> None:
    """``ScaledRationalBatch`` (#445): a batch at a common scale with exceptions, and the edges
    of 64 bits, through every public method."""
    srb = "ScaledRationalBatch"
    values = [F(1, 10), F(3, 10), F(-7, 10), F(1, 3), F(9, 10), F(9, 10), F(10**30, 10), F(2, 10)]
    c.add("experimental/batch/values", (srb, f"{srb}.scale", f"{srb}.exception_count"), lambda: (list(_batch(10, values)), _batch(10, values).scale, _batch(10, values).exception_count))
    c.add(
        "experimental/batch/from_numerators",
        f"{srb}.from_numerators",
        lambda: [list(batch.ScaledRationalBatch.from_numerators(1 << 20, ns)) for ns in ([-3, 0, 5], [(1 << 63) - 1, -(1 << 63), 1 << 63])],
    )
    c.add("experimental/batch/append_extend", (f"{srb}.append", f"{srb}.extend"), _batch_appended)
    c.add("experimental/batch/sum_mean", (f"{srb}.sum", f"{srb}.mean"), lambda: (_batch(10, values).sum(), _batch(10, values).mean()))
    c.add("experimental/batch/extremes", (f"{srb}.maximum", f"{srb}.minimum"), lambda: (_batch(10, values).maximum(), _batch(10, values).minimum()))
    c.add(
        "experimental/batch/windows",
        (f"{srb}.window_sums", f"{srb}.window_means"),
        lambda: [(list(_batch(10, values).window_sums(w)), list(_batch(10, values).window_means(w))) for w in (1, 3, 8, 9)],
    )


def build_cases() -> dict[str, Case]:
    """Every case of the corpus, keyed by name."""
    c = Corpus()
    for section in (
        _constant_cases,
        _expansion_cases,
        _certificate_cases,
        _interval_cases,
        _zeta_cases,
        _laurent_cases,
        _oppenheim_cases,
        _residue_and_series_cases,
        _algebraic_cases,
        _verify_cases,
        _experimental_cases,
        _batch_cases,
    ):
        section(c)
    return c.cases


def public_surface() -> set[str]:
    """Qualified names of every public function, class, method, operator and constant."""
    names: set[str] = set()
    for mod in MODULES:
        exported = getattr(mod, "__all__", None)
        if exported is None:
            exported = [
                n
                for n, v in vars(mod).items()
                if not n.startswith("_") and callable(v) and getattr(v, "__module__", None) == mod.__name__
            ]
        for name in exported:
            obj = getattr(mod, name)
            if inspect.isclass(obj):
                names.add(obj.__qualname__)
                fields = {f.name for f in dataclasses.fields(obj)} if dataclasses.is_dataclass(obj) else set()
                for attr, value in vars(obj).items():
                    if attr in fields or (attr.startswith("_") and attr not in OPERATORS):
                        continue
                    if isinstance(value, (property, classmethod, staticmethod)) or inspect.isfunction(value):
                        names.add(f"{obj.__qualname__}.{attr}")
            elif callable(obj):
                names.add(getattr(obj, "__qualname__", name))
            elif not inspect.ismodule(obj):
                names.add(name)
    return names


def compute_all(timings: dict[str, float] | None = None) -> dict[str, dict[str, Any]]:
    """Run the corpus and return its fixture entries; report every failing case at once."""
    out: dict[str, dict[str, Any]] = {}
    failures: dict[str, str] = {}
    for name, (_, fn) in build_cases().items():
        t0 = time.perf_counter()
        try:
            out[name] = record(run_case(name, fn))
        except Exception as exc:  # collected so a broken corpus reports every case at once
            failures[name] = f"{type(exc).__name__}: {exc}"
        if timings is not None:
            timings[name] = time.perf_counter() - t0
    if failures:
        raise RuntimeError("cases failed:\n" + "\n".join(f"  {k}: {v}" for k, v in failures.items()))
    return out


def _fixture_text(cases: dict[str, dict[str, Any]]) -> str:
    lines = [f"  {json.dumps(name)}: {json.dumps(entry, sort_keys=True, separators=(',', ':'))}" for name, entry in sorted(cases.items())]
    return '{\n "schema_version": %d,\n "cases": {\n%s\n }\n}\n' % (SCHEMA_VERSION, ",\n".join(lines))


# A Python built without libmpdec has no C module for ``decimal``, and the one in Python stops at 4,300
# digits: GitHub's Linux builds of 3.15 are such. These two cases have longer numbers.
LONG_DECIMALS = importlib.util.find_spec("_decimal") is not None
NEED_LONG_DECIMALS = {"zeta/DecimalInterval/from_int", "zeta/DecimalInterval/root_int"}


@unittest.skipUnless(FIXTURE.is_file(), "API golden fixture missing")
class TestApiGolden(unittest.TestCase):
    golden: dict[str, dict[str, Any]]

    @classmethod
    def setUpClass(cls) -> None:
        data = json.loads(FIXTURE.read_text(encoding="utf-8"))
        assert data["schema_version"] == SCHEMA_VERSION
        cls.golden = data["cases"]

    def _check(self) -> None:
        cases = build_cases()
        self.assertEqual(sorted(set(cases) ^ set(self.golden)), [], "corpus and fixture list different cases")
        for name, (_, fn) in cases.items():
            with self.subTest(case=name):
                if name in NEED_LONG_DECIMALS and not LONG_DECIMALS:
                    with self.assertRaisesRegex(ValueError, "4300 digits"):
                        run_case(name, fn)
                    continue
                self.assertEqual(record(run_case(name, fn)), self.golden[name])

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


class TestApiGoldenCoverage(unittest.TestCase):
    def test_every_public_name_is_covered(self) -> None:
        surface = public_surface()
        covered = set().union(*(covers for covers, _ in build_cases().values()))
        self.assertEqual(sorted(surface - covered - set(EXEMPT)), [], "public names without a golden case")
        self.assertEqual(sorted(covered - surface), [], "cases that claim to cover a name that is not public")
        self.assertEqual(sorted(set(EXEMPT) - surface), [], "stale EXEMPT entries")

    def test_canonical_form_is_exact_and_type_tagged(self) -> None:
        self.assertEqual(canon(10**5000)[-4:], hex(10**5000)[-4:])
        self.assertNotEqual(canon(1), canon(True))
        self.assertNotEqual(canon((1, 2)), canon([1, 2]))
        self.assertNotEqual(canon(F(1, 2)), canon(Decimal("0.5")))
        self.assertNotEqual(canon(Decimal("1.0")), canon(Decimal("1.00")))
        self.assertEqual(canon(0.1 + 0.2), canon(0.30000000000000004))
        with self.assertRaises(TypeError):
            canon(object())


def main() -> int:
    parser = argparse.ArgumentParser(description="Check or regenerate the API golden corpus.")
    parser.add_argument("--write", action="store_true", help="rewrite tests/fixtures/api_golden.json")
    args = parser.parse_args()
    timings: dict[str, float] = {}
    default = compute_all(timings)
    with _backend.force_stdlib():
        stdlib = compute_all()
    differ = sorted(k for k in default if default[k] != stdlib[k])
    if differ:
        print("default and stdlib backends disagree on:", *differ, sep="\n  ")
        return 1
    for name in sorted(timings, key=timings.__getitem__, reverse=True)[:8]:
        print(f"{timings[name]:8.3f}s  {name}")
    print(f"total {sum(timings.values()):.2f}s for {len(timings)} cases (gmpy2={_backend.HAS_GMPY2}, ceexp from {Path(ceexp.__file__).parent})")
    if args.write:
        FIXTURE.write_text(_fixture_text(default), encoding="utf-8")
        print(f"wrote {FIXTURE}")
        return 0
    golden = json.loads(FIXTURE.read_text(encoding="utf-8"))["cases"]
    changed = sorted(k for k in set(default) | set(golden) if default.get(k) != golden.get(k))
    if changed:
        print("outputs differ from the golden fixture:", *changed, sep="\n  ")
        return 1
    print("API golden corpus OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
