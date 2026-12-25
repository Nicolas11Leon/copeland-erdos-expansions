"""Boundary behaviour of ceexp 4.1.0, frozen for the 4.2.0 cycle (V42-1.1, issue #423).

``tests/fixtures/frozen_v4_1_0.json`` records what the sources of tag ``v4.1.0`` (native
contract 13) return on fixed grids of boundary inputs, and on inputs drawn with a fixed seed
where a grid would not reach:

- ``decimal_places``: ``NLPReal(q).digits(d, rounding=mode, max_digits=d + 64)`` for the exact
  rationals ``q = (i + offset) / 10**d``, on a decimal boundary, halfway past it and a third on
  either side, with ``i`` of both signs and zero;
- ``irrational_places``: the same call on ``±sqrt(2)`` and ``±pi``, whose digits never sit on a
  boundary, and ``errors``: the exceptions of invalid arguments and the active context;
- ``decimal_bounds``: ``iv_to_decimal_rounded`` and ``iv_to_decimal_bounds`` on dyadic intervals
  of both signs, across zero, degenerate and wide, below and above the native threshold of 600
  places;
- ``deep_expressions``: the enclosures of two sums of square roots, 128 to 1,024 nodes deep,
  one of them with a leaf shared by every node, at 128 bits, then at 512 bits on the same object
  and on a fresh one;
- ``rational_intervals``: ``certify_rational_interval`` on the 64 inputs of the 4.2.0 audit
  around ``2**32768`` (seed 424242), on a sweep of dyadic denominators from ``2**128`` to
  ``2**65536`` with 0 to 129 requested terms, on invalid intervals and through callbacks;
- ``containers``: the bytes ``to_ceexp`` writes for the certificates of
  ``certificates_v4_0_0.json`` with each admissible codec, with and without checkpoints, and the
  errors ``from_ceexp`` raises on damaged copies;
- ``records``: the records of ``iter_tau_r_records`` for ``r = 1, 2, 3``, with and without
  ``coprime_to``, bounded up to ``10**800`` and as unbounded prefixes.

Each grid keeps its count of cases and the SHA-256 of its canonical outcomes. Every outcome is
also checked against an oracle written here: exact ``Fraction`` arithmetic for the decimal grids,
``isqrt`` and ``tests/fixtures/pi_2000.txt`` for the irrational ones, enclosures from ``isqrt``
for the deep expressions, the Euclidean algorithm for the certificates of the audit's inputs,
the independent verifier ``scripts/verify_ceexp.py`` for the containers (outside the sdist,
which does not ship ``scripts/``), and a count of divisors up to 20,000 for the records. The
calls that 4.1.0 could not answer are frozen too: decimal places of rationals that raise
``PrecisionLimitError``, listed under ``limitations``, and the expressions of 512 and 1,024
nodes, which raise ``RecursionError``. A change of 4.2.0 that answers them updates this test
with the answers and their oracle: #424 answers the limitations, and #440 the deep expressions
(``DEEP_ANSWERS``). Every other outcome must stay byte for byte what 4.1.0
returned.

Regenerate the fixture only from the sources of tag v4.1.0, for instance from an export of the
tag: ``git archive v4.1.0 src | tar -x -C /tmp/v4.1.0``, then
``PYTHONPATH=/tmp/v4.1.0/src python tests/test_frozen_v4_1_0.py --write``. The command refuses
when any file of the imported package differs from the one of the tag.
"""

from __future__ import annotations

import base64
import hashlib
import json
import math
import os
import random
import subprocess
import sys
import unittest
from collections.abc import Callable, Iterator
from fractions import Fraction
from pathlib import Path
from typing import Any

from ceexp import _backend
from ceexp.certificate import (
    ExpansionCertificate,
    certify_rational_interval,
    from_ceexp,
    to_ceexp,
    verify_certificate,
)
from ceexp.compute import NLPReal, PrecisionLimitError, pi, precision, sqrt
from ceexp.compute import interval_ops as io
from ceexp.generators.composite import MultiplicativeRecord, iter_tau_r_records

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "tests" / "fixtures" / "frozen_v4_1_0.json"
CERTIFICATES = ROOT / "tests" / "fixtures" / "certificates_v4_0_0.json"
PI_DIGITS = (ROOT / "tests" / "fixtures" / "pi_2000.txt").read_text(encoding="utf-8").strip()
# The sdist ships tests/ without scripts/: there the containers skip the independent verifier.
VERIFIER_SCRIPT = ROOT / "scripts" / "verify_ceexp.py"
if VERIFIER_SCRIPT.exists():
    sys.path.insert(0, str(VERIFIER_SCRIPT.parent))
    import verify_ceexp

MODES = ("truncate", "floor", "ceil", "nearest")
LIMIT = "!PrecisionLimitError"
RECURSION = "!RecursionError"

# Exact rationals q = (i + offset) / 10**d: q * 10**d is the integer i itself (a boundary of
# floor, ceil and truncate), i + 1/2 (a tie of nearest) or i -/+ 1/3 (just inside a boundary).
PLACES = (0, 1, 2, 3, 6, 16, 64, 128, 512, 1000)
INTEGERS = (-31, -19, -10, -3, -2, -1, 0, 1, 2, 3, 10, 19, 31)
OFFSETS = (Fraction(0), Fraction(1, 2), Fraction(1, 3), Fraction(-1, 3))
IRRATIONAL_PLACES = (0, 1, 5, 50, 700)

# Dyadic intervals [i, j] / 2**p: degenerate (j = i), one and three ulps wide, and wide across
# zero (j = |i| + 2 for negative i), at 0 to 601 places, around the native threshold of 600.
BOUND_BITS = (0, 1, 3, 7, 53, 128, 4096)
BOUND_PLACES = (0, 1, 2, 7, 64, 599, 600, 601)

# Records: r = 1 (primorials), r = 2 (the Double-Primorial Theorem) and r = 3, a control that
# keeps the general search, with the primes coprime to b only.
RECORD_COPRIME = (None, 2, 6, 7, 10, 30)
RECORD_LIMIT_EXPONENTS = (8, 80, 300)
RECORD_ORACLE_LIMIT = 20_000

# Deep expressions: the sum of square roots of the audit, sqrt(2) + sqrt(3) + ... over eleven
# leaves; a chain that adds and subtracts one leaf, sqrt(3), shared by every node; and a chain
# that adds the shared leaf and multiplies by leaf / (leaf + 1), held to 128 nodes because 4.1.0
# takes seconds on it at 256. 4.1.0 evaluates them by recursion and runs out of interpreter
# stack between 256 and 512 nodes.
DEPTHS = {"sum": (128, 256, 512, 1024), "shared": (128, 256, 512, 1024), "muldiv": (128, 512, 1024)}
DEPTH_ORACLE_BITS = 1100
# The expressions that 4.1.0 left at RecursionError, answered since #440 by the explicit stack of
# NLPReal: the SHA-256 of each outcome, the same on every backend, which the oracle encloses. The
# chains of products ask for each operand at 16 bits before its full precision, so their work
# grows with the square of the depth, as in 4.1.0: muldiv/512 took 70 s without gmpy2 and 54 s
# with it, and muldiv/1024 621 s with it. Both run only with CEEXP_NLPREAL_SLOW=1.
DEEP_ANSWERS = {
    "sum/512": "d828e4ef6e65891d3c5907618174757767dcae69f7403602677d3cf37de4b1e8",
    "sum/1024": "f88cda483368804379879af11364fcc6eb120a369436b2db822ba9eb03b9d513",
    "shared/512": "5a2bd0fcda32bdd030e583f64a023cddda6725dfe506421369052570f31f5cf1",
    "shared/1024": "5a2bd0fcda32bdd030e583f64a023cddda6725dfe506421369052570f31f5cf1",
    "muldiv/512": "1a6a83a89cb6bc896b2e72aa5d18259cb27cd4a1452e250e685d5b3ddb46a3fd",
    "muldiv/1024": "5a001f9dc2c1aa0752027d028303ff77adce2391064f16e9c94ceec934aa4e5e",
}
SLOW_DEEP = {"muldiv/512", "muldiv/1024"}

# Rational intervals: the inputs of the audit, odd numerators u and u + gap over 2**32768
# ("other": over 2**32768 + 123), 16 per kind, from random.Random(424242); then the shapes of
# its sweep over dyadic denominators 2**p around the sizes where the conversion of the endpoints
# and the continued fraction may change strategy, with 0 to 129 requested terms.
RATIONAL_SEED = 424242
RATIONAL_KINDS = (("adjacent", 1), ("width20", 20), ("equal", 0), ("other", 1))
RATIONAL_PER_KIND = 16
RATIONAL_TERMS = 24
SWEEP_BITS = (128, 4095, 4096, 16383, 16384, 16385, 32768, 65536)
SWEEP_TERMS = (0, 1, 24, 128, 129)


def _digest(lines: Iterator[str]) -> tuple[int, str]:
    h = hashlib.sha256()
    count = 0
    for line in lines:
        h.update(line.encode("utf-8"))
        h.update(b"\n")
        count += 1
    return count, h.hexdigest()


def _fixed(v: int, d: int) -> str:
    """``v * 10**-d`` as text: the oracle's own formatter, independent of the library's."""
    raw = str(abs(v)).rjust(d + 1, "0")
    text = raw if d == 0 else f"{raw[:-d]}.{raw[-d:]}"
    return f"-{text}" if v < 0 else text


def _round(t: Fraction, mode: str) -> int:
    if mode == "floor":
        return math.floor(t)
    if mode == "ceil":
        return math.ceil(t)
    if mode == "nearest":  # half toward +infinity, the convention of iv_to_decimal_rounded
        return math.floor(t + Fraction(1, 2))
    return int(t)  # truncate: toward zero


# --- decimal places of exact rationals ---------------------------------------------------------


def _place_cases() -> Iterator[tuple[int, int, Fraction, str]]:
    for d in PLACES:
        for i in INTEGERS:
            for offset in OFFSETS:
                for mode in MODES:
                    yield d, i, offset, mode


def _place_key(d: int, i: int, offset: Fraction, mode: str) -> list[Any]:
    return [d, i, str(offset), mode]


def _place_outcome(d: int, i: int, offset: Fraction, mode: str) -> str:
    try:
        return NLPReal((i + offset) / 10**d).digits(d, rounding=mode, max_digits=d + 64)  # type: ignore[arg-type]
    except PrecisionLimitError:
        return LIMIT


def _place_oracle(d: int, i: int, offset: Fraction, mode: str) -> str:
    return _fixed(_round((i + offset), mode), d)


def _irrational_cases() -> Iterator[tuple[str, int, str]]:
    for name in ("sqrt2", "-sqrt2", "pi", "-pi"):
        for d in IRRATIONAL_PLACES:
            for mode in MODES:
                yield name, d, mode


def _irrational_real(name: str) -> NLPReal:
    base = sqrt(2) if name.endswith("sqrt2") else pi
    return -base if name.startswith("-") else base


def _irrational_outcome(name: str, d: int, mode: str) -> str:
    return _irrational_real(name).digits(d, rounding=mode, max_digits=d + 64)  # type: ignore[arg-type]


def _irrational_oracle(name: str, d: int, mode: str) -> str:
    # floor(x * 10**d) and the next digit, for x = sqrt(2) or pi; neither is ever a boundary.
    if name.endswith("sqrt2"):
        low = math.isqrt(2 * 10 ** (2 * d))
        next_digit = math.isqrt(2 * 10 ** (2 * d + 2)) % 10
    else:
        low = int(PI_DIGITS[: d + 1])
        next_digit = int(PI_DIGITS[d + 1])
    up = low + 1
    if not name.startswith("-"):
        v = {"floor": low, "truncate": low, "ceil": up, "nearest": up if next_digit >= 5 else low}[mode]
    else:
        v = {"floor": -up, "truncate": -low, "ceil": -low, "nearest": -(up if next_digit >= 5 else low)}[mode]
    return _fixed(v, d)


def _error_cases() -> list[tuple[str, Callable[[], str]]]:
    third = NLPReal(Fraction(1, 3))

    def in_context(**kwargs: Any) -> Callable[[], str]:
        def call() -> str:
            with precision(**kwargs):
                return NLPReal(Fraction(1, 10)).digits()

        return call

    return [
        ("1/3 at -1 places", lambda: third.digits(-1)),
        ("1/3 at 2 places, rounding 'bogus'", lambda: third.digits(2, rounding="bogus")),  # type: ignore[arg-type]
        ("1/3 at 700 places, rounding 'bogus'", lambda: third.digits(700, rounding="bogus")),  # type: ignore[arg-type]
        ("1/3 at 2 places, rounding None", lambda: third.digits(2, rounding=None)),
        ("1/10 in precision(digits=3)", in_context(digits=3)),
        ("1/10 in precision(digits=3, rounding='ceil')", in_context(digits=3, rounding="ceil")),
        ("1/10 in precision(digits=1, rounding='floor', max_digits=8)", in_context(digits=1, rounding="floor", max_digits=8)),
        ("sqrt(2) at -1 places", lambda: sqrt(2).digits(-1)),
    ]


def _error_outcome(call: Callable[[], str]) -> str:
    try:
        return call()
    except PrecisionLimitError:
        return LIMIT
    except Exception as exc:  # noqa: BLE001 - the type and text of each exception are frozen
        return f"!{type(exc).__name__}: {exc}"


# --- decimal bounds of dyadic intervals --------------------------------------------------------


def _bound_cases() -> Iterator[tuple[int, int, int, int, str]]:
    for p in BOUND_BITS:
        for d in BOUND_PLACES:
            for i in (-21, -2, -1, 0, 1, 2, 17, 1 << p):
                for j in (i, i + 1, i + 3, abs(i) + 2):
                    for mode in MODES:
                        yield p, d, i, j, mode


def _bound_outcome(p: int, d: int, i: int, j: int, mode: str) -> str:
    lo, hi, ok = io.iv_to_decimal_rounded(io.BinInterval(i, j, p), d, mode)
    if mode == "truncate":
        assert (lo, hi, ok) == io.iv_to_decimal_bounds(io.BinInterval(i, j, p), d)
    return f"{lo}|{hi}|{int(ok)}"


def _bound_oracle(p: int, d: int, i: int, j: int, mode: str) -> str:
    """The convention of 4.1.0, per sign: each endpoint rounded in ``mode``, except truncation of
    an interval with zero inside, which gives ``floor`` of the lower endpoint and ``ceil`` of the
    upper one, and can never agree. Truncation of a fixed-sign interval rounds both endpoints
    toward zero, so its two texts are digits, not an enclosure: [1/8, 1/8] gives 0.12 twice."""
    a, b = Fraction(i * 10**d, 1 << p), Fraction(j * 10**d, 1 << p)
    if mode == "truncate" and a < 0 < b:
        x, y = math.floor(a), math.ceil(b)
    else:
        x, y = _round(a, mode), _round(b, mode)
    return f"{_fixed(x, d)}|{_fixed(y, d)}|{int(x == y)}"


# --- binary containers -------------------------------------------------------------------------


def _container_cases() -> Iterator[tuple[str, str, str | None, int | None]]:
    sources = json.loads(CERTIFICATES.read_text(encoding="utf-8"))["certificates"]
    for label, text in sources.items():
        for codec in (None, "varlen_zigzag", "elias_gamma_cf", "elias_gamma_luroth"):
            for block_size in (None, 2):
                yield f"{label} codec={codec} block_size={block_size}", text, codec, block_size


def _container_outcome(text: str, codec: str | None, block_size: int | None) -> dict[str, Any]:
    cert = ExpansionCertificate.from_json(text)
    try:
        blob = to_ceexp(cert, codec=codec, block_size=block_size)
    except ValueError as exc:
        return {"error": f"ValueError: {exc}"}
    out: dict[str, Any] = {"bytes": len(blob), "sha256": hashlib.sha256(blob).hexdigest()}
    # The automatic codec already writes the two Elias-gamma codecs, so the bytes are kept for
    # it and for varlen_zigzag, the codec every certificate admits; the others keep a digest.
    if codec in (None, "varlen_zigzag"):
        out["base64"] = base64.b64encode(blob).decode("ascii")
    return out


def _damaged(blob: bytes) -> list[tuple[str, bytes]]:
    flipped_last = blob[:-1] + bytes([blob[-1] ^ 1])
    return [
        ("empty", b""),
        ("magic only", blob[:8]),
        ("last byte cut", blob[:-1]),
        ("first byte changed", b"X" + blob[1:]),
        ("last bit flipped", flipped_last),
        ("one byte appended", blob + b"\x00"),
    ]


def _damage_outcome(data: bytes) -> str:
    try:
        from_ceexp(data)
    except ValueError as exc:
        return f"ValueError: {exc}"
    return "read"


# --- records -----------------------------------------------------------------------------------


def _record_cases() -> Iterator[dict[str, Any]]:
    for r in (1, 2):
        for coprime_to in RECORD_COPRIME:
            for exponent in RECORD_LIMIT_EXPONENTS:
                yield {"r": r, "coprime_to": coprime_to, "limit_exponent": exponent}
            yield {"r": r, "coprime_to": coprime_to, "prefix": 80}
    yield {"r": 2, "coprime_to": None, "limit_exponent": 800}
    for coprime_to in (None, 10):
        yield {"r": 3, "coprime_to": coprime_to, "limit_exponent": 80}
        yield {"r": 3, "coprime_to": coprime_to, "prefix": 40}


def _records(case: dict[str, Any]) -> list[MultiplicativeRecord]:
    if "prefix" in case:
        stream = iter_tau_r_records(case["r"], coprime_to=case["coprime_to"])
        return [next(stream) for _ in range(case["prefix"])]
    return list(iter_tau_r_records(case["r"], limit=10 ** case["limit_exponent"], coprime_to=case["coprime_to"]))


def _record_oracle(r: int, coprime_to: int | None, limit: int) -> list[tuple[int, int, tuple[int, ...], tuple[int, ...]]]:
    """Records up to ``limit`` by brute force: Omega from a smallest-prime-factor sieve, tau_r(n)
    as the number of divisors d of n with Omega(d) = r, counted over the multiples of each d."""
    spf = list(range(limit + 1))
    for p in range(2, math.isqrt(limit) + 1):
        if spf[p] == p:
            for m in range(p * p, limit + 1, p):
                if spf[m] == m:
                    spf[m] = p
    omega = [0] * (limit + 1)
    for n in range(2, limit + 1):
        omega[n] = omega[n // spf[n]] + 1
    tau = [0] * (limit + 1)
    for d in range(2, limit + 1):
        if omega[d] == r:
            for m in range(d, limit + 1, d):
                tau[m] += 1
    out = []
    best = 0
    for n in range(2, limit + 1):
        if coprime_to is not None and math.gcd(n, coprime_to) != 1:
            continue
        if tau[n] > best:
            best = tau[n]
            factors: dict[int, int] = {}
            m = n
            while m > 1:
                factors[spf[m]] = factors.get(spf[m], 0) + 1
                m //= spf[m]
            primes = tuple(sorted(factors))
            out.append((n, tau[n], tuple(factors[p] for p in primes), primes))
    return out


# --- deep expressions --------------------------------------------------------------------------


def _deep(shape: str, n: int) -> NLPReal:
    if shape == "sum":
        x = sqrt(2)
        for i in range(1, n):
            x = x + sqrt(i % 11 + 2)
        return x
    leaf = sqrt(3)
    y = leaf
    for i in range(1, n):
        if i % 2:
            y = y + leaf
        elif shape == "shared":
            y = y - leaf
        else:
            y = y * leaf / (leaf + 1)
    return y


def _deep_outcome(shape: str, n: int) -> str:
    try:
        x = _deep(shape, n)
        cold, warm = x.interval(128), x.interval(512)
        fresh = _deep(shape, n).interval(512)
    except RecursionError:
        return RECURSION
    return "|".join(f"{iv.lo},{iv.hi},{iv.bits}" for iv in (cold, warm, fresh))


def _deep_oracle(shape: str, n: int) -> tuple[int, int]:
    """Bounds ``(a, b)`` with ``a / 2**DEPTH_ORACLE_BITS <= x <= b / 2**DEPTH_ORACLE_BITS``, from
    ``isqrt`` and integer arithmetic rounded outward (every node of the chains is positive)."""
    k = DEPTH_ORACLE_BITS

    def root(m: int) -> tuple[int, int]:
        r = math.isqrt(m << (2 * k))
        return r, r if r * r == m << (2 * k) else r + 1

    if shape == "sum":
        lo, hi = root(2)
        for i in range(1, n):
            a, b = root(i % 11 + 2)
            lo, hi = lo + a, hi + b
        return lo, hi
    one = 1 << k
    sa, sb = root(3)
    lo, hi = sa, sb
    for i in range(1, n):
        if i % 2:
            lo, hi = lo + sa, hi + sb
        elif shape == "shared":
            lo, hi = lo - sb, hi - sa
        else:
            pa, pb = (lo * sa) >> k, -((-hi * sb) >> k)
            lo, hi = (pa << k) // (sb + one), -((-pb << k) // (sa + one))
    return lo, hi


def _deep_encloses(out: str, bounds: tuple[int, int]) -> bool:
    """Whether every interval of ``out`` holds the interval of ``bounds``, and so the value."""
    a, b = bounds
    for part in out.split("|"):
        lo, hi, bits = map(int, part.split(","))
        if not (lo << DEPTH_ORACLE_BITS <= a << bits and b << bits <= hi << DEPTH_ORACLE_BITS):
            return False
    return True


# --- certificates of rational intervals --------------------------------------------------------


def _rational_cases() -> Iterator[tuple[str, Fraction, Fraction, int]]:
    draw = random.Random(RATIONAL_SEED)
    for kind, gap in RATIONAL_KINDS:
        d = (1 << 32768) + (123 if kind == "other" else 0)
        for j in range(RATIONAL_PER_KIND):
            u = draw.randrange(d // 10, 9 * d // 10) | 1
            yield f"{kind}/{j}", Fraction(u, d), Fraction(u + gap, d), RATIONAL_TERMS
    shapes: list[tuple[str, Fraction, Fraction]] = [
        ("sevenths", Fraction(1, 7), Fraction(2, 7)),
        ("quarter", Fraction(1, 4), Fraction(1, 4)),
    ]
    for p in SWEEP_BITS:
        d = 1 << p
        z = random.Random(p + 41).randrange(d // 5, d // 2)
        shapes += [
            (f"2^{p}/random", Fraction(z, d), Fraction(z + 1, d)),
            (f"2^{p}/third", Fraction(d // 3, d), Fraction(d // 3 + 1, d)),
            (f"2^{p}/nine", Fraction(9, d), Fraction(10, d)),
            (f"2^{p}/point", Fraction(1, d), Fraction(1, d)),
            (f"2^{p}/zero", Fraction(0), Fraction(1, d)),
        ]
    for label, lo, hi in shapes:
        for n in SWEEP_TERMS:
            yield f"{label}/{n}", lo, hi, n


def _hex(x: Fraction) -> str:
    """``x`` in hexadecimal, which the limit on int-to-str conversion leaves alone."""
    return f"{x.numerator:x}/{x.denominator:x}"


def _rational_inputs_digest() -> str:
    return _digest(f"{label}|{_hex(lo)}|{_hex(hi)}|{n}" for label, lo, hi, n in _rational_cases())[1]


def _exception(exc: Exception) -> str:
    text = str(exc)
    # A message that quotes endpoints of 10,000 digits fails on the limit of int-to-str
    # conversion, whose wording depends on the Python release: only the type is frozen.
    if "integer string conversion" in text:
        text = "<limit of int-to-str conversion>"
    return f"!{type(exc).__name__}: {text}"


def _certificate_outcome(call: Callable[[], ExpansionCertificate]) -> str:
    """The SHA-256 of the certificate's dictionary and the status of its strict verification;
    the dictionary drops the release and the integer engine that wrote it."""
    try:
        cert = call()
    except Exception as exc:  # noqa: BLE001 - the type and text of each exception are frozen
        return _exception(exc)
    data = cert.to_dict()
    del data["ceexp_version"], data["engine"]
    digest = hashlib.sha256(json.dumps(data, sort_keys=True).encode("utf-8")).hexdigest()
    return f"{digest}|{verify_certificate(cert, strict_maximal=True).status}"


def _rational_outcome(lo: Fraction, hi: Fraction, n: int) -> str:
    return _certificate_outcome(lambda: certify_rational_interval("continued_fraction", lo, hi, max_terms=n))


def _cf_prefix(lo: Fraction, hi: Fraction, n: int) -> tuple[int, ...]:
    """The common prefix of the Euclidean continued fractions of ``lo`` and ``hi``, at most ``n``."""

    def terms(x: Fraction) -> Iterator[int]:
        a, b = x.numerator, x.denominator
        while b:
            q, r = divmod(a, b)
            yield q
            a, b = b, r

    prefix = []
    for x, y in zip(terms(lo), terms(hi)):
        if x != y or len(prefix) == n:
            break
        prefix.append(x)
    return tuple(prefix)


def _rational_error_cases() -> list[tuple[str, Callable[[], ExpansionCertificate]]]:
    d = 1 << 32768
    cf = "continued_fraction"
    return [
        ("hi < lo over 2**32768", lambda: certify_rational_interval(cf, Fraction(2, d), Fraction(1, d), max_terms=24)),
        ("hi < lo over 3", lambda: certify_rational_interval(cf, Fraction(2, 3), Fraction(1, 3), max_terms=24)),
        ("lo < 0 over 2**32768", lambda: certify_rational_interval(cf, Fraction(-1, d), Fraction(1, d), max_terms=24)),
        ("max_terms -1", lambda: certify_rational_interval(cf, Fraction(1, d), Fraction(2, d), max_terms=-1)),
        ("lo float", lambda: certify_rational_interval(cf, 0.5, Fraction(2, 3), max_terms=24)),  # type: ignore[arg-type]
    ]


def _callback_outcomes() -> dict[str, str]:
    """The calls a certificate makes to user callbacks, in order, and the certificate."""
    d = 1 << 32768
    lo, hi = Fraction(5 * d // 7, d), Fraction(5 * d // 7 + 1, d)
    calls: list[str] = []

    def certifier(a: Fraction, b: Fraction, n: int | None) -> list[int]:
        calls.append(f"certifier|{_hex(a)}|{_hex(b)}|{n}")
        return list(_cf_prefix(a, b, 1 << 30))

    def expansion(num: int, den: int, **kw: Any) -> list[int]:
        calls.append(f"expansion|{int(num):x}|{int(den):x}|{sorted(kw.items())}")
        return list(_cf_prefix(Fraction(int(num), int(den)), Fraction(int(num), int(den)), kw.get("max_terms") or 1 << 30))

    out = {}
    for label, call in (
        ("interval_certifier", lambda: certify_rational_interval(None, lo, hi, max_terms=24, interval_certifier=certifier)),
        ("expansion callable", lambda: certify_rational_interval(expansion, lo, hi, max_terms=24, assume_interval_cylinders=True)),
    ):
        calls.clear()
        certificate = _certificate_outcome(call)
        out[label] = f"{certificate}|calls {len(calls)}|" + hashlib.sha256("\n".join(calls).encode("utf-8")).hexdigest()
    return out


# --- the fixture -------------------------------------------------------------------------------


def _build() -> dict[str, Any]:
    places = [(case, _place_outcome(*case)) for case in _place_cases()]
    irrational = [(case, _irrational_outcome(*case)) for case in _irrational_cases()]
    bounds = [(case, _bound_outcome(*case)) for case in _bound_cases()]
    containers: dict[str, Any] = {}
    for label, text, codec, block_size in _container_cases():
        containers[label] = _container_outcome(text, codec, block_size)
    first = next(v for v in containers.values() if "base64" in v)
    damaged = {name: _damage_outcome(data) for name, data in _damaged(base64.b64decode(first["base64"]))}
    deep = {}
    for shape, depths in DEPTHS.items():
        for n in depths:
            out = deep[f"{shape}/{n}"] = _deep_outcome(shape, n)
            assert out == RECURSION or _deep_encloses(out, _deep_oracle(shape, n)), (shape, n)
    rational = {label: _rational_outcome(lo, hi, n) for label, lo, hi, n in _rational_cases()}
    records = []
    for case in _record_cases():
        found = _records(case)
        # The digest of the text of the whole list, as benchmarks/bench_release.py takes it.
        records.append({**case, "count": len(found), "sha256_of_repr": hashlib.sha256(repr(found).encode("utf-8")).hexdigest()})
    return {
        "ceexp_version": "4.1.0",
        "native_contract": _backend.NATIVE_CONTRACT,
        "description": __doc__.split("\n\n")[0],
        "decimal_places": {
            "places": list(PLACES),
            "integers": list(INTEGERS),
            "offsets": [str(o) for o in OFFSETS],
            "modes": list(MODES),
            "max_digits": "places + 64",
            "count": len(places),
            "sha256": _digest(f"{_place_key(*c)}|{out}" for c, out in places)[1],
            "limitations": [_place_key(*c) for c, out in places if out == LIMIT],
        },
        "irrational_places": {
            "reals": ["sqrt2", "-sqrt2", "pi", "-pi"],
            "places": list(IRRATIONAL_PLACES),
            "count": len(irrational),
            "sha256": _digest(f"{list(c)}|{out}" for c, out in irrational)[1],
        },
        "errors": {label: _error_outcome(call) for label, call in _error_cases()},
        "decimal_bounds": {
            "bits": list(BOUND_BITS),
            "places": list(BOUND_PLACES),
            "count": len(bounds),
            "sha256": _digest(f"{list(c)}|{out}" for c, out in bounds)[1],
        },
        "deep_expressions": {
            "depths": {shape: list(depths) for shape, depths in DEPTHS.items()},
            "outcomes": {k: v if v == RECURSION else hashlib.sha256(v.encode("utf-8")).hexdigest() for k, v in deep.items()},
        },
        "rational_intervals": {
            "seed": RATIONAL_SEED,
            "inputs_sha256": _rational_inputs_digest(),
            "count": len(rational),
            "outcomes": rational,
            "errors": {label: _certificate_outcome(call) for label, call in _rational_error_cases()},
            "callbacks": _callback_outcomes(),
        },
        "containers": containers,
        "damaged_containers": {"source": next(k for k, v in containers.items() if "base64" in v), "errors": damaged},
        "records": records,
    }


def _imported_package_is_v4_1_0() -> bool:
    """Whether the files of the imported ``ceexp`` package are exactly those of tag v4.1.0, by the
    git blob ids of ``src/ceexp`` at the tag."""
    import ceexp

    package = Path(ceexp.__file__).resolve().parent
    try:
        listing = subprocess.run(
            ["git", "-C", str(ROOT), "ls-tree", "-r", "v4.1.0", "src/ceexp"], capture_output=True, text=True, check=True
        ).stdout
    except (OSError, subprocess.CalledProcessError):
        return False
    tagged = {}
    for line in listing.splitlines():
        meta, path = line.split("\t", 1)
        tagged[path.removeprefix("src/ceexp/")] = meta.split()[2]
    found = {}
    for f in package.rglob("*"):
        if f.is_file() and "__pycache__" not in f.parts:
            data = f.read_bytes()
            found[f.relative_to(package).as_posix()] = hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()
    return found == tagged


class TestFrozenV410(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.frozen = json.loads(FIXTURE.read_text(encoding="utf-8"))

    def setUp(self) -> None:
        # Some outcomes depend on the limit of int-to-str conversion, such as the messages that
        # quote endpoints of 10,000 digits: every test runs under the interpreter's default, as
        # --write does, whatever limit another test or module left.
        self.addCleanup(sys.set_int_max_str_digits, sys.get_int_max_str_digits())
        sys.set_int_max_str_digits(sys.int_info.default_max_str_digits)

    def test_metadata(self) -> None:
        self.assertEqual(self.frozen["ceexp_version"], "4.1.0")
        self.assertEqual(self.frozen["native_contract"], 13)

    def test_decimal_places_of_rationals(self) -> None:
        frozen = self.frozen["decimal_places"]
        limitations = {json.dumps(k) for k in frozen["limitations"]}
        lines = []
        for case in _place_cases():
            key = _place_key(*case)
            out = _place_outcome(*case)
            with self.subTest(case=key):
                # 4.1.0 left the limitations unanswered; since #424 every call has the exact digits.
                self.assertEqual(out, _place_oracle(*case))
            lines.append(f"{key}|{LIMIT if json.dumps(key) in limitations else out}")
        self.assertEqual(_digest(iter(lines)), (frozen["count"], frozen["sha256"]))

    def test_decimal_places_of_irrationals(self) -> None:
        frozen = self.frozen["irrational_places"]
        lines = []
        for case in _irrational_cases():
            out = _irrational_outcome(*case)
            with self.subTest(case=case):
                self.assertEqual(out, _irrational_oracle(*case))
            lines.append(f"{list(case)}|{out}")
        self.assertEqual(_digest(iter(lines)), (frozen["count"], frozen["sha256"]))

    def test_errors_and_context(self) -> None:
        expected = dict(self.frozen["errors"])
        # 4.1.0 could not certify 1/10 at a decimal boundary in floor and ceil; #424 answers it.
        for label, exact in (
            ("1/10 in precision(digits=3, rounding='ceil')", "0.100"),
            ("1/10 in precision(digits=1, rounding='floor', max_digits=8)", "0.1"),
        ):
            self.assertEqual(expected[label], LIMIT, label)
            expected[label] = exact
        self.assertEqual({label: _error_outcome(call) for label, call in _error_cases()}, expected)

    def test_decimal_bounds_of_intervals(self) -> None:
        frozen = self.frozen["decimal_bounds"]
        lines = []
        for case in _bound_cases():
            out = _bound_outcome(*case)
            with self.subTest(case=case):
                self.assertEqual(out, _bound_oracle(*case))
            lines.append(f"{list(case)}|{out}")
        self.assertEqual(_digest(iter(lines)), (frozen["count"], frozen["sha256"]))

    def test_truncation_is_not_an_enclosure(self) -> None:
        # The digits of 1/8 and -1/8 truncated at two places, not the enclosures [0.12, 0.13]
        # and [-0.13, -0.12]: floor and ceil give those.
        for sign, digits in ((1, "0.12"), (-1, "-0.12")):
            iv = io.BinInterval(sign, sign, 3)
            self.assertEqual(io.iv_to_decimal_bounds(iv, 2), (digits, digits, True))
            floor, ceil = io.iv_to_decimal_rounded(iv, 2, "floor"), io.iv_to_decimal_rounded(iv, 2, "ceil")
            self.assertEqual((floor[0], ceil[1]), ("0.12", "0.13") if sign > 0 else ("-0.13", "-0.12"))

    def test_deep_expressions(self) -> None:
        frozen = self.frozen["deep_expressions"]
        self.assertEqual(frozen["depths"], {shape: list(depths) for shape, depths in DEPTHS.items()})
        for shape, depths in DEPTHS.items():
            for n in depths:
                with self.subTest(shape=shape, depth=n):
                    key = f"{shape}/{n}"
                    expected = frozen["outcomes"][key]
                    if expected == RECURSION:
                        # 4.1.0 raised RecursionError; since #440 the explicit stack answers.
                        expected = DEEP_ANSWERS[key]
                        if key in SLOW_DEEP and os.environ.get("CEEXP_NLPREAL_SLOW") != "1":
                            continue
                    out = _deep_outcome(shape, n)
                    self.assertEqual(hashlib.sha256(out.encode("utf-8")).hexdigest(), expected)
                    self.assertTrue(_deep_encloses(out, _deep_oracle(shape, n)))

    def test_rational_intervals(self) -> None:
        frozen = self.frozen["rational_intervals"]
        # The inputs come from random.Random(424242): a change of the generator would show here.
        self.assertEqual(_rational_inputs_digest(), frozen["inputs_sha256"])
        cases = list(_rational_cases())
        self.assertEqual([label for label, *_ in cases], list(frozen["outcomes"]))
        for label, lo, hi, n in cases:
            with self.subTest(label):
                self.assertEqual(_rational_outcome(lo, hi, n), frozen["outcomes"][label])
                if not label.startswith("2^") and label.split("/")[0] in dict(RATIONAL_KINDS):
                    cert = certify_rational_interval("continued_fraction", lo, hi, max_terms=n)
                    self.assertEqual(cert.terms, _cf_prefix(lo, hi, n))
        self.assertEqual({label: _certificate_outcome(call) for label, call in _rational_error_cases()}, frozen["errors"])
        self.assertEqual(_callback_outcomes(), frozen["callbacks"])

    def test_containers(self) -> None:
        frozen = self.frozen["containers"]
        labels = []
        for label, text, codec, block_size in _container_cases():
            labels.append(label)
            with self.subTest(label):
                expected = frozen[label]
                self.assertEqual(_container_outcome(text, codec, block_size), expected)
                if "base64" not in expected:
                    continue
                blob = base64.b64decode(expected["base64"])
                self.assertEqual(from_ceexp(blob).to_json(), text)
        self.assertEqual(labels, list(frozen))

    @unittest.skipUnless(VERIFIER_SCRIPT.exists(), "scripts/verify_ceexp.py is not packaged in sdist")
    def test_containers_through_the_independent_verifier(self) -> None:
        frozen = self.frozen["containers"]
        for label, text, _, _ in _container_cases():
            if "base64" in frozen[label]:
                with self.subTest(label):
                    blob = base64.b64decode(frozen[label]["base64"])
                    certificate = verify_ceexp.decode_ceexp(blob).certificate
                    self.assertEqual(verify_ceexp.certificate_json(certificate), text)

    def test_damaged_containers(self) -> None:
        frozen = self.frozen["damaged_containers"]
        blob = base64.b64decode(self.frozen["containers"][frozen["source"]]["base64"])
        self.assertEqual({name: _damage_outcome(data) for name, data in _damaged(blob)}, frozen["errors"])

    def test_records(self) -> None:
        frozen = self.frozen["records"]
        cases = list(_record_cases())
        self.assertEqual([{k: v for k, v in f.items() if k not in ("count", "sha256_of_repr")} for f in frozen], cases)
        checked = set()
        for case, expected in zip(cases, frozen):
            with self.subTest(case=case):
                found = _records(case)
                self.assertEqual(len(found), expected["count"])
                self.assertEqual(hashlib.sha256(repr(found).encode("utf-8")).hexdigest(), expected["sha256_of_repr"])
                key = (case["r"], case["coprime_to"])
                if key not in checked and "limit_exponent" in case:
                    checked.add(key)
                    small = [(x.value, x.score, x.exponents, x.primes) for x in found if x.value <= RECORD_ORACLE_LIMIT]
                    self.assertEqual(small, _record_oracle(case["r"], case["coprime_to"], RECORD_ORACLE_LIMIT))


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        if not _imported_package_is_v4_1_0():
            sys.exit("refusing to write: the imported ceexp package is not the one of tag v4.1.0")
        sys.set_int_max_str_digits(sys.int_info.default_max_str_digits)
        FIXTURE.write_text(json.dumps(_build(), indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"wrote {FIXTURE}")
    else:
        unittest.main()
