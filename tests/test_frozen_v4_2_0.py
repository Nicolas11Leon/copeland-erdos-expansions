"""Behaviour of ceexp 4.2.0 on the paths of the 4.2.1 tickets, frozen for that cycle (V421-1.1, issue #497).

``tests/fixtures/frozen_v4_2_0.json`` records what the sources of tag ``v4.2.0`` (native
contract 14) return on fixed grids, one for each area that a ticket of
``docs/plans/BACKLOG_V4_2_1.md`` changes:

- ``rational_expansions`` (S05, #502): ``NLPReal(q).engel``, ``pierce``, ``cf`` and ``luroth``
  with 1 to 4 terms and ``max_digits=200``, for the 45 reduced fractions ``q`` of ``(0, 1)`` with
  denominator up to 12;
- ``real_powers`` (S04, #503): ``(NLPReal(2**-k) ** NLPReal(e)).digits(d, rounding=mode)`` on
  fresh objects, for ``k = 32, 64, 128, 256``, ``e = 2, 3, 1/2`` and ``d = 10, 80``;
- ``square_roots`` (S04, #505): ``sqrt(NLPReal((i/100)**2)).digits(4, rounding=mode)`` for
  ``i = 1..100``;
- ``interval_quotients`` (S02, #506): ``iv_div`` and ``iv_from_rational`` on 600 seeded inputs
  each, of both signs, at scales from 0 to 2,048 bits, a tenth of the divisors across zero;
- ``positional`` (S12, #499, #508): ``concat_digits``, ``pad_const`` and ``pad_linear`` on ranges,
  lists and generators, with term and digit limits, in bases 2, 10 and 16;
- ``batches`` (S08, #507, #512): length, sum, mean, extremes and window sums and means of
  ``ScaledRationalBatch`` built from ranges, generators and lists, regular, with thirds among
  hundredths, with incompatible denominators and beyond 64 bits, with the scale and the number of
  exceptions of every result;
- ``thermometer`` (S13, #512): ``analyze_modular_thermometer`` on four sequences and four bases;
- ``containers`` (S07, S06, #498, #509): the bytes that ``CeexpBlockWriter`` writes for the
  certificates of ``certificates_v4_0_0.json`` with blocks of 32, 256 and 2,048 terms and fixed
  metadata, through ``finish`` and through ``finish_into`` an ``io.BytesIO``;
- ``witnesses`` (S11, #510): ``PrimePurityCertificate.verify`` on the certificates of four bases
  and on seven tampered copies of the one of base 10, one field each;
- ``surface`` (S01, S04, #513, #514): ``__all__`` and the public names of ``dir(ceexp)`` in a
  fresh interpreter, and the ``repr``, ``copy`` and ``pickle`` behaviour of ``NLPReal``.

Each grid keeps the count and the SHA-256 of its canonical outcomes, and every outcome is
checked against an oracle written here wherever one exists: integer recurrences, themselves
checked against the point certificates, for the expansions; exact ``Fraction`` arithmetic for
the powers, roots, quotients, batches and thermometer; the digit strings built directly for the
positional operators; the reader for the containers; ``False`` for every tampered witness.

A call that 4.2.0 answers wrongly, or cannot answer although the oracle has the answer, is frozen
as such and listed under the ``known_failures`` of its grid: a ticket of 4.2.1 may change it, but
only into the oracle's answer, which this file checks. Every other outcome, errors included,
must stay exactly what 4.2.0 returned.

Regenerate the fixture only from the sources of tag v4.2.0, for instance from an export of the
tag: ``git archive v4.2.0 src | tar -x -C /tmp/v4.2.0``, then
``PYTHONPATH=/tmp/v4.2.0/src python tests/test_frozen_v4_2_0.py --write``. The command refuses
when any file of the imported package differs from the one of the tag.
"""

from __future__ import annotations

import copy
import dataclasses
import hashlib
import io
import json
import math
import pickle
import random
import subprocess
import sys
import unittest
from collections.abc import Callable, Iterable, Iterator
from fractions import Fraction
from pathlib import Path
from typing import Any

import ceexp
from ceexp.analyzers.modular_stats import analyze_modular_thermometer
from ceexp.certificate import CeexpBlockWriter, ExpansionCertificate, certify_rational_interval, from_ceexp
from ceexp.compute import interval_ops as iv
from ceexp.compute.real import NLPReal, sqrt
from ceexp.experimental.batch import ScaledRationalBatch
from ceexp.generators.rings import PrimePurityCertificate, certify_prime_purity_thresholds
from ceexp.operators.positional import concat_digits, pad_const, pad_linear

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "tests" / "fixtures" / "frozen_v4_2_0.json"
CERTIFICATES = ROOT / "tests" / "fixtures" / "certificates_v4_0_0.json"
TAG = "v4.2.0"

MODES = ("truncate", "floor", "ceil", "nearest")
Case = tuple[str, Callable[[], str], Callable[[], "str | None"]]


def _digest(lines: Iterable[str]) -> tuple[int, str]:
    h = hashlib.sha256()
    count = 0
    for line in lines:
        h.update(line.encode("utf-8"))
        h.update(b"\n")
        count += 1
    return count, h.hexdigest()


def _outcome(call: Callable[[], str]) -> str:
    try:
        return call()
    except Exception as exc:  # the class of an error is part of the frozen behaviour
        return "!" + type(exc).__name__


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
    if mode == "nearest":  # half toward +infinity, the convention of NLPReal.digits
        return math.floor(t + Fraction(1, 2))
    return int(t)  # truncate: toward zero


def _places(v: Fraction, d: int, mode: str) -> str:
    return _fixed(_round(v * 10**d, mode), d)


# --- S05: expansions of exact rationals ----------------------------------------------------------

EXPANSIONS = ("engel", "pierce", "cf", "luroth")
EXPANSION_MAX_DEN = 12
EXPANSION_COUNTS = (1, 2, 3, 4)


def _fractions() -> list[Fraction]:
    return [
        Fraction(p, q) for q in range(2, EXPANSION_MAX_DEN + 1) for p in range(1, q) if math.gcd(p, q) == 1
    ]


def _expansion_terms(name: str, x: Fraction, limit: int) -> list[int]:
    """At most ``limit`` terms of ``x`` in ``(0, 1)`` by integer recurrences: Engel and Luroth take
    ``a = ceil(1/x)`` (so Luroth writes ``1/n`` as ``[n]``), Pierce ``a = floor(1/x)``, and the
    continued fraction starts with ``a_0 = 0``."""
    p, q = x.numerator, x.denominator
    out: list[int] = []
    if name == "cf":
        while q and len(out) < limit:
            a = p // q
            out.append(a)
            p, q = q, p - a * q
        return out
    while p and len(out) < limit:
        if name == "pierce":
            a = q // p
            p = q - a * p
        else:
            a = -(-q // p)
            p = a * p - q if name == "engel" else (a - 1) * (a * p - q)
        out.append(a)
    return out


def _expansion_cases() -> Iterator[Case]:
    for x in _fractions():
        for name in EXPANSIONS:
            for n in EXPANSION_COUNTS:
                def call(x: Fraction = x, name: str = name, n: int = n) -> str:
                    return " ".join(map(str, getattr(NLPReal(x), name)(n, max_digits=200)))

                def oracle(x: Fraction = x, name: str = name, n: int = n) -> str:
                    terms = _expansion_terms(name, x, n)
                    return " ".join(map(str, terms)) if len(terms) == n else "!PrecisionLimitError"

                yield f"{x} {name} {n}", call, oracle


# --- S04: real powers of tiny bases and square roots of rational squares -------------------------

POWER_SHIFTS = (32, 64, 128, 256)
POWER_EXPONENTS = (Fraction(2), Fraction(3), Fraction(1, 2))
POWER_PLACES = (10, 80)


def _power_cases() -> Iterator[Case]:
    for k in POWER_SHIFTS:
        for e in POWER_EXPONENTS:
            for d in POWER_PLACES:
                for mode in MODES:
                    def call(k: int = k, e: Fraction = e, d: int = d, mode: str = mode) -> str:
                        x = NLPReal(Fraction(1, 1 << k)) ** NLPReal(e)
                        return x.digits(d, rounding=mode, max_digits=400)

                    def oracle(k: int = k, e: Fraction = e, d: int = d, mode: str = mode) -> str:
                        shift = k * e  # 2**-k to the power e, exact for these exponents
                        return _places(Fraction(1, 1 << int(shift)), d, mode)

                    yield f"2^-{k} ** {e} {d} {mode}", call, oracle


def _root_cases() -> Iterator[Case]:
    for i in range(1, 101):
        for mode in MODES:
            def call(i: int = i, mode: str = mode) -> str:
                return sqrt(NLPReal(Fraction(i, 100) ** 2)).digits(4, rounding=mode, max_digits=40)

            def oracle(i: int = i, mode: str = mode) -> str:
                return _places(Fraction(i, 100), 4, mode)

            yield f"sqrt(({i}/100)^2) {mode}", call, oracle


# --- S02: interval quotients and enclosures of rationals -----------------------------------------

QUOTIENT_SEED = 421
QUOTIENT_CASES = 600
QUOTIENT_SCALES = (0, 1, 7, 53, 64, 65, 128, 512, 2048)


def _interval(rng: random.Random, bits: int, zero: bool | None) -> iv.BinInterval:
    """A dyadic interval at scale ``bits``: across zero when ``zero`` is true, away from it when
    false, either when ``None``."""
    size = rng.choice((1, 8, 64, bits + 64))
    width = rng.choice((0, 1, rng.randrange(1 << max(1, size // 2))))
    if zero:
        lo = -rng.randrange(1 << size)
        return iv.BinInterval(lo, max(0, lo + width), bits)
    if zero is False:
        lo = rng.randrange(1, 1 << size)
        hi = lo + width
        return iv.BinInterval(lo, hi, bits) if rng.random() < 0.5 else iv.BinInterval(-hi, -lo, bits)
    lo = rng.randrange(-(1 << size), 1 << size)
    return iv.BinInterval(lo, lo + width, bits)


def _hex(b: iv.BinInterval) -> str:
    return f"{b.lo:x} {b.hi:x} {b.bits}"


def _quotient_oracle(a: iv.BinInterval, b: iv.BinInterval, bits: int) -> str:
    if b.lo <= 0 <= b.hi:
        return "!ZeroDivisionError"
    corners = [Fraction(n, 1 << a.bits) / Fraction(m, 1 << b.bits) for n in (a.lo, a.hi) for m in (b.lo, b.hi)]
    return f"{math.floor(min(corners) * (1 << bits)):x} {math.ceil(max(corners) * (1 << bits)):x} {bits}"


def _rational_oracle(num: int, den: int, bits: int) -> str:
    if den == 0:
        return "!ZeroDivisionError"
    q = Fraction(num, den) * (1 << bits)
    return f"{math.floor(q):x} {math.ceil(q):x} {bits}"


def _quotient_cases() -> Iterator[Case]:
    rng = random.Random(QUOTIENT_SEED)
    for j in range(QUOTIENT_CASES):
        bits = rng.choice(QUOTIENT_SCALES)
        a = _interval(rng, rng.choice(QUOTIENT_SCALES), None)
        b = _interval(rng, rng.choice(QUOTIENT_SCALES), j % 10 == 0)
        yield (
            f"div {_hex(a)} / {_hex(b)} @ {bits}",
            lambda a=a, b=b, bits=bits: _hex(iv.iv_div(a, b, bits)),
            lambda a=a, b=b, bits=bits: _quotient_oracle(a, b, bits),
        )
        num = rng.randrange(-(1 << 96), 1 << 96)
        den = 0 if j % 50 == 0 else rng.randrange(1, 1 << rng.choice((1, 16, 70, 200))) * rng.choice((1, -1))
        yield (
            f"rat {num:x} / {den:x} @ {bits}",
            lambda num=num, den=den, bits=bits: _hex(iv.iv_from_rational(num, den, bits)),
            lambda num=num, den=den, bits=bits: _rational_oracle(num, den, bits),
        )


# --- S12: positional concatenation and padding ---------------------------------------------------

DIGITS = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
POSITIONAL_SEQUENCES: dict[str, Callable[[], Iterable[int]]] = {
    "range": lambda: range(1, 400),
    "step": lambda: range(7, 3000, 13),
    "zero": lambda: range(0, 40),
    "list": lambda: [0, 1, 9, 10, 99, 100, 2**64, 10**30, 7, 1],
    "generator": lambda: (n * n for n in range(1, 200)),
}
POSITIONAL_MODES: dict[str, tuple[Callable[..., str], dict[str, int], Callable[[int], int]]] = {
    "concat": (concat_digits, {}, lambda j: 0),
    "const3": (pad_const, {"zeros": 3}, lambda j: 3),
    "linear": (pad_linear, {"start_zeros": 2, "step": 1}, lambda j: j),
}
POSITIONAL_LIMITS = ((None, 600), (50, None), (0, None), (None, 0), (10, 25), (3, 1000))
POSITIONAL_BASES = (2, 10, 16)


def _in_base(n: int, base: int) -> str:
    out = []
    while True:
        n, r = divmod(n, base)
        out.append(DIGITS[r])
        if not n:
            return "".join(reversed(out))


def _positional_oracle(values: list[int], gap: Callable[[int], int], terms: int | None, digits: int | None, base: int) -> str:
    text = ""
    for j, v in enumerate(values[:terms], start=1):
        text += ("0" * gap(j) if j >= 2 else "") + _in_base(v, base)
        if digits is not None and len(text) >= digits:
            break
    return text if digits is None else text[:digits]


def _positional_cases() -> Iterator[Case]:
    for mode, (fn, extra, gap) in POSITIONAL_MODES.items():
        for name, seq in POSITIONAL_SEQUENCES.items():
            for terms, digits in POSITIONAL_LIMITS:
                for base in POSITIONAL_BASES:
                    def call(fn: Callable[..., str] = fn, extra: dict[str, int] = extra, seq: Callable[[], Iterable[int]] = seq,
                             terms: int | None = terms, digits: int | None = digits, base: int = base) -> str:
                        return fn(seq(), **extra, max_terms=terms, max_digits=digits, base=base)

                    def oracle(gap: Callable[[int], int] = gap, seq: Callable[[], Iterable[int]] = seq,
                               terms: int | None = terms, digits: int | None = digits, base: int = base) -> str:
                        return _positional_oracle(list(seq()), gap, terms, digits, base)

                    yield f"{mode} {name} terms={terms} digits={digits} base={base}", call, oracle


# --- S08: scaled rational batches ----------------------------------------------------------------

BATCH_SEED = 4212


def _batch_inputs() -> dict[str, tuple[int, bool, Callable[[], Iterable[Any]]]]:
    """Name -> (scale, from_numerators, a function that builds the input afresh)."""
    rng = random.Random(BATCH_SEED)
    listed = [rng.randrange(-(10**6), 10**6) for _ in range(1500)]
    thirds = [Fraction(rng.randrange(-900, 900), rng.choice((1, 3, 100))) for _ in range(1200)]
    hard = [Fraction(rng.randrange(1, 10**4), rng.choice((7, 11, 13, 97, 101, 9973, 2**31 - 1))) for _ in range(800)]
    huge = [Fraction(rng.randrange(-(2**70), 2**70), 2**64) for _ in range(300)]
    return {
        "range": (100, True, lambda: range(-1500, 1500, 7)),
        "generator": (100, True, lambda: (i * i % 1009 - 500 for i in range(2000))),
        "list": (300, True, lambda: list(listed)),
        "thirds": (100, False, lambda: list(thirds)),
        "hard": (1, False, lambda: list(hard)),
        "huge": (2**64, False, lambda: list(huge)),
    }


def _batch(scale: int, numerators: bool, source: Callable[[], Iterable[Any]]) -> ScaledRationalBatch:
    if numerators:
        return ScaledRationalBatch.from_numerators(scale, source())
    return ScaledRationalBatch(scale, source())


def _exact_values(scale: int, numerators: bool, source: Callable[[], Iterable[Any]]) -> list[Fraction]:
    return [Fraction(v, scale) for v in source()] if numerators else [Fraction(v) for v in source()]


def _list_text(values: Iterable[Fraction]) -> str:
    count, sha = _digest(str(v) for v in values)
    return f"{count} {sha}"


def _batch_cases() -> Iterator[Case]:
    for name, (scale, numerators, source) in _batch_inputs().items():
        def ops(b: ScaledRationalBatch) -> dict[str, Callable[[], str]]:
            return {
                "len": lambda: str(len(b)),
                "sum": lambda: str(b.sum()),
                "mean": lambda: str(b.mean()),
                "maximum": lambda: repr(b.maximum()),
                "minimum": lambda: repr(b.minimum()),
                "rows": lambda: _list_text(b),
                **{f"window_sums {w}": (lambda w=w: _list_text(b.window_sums(w))) for w in (1, 2, 8)},
                "window_means 8": lambda: _list_text(b.window_means(8)),
            }

        def answers(vals: list[Fraction]) -> dict[str, str]:
            top, low = max(vals), min(vals)
            windows = {w: [sum(vals[i : i + w]) for i in range(len(vals) - w + 1)] for w in (1, 2, 8)}
            return {
                "len": str(len(vals)),
                "sum": str(sum(vals)),
                "mean": str(sum(vals) / len(vals)),
                "maximum": repr((top, [i for i, v in enumerate(vals) if v == top])),
                "minimum": repr((low, [i for i, v in enumerate(vals) if v == low])),
                "rows": _list_text(vals),
                **{f"window_sums {w}": _list_text(windows[w]) for w in (1, 2, 8)},
                "window_means 8": _list_text(v / 8 for v in windows[8]),
            }

        for op in ("len", "sum", "mean", "maximum", "minimum", "rows", "window_sums 1", "window_sums 2",
                   "window_sums 8", "window_means 8"):
            yield (
                f"{name} {op}",
                lambda op=op, s=(scale, numerators, source): ops(_batch(*s))[op](),
                lambda op=op, s=(scale, numerators, source): answers(_exact_values(*s))[op],
            )

        def representation(s: tuple[int, bool, Callable[[], Iterable[Any]]] = (scale, numerators, source)) -> str:
            b = _batch(*s)
            parts = [f"{b.scale}/{b.exception_count}"]
            for w in (1, 2, 8):
                r = b.window_sums(w)
                parts.append(f"{r.scale}/{r.exception_count}")
            return " ".join(parts)

        yield f"{name} representation", representation, lambda: None


# --- S13: the modular thermometer ----------------------------------------------------------------

THERMOMETER_BASES = (1, 2, 3, 10)


def _thermometer_sequences() -> dict[str, list[int] | range]:
    rng = random.Random(BATCH_SEED + 1)
    primes = [n for n in range(2, 3000) if all(n % d for d in range(2, math.isqrt(n) + 1))]
    return {
        "1..1999": range(1, 2000),
        "odd": range(3, 6000, 2),
        "primes": primes,
        "large": [rng.randrange(10**20, 10**22) for _ in range(50)],
    }


def _thermometer_oracle(seq: Iterable[int], base: int) -> str:
    values = list(seq)
    residues = [pow(base, n, n) for n in values]
    mean = sum((Fraction(r, n) for r, n in zip(residues, values) if r), Fraction(0)) / len(values)
    fermat = sum(r == base % n for r, n in zip(residues, values))
    return f"{len(values)} {residues.count(0)} {fermat} {mean}"


def _thermometer_cases() -> Iterator[Case]:
    for name, seq in _thermometer_sequences().items():
        for base in THERMOMETER_BASES:
            def call(seq: list[int] | range = seq, base: int = base) -> str:
                r = analyze_modular_thermometer(seq, base=base)
                return f"{r.sample_size} {r.extinction_count} {r.fermat_fixed_count} {r.mean_normalized_exact}"

            yield f"{name} base={base}", call, lambda seq=seq, base=base: _thermometer_oracle(seq, base)


# --- S07, S06: .ceexp v3 containers with fixed metadata ------------------------------------------

CONTAINER_BLOCKS = (32, 256, 2048)


def _writer(cert: ExpansionCertificate, block_size: int) -> CeexpBlockWriter:
    writer = CeexpBlockWriter(
        algorithm=cert.algorithm,
        lo_num=cert.lo_num,
        hi_num=cert.hi_num,
        den=cert.den,
        base=cert.base,
        digits=cert.digits,
        base_digits=cert.base_digits,
        max_terms=cert.max_terms,
        guard=cert.guard,
        guarantee_level=cert.guarantee_level,
        block_size=block_size,
        ceexp_version="4.2.0",
        engine="stdlib",
    )
    writer.write(cert.terms)
    return writer


def _container_cases() -> Iterator[Case]:
    sources = json.loads(CERTIFICATES.read_text(encoding="utf-8"))["certificates"]
    for label, text in sources.items():
        cert = ExpansionCertificate.from_json(text)
        for block_size in CONTAINER_BLOCKS:
            def written(cert: ExpansionCertificate = cert, block_size: int = block_size) -> str:
                blob = _writer(cert, block_size).finish()
                return f"{len(blob)} {hashlib.sha256(blob).hexdigest()}"

            def read_back(cert: ExpansionCertificate = cert, block_size: int = block_size) -> str:
                blob = _writer(cert, block_size).finish()
                sink = io.BytesIO()
                length = _writer(cert, block_size).finish_into(sink)
                same = sink.getvalue() == blob and length == len(blob)
                return "ok" if same and list(from_ceexp(blob).terms) == list(cert.terms) else "differs"

            yield f"{label} block={block_size} bytes", written, lambda: None
            yield f"{label} block={block_size} read", read_back, lambda: "ok"


# --- S11: witness certificates and tampered copies -----------------------------------------------

WITNESS_BASES = (6, 10, 12, 30)


def _tampered() -> dict[str, Callable[[PrimePurityCertificate], PrimePurityCertificate]]:
    return {
        "base as float": lambda c: dataclasses.replace(c, base=float(c.base)),
        "lower_threshold as float": lambda c: dataclasses.replace(c, lower_threshold=float(c.lower_threshold)),
        "lower_witness over zero": lambda c: dataclasses.replace(c, lower_witness=(c.lower_witness[0], 0)),
        "lower_window as float": lambda c: dataclasses.replace(c, lower_window=float(c.lower_window)),
        "upper_threshold as text": lambda c: dataclasses.replace(c, upper_threshold=str(c.upper_threshold)),
        "upper_witness as floats": lambda c: dataclasses.replace(c, upper_witness=tuple(map(float, c.upper_witness))),
        "upper_window as None": lambda c: dataclasses.replace(c, upper_window=None),
    }


def _witness_cases() -> Iterator[Case]:
    for base in WITNESS_BASES:
        yield f"verify {base}", lambda base=base: str(certify_prime_purity_thresholds(base).verify()), lambda: "True"
        yield f"fields {base}", lambda base=base: repr(dataclasses.astuple(certify_prime_purity_thresholds(base))), lambda: None
    for label, tamper in _tampered().items():
        yield f"tampered {label}", lambda t=tamper: str(t(certify_prime_purity_thresholds(10)).verify()), lambda: "False"


# --- S01, S04: public surface and object protocols -----------------------------------------------


def _fresh_dir() -> str:
    code = "import ceexp; print('\\n'.join(n for n in sorted(dir(ceexp)) if not n.startswith('_')))"
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True).stdout
    count, sha = _digest(out.splitlines())
    return f"{count} {sha}"


def _works(call: Callable[[], object]) -> str:
    """Whether ``call`` returns: the class of the error depends on the version of Python (pickle
    raises ``AttributeError`` for a local object up to 3.13 and ``PicklingError`` from 3.14)."""
    try:
        call()
    except Exception:  # which error is the interpreter's choice; whether one occurs is ours
        return "no"
    return "yes"


def _protocols(x: Callable[[], NLPReal]) -> str:
    value = x()
    return " | ".join(
        (
            repr(value),
            "copy " + _works(lambda: copy.copy(value)),
            "deepcopy " + _works(lambda: copy.deepcopy(value)),
            "pickle " + _works(lambda: pickle.loads(pickle.dumps(value))),
        )
    )


def _surface_cases() -> Iterator[Case]:
    yield "__all__", lambda: "{} {}".format(*_digest(sorted(ceexp.__all__))), lambda: None
    yield "dir", _fresh_dir, lambda: None
    values: dict[str, Callable[[], NLPReal]] = {
        "1/3": lambda: NLPReal(Fraction(1, 3)),
        "5": lambda: NLPReal(5),
        "sqrt 2": lambda: sqrt(NLPReal(2)),
        "1/3 + sqrt 2": lambda: NLPReal(Fraction(1, 3)) + sqrt(NLPReal(2)),
    }
    for label, make in values.items():
        yield f"protocols {label}", lambda make=make: _protocols(make), lambda: None


GRIDS: dict[str, Callable[[], Iterator[Case]]] = {
    "rational_expansions": _expansion_cases,
    "real_powers": _power_cases,
    "square_roots": _root_cases,
    "interval_quotients": _quotient_cases,
    "positional": _positional_cases,
    "batches": _batch_cases,
    "thermometer": _thermometer_cases,
    "containers": _container_cases,
    "witnesses": _witness_cases,
    "surface": _surface_cases,
}


def _build_grid(cases: Iterator[Case]) -> dict[str, Any]:
    lines: list[str] = []
    known: dict[str, str] = {}
    for key, call, oracle in cases:
        out = _outcome(call)
        answer = oracle()
        if answer is not None and out != answer:
            known[key] = out
        lines.append(f"{key}\t{out}")
    count, sha = _digest(lines)
    grid: dict[str, Any] = {"count": count, "sha256": sha, "known_failures": known}
    if count <= SMALL_GRID:
        # A small grid keeps each outcome, so that a change names the entry that moved.
        grid["outcomes"] = dict(line.split("\t", 1) for line in lines)
    return grid


SMALL_GRID = 120


def _build() -> dict[str, Any]:
    return {
        "ceexp_version": ceexp.__version__,
        "native_contract": 14,
        "description": "Outcomes of the sources of tag v4.2.0 on the grids of tests/test_frozen_v4_2_0.py",
        **{name: _build_grid(grid()) for name, grid in GRIDS.items()},
    }


def _imported_package_is(tag: str) -> bool:
    """Whether the files of the imported ``ceexp`` package are exactly those of ``tag``, by the git
    blob ids of ``src/ceexp`` at the tag."""
    package = Path(ceexp.__file__).resolve().parent
    try:
        listing = subprocess.run(
            ["git", "-C", str(ROOT), "ls-tree", "-r", tag, "src/ceexp"], capture_output=True, text=True, check=True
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


class TestFrozenV420(unittest.TestCase):
    frozen: dict[str, Any]

    @classmethod
    def setUpClass(cls) -> None:
        cls.frozen = json.loads(FIXTURE.read_text(encoding="utf-8"))

    def setUp(self) -> None:
        self.addCleanup(sys.set_int_max_str_digits, sys.get_int_max_str_digits())
        sys.set_int_max_str_digits(sys.int_info.default_max_str_digits)

    def check_grid(self, name: str) -> None:
        """Every outcome equals the frozen one, or, for a known failure, the frozen one or the
        oracle's answer; every outcome that is not a known failure agrees with its oracle."""
        frozen = self.frozen[name]
        known: dict[str, str] = frozen["known_failures"]
        outcomes: dict[str, str] = frozen.get("outcomes", {})
        lines: list[str] = []
        problems: list[str] = []
        for key, call, oracle in GRIDS[name]():
            out = _outcome(call)
            answer = oracle()
            if key in outcomes and key not in known and out != outcomes[key]:
                problems.append(f"{key}: {outcomes[key]!r} became {out!r}")
            if key in known:
                if out not in (known[key], answer):
                    problems.append(f"{key}: known failure {known[key]!r} became {out!r}, not the answer {answer!r}")
                lines.append(f"{key}\t{known[key]}")
            else:
                if answer is not None and out != answer:
                    problems.append(f"{key}: {out!r} differs from the oracle's {answer!r}")
                lines.append(f"{key}\t{out}")
        self.assertEqual(problems[:20], [], f"{len(problems)} outcome(s) of {name} changed")
        self.assertEqual(_digest(lines), (frozen["count"], frozen["sha256"]), f"the outcomes of {name} changed")

    def test_metadata(self) -> None:
        self.assertEqual(self.frozen["ceexp_version"], "4.2.0")
        self.assertEqual(self.frozen["native_contract"], 14)
        self.assertEqual(set(self.frozen) - {"ceexp_version", "native_contract", "description"}, set(GRIDS))

    def test_expansion_oracle_matches_the_point_certificates(self) -> None:
        for x in _fractions():
            for name in EXPANSIONS:
                algorithm = "continued_fraction" if name == "cf" else name
                cert = certify_rational_interval(algorithm, x, x, max_terms=max(EXPANSION_COUNTS))
                self.assertEqual(list(cert.terms), _expansion_terms(name, x, max(EXPANSION_COUNTS)), (x, name))

    def test_rational_expansions(self) -> None:
        self.check_grid("rational_expansions")

    def test_real_powers(self) -> None:
        self.check_grid("real_powers")

    def test_square_roots(self) -> None:
        self.check_grid("square_roots")

    def test_interval_quotients(self) -> None:
        self.check_grid("interval_quotients")

    def test_positional(self) -> None:
        self.check_grid("positional")

    def test_batches(self) -> None:
        self.check_grid("batches")

    def test_thermometer(self) -> None:
        self.check_grid("thermometer")

    def test_containers(self) -> None:
        self.check_grid("containers")

    def test_witnesses(self) -> None:
        self.check_grid("witnesses")

    def test_surface(self) -> None:
        self.check_grid("surface")


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        if not _imported_package_is(TAG):
            sys.exit(f"refusing to write: the imported ceexp package is not the one of tag {TAG}")
        sys.set_int_max_str_digits(sys.int_info.default_max_str_digits)
        FIXTURE.write_text(json.dumps(_build(), indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"wrote {FIXTURE}")
    else:
        unittest.main()
