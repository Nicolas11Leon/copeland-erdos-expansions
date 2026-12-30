"""Behaviour of ceexp 4.2.1 on the paths of the 4.3.0 tickets, frozen for that cycle (V43-1.1).

``tests/fixtures/frozen_v4_2_1.json`` records what the sources of tag ``v4.2.1`` (native
contract 14) return on fixed grids, one for each area that a ticket of
``docs/plans/BACKLOG_V4_3.md`` changes:

- ``enclosures`` (V43-2.1 to V43-2.3): ``exp``, ``ln``, ``sin``, ``cos``, ``tan``, ``atan`` and
  ``x**y`` on seeded dyadic points and intervals, tiny, wide and around the multiples of pi/2,
  and pi, e and ln 2, at scales from 0 to 8,192 bits;
- ``lazy_enclosures`` (V43-2.4): ``NLPReal.interval`` on fresh expressions;
- ``digits`` and ``terms`` (V43-2.4): the digits of the same expressions, from 0 to 2,000 places
  and in the four rounding modes, and the terms of their four expansions, on fresh objects;
- ``decimal`` (V43-7.5): ``certify_expansion`` on decimal strings of 1 to 20,000 digits, and on
  strings and objects that it refuses;
- ``batch`` (V43-7.6): ``certify_batch`` with every ``max_workers``, and its errors;
- ``buffers`` (V43-7.4): the functions fed by sequences, on lists, tuples, ranges, arrays, bytes
  and memory views, with the elements and the formats that they refuse;
- ``primes`` (V43-7.1): the lists and buffers of primes around the ends of their segments;
- ``surface`` (V43-1.4): ``__all__``, ``dir(ceexp)`` and ``from ceexp import *`` in a fresh
  interpreter.

The first two grids keep, for each enclosure, how many units of its scale each end lies outside the
optimal enclosure, the narrowest one at that scale, which ``tests/elementary_oracle.py`` computes
without ``ceexp``. A later version may only bring those distances down, never under zero: its
enclosures lie inside those of 4.2.1 and hold the exact values. An error of 4.2.1 may also become an
enclosure. Every other outcome, errors included, must stay exactly what 4.2.1 returned, and it is
checked against an oracle written here or in ``elementary_oracle`` wherever one exists.

Regenerate the fixture only from the sources of tag v4.2.1, for instance from an export of the
tag: ``git archive v4.2.1 src | tar -x -C /tmp/v4.2.1``, then
``PYTHONPATH=/tmp/v4.2.1/src python tests/test_frozen_v4_2_1.py --write``. The command refuses
when any file of the imported package differs from the one of the tag.
"""

from __future__ import annotations

import hashlib
import json
import math
import random
import subprocess
import sys
import unittest
from array import array
from collections.abc import Callable, Iterable, Iterator
from fractions import Fraction
from pathlib import Path
from typing import Any

import ceexp
from ceexp.analyzers.modular_stats import analyze_modular_thermometer
from ceexp.analyzers.pattern_finder import detect_patterns
from ceexp.certificate import certify_batch, certify_expansion
from ceexp.compute import constants, real, transcendentals
from ceexp.compute.interval_ops import BinInterval
from ceexp.compute.real import NLPReal
from ceexp.constant import first_primes, primes_up_to, primes_up_to_buffer
from ceexp.experimental.batch import ScaledRationalBatch
from ceexp.operators.arithmetic import engel_dual_digits, rad_sequence, rad_sequence_buffer, staircase_digits
from ceexp.operators.combinators import cross_pad, diag_rad, hex_combine
from ceexp.operators.modular import extinction_mask, iter_modular_residue
from ceexp.operators.positional import concat_digits, pad_const, pad_linear

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "tests") not in sys.path:
    sys.path.insert(0, str(ROOT / "tests"))
import elementary_oracle as oracle  # noqa: E402

FIXTURE = ROOT / "tests" / "fixtures" / "frozen_v4_2_1.json"
TAG = "v4.2.1"

Case = tuple[str, Callable[[], str], Callable[[], "str | None"]]


def _digest(lines: Iterable[str]) -> tuple[int, str]:
    h = hashlib.sha256()
    count = 0
    for line in lines:
        h.update(line.encode("utf-8"))
        h.update(b"\n")
        count += 1
    return count, h.hexdigest()


def _text_digest(text: str) -> str:
    return f"{len(text)} {hashlib.sha256(text.encode('utf-8')).hexdigest()[:32]}"


def _outcome(call: Callable[[], str]) -> str:
    try:
        return call()
    except Exception as exc:  # the class of an error is part of the frozen behaviour
        return "!" + type(exc).__name__


# --- E2: enclosures of the elementary functions --------------------------------------------------

ENCLOSURE_SEED = 43
UNARY: dict[str, Callable[[BinInterval, int], BinInterval]] = {
    "exp": constants.exp_interval,
    "ln": transcendentals.ln_interval,
    "sin": transcendentals.sin_interval,
    "cos": transcendentals.cos_interval,
    "tan": transcendentals.tan_interval,
    "atan": transcendentals.atan_interval,
}
CONSTANTS = {"pi": constants.pi_interval, "e": constants.e_interval, "ln2": constants.ln2_interval}
ENCLOSURE_SCALES = (0, 1, 7, 31, 32, 63, 64, 65, 128, 200, 256, 512, 1024)
CONSTANT_SCALES = (0, 1, 2, 31, 32, 63, 64, 65, 127, 128, 1000, 4096, 8192)
RANDOM_POINTS = 24
RANDOM_INTERVALS = 16
LONG_SCALES = {"exp": (2048, 4096, 8192), "ln": (2048, 8192), "sin": (2048, 8192), "cos": (4096,), "tan": (2048,), "atan": (2048, 4096)}

Dyadic = tuple[int, int, int]  # lo, hi, bits


def _corner_boxes(name: str) -> list[Dyadic]:
    """The ends of the domain, tiny and large arguments, and wide intervals."""
    boxes = [(1, 1, 0), (1, 1, 200), ((1 << 200) - 1, (1 << 200) + 1, 200), (3, 5, 1), (1, 1 << 40, 40), (1, 40, 2)]
    if name != "ln":
        boxes += [(0, 0, 0), (0, 1, 60), (-1, 1, 60), (-7, -7, 1), (-1, 3, 0), (0, 10, 0)]
    if name in ("sin", "cos", "tan"):
        # Around pi/2, pi and 2 pi, and arguments that need their first multiple of pi/2 exactly.
        boxes += [(201, 202, 7), (402, 403, 7), (804, 805, 7), (3, 4, 0), (6, 7, 0), (355, 355, 0), (10**6, 10**6, 0), (-(10**22), -(10**22), 0)]
    if name == "exp":  # large results, of which 4.2.1 keeps a number of significant bits, and small ones
        boxes += [(-300, -300, 0), (300, 300, 0), (5000, 5000, 0), (-1000, -20, 0), (-5, 200, 0)]
    if name in ("ln", "atan"):
        boxes += [(10**40, 10**40, 0), (1, 10**40, 130)]
    if name == "ln":  # next to the zero of the logarithm
        boxes += [((1 << 200) + 1, (1 << 200) + 1, 200), ((1 << 200) - 1, (1 << 200) - 1, 200)]
    else:  # next to 0, where every other function takes an exact value or is close to its argument
        boxes += [(-1, -1, 200), (1, 1, 40), (-3, -3, 70)]
    return boxes


def _boxes(name: str, rng: random.Random) -> Iterator[Dyadic]:
    yield from _corner_boxes(name)
    for j in range(RANDOM_POINTS + RANDOM_INTERVALS):
        bits = rng.choice((1, 10, 64, 130, 300))
        lo = rng.randrange(1, 1 << rng.randrange(1, bits + 4))
        if name != "ln" and rng.random() < 0.5:
            lo = -lo
        width = 0 if j < RANDOM_POINTS else rng.randrange(1, 1 << rng.randrange(1, bits + 2))
        yield lo, lo + width, bits


def _box_text(box: Dyadic) -> str:
    return f"[{box[0]:x}, {box[1]:x}]/2^{box[2]}"


def _slack(out: BinInterval, best: oracle.Pair, p: int) -> str:
    """How many units of ``2**-p`` each end of ``out`` lies outside ``best``."""
    if out.bits != p:
        return f"scale {out.bits}"
    return f"{best[0] - out.lo} {out.hi - best[1]}"


def _enclosure_cases() -> Iterator[Case]:
    """The oracle of these cases gives the optimal enclosure, so ``call`` returns the distances to it."""
    rng = random.Random(ENCLOSURE_SEED)
    for name, fn in UNARY.items():
        cases = [(box, rng.choice(ENCLOSURE_SCALES)) for box in _boxes(name, rng)]
        cases += [((577, 577, 9), p) for p in LONG_SCALES[name]]
        for box, p in dict.fromkeys(cases):  # each case once: its text is its key
            def call(fn: Callable[[BinInterval, int], BinInterval] = fn, name: str = name, box: Dyadic = box, p: int = p) -> str:
                return _slack(fn(BinInterval(*box), p), oracle.optimal(name, (box,), p), p)

            yield f"{name} {_box_text(box)} @ {p}", call, lambda: None
    for j in range(RANDOM_POINTS + RANDOM_INTERVALS):
        bits = rng.choice((4, 64, 130))
        lo, w = rng.randrange(1, 1 << (bits + 3)), 0 if j < RANDOM_POINTS else rng.randrange(1, 1 << bits)
        e = rng.randrange(-160, 160)
        x, y, p = (lo, lo + w, bits), (e, e + (j % 3 if w else 0), 4), rng.choice(ENCLOSURE_SCALES)

        def power(x: Dyadic = x, y: Dyadic = y, p: int = p) -> str:
            return _slack(transcendentals.pow_real_interval(BinInterval(*x), BinInterval(*y), p), oracle.optimal("pow", (x, y), p), p)

        yield f"pow {_box_text(x)} ** {_box_text(y)} @ {p}", power, lambda: None
    for name, constant in CONSTANTS.items():
        for p in CONSTANT_SCALES:
            def constant_call(constant: Callable[[int], BinInterval] = constant, name: str = name, p: int = p) -> str:
                return _slack(constant(p), oracle.value(name, (), p), p)

            yield f"{name} @ {p}", constant_call, lambda: None


# --- E2: fresh lazy reals ------------------------------------------------------------------------

Tree = tuple[Any, ...]


def _q(num: int, den: int = 1) -> Tree:
    return ("q", Fraction(num, den))


TREES: dict[str, Tree] = {
    "exp(1/3)": ("exp", _q(1, 3)),
    "exp(-7/2)": ("exp", _q(-7, 2)),
    "exp(-60)": ("exp", _q(-60)),
    "ln(2)": ("ln", _q(2)),
    "ln(1000/999)": ("ln", _q(1000, 999)),
    "sin(1)": ("sin", _q(1)),
    "sin(355)": ("sin", _q(355)),
    "cos(1/7)": ("cos", _q(1, 7)),
    "tan(11/7)": ("tan", _q(11, 7)),
    "atan(1/2)": ("atan", _q(1, 2)),
    "atan(50)": ("atan", _q(50)),
    "sqrt(2)": ("sqrt", _q(2)),
    "2**(1/3)": ("pow", _q(2), _q(1, 3)),
    "pi": ("pi",),
    "e": ("e",),
    "ln2": ("ln2",),
    "pi-3": ("sub", ("pi",), _q(3)),
    "e-2": ("sub", ("e",), _q(2)),
    "sqrt(2)-1": ("sub", ("sqrt", _q(2)), _q(1)),
    "1/pi": ("div", _q(1), ("pi",)),
    "pi**e": ("pow", ("pi",), ("e",)),
    "exp(sin(1/3))": ("exp", ("sin", _q(1, 3))),
    "ln(1+pi)": ("ln", ("add", _q(1), ("pi",))),
    "sin(e)*cos(e)": ("mul", ("sin", ("e",)), ("cos", ("e",))),
    "16*atan(1/5)-4*atan(1/239)": ("sub", ("mul", _q(16), ("atan", _q(1, 5))), ("mul", _q(4), ("atan", _q(1, 239)))),
    "exp(pi*sqrt(163))/10**18": ("div", ("exp", ("mul", ("pi",), ("sqrt", _q(163)))), _q(10**18)),
}
UNIT_TREES = (  # values in (0, 1), for the four expansions
    "exp(-7/2)", "ln(2)", "ln(1000/999)", "sin(1)", "cos(1/7)", "atan(1/2)", "ln2", "pi-3", "e-2", "sqrt(2)-1", "1/pi", "exp(pi*sqrt(163))/10**18",
)
FUNCTIONS: dict[str, Callable[..., NLPReal]] = {
    "exp": real.exp,
    "ln": real.ln,
    "sin": real.sin,
    "cos": real.cos,
    "tan": real.tan,
    "atan": real.atan,
    "sqrt": real.sqrt,
    "pow": lambda x, y: x**y,
    "add": lambda x, y: x + y,
    "sub": lambda x, y: x - y,
    "mul": lambda x, y: x * y,
    "div": lambda x, y: x / y,
}
LAZY_CONSTANTS = {"pi": constants.pi_interval, "e": constants.e_interval, "ln2": constants.ln2_interval}
LAZY_SCALES = (0, 16, 64, 200, 700)


def _fresh(tree: Tree) -> NLPReal:
    """The expression built anew, constants included: nothing it returns depends on earlier queries."""
    if tree[0] == "q":
        return NLPReal(tree[1])
    if tree[0] in LAZY_CONSTANTS:
        return NLPReal(LAZY_CONSTANTS[tree[0]])
    return FUNCTIONS[tree[0]](*map(_fresh, tree[1:]))


def _lazy_cases() -> Iterator[Case]:
    for label, tree in TREES.items():
        for p in LAZY_SCALES:
            def call(tree: Tree = tree, p: int = p) -> str:
                return _slack(_fresh(tree).interval(p), oracle.optimal_tree(tree, p), p)

            yield f"{label} @ {p}", call, lambda: None


MODES = ("truncate", "floor", "ceil", "nearest")
SHORT_PLACES = (0, 1, 20, 50, 100)
LONG_PLACES = {500: tuple(TREES), 1000: tuple(TREES)[::3], 2000: ("exp(1/3)", "ln(2)", "sin(1)", "atan(1/2)")}


def _digit_cases() -> Iterator[Case]:
    grid = [(label, n, mode) for label in TREES for n in SHORT_PLACES for mode in MODES]
    grid += [(label, n, "truncate") for n, labels in LONG_PLACES.items() for label in labels]
    for label, n, mode in grid:
        def call(label: str = label, n: int = n, mode: str = mode) -> str:
            return _fresh(TREES[label]).digits(n, rounding=mode)

        def expected(label: str = label, n: int = n, mode: str = mode) -> str:
            return oracle.decimal(TREES[label], n, mode)

        yield f"{label} {n} {mode}", call, expected


EXPANSIONS = ("engel", "pierce", "cf", "luroth")
TERM_COUNTS = (1, 6, 40)  # the Pierce terms of a quadratic irrational triple their length, so 40 are out of reach
TERM_BITS = 20_000


def _expansion_terms(name: str, x: Fraction, limit: int) -> list[int]:
    """At most ``limit`` terms of ``x`` in ``(0, 1)`` by integer recurrences: Engel and Luroth take
    ``a = ceil(1/x)``, Pierce ``a = floor(1/x)``, and the continued fraction starts with ``a_0 = 0``."""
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


def _term_cases() -> Iterator[Case]:
    for label in UNIT_TREES:
        for name in EXPANSIONS:
            for n in TERM_COUNTS:
                def call(label: str = label, name: str = name, n: int = n) -> str:
                    return " ".join(map(str, getattr(_fresh(TREES[label]), name)(n)))

                def expected(label: str = label, name: str = name, n: int = n) -> str:
                    w = 64 * n  # the numbers with given first terms form an interval, so its ends decide
                    while w < TERM_BITS:
                        lo, hi = (Fraction(end, 1 << w) for end in oracle.tree_enclosure(TREES[label], w))
                        a, b = _expansion_terms(name, lo, n + 1), _expansion_terms(name, hi, n + 1)
                        if a[:n] == b[:n] and min(len(a), len(b)) > n:
                            return " ".join(map(str, a[:n]))
                        w *= 2
                    return "!PrecisionLimitError"  # the 5,000 digits of the default budget are 16,674 bits

                yield f"{label} {name} {n}", call, expected


# --- V43-7.5: certificates of decimal strings ----------------------------------------------------

ALGORITHMS = ("engel", "pierce", "luroth", "continued_fraction", "greedy_egyptian")
DECIMAL_LENGTHS = {name: (1, 2, 18, 19, 20, 500) for name in ALGORITHMS} | {"continued_fraction": (1, 2, 18, 19, 20, 500, 4300, 4301, 20000)}
DECIMAL_REFUSED: dict[str, Any] = {
    "empty": "",
    "space before": " 12",
    "space inside": "1 2",
    "newline after": "12\n",
    "underscore": "1_2",
    "minus": "-12",
    "plus": "+12",
    "point": "12.5",
    "exponent": "1e5",
    "hexadecimal": "0x12",
    "letters": "12a",
    "Arabic-Indic digits": "\u0663\u0664",
    "full-width digits": "\uff11\uff12",
    "superscript": "1\u00b2",
    "null byte": "12\x00",
    "surrogate": "12\ud800",
    "bytes": b"12",
    "int": 12,
    "None": None,
    "zeros": "0000",
    "nines": "9999",
}


def _decimal_digits(length: int) -> str:
    rng = random.Random(length)
    return str(rng.randrange(1, 10)) + "".join(rng.choices("0123456789", k=length - 1))


def _certificate_text(name: str, digits: Any) -> str:
    before = sys.get_int_max_str_digits()
    cert = certify_expansion(name, digits)
    if sys.get_int_max_str_digits() != before:
        return "the limit of the interpreter changed"
    return f"{len(cert.terms)} {cert.terms_sha256} {cert.interval_sha256}"


def _decimal_cases() -> Iterator[Case]:
    for name, lengths in DECIMAL_LENGTHS.items():
        for length in lengths:
            yield f"{name} {length}", lambda name=name, length=length: _certificate_text(name, _decimal_digits(length)), lambda: None
    for label, digits in DECIMAL_REFUSED.items():
        yield f"continued_fraction {label}", lambda digits=digits: _certificate_text("continued_fraction", digits), lambda: None


# --- V43-7.6: batches of certificates ------------------------------------------------------------

BATCHES: dict[str, Any] = {
    "empty": [],
    "one": [("engel", "14159265358979")],
    "five": [(name, _decimal_digits(60 + i)) for i, name in enumerate(ALGORITHMS)],
    "aliases": (("cf", "333"), ("engel", "5")),
    "unknown map": [("engel", "5"), ("nothing", "5")],
    "refused digits": [("engel", "5"), ("engel", "5x")],
    "empty digits": [("engel", ""), ("engel", "5")],
    "triple": [("engel", "5", 3)],
    "list as task": [["engel", "5"]],
    "digits as int": [("engel", 5)],
}
WORKERS: dict[str, Any] = {"default": None, "1": 1, "2": 2, "0": 0, "-1": -1, "True": True, "1.0": 1.0}


def _batch_text(tasks: Any, workers: Any) -> str:
    return " ".join(f"{c.algorithm}:{len(c.terms)}:{c.terms_sha256[:16]}:{c.interval_sha256[:16]}" for c in certify_batch(tasks, max_workers=workers))


def _batch_cases() -> Iterator[Case]:
    for label, tasks in BATCHES.items():
        for who, workers in WORKERS.items():
            if who == "2" and label not in ("one", "five"):
                continue  # each pool of processes takes a while to start

            def one_by_one(tasks: Any = tasks, workers: Any = workers) -> str | None:
                if type(workers) is not int and workers is not None or workers == 0 or workers == -1:
                    return None
                return _outcome(lambda: _batch_text(tasks, 1))

            yield f"{label} workers={who}", lambda tasks=tasks, workers=workers: _batch_text(tasks, workers), one_by_one


# --- V43-7.4: sequences and buffers --------------------------------------------------------------

BUFFER_VALUES = (1, 2, 6, 12, 97, 100, 127, 30, 75, 8, 121, 3, 64, 90, 11, 49, 50, 77, 105, 36) * 8
BUFFER_CODES = "bBhHiIlLqQ"


def _buffer_inputs() -> dict[str, Callable[[], Any]]:
    values = BUFFER_VALUES
    inputs: dict[str, Callable[[], Any]] = {
        "list": lambda: list(values),
        "tuple": lambda: values,
        "range": lambda: range(1, 160),
        "generator": lambda: iter(values),
        "bytes": lambda: bytes(values),
        "bytearray": lambda: bytearray(values),
        "view of bytes": lambda: memoryview(bytes(values)),
        "strided view": lambda: memoryview(array("q", values))[::3],
        "reversed view": lambda: memoryview(array("Q", values))[::-1],
        "view in two dimensions": lambda: memoryview(bytes(values)).cast("B", (16, 10)),
        "view of chars": lambda: memoryview(bytes(values)).cast("c"),
        "empty array": lambda: array("Q"),
        "short array": lambda: array("Q", values[:5]),
        "doubles": lambda: array("d", values),
        "view of doubles": lambda: memoryview(array("d", values)),
        "floats": lambda: [float(v) for v in values],
        "booleans": lambda: [True, *values],
        "with zero": lambda: array("Q", (*values, 0, 5)),
        "with a negative": lambda: array("q", (*values, -7, 5)),
        "largest words": lambda: array("Q", (*values, 2**64 - 1, 2**64 - 2**32)),  # products of small primes
        "beyond a word": lambda: [*values, 2**64, 3 * 2**70],
        "None inside": lambda: [*values, None, 5],
        "text inside": lambda: [*values, "7"],
    }
    for code in BUFFER_CODES:
        inputs[f"array {code}"] = lambda code=code: array(code, values)
        inputs[f"view {code}"] = lambda code=code: memoryview(array(code, values))
    return inputs


def _joined(values: Iterable[object]) -> str:
    return _text_digest(" ".join(map(str, values)))


CONSUMERS: dict[str, Callable[[Any], str]] = {
    "rad_sequence": lambda s: _joined(rad_sequence(s)),
    "rad_sequence_buffer": lambda s: _joined(rad_sequence_buffer(s)),
    "diag_rad": lambda s: _joined(diag_rad(s, BUFFER_VALUES)),
    "iter_modular_residue": lambda s: _joined(iter_modular_residue(s, base=3)),
    "extinction_mask": lambda s: _joined(extinction_mask(s, base=10)),
    "staircase_digits": lambda s: _text_digest(staircase_digits(s, terms=24)),
    "engel_dual_digits": lambda s: engel_dual_digits(s, terms=8, digits=20),
    "concat_digits": lambda s: _text_digest(concat_digits(s, base=16)),
    "pad_const": lambda s: _text_digest(pad_const(s, 2, max_digits=300)),
    "pad_linear": lambda s: _text_digest(pad_linear(s, max_terms=50)),
    "cross_pad": lambda s: _text_digest(cross_pad(BUFFER_VALUES, s, max_digits=2000)),
    "hex_combine": lambda s: _text_digest(hex_combine(BUFFER_VALUES, BUFFER_VALUES, s, max_terms=40)),
    "thermometer": lambda s: _text_digest(repr(analyze_modular_thermometer(s, base=10))),
    "detect_patterns": lambda s: _text_digest(repr(detect_patterns(s))),
    "from_numerators": lambda s: repr(ScaledRationalBatch.from_numerators(s, 10).sum()),
}


def _buffer_cases() -> Iterator[Case]:
    same_as_list = {"tuple", "bytes", "bytearray", "view of bytes"} | {f"{kind} {code}" for kind in ("array", "view") for code in BUFFER_CODES}
    for function, consume in CONSUMERS.items():
        listed = _outcome(lambda consume=consume: consume(list(BUFFER_VALUES)))
        for label, build in _buffer_inputs().items():
            answer = listed if label in same_as_list else None
            yield f"{function} {label}", lambda consume=consume, build=build: consume(build()), lambda answer=answer: answer


# --- V43-7.1: primes -----------------------------------------------------------------------------

PRIME_LIMITS = (-1, 0, 1, 2, 3, 4, 100, 7919, 65535, 65536, 65537, 524_287, 524_288, 524_309, 1_048_576, 2_000_003)
PRIME_COUNTS = (0, 1, 2, 25, 6542, 10_000)


def _reference_primes(limit: int) -> list[int]:
    """The primes up to ``limit`` by the plain sieve of Eratosthenes, a flag for every integer."""
    flags = bytearray(b"\x01") * (limit + 1)
    flags[:2] = b"\x00" * min(2, limit + 1)
    for i in range(2, math.isqrt(limit) + 1):
        if flags[i]:
            flags[i * i :: i] = bytes(len(range(i * i, limit + 1, i)))
    return [i for i, flag in enumerate(flags) if flag]


def _prime_cases() -> Iterator[Case]:
    reference = _reference_primes(max(PRIME_LIMITS))
    for limit in PRIME_LIMITS:
        for label, build in (("list", primes_up_to), ("buffer", primes_up_to_buffer)):
            def call(build: Callable[[int], Any] = build, limit: int = limit) -> str:
                out = build(limit)
                kind = type(out).__name__ + (f" {out.format} {out.readonly}" if isinstance(out, memoryview) else "")
                return f"{kind} {_joined(out)}"

            def expected(label: str = label, limit: int = limit) -> str | None:
                kind = "list" if label == "list" else "memoryview Q True"
                return None if limit < 0 else f"{kind} {_joined(p for p in reference if p <= limit)}"

            yield f"{label} {limit}", call, expected
    for count in PRIME_COUNTS:
        yield f"first {count}", lambda count=count: _joined(first_primes(count)), lambda count=count: _joined(reference[:count])


# --- V43-1.4: public surface ---------------------------------------------------------------------

SURFACE_CODE = {
    "dir": "import ceexp; print('\\n'.join(n for n in sorted(dir(ceexp)) if not n.startswith('_')))",
    "star": "from ceexp import *; print('\\n'.join(sorted(n for n in globals() if not n.startswith('_'))))",
}


def _fresh_interpreter(code: str) -> str:
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True).stdout
    count, sha = _digest(out.splitlines())
    return f"{count} {sha}"


def _surface_cases() -> Iterator[Case]:
    yield "__all__", lambda: "{} {}".format(*_digest(sorted(ceexp.__all__))), lambda: None
    for label, code in SURFACE_CODE.items():
        yield label, lambda code=code: _fresh_interpreter(code), lambda: None


ENCLOSURE_GRIDS: dict[str, Callable[[], Iterator[Case]]] = {"enclosures": _enclosure_cases, "lazy_enclosures": _lazy_cases}
GRIDS: dict[str, Callable[[], Iterator[Case]]] = {
    "digits": _digit_cases,
    "terms": _term_cases,
    "decimal": _decimal_cases,
    "batch": _batch_cases,
    "buffers": _buffer_cases,
    "primes": _prime_cases,
    "surface": _surface_cases,
}
SMALL_GRID = 120


def _groups(lines: list[str]) -> dict[str, str]:
    """The digest of the outcomes of each group, the keys that share their first word."""
    groups: dict[str, list[str]] = {}
    for line in lines:
        groups.setdefault(line.split(" ", 1)[0], []).append(line)
    return {name: _digest(group)[1][:16] for name, group in groups.items()}


def _build_grid(cases: Iterator[Case]) -> dict[str, Any]:
    lines: list[str] = []
    for key, call, expected in cases:
        out, answer = _outcome(call), expected()
        if answer is not None and out != answer:
            raise AssertionError(f"{key}: 4.2.1 returns {out!r} and the oracle {answer!r}")
        lines.append(f"{key}\t{out}")
    count, sha = _digest(lines)
    grid: dict[str, Any] = {"count": count, "sha256": sha}
    # A small grid keeps each outcome, so that a change names the entry that moved, and a large one its groups.
    if count <= SMALL_GRID:
        grid["outcomes"] = dict(line.split("\t", 1) for line in lines)
    else:
        grid["groups"] = _groups(lines)
    return grid


def _build() -> dict[str, Any]:
    return {
        "ceexp_version": ceexp.__version__,
        "native_contract": 14,
        "description": "Outcomes of the sources of tag v4.2.1 on the grids of tests/test_frozen_v4_2_1.py",
        **{name: {key: _outcome(call) for key, call, _ in grid()} for name, grid in ENCLOSURE_GRIDS.items()},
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


class TestFrozenV421(unittest.TestCase):
    frozen: dict[str, Any]

    @classmethod
    def setUpClass(cls) -> None:
        cls.frozen = json.loads(FIXTURE.read_text(encoding="utf-8"))

    def setUp(self) -> None:
        self.addCleanup(sys.set_int_max_str_digits, sys.get_int_max_str_digits())
        sys.set_int_max_str_digits(sys.int_info.default_max_str_digits)

    def check_enclosures(self, name: str) -> None:
        """Every enclosure holds the optimal one and lies inside the one of 4.2.1."""
        frozen: dict[str, str] = self.frozen[name]
        problems: list[str] = []
        keys = []
        for key, call, _ in ENCLOSURE_GRIDS[name]():
            keys.append(key)
            out, before = _outcome(call), frozen.get(key, "missing")
            if out == before.split(" ")[0] and out.startswith("!"):
                continue
            try:
                now = tuple(map(int, out.split()))
                then = None if before.startswith("!") else tuple(map(int, before.split()))
            except ValueError:
                problems.append(f"{key}: {before!r} became {out!r}")
                continue
            if min(now) < 0:
                problems.append(f"{key}: the enclosure leaves out part of the range: {out}")
            elif then is not None and any(a > b for a, b in zip(now, then, strict=True)):
                problems.append(f"{key}: the enclosure grew, from {before} to {out} units outside the optimal one")
        self.assertEqual(problems[:20], [], f"{len(problems)} enclosure(s) of {name} changed for the worse")
        self.assertEqual(keys, list(frozen), f"the cases of {name} changed")

    def check_grid(self, name: str) -> None:
        """Every outcome equals the frozen one and agrees with its oracle."""
        frozen = self.frozen[name]
        outcomes: dict[str, str] = frozen.get("outcomes", {})
        lines: list[str] = []
        problems: list[str] = []
        for key, call, expected in GRIDS[name]():
            out, answer = _outcome(call), expected()
            if key in outcomes and out != outcomes[key]:
                problems.append(f"{key}: {outcomes[key]!r} became {out!r}")
            if answer is not None and out != answer:
                problems.append(f"{key}: {out!r} differs from the oracle's {answer!r}")
            lines.append(f"{key}\t{out}")
        self.assertEqual(problems[:20], [], f"{len(problems)} outcome(s) of {name} changed")
        if "groups" in frozen:
            self.assertEqual(_groups(lines), frozen["groups"], f"the outcomes of {name} changed")
        self.assertEqual(_digest(lines), (frozen["count"], frozen["sha256"]), f"the outcomes of {name} changed")

    def test_metadata(self) -> None:
        self.assertEqual(self.frozen["ceexp_version"], "4.2.1")
        self.assertEqual(self.frozen["native_contract"], 14)
        self.assertEqual(set(self.frozen) - {"ceexp_version", "native_contract", "description"}, set(ENCLOSURE_GRIDS) | set(GRIDS))

    def test_enclosures(self) -> None:
        self.check_enclosures("enclosures")

    def test_lazy_enclosures(self) -> None:
        self.check_enclosures("lazy_enclosures")

    def test_digits(self) -> None:
        self.check_grid("digits")

    def test_terms(self) -> None:
        self.check_grid("terms")

    def test_decimal(self) -> None:
        self.check_grid("decimal")

    def test_batch(self) -> None:
        self.check_grid("batch")

    def test_buffers(self) -> None:
        self.check_grid("buffers")

    def test_primes(self) -> None:
        self.check_grid("primes")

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
