"""Batches built from ranges and iterators, and the sum of the thermometer, a chunk at a time (#512).

``ScaledRationalBatch.from_numerators`` packs a ``range`` inside 64 bits into an array of its
length, and reads any other iterable but a list, a tuple or an ``array('q')`` 1,024 numerators at
a time; the Python loop of ``analyze_modular_thermometer`` reads blocks of 4,096 terms and joins
the sums of blocks of pairs by halves. The code of 4.2.0, which read every numerator into a list and
kept every pair, is the oracle: the batches, their exceptions and the errors are equal to its own,
and so is how far an iterator is read. The sums are equal, unreduced, to those of its product
tree, and their means to exact sums of ``Fraction``.
"""

from __future__ import annotations

import gc
import itertools
import sys
import tracemalloc
import unittest
from array import array
from collections.abc import Callable, Iterable, Iterator, Sequence
from fractions import Fraction
from typing import Any
from unittest import mock

from ceexp.analyzers import modular_stats
from ceexp.analyzers.modular_stats import analyze_modular_thermometer
from ceexp.experimental.batch import ScaledRationalBatch

MARK = -(1 << 63)
LOW = MARK + 1
HIGH = (1 << 63) - 1
# Rows on both sides of the first two chunk boundaries of from_numerators.
EDGES = (0, 1, 1022, 1023, 1024, 1025, 2046, 2047, 2048, 2049)
# A block of the thermometer small enough for samples that cross many blocks of pairs.
SMALL_BLOCK = 128
LENGTHS = (0, 1, 2, 1023, 1024, 1025, 2047, 2048, 2049, 3071, 3072, 3073, 5000)


def old_from_numerators(scale: int, numerators: Iterable[int]) -> ScaledRationalBatch:
    """``from_numerators`` of 4.2.0."""
    batch = ScaledRationalBatch(scale)
    if isinstance(numerators, array) and numerators.typecode == "q":
        items: array[int] | list[int] | tuple[int, ...] = numerators
    else:
        items = numerators if isinstance(numerators, (list, tuple)) else list(numerators)
        if not all(type(n) is int for n in items):
            raise TypeError("numerators must be ints")
    try:
        packed: array[int] | None = array("q", items)
    except OverflowError:
        packed = None
    if packed is not None and MARK not in packed:
        batch._numerators = packed
        return batch
    nums = batch._numerators
    rows = batch._exception_rows
    exact = batch._exception_values
    for n in items:
        if LOW <= n <= HIGH:
            nums.append(n)
        else:
            rows.append(len(nums))
            exact.append(Fraction(n, scale))
            nums.append(MARK)
    return batch


def state(b: ScaledRationalBatch) -> tuple[Any, ...]:
    """Every field of a batch, with the types of its containers and exceptions."""
    return (
        b.scale,
        type(b._numerators),
        b._numerators.typecode,
        list(b._numerators),
        type(b._exception_rows),
        list(b._exception_rows),
        type(b._exception_values),
        [(type(v), v) for v in b._exception_values],
    )


def outcome(build: Callable[[int, Iterable[int]], ScaledRationalBatch], scale: int, make: Callable[[], Iterable[Any]]) -> tuple[Any, ...]:
    """The state of the batch, or the error; then what is left of an iterator."""
    source = make()
    try:
        result: tuple[Any, ...] = ("batch", state(build(scale, source)))
    except Exception as exc:  # noqa: BLE001 - the error is the outcome
        result = ("error", type(exc), str(exc))
    if isinstance(source, Iterator):
        try:
            rest: Any = list(source)
        except Exception as exc:  # noqa: BLE001 - an iterator that fails again
            rest = ("error", type(exc), str(exc))
        result += (rest,)
    return result


def ints(length: int) -> list[int]:
    return [(i * 7919) % 2_000_003 - 1_000_001 for i in range(length)]


def placed(length: int, value: Any, where: int) -> list[Any]:
    values: list[Any] = ints(length)
    values[where] = value
    return values


class _Int(int):
    pass


def failing(values: Sequence[Any], at: int) -> Iterator[Any]:
    yield from values[:at]
    raise ValueError(f"failed at {at}")


class _Strict:
    """An iterator that raises RuntimeError if it is called again after its end."""

    def __init__(self, values: Sequence[Any]) -> None:
        self.values = list(values)
        self.read = 0
        self.ended = False

    def __iter__(self) -> _Strict:
        return self

    def __next__(self) -> Any:
        if self.ended:
            raise RuntimeError("called again after its end")
        if self.read == len(self.values):
            self.ended = True
            raise StopIteration
        self.read += 1
        return self.values[self.read - 1]


class _Iterable:
    def __init__(self, values: Sequence[int]) -> None:
        self.values = values

    def __iter__(self) -> Iterator[int]:
        return iter(self.values)


def numerator_inputs() -> dict[str, Callable[[], Iterable[Any]]]:
    """Name -> a function that builds the input afresh."""
    out: dict[str, Callable[[], Iterable[Any]]] = {}
    for length in LENGTHS:
        for step in (1, -1, 7, -3):
            out[f"range {length} step {step}"] = lambda n=length, s=step: range(-500 * s, -500 * s + n * s, s)
        out[f"generator {length}"] = lambda n=length: (v for v in ints(n))
        out[f"iterator {length}"] = lambda n=length: iter(ints(n))
        out[f"list {length}"] = lambda n=length: ints(n)
        out[f"tuple {length}"] = lambda n=length: tuple(ints(n))
        out[f"array q {length}"] = lambda n=length: array("q", ints(n))
        out[f"array i {length}"] = lambda n=length: array("i", ints(n))
    # Ranges at the bounds of 64 bits, inside them and across them, with the marker on both sides
    # of the chunk boundaries.
    for length in (3, 1024, 2049, 3000):
        out[f"range up to the top {length}"] = lambda n=length: range(HIGH - n + 1, HIGH + 1)
        out[f"range from the bottom {length}"] = lambda n=length: range(LOW, LOW + n)
        out[f"range down to the bottom {length}"] = lambda n=length: range(LOW + n - 1, LOW - 1, -1)
        out[f"range past the top {length}"] = lambda n=length: range(HIGH - n + 3, HIGH + 3)
        out[f"range past the bottom {length}"] = lambda n=length: range(MARK - 2, MARK - 2 + n)
    for where in EDGES:
        out[f"range with the marker at {where}"] = lambda w=where: range(MARK - w, MARK - w + 3000)
        out[f"range down through the marker at {where}"] = lambda w=where: range(MARK + w, MARK + w - 3000, -1)
        out[f"range across the top at {where}"] = lambda w=where: range(HIGH - w + 1, HIGH - w + 3001)
    out["range of huge numerators"] = lambda: range(1 << 200, (1 << 200) + 3000 * (1 << 190), 1 << 190)
    out["range of more rows than sys.maxsize"] = lambda: range(LOW, HIGH + 1)
    out["empty range past 64 bits"] = lambda: range(1 << 70, 1 << 70)
    # Markers and numerators past 64 bits, on both sides of the chunk boundaries.
    specials = {"marker": MARK, "top": HIGH, "bottom": LOW, "past the top": HIGH + 1, "past the bottom": MARK - 1, "2**64": 1 << 64, "-2**70": -(1 << 70), "2**200": 1 << 200}
    for name, value in specials.items():
        for where in EDGES:
            for kind in ("generator", "iterator", "list"):
                def make(v: int = value, w: int = where, k: str = kind) -> Iterable[int]:
                    values = placed(3000, v, w)
                    return (x for x in values) if k == "generator" else iter(values) if k == "iterator" else values

                out[f"{kind} with {name} at {where}"] = make
    # Three kinds of array beside array('q'): unsigned past 63 bits, int and double.
    for where in EDGES:
        out[f"array Q with 2**63 at {where}"] = lambda w=where: array("Q", [abs(v) for v in placed(3000, 1 << 63, w)])
        out[f"array Q with 2**64 - 1 at {where}"] = lambda w=where: array("Q", [abs(v) for v in placed(3000, (1 << 64) - 1, w)])
        out[f"array q with the marker at {where}"] = lambda w=where: array("q", placed(3000, MARK, w))
    out["array b"] = lambda: array("b", [v % 256 - 128 for v in ints(2100)])
    out["array d"] = lambda: array("d", [float(v) for v in ints(2100)])
    # Values that are not ints, on both sides of the chunk boundaries: the error comes once the
    # iterator has ended.
    for name, value in {"float": 1.0, "bool": True, "int subclass": _Int(5), "None": None, "str": "7", "Fraction": Fraction(1)}.items():
        for where in (0, 1023, 1024, 2048, 2999):
            out[f"generator with a {name} at {where}"] = lambda v=value, w=where: (x for x in placed(3000, v, w))
            out[f"list with a {name} at {where}"] = lambda v=value, w=where: placed(3000, v, w)
    # An iterator that fails: its error comes first, before that of a value that is not an int.
    for at in (0, 5, 1024, 1025, 2049):
        out[f"failing at {at}"] = lambda a=at: failing(ints(3000), a)
        for where in (0, 3, 1023, 2048):
            if where < at:
                out[f"failing at {at} after a float at {where}"] = lambda a=at, w=where: failing(placed(3000, 1.5, w), a)
    # An iterator is not called again after its end, as by the list of 4.2.0.
    for length in (3, 1023, 1024, 2048, 2050):
        out[f"strict iterator {length}"] = lambda n=length: _Strict(ints(n))
        out[f"strict iterator {length} with a float"] = lambda n=length: _Strict(placed(n, 1.5, n - 1))
    out["set"] = lambda: set(ints(2500))
    out["dict keys"] = lambda: dict.fromkeys(ints(2500)).keys()
    out["bytes"] = lambda: bytes(range(256)) * 9
    out["bytearray"] = lambda: bytearray(range(256)) * 9
    out["map"] = lambda: map(int, ints(2100))
    out["chain"] = lambda: itertools.chain(range(1000), [MARK, 1 << 64], range(2000))
    out["object with __iter__"] = lambda: _Iterable(ints(2100))
    out["not iterable"] = lambda: 7  # type: ignore[return-value]
    return out


class FromNumeratorsTests(unittest.TestCase):
    def test_every_input_gives_the_batch_or_the_error_of_4_2_0(self) -> None:
        inputs = numerator_inputs()
        self.assertGreater(len(inputs), 500)
        for scale in (100, 1 << 64):
            for name, make in inputs.items():
                with self.subTest(scale=scale, input=name):
                    self.assertEqual(outcome(ScaledRationalBatch.from_numerators, scale, make), outcome(old_from_numerators, scale, make))

    def test_the_reductions_agree_with_fractions(self) -> None:
        for name, make in numerator_inputs().items():
            source = make()
            try:
                b = ScaledRationalBatch.from_numerators(100, source)
            except (TypeError, ValueError, OverflowError):
                continue
            with self.subTest(input=name):
                values = [Fraction(n, 100) for n in make()]
                self.assertEqual(list(b), values)
                self.assertEqual(b.sum(), sum(values, Fraction(0)))

    def test_a_batch_extended_by_itself_is_that_of_4_2_0(self) -> None:
        """45 cases: five kinds of construction, three lengths, three ways to extend."""
        constructions: dict[str, Callable[[int], Iterable[int]]] = {
            "range": lambda n: range(-n, 3 * n, 4),
            "range past the top": lambda n: range(HIGH - n + 3, HIGH + 3),
            "generator with markers": lambda n: (MARK if i in (n // 2, n - 1) else v for i, v in enumerate(ints(n))),
            "generator past 64 bits": lambda n: ((1 << 64) + i if i % 1000 == 999 else v for i, v in enumerate(ints(n))),
            "array Q": lambda n: array("Q", [abs(v) if i % 700 else 1 << 63 for i, v in enumerate(ints(n))]),
        }
        ways: dict[str, Callable[[ScaledRationalBatch], Iterable[Fraction]]] = {
            "batch": lambda b: b,
            "iterator": lambda b: iter(b),
            "generator": lambda b: (v for v in b),
        }
        cases = 0
        for label, make in constructions.items():
            for length in (1023, 1025, 2049):
                for how, source in ways.items():
                    with self.subTest(construction=label, length=length, how=how):
                        new = ScaledRationalBatch.from_numerators(3, make(length))
                        old = old_from_numerators(3, make(length))
                        new.extend(source(new))
                        old.extend(source(old))
                        self.assertEqual(state(new), state(old))
                        self.assertEqual(len(new), 2 * length)
                    cases += 1
        self.assertEqual(cases, 45)

    def test_a_million_rows_from_a_range_or_a_generator_peak_under_10_mib(self) -> None:
        n = 10**6
        for kind in ("range", "generator"):
            with self.subTest(kind=kind):
                source: Iterable[int] = range(n) if kind == "range" else (i for i in range(n))
                gc.collect()
                tracemalloc.start()
                try:
                    b = ScaledRationalBatch.from_numerators(100, source)
                    kept, peak = tracemalloc.get_traced_memory()
                finally:
                    tracemalloc.stop()
                self.assertLess(peak, 10 << 20)
                # A range fills an array of its exact length; a generator grows it as extend
                # does, by at most about 1/16 of its length.
                self.assertLess(kept, (8.01 if kind == "range" else 8.55) * n)
                self.assertEqual(b.sum(), Fraction(n * (n - 1), 200))


def old_thermometer(seq: Sequence[int], base: int) -> tuple[int, int, int, int, int]:
    """The Python loop and the product tree of 4.2.0."""
    pairs: list[tuple[int, int]] = []
    ext = fermat = 0
    for n in seq:
        r = pow(base, n, n)
        if r == 0:
            ext += 1
        else:
            pairs.append((r, n))
        if r == base % n:
            fermat += 1
    level = pairs or [(0, 1)]
    while len(level) > 1:
        nxt: list[tuple[int, int]] = []
        it = iter(level)
        for a_num, a_den in it:
            b = next(it, None)
            if b is None:
                nxt.append((a_num, a_den))
            else:
                nxt.append((a_num * b[1] + b[0] * a_den, a_den * b[1]))
        level = nxt
    return len(seq), ext, fermat, level[0][0], level[0][1]


class _Seq(list[int]):
    """A list subclass: the native kernels never read it, so the Python loop runs."""


def thermometer_sample(pairs: int, base: int) -> list[int]:
    """Terms with exactly ``pairs`` nonzero residues: the extinct term 1 first and after every
    fifth of them, so that the blocks of pairs and the terms do not line up."""
    out = [1]
    found = 0
    n = 2
    while found < pairs:
        if pow(base, n, n):
            out.append(n)
            found += 1
            if found % 5 == 0:
                out.append(1)
        n += 1
    return out


# Pairs that give no sum of a block, one, and up to eight to join, and a last block with no pair,
# one, all or some of them.
PAIR_COUNTS = (0, 1, 2, 127, 128, 129, 256, 257, 385, 512, 639, 1024, 1025)


class ThermometerTests(unittest.TestCase):
    def assert_reports_of_4_2_0(self, seq: list[int], base: int) -> None:
        expected = old_thermometer(seq, base)
        # A list is read by slices or, when it is long enough, by the kernel; a list subclass goes
        # through islice.
        for kind, sample in (("list", list(seq)), ("tuple", tuple(seq)), ("list subclass", _Seq(seq))):
            with self.subTest(base=base, length=len(seq), kind=kind):
                r = analyze_modular_thermometer(sample, base=base)
                self.assertEqual((r.sample_size, r.extinction_count, r.fermat_fixed_count, r._sum_num, r._sum_den), expected)

    def test_39_means_against_fractions_and_the_sums_of_4_2_0(self) -> None:
        cases = 0
        with mock.patch.object(modular_stats, "_SUM_BLOCK", SMALL_BLOCK), mock.patch.object(modular_stats, "THERMOMETER_NATIVE_MIN", 1 << 60):
            for base in (2, 3, 10):
                for pairs in PAIR_COUNTS:
                    seq = thermometer_sample(pairs, base)
                    self.assert_reports_of_4_2_0(seq, base)
                    mean = sum((Fraction(pow(base, n, n), n) for n in seq), Fraction(0)) / len(seq)
                    self.assertEqual(analyze_modular_thermometer(_Seq(seq), base=base).mean_normalized_exact, mean)
                    cases += 1
        self.assertEqual(cases, 39)

    def test_long_samples_at_the_real_block(self) -> None:
        # Powers of two, extinct for base 2, among odd terms, and terms near 2**40; the counts of
        # terms and of pairs on both sides of 4,096 and 8,192.
        mixed = [2 ** (k % 64 + 1) if k % 4 == 0 else 2 * k + 1 for k in range(5500)]
        for base in (2, 7, 10, 2**64 - 1):
            for seq in (mixed, list(range(2**40, 2**40 + 4097)), [*range(3, 8195, 2), *range(8195, 8195 + 4097)]):
                self.assert_reports_of_4_2_0(seq, base)
        self.assert_reports_of_4_2_0(list(range(1, 12_300)), 10)

    def test_a_term_below_one_is_refused_where_it_comes(self) -> None:
        for at in (0, 4095, 4096, 4999):
            for kind in (list, _Seq):
                seq = kind(range(1, 5001))
                seq[at] = 0
                with self.subTest(at=at, kind=kind.__name__), mock.patch.object(modular_stats, "THERMOMETER_NATIVE_MIN", 1 << 60):
                    with self.assertRaisesRegex(ValueError, "^sequence terms must be >= 1; got 0$"):
                        analyze_modular_thermometer(seq, base=10)

    def test_a_sequence_is_read_as_far_as_it_is_used(self) -> None:
        # The iterator of a sequence is asked for a term when the loop needs it, and not after a
        # term below 1 or after its end, on both sides of a block; its length comes last.
        class Counted(Sequence[int]):
            def __init__(self, terms: list[int]) -> None:
                self.terms, self.read = terms, 0

            def __len__(self) -> int:
                return len(self.terms)

            def __getitem__(self, i: Any) -> Any:
                return self.terms[i]

            def __iter__(self) -> Iterator[int]:
                for n in self.terms:
                    self.read += 1
                    yield n

        for length in (1, 5, 127, 128, 129, 300):
            with self.subTest(length=length), mock.patch.object(modular_stats, "_SUM_BLOCK", SMALL_BLOCK):
                seq = Counted(list(range(1, length + 1)))
                analyze_modular_thermometer(seq, base=10)
                self.assertEqual(seq.read, length)
                bad = Counted([*range(1, length + 1), 0, *range(1, 200)])
                with self.assertRaisesRegex(ValueError, "got 0"):
                    analyze_modular_thermometer(bad, base=10)
                self.assertEqual(bad.read, length + 1)
                with self.assertRaises(TypeError):  # an iterator is read to its end, then has no length
                    analyze_modular_thermometer(iter([*range(1, length + 1)]), base=10)  # type: ignore[arg-type]

    def test_the_python_loop_holds_one_block_of_pairs(self) -> None:
        seq = _Seq(range(1, 30_001))
        gc.collect()
        tracemalloc.start()
        try:
            r = analyze_modular_thermometer(seq, base=10)
            _, peak = tracemalloc.get_traced_memory()
        finally:
            tracemalloc.stop()
        # 4.2.0 peaked at 6.2 MiB here: the list of every pair and a level of the tree.
        self.assertLess(peak, 3 << 20)
        self.assertEqual(r.extinction_count, sum(1 for n in seq if pow(10, n, n) == 0))


if __name__ == "__main__":
    sys.exit(unittest.main())
