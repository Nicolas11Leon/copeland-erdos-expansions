"""The guide ``docs/readers_and_buffers.md`` and the helpers it introduces (#439).

The examples of the guide run here as doctests, so that every CI job runs them: without
``ceexp-core``, with ``gmpy2``, and with the extension under ``auto`` and
``CEEXP_BACKEND=rust``, on each platform. ``CeexpReader.read_terms`` is checked against
slices of the terms, block by block, and ``rad_sequence_buffer`` against
``array("Q", rad_sequence(seq))``, errors included.
"""

from __future__ import annotations

import doctest
import random
import re
import unittest
from array import array
from collections.abc import Callable, Iterable
from pathlib import Path
from typing import Any
from unittest import mock

import ceexp
from ceexp import _backend
from ceexp.analyzers import analyze_modular_thermometer, detect_patterns
from ceexp.operators import (
    arithmetic,
    concat_digits,
    cross_pad,
    diag_rad,
    hex_combine,
    iter_modular_residue,
    pad_const,
    pad_linear,
    rad_sequence,
    rad_sequence_buffer,
    staircase_digits,
)

GUIDE = Path(__file__).resolve().parents[1] / "docs" / "readers_and_buffers.md"

# The 562 terms of the continued fraction of the first 600 digits of the Copeland-Erdos
# constant: a short block, and blocks of one to many terms.
CERT = ceexp.certify_expansion("continued_fraction", ceexp.copeland_erdos_digits(600))
TERMS = CERT.terms
BLOCK_SIZES = (1, 2, 3, 7, 64, 561, 562, 563, 8192)


def _outcome(fn: Callable[[], Any]) -> tuple[str, Any]:
    try:
        return "ok", fn()
    except Exception as exc:  # the type and message are the outcome
        return type(exc).__name__, str(exc)


class _Int(int):
    pass


class TestGuide(unittest.TestCase):
    @unittest.skipUnless(GUIDE.is_file(), "Requires full repository checkout")
    def test_examples_of_the_guide(self) -> None:
        text = GUIDE.read_text(encoding="utf-8")
        # The examples of each ```pycon block, without the fences, which doctest would read
        # as expected output; the blocks share one namespace, in the order of the guide.
        blocks = re.findall(r"^```pycon\n(.*?)^```$", text, re.DOTALL | re.MULTILINE)
        outside = re.sub(r"^```pycon\n.*?^```$", "", text, flags=re.DOTALL | re.MULTILINE)
        self.assertNotIn(">>>", outside, "an example outside a pycon block would not run")
        source = "\n".join(blocks)
        test = doctest.DocTestParser().get_doctest(source, {}, GUIDE.name, str(GUIDE), 0)
        runner = doctest.DocTestRunner(optionflags=doctest.ELLIPSIS)
        report: list[str] = []
        runner.run(test, out=report.append)
        self.assertGreaterEqual(len(test.examples), 30)
        self.assertEqual(runner.failures, 0, "".join(report))


class TestReadTerms(unittest.TestCase):
    def test_windows_equal_slices_of_the_terms(self) -> None:
        rng = random.Random(439)
        n = len(TERMS)
        for block_size in BLOCK_SIZES:
            reader = ceexp.CeexpReader(ceexp.to_ceexp(CERT, block_size=block_size))
            self.assertEqual((reader.term_count, reader.block_size), (n, block_size))
            # Both ends, and one term on each side of the first two block boundaries, of one
            # in the middle and of the last: a window starts and stops in every way it can.
            boundaries = range(block_size, n, block_size)
            middle = len(boundaries) // 2
            edges = {0, 1, n - 1, n}
            for boundary in (*boundaries[:2], *boundaries[middle : middle + 1], *boundaries[-1:]):
                edges.update(k for k in (boundary - 1, boundary, boundary + 1) if 0 <= k <= n)
            windows = {(a, b) for a in edges for b in edges if a <= b}
            windows.update(tuple(sorted(rng.sample(range(n + 1), 2))) for _ in range(30))
            for start, stop in sorted(windows):
                with self.subTest(block_size=block_size, start=start, stop=stop):
                    self.assertEqual(reader.read_terms(start, stop), TERMS[start:stop])
            self.assertEqual(reader.read_terms(), TERMS)
            self.assertEqual(reader.read_terms(5), TERMS[5:])
            self.assertEqual(reader.read_terms(stop=9), TERMS[:9])

    def test_only_the_blocks_of_the_window_are_read(self) -> None:
        reader = ceexp.CeexpReader(ceexp.to_ceexp(CERT, block_size=64))
        read: list[int] = []
        verify = ceexp.CeexpReader.verify_block

        def spy(self: ceexp.CeexpReader, block_index: int) -> ceexp.BlockVerification:
            read.append(block_index)
            return verify(self, block_index)

        cases = (
            ((250, 260), [3, 4]),
            ((255, 256), [3]),
            ((256, 257), [4]),
            ((256, 320), [4]),
            ((0, 0), []),
            ((562, 562), []),
            ((561, 562), [8]),
            ((0, 562), list(range(9))),
        )
        with mock.patch.object(ceexp.CeexpReader, "verify_block", spy):
            for (start, stop), blocks in cases:
                read.clear()
                with self.subTest(start=start, stop=stop):
                    self.assertEqual(reader.read_terms(start, stop), TERMS[start:stop])
                    self.assertEqual(read, blocks)

    def test_a_damaged_block_fails_only_the_windows_that_hold_it(self) -> None:
        data = bytearray(ceexp.to_ceexp(CERT, block_size=64))
        reader = ceexp.CeexpReader(data)
        block = reader._blocks[5]
        body_start = len(data) - sum(b["length"] for b in reader._blocks)
        data[body_start + block["offset"] + block["length"] // 2] ^= 0x10
        damaged = ceexp.CeexpReader(bytes(data))  # the header and the Merkle root are intact
        self.assertEqual(damaged.read_terms(0, 320), TERMS[:320])
        self.assertEqual(damaged.read_terms(384, 562), TERMS[384:])
        for start, stop in ((320, 321), (300, 400), (0, 562)):
            with self.subTest(start=start, stop=stop):
                with self.assertRaisesRegex(ValueError, r"^\.ceexp v3 block 5: block SHA-256 mismatch$"):
                    damaged.read_terms(start, stop)
        self.assertFalse(damaged.verify_block(5).ok)

    def test_bounds_and_types(self) -> None:
        reader = ceexp.CeexpReader(ceexp.to_ceexp(CERT, block_size=64))
        n = len(TERMS)
        for start, stop in ((-1, 3), (0, n + 1), (5, 4), (n + 1, None), (-2, -1)):
            with self.subTest(start=start, stop=stop):
                with self.assertRaisesRegex(IndexError, rf"^terms {start} to .* out of range for {n} terms$"):
                    reader.read_terms(start, stop)
        for start, stop, name in ((True, 3, "start"), (0, 2.0, "stop"), ("0", None, "start"), (0, False, "stop")):
            with self.subTest(start=start, stop=stop):
                with self.assertRaisesRegex(TypeError, rf"^{name} must be an int, got "):
                    reader.read_terms(start, stop)  # type: ignore[arg-type]

    def test_one_term_and_no_terms(self) -> None:
        one = ceexp.ExpansionCertificate.from_dict({**CERT.to_dict(), "terms": [7], "terms_sha256": _terms_sha256((7,))})
        reader = ceexp.CeexpReader(ceexp.to_ceexp(one, block_size=4))
        self.assertEqual((reader.term_count, reader.block_size, reader.block_count), (1, 4, 1))
        self.assertEqual(reader.read_terms(), (7,))
        self.assertEqual(reader.read_terms(1), ())
        empty = ceexp.ExpansionCertificate.from_dict({**CERT.to_dict(), "terms": [], "terms_sha256": _terms_sha256(())})
        reader = ceexp.CeexpReader(ceexp.to_ceexp(empty, block_size=4))
        self.assertEqual((reader.term_count, reader.block_count), (0, 0))
        self.assertEqual(reader.read_terms(), ())
        with self.assertRaises(IndexError):
            reader.read_terms(0, 1)


def _terms_sha256(terms: tuple[int, ...]) -> str:
    from ceexp.certificate import _compute_terms_sha256

    return _compute_terms_sha256(terms)


# Each case gives the same values or the same error, at the same term, as
# array("Q", rad_sequence(seq)); "generator" builds a fresh iterator for each side.
RAD_CASES: dict[str, Callable[[], Iterable[Any]]] = {
    "empty list": lambda: [],
    "empty range": lambda: range(5, 5),
    "range": lambda: range(1, 5_001),
    "range with a step": lambda: range(3_000_001, 3_020_001, 13),
    "tuple": lambda: tuple(range(100, 400)),
    "two terms": lambda: [12, 18],
    "zero": lambda: [6, 0, 10] + list(range(1, 50)),
    "negative last": lambda: list(range(1, 40)) + [-3],
    "bools": lambda: [True, 4, 9] * 10,
    "int subclass": lambda: [_Int(12)] * 20 + [30],
    "float": lambda: list(range(1, 30)) + [6.0, 7],
    "large terms with small radicals": lambda: [2**70, 3**50, 2**63, 2**64] + list(range(2, 30)),
    "radical of 2**64 or more": lambda: list(range(1, 20)) + [32589158477190044730] + [7] * 5,
    "radical of 2**64 or more first": lambda: [32589158477190044730] + list(range(1, 20)),
    "largest u64": lambda: [2**64 - 1] + list(range(1, 20)),
    "generator": lambda: (n for n in range(1, 3_000)),
    "set": lambda: {4, 9, 12},
    "string": lambda: [4, "x"] + [5] * 20,
    "None": lambda: [4, None] * 10,
}


class TestRadSequenceBuffer(unittest.TestCase):
    def test_values_and_errors_of_array_of_rad_sequence(self) -> None:
        for name, seq in RAD_CASES.items():
            with self.subTest(case=name):
                expected = _outcome(lambda: array("Q", rad_sequence(seq())).tolist())
                self.assertEqual(_outcome(lambda: rad_sequence_buffer(seq()).tolist()), expected)

    def test_without_the_extension(self) -> None:
        # The stdlib path in every job: readable() then takes nothing ahead.
        with mock.patch.object(_backend, "native", return_value=None):
            for name in ("range", "tuple", "zero", "bools", "radical of 2**64 or more"):
                with self.subTest(case=name):
                    seq = RAD_CASES[name]
                    expected = _outcome(lambda: array("Q", rad_sequence(seq())).tolist())
                    self.assertEqual(_outcome(lambda: rad_sequence_buffer(seq()).tolist()), expected)

    def test_a_read_only_view_of_64_bit_integers(self) -> None:
        view = rad_sequence_buffer(range(1, 13))
        self.assertEqual((view.format, view.itemsize, view.readonly), ("Q", 8, True))
        self.assertEqual(view.tolist(), [1, 2, 3, 2, 5, 6, 7, 2, 3, 10, 11, 6])
        with self.assertRaises(TypeError):
            view[0] = 5  # type: ignore[index]
        self.assertEqual(rad_sequence_buffer([]).tolist(), [])
        self.assertEqual(rad_sequence_buffer([]).format, "Q")

    @unittest.skipUnless(_backend.HAS_RUST, "needs ceexp-core")
    def test_the_kernel_reads_windows_and_rad_takes_the_rest(self) -> None:
        calls: list[tuple[int, int]] = []
        call_native = _backend.call_native

        def spy(name: str, *args: Any) -> Any:
            if name == "rad_window":
                calls.append((args[1], args[2]))
            return call_native(name, *args)

        window = arithmetic._BUFFER_WINDOW
        seq = list(range(1, 2 * window + 5))
        seq[window + 7] = 1 << 64  # not a u64: the kernel stops before it, rad computes 2
        with mock.patch.object(_backend, "call_native", spy):
            values = rad_sequence_buffer(seq).tolist()
        self.assertEqual(values, list(rad_sequence(seq)))
        self.assertEqual(values[window + 7], 2)
        self.assertEqual(
            calls,
            [(0, window), (window, window), (window + 8, len(seq) - window - 8)],
        )

        # A kernel that refuses its arguments leaves every later term to rad.
        def refuse(name: str, *args: Any) -> Any:
            return None if name == "rad_window" and args[1] > 0 else call_native(name, *args)

        with mock.patch.object(_backend, "call_native", refuse):
            self.assertEqual(rad_sequence_buffer(seq).tolist(), values)

        # A term that rad refuses after a whole window: the error of array(rad_sequence).
        seq = list(range(1, window + 10)) + [0]
        expected = _outcome(lambda: array("Q", rad_sequence(seq)).tolist())
        self.assertEqual(expected, ("ValueError", "rad(n) requires n >= 1"))
        self.assertEqual(_outcome(lambda: rad_sequence_buffer(seq).tolist()), expected)


# Arrays and views, which the kernels take as lists of integers: around the lengths from which
# they do, past the first windows, with elements that a kernel refuses, and those it never sees.
SMALL = range(1, 101)
VIEWS: dict[str, Callable[[], Any]] = {
    **{f"array {code}": lambda code=code: array(code, SMALL) for code in "bBhHiIlLqQ"},
    **{f"{n} elements": lambda n=n: array("Q", range(2, n + 2)) for n in (0, 1, 15, 16, 63, 64, 65, 700)},
    "zero": lambda: array("Q", [*range(1, 70), 0, 7]),
    "negative": lambda: array("q", [*range(1, 70), -3, 7]),
    "largest u64": lambda: array("Q", [*range(1, 70), 32589158477190044730 >> 1, 2**64 - 1]),
    "floats": lambda: array("d", SMALL),
    "view": lambda: memoryview(array("Q", SMALL)),
    "read-only view": lambda: memoryview(array("I", SMALL)).toreadonly(),
    "view with a step": lambda: memoryview(array("Q", range(1, 301)))[::-3],
    "view of bytes": lambda: memoryview(bytes(SMALL)),
    "view of characters": lambda: memoryview(bytes(SMALL)).cast("c"),
    "view of floats": lambda: memoryview(array("d", SMALL)),
    "view of two dimensions": lambda: memoryview(bytes(SMALL)).cast("B", (10, 10)),
    "view without dimensions": lambda: memoryview(bytes(8)).cast("Q", ()),
    "released view": lambda: _released(memoryview(array("Q", SMALL))),
    "primes_up_to_buffer": lambda: ceexp.primes_up_to_buffer(2_000),
    "rad_sequence_buffer": lambda: rad_sequence_buffer(SMALL),
}
LAZY: dict[str, Callable[..., Any]] = {
    "rad_sequence": rad_sequence,
    "iter_modular_residue": lambda seq: iter_modular_residue(seq, base=10),
    "diag_rad": lambda seq: diag_rad(seq, seq),
    "diag_rad with a range": lambda seq: diag_rad(range(3, 200), seq),
}
EAGER: dict[str, Callable[..., Any]] = {
    "rad_sequence_buffer": lambda seq: rad_sequence_buffer(seq).tolist(),
    "detect_patterns": detect_patterns,
    "analyze_modular_thermometer": lambda seq: analyze_modular_thermometer(seq, base=10),
}
BUILDERS: dict[str, Callable[..., Any]] = {
    "concat_digits": concat_digits,
    "pad_const": lambda seq, **limits: pad_const(seq, 3, base=7, **limits),
    "pad_linear": lambda seq, **limits: pad_linear(seq, start_zeros=1, step=0, **limits),
    "cross_pad": lambda seq, **limits: cross_pad(seq, seq, cap_zeros=4, **limits),
    "hex_combine": lambda seq, **limits: hex_combine(seq, range(5_000), seq, cap_zeros=4, **limits),
}
CALLS: dict[str, Callable[[Any], Any]] = {
    **{name: lambda seq, fn=fn: list(fn(seq)) for name, fn in LAZY.items()},
    **EAGER,
    **{f"staircase_digits, {n} terms": lambda seq, n=n: staircase_digits(seq, terms=n) for n in (0, 5, 900)},
    **{
        f"{name}, {limits}": lambda seq, fn=fn, limits=limits: fn(seq, **limits)
        for name, fn in BUILDERS.items()
        for limits in ({}, {"max_terms": 7}, {"max_digits": 25}, {"max_terms": 0}, {"max_digits": 0})
    },
}


def _released(view: memoryview) -> memoryview:
    view.release()
    return view


@unittest.skipUnless(_backend.HAS_RUST, "needs ceexp-core")
class TestIntegersFromABuffer(unittest.TestCase):
    def test_the_values_and_errors_of_the_python_code(self) -> None:
        outcomes = set()
        for name, seq in VIEWS.items():
            for call, fn in CALLS.items():
                with self.subTest(case=name, call=call):
                    with mock.patch.object(_backend, "native", return_value=None):
                        expected = _outcome(lambda: fn(seq()))
                    self.assertEqual(_outcome(lambda: fn(seq())), expected)
                    outcomes.add(expected[0])
        self.assertLessEqual({"ok", "ValueError", "TypeError", "NotImplementedError"}, outcomes)

    def test_long_arrays_give_the_values_of_a_range(self) -> None:
        terms = range(1, 2 * arithmetic._BUFFER_WINDOW + 5)
        for call, fn in CALLS.items():
            with self.subTest(call=call):
                self.assertEqual(fn(array("Q", terms)), fn(terms))

    def test_an_array_that_changes_between_two_terms(self) -> None:
        # A lazy operator sees each element of an array as it is when its term is asked for,
        # as the loops of the Python operators do; of a list, as it was when its window was
        # read (contract version 9, "One difference").
        rng = random.Random(515)
        for trial in range(300):
            size = rng.choice((64, 65, 100, 200, 500))
            terms = [rng.randrange(1, 10 ** rng.choice((1, 2, 3))) for _ in range(size)]
            terms[rng.randrange(size)] *= rng.random() < 0.7
            changes = {
                rng.randrange(size + 5): (rng.choice("set append pop extend cut".split()), rng.randrange(1_000))
                for _ in range(rng.randrange(12))
            }
            call, fn = rng.choice(list(LAZY.items()))
            with mock.patch.object(_backend, "native", return_value=None):
                expected = self._run(fn, array("Q", terms), changes)
            with self.subTest(trial=trial, call=call, size=size, changes=changes):
                self.assertEqual(self._run(fn, array("Q", terms), changes), expected)

    def test_a_view_released_between_two_terms(self) -> None:
        # Before any term, inside and between windows, before the last term and after it: a
        # view released once its last term is out ends its operator, as in the Python loops.
        for call, fn in LAZY.items():
            for stop in (0, 1, 63, 64, 65, 99, 100, 101):
                changes = {stop: ("release", 0)}
                with mock.patch.object(_backend, "native", return_value=None):
                    expected = self._run(fn, memoryview(array("Q", SMALL)), changes)
                with self.subTest(call=call, stop=stop):
                    self.assertEqual(self._run(fn, memoryview(array("Q", SMALL)), changes), expected)
                    self.assertEqual(len(expected), min(stop, len(SMALL)) + 1)

    @staticmethod
    def _run(fn: Callable[..., Any], seq: Any, changes: dict[int, tuple[str, int]]) -> list[Any]:
        iterator = fn(seq)
        out: list[Any] = []
        for i in range(1_000):
            change, value = changes.get(i, ("", 0))
            if change == "set" and seq:
                seq[value % len(seq)] = value
            elif change == "append":
                seq.append(value)
            elif change == "pop" and seq:
                seq.pop()
            elif change == "extend":
                seq.extend(range(value % 90))
            elif change == "cut":
                del seq[value:]
            elif change == "release":
                seq.release()
            out.append(_outcome(lambda: next(iterator)))
            if out[-1][0] != "ok":
                break
        return out

    def test_the_kernels_take_lists_of_what_they_may_read(self) -> None:
        calls: list[tuple[Any, ...]] = []
        call_native = _backend.call_native

        def spy(name: str, *args: Any) -> Any:
            calls.append(args)
            return call_native(name, *args)

        window = arithmetic._BUFFER_WINDOW
        seq = array("Q", range(1, 2 * window + 5))
        with mock.patch.object(_backend, "call_native", spy):
            for buffer in (seq, memoryview(seq)):
                calls.clear()
                rad_sequence_buffer(buffer)
                sizes = [(type(terms), len(terms), start) for terms, start, _ in calls]
                self.assertEqual(sizes, [(list, n, 0) for n in (window, window, 4)])
            for call, fn in CALLS.items():
                with self.subTest(call=call):
                    calls.clear()
                    fn(seq[:1_000])
                    self.assertTrue(calls and all(type(args[0]) in (list, range) for args in calls))
            for call, build in BUILDERS.items():
                with self.subTest(call=call):
                    calls.clear()
                    build(seq, max_terms=20, max_digits=10)
                    self.assertEqual([len(calls), type(calls[0][0]), len(calls[0][0])], [1, list, 11])


if __name__ == "__main__":
    unittest.main()
