"""Writing ``.ceexp`` v3 containers block by block (#438).

``CeexpBlockWriter`` takes the fields of a certificate other than its terms, then the terms in
pieces. For the same terms, ``block_size`` and codec it must write the bytes that ``to_ceexp``
writes for the certificate, whatever the pieces: all at once, one term at a time, uneven
pieces, iterators. ``from_ceexp``, ``CeexpReader.iter_blocks`` and the independent verifier
``scripts/verify_ceexp.py`` must read the containers back.
"""

from __future__ import annotations

import dataclasses
import errno
import hashlib
import io
import random
import sys
import tracemalloc
import unittest
from collections.abc import Iterator
from fractions import Fraction
from pathlib import Path
from typing import Any

import ceexp
from ceexp import _backend
from ceexp.certificate import (
    CEEXP_CODECS,
    GUARANTEE_CUSTOM_CERTIFIER,
    CeexpBlockWriter,
    CeexpReader,
    ExpansionCertificate,
    _compute_interval_sha256,
    _compute_terms_sha256,
    _update_terms_digest,
    certify_expansion,
    certify_rational_interval,
    from_ceexp,
    to_ceexp,
)

SCRIPTS = Path(__file__).resolve().parent.parent / "scripts"
if (SCRIPTS / "verify_ceexp.py").exists():
    if str(SCRIPTS) not in sys.path:
        sys.path.insert(0, str(SCRIPTS))
    import verify_ceexp
else:  # pragma: no cover - the sdist leaves scripts/ out
    verify_ceexp = None

DIGITS = ceexp.copeland_erdos_digits(120)
HUGE = (1 << 300) + 123456789


def _custom(algorithm: str, terms: tuple[int, ...], **fields: Any) -> ExpansionCertificate:
    lo, hi, den = fields.pop("lo_num", "1"), fields.pop("hi_num", "2"), fields.pop("den", "3")
    return ExpansionCertificate(
        algorithm=algorithm,
        base=10,
        digits=None,
        base_digits=None,
        lo_num=lo,
        hi_num=hi,
        den=den,
        max_terms=fields.get("max_terms"),
        terms=terms,
        terms_sha256=_compute_terms_sha256(terms),
        interval_sha256=_compute_interval_sha256(
            algorithm,
            10,
            lo,
            hi,
            den,
            fields.get("max_terms"),
            fields.get("guarantee_level", "builtin_interval_cylinder"),
            fields.get("guard"),
        ),
        ceexp_version="4.2.0",
        engine="stdlib",
        guard=fields.get("guard"),
        guarantee_level=fields.get("guarantee_level", "builtin_interval_cylinder"),
    )


def _certificates() -> dict[str, ExpansionCertificate]:
    certs = {f"{name}/decimal": certify_expansion(name, DIGITS) for name in ("engel", "pierce", "luroth", "continued_fraction", "greedy_egyptian")}
    certs["engel/base3"] = certify_expansion("engel", [1, 0, 2, 1, 0, 2, 2, 1, 1, 0, 2, 1, 2, 0, 1, 2] * 3, base=3)
    certs["cf/guard"] = certify_expansion("continued_fraction", DIGITS, max_terms=40, guard=7)
    r = Fraction(355, 113)
    certs["cf/rational"] = certify_rational_interval("continued_fraction", r - Fraction(1, 10**30), r + Fraction(1, 10**30))
    ten = (3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5, 8, 9, 7, 9, 3, 2, 3, 8, 4)
    certs["cf/zero at 8"] = _custom("continued_fraction", (*ten[:8], 0, *ten[9:]))
    certs["cf/negative at 16"] = _custom("cf", (*ten[:16], -1, *ten[17:]))
    certs["cf/zero at 5"] = _custom("continued_fraction", (*ten[:5], 0, *ten[6:]))
    certs["cf/zero last"] = _custom("continued_fraction", (*ten[:19], 0))
    certs["cf/negative first"] = _custom("continued_fraction", (-7, *ten[1:]))
    certs["luroth/one at 9"] = _custom("luroth", (2, 3, 4, 5, 6, 7, 8, 9, 10, 1, 2, 3))
    certs["custom/signed"] = _custom(
        "custom_signed", (0, -1, 1, 119, -120, 120, HUGE, -HUGE), guard=3, guarantee_level=GUARANTEE_CUSTOM_CERTIFIER
    )
    certs["cf/huge"] = _custom("continued_fraction", (-HUGE, 1 << 64, HUGE, 1, 2))
    certs["cf/empty"] = _custom("continued_fraction", ())
    certs["engel/one"] = _custom("engel", (5,))
    return certs


def _writer(cert: ExpansionCertificate, block_size: int, codec: str | None = None) -> CeexpBlockWriter:
    return CeexpBlockWriter(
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
        codec=codec,
        ceexp_version=cert.ceexp_version,
        engine=cert.engine,
    )


def _pieces(terms: tuple[int, ...], how: str, rng: random.Random) -> Iterator[Any]:
    if how == "at once":
        yield terms
    elif how == "one by one":
        for t in terms:
            yield [t]
    elif how == "uneven":
        i = 0
        while i < len(terms):
            n = rng.randrange(0, 12)
            yield terms[i : i + n]
            i += n
        yield ()
    else:  # iterators of uneven pieces
        i = 0
        while i < len(terms):
            n = rng.randrange(1, 30)
            yield iter(terms[i : i + n])
            i += n


def _written(cert: ExpansionCertificate, block_size: int, codec: str | None, how: str, rng: random.Random) -> bytes:
    writer = _writer(cert, block_size, codec)
    for piece in _pieces(cert.terms, how, rng):
        writer.write(piece)
    return writer.finish()


def _outcome(call: Any) -> str:
    try:
        return hashlib.sha256(call()).hexdigest()
    except Exception as exc:  # noqa: BLE001 - any exception is an outcome to compare
        return f"{type(exc).__name__}: {exc}"


class _Quota(io.RawIOBase):
    """A raw destination that takes at most ``quota`` bytes a call and, once it holds
    ``block_after`` bytes, returns ``None``: it would block."""

    def __init__(self, quota: int, block_after: int | None = None) -> None:
        self.quota = quota
        self.block_after = block_after
        self.data = bytearray()

    def writable(self) -> bool:
        return True

    def write(self, b: Any) -> int | None:
        if self.block_after is not None and len(self.data) >= self.block_after:
            return None
        chunk = bytes(memoryview(b)[: self.quota])
        self.data += chunk
        return len(chunk)


class _Returns(io.RawIOBase):
    """A raw destination whose ``write`` takes nothing and returns ``value``."""

    def __init__(self, value: Any) -> None:
        self.value = value

    def writable(self) -> bool:
        return True

    def write(self, b: Any) -> Any:
        return self.value


class _Collector:
    """A destination that is no stream class and whose ``write`` returns nothing."""

    def __init__(self) -> None:
        self.data = bytearray()

    def write(self, b: Any) -> None:
        self.data += bytes(b)


class _FailsOnSecondCall:
    def __init__(self) -> None:
        self.data = bytearray()
        self.calls = 0

    def write(self, b: Any) -> int:
        self.calls += 1
        if self.calls == 2:
            raise RuntimeError("the destination failed")
        self.data += bytes(b)
        return len(self.data)


class BlockWriterTests(unittest.TestCase):
    def test_the_bytes_of_to_ceexp_whatever_the_pieces(self) -> None:
        rng = random.Random(438)
        checked = 0
        for label, cert in _certificates().items():
            for block_size in (1, 2, 3, 4, 5, 8, 16, 64, 8192):
                for codec in (None, *CEEXP_CODECS):
                    expected = _outcome(lambda: to_ceexp(cert, codec=codec, block_size=block_size))
                    for how in ("at once", "one by one", "uneven", "iterators"):
                        with self.subTest(label=label, block_size=block_size, codec=codec, how=how):
                            self.assertEqual(_outcome(lambda: _written(cert, block_size, codec, how, rng)), expected)
                            checked += 1
        self.assertEqual(checked, 18 * 9 * 4 * 4)

    def test_containers_read_back(self) -> None:
        for label, cert in _certificates().items():
            for block_size in (3, 64):
                blob = _written(cert, block_size, None, "uneven", random.Random(1))
                with self.subTest(label=label, block_size=block_size):
                    self.assertEqual(from_ceexp(blob), cert)
                    blocks = list(CeexpReader(blob).iter_blocks())
                    self.assertTrue(all(blocks))
                    self.assertEqual(tuple(t for b in blocks for t in b.terms), cert.terms)
                    self.assertEqual([b.start_index for b in blocks], list(range(0, len(cert.terms), block_size)))
                    if verify_ceexp is not None:
                        decoded = verify_ceexp.decode_ceexp(blob)
                        self.assertEqual(verify_ceexp.check_certificate(decoded.certificate, digests_checked=True)[0], True)
                        self.assertEqual(decoded.certificate["terms"], list(cert.terms))

    def test_a_term_outside_the_domain_writes_the_blocks_again(self) -> None:
        cf = certify_expansion("continued_fraction", DIGITS).terms
        for position in (1, 7, 8, 9, 64, len(cf) - 1):
            terms = (*cf[:position], 0, *cf[position + 1 :])
            cert = _custom("continued_fraction", terms)
            writer = _writer(cert, 8)
            writer.write(terms[:position])
            self.assertEqual(writer.codec, "elias_gamma_cf")
            writer.write(terms[position:])
            with self.subTest(position=position):
                blob = writer.finish()
                self.assertEqual(writer.codec, "varlen_zigzag")
                self.assertEqual(blob, to_ceexp(cert, block_size=8))
        luroth = certify_expansion("luroth", DIGITS).terms
        cert = _custom("luroth", (*luroth, 1))
        self.assertEqual(_written(cert, 16, None, "one by one", random.Random(2)), to_ceexp(cert, block_size=16))

    def test_terms_that_are_not_ints(self) -> None:
        for bad in (True, 2.0, "3", Fraction(4), None):
            for codec in (None, "varlen_zigzag"):
                writer = _writer(_custom("continued_fraction", ()), 4, codec)
                with self.subTest(bad=bad, codec=codec):
                    with self.assertRaisesRegex(TypeError, "CeexpBlockWriter takes int terms"):
                        writer.write([1, 2, 3, bad])
                    with self.assertRaisesRegex(ValueError, "CeexpBlockWriter is closed"):
                        writer.write([1])

    def test_errors(self) -> None:
        cert = _custom("continued_fraction", (3, 1, 0, 2))
        for block_size in (0, -1, True, 2.0, None):
            with self.subTest(block_size=block_size), self.assertRaisesRegex(ValueError, "block_size must be a positive int"):
                _writer(cert, block_size)  # type: ignore[arg-type]
        with self.assertRaisesRegex(ValueError, "unknown .ceexp v3 codec 'zstd'"):
            _writer(cert, 4, "zstd")
        for change, message in (
            ({"algorithm": ""}, "algorithm must be a non-empty string"),
            ({"base": 1}, "base must be an int >= 2"),
            ({"lo_num": 7}, "lo_num must be a string"),
            ({"guard": -1}, "guard must be a non-negative int or None"),
            ({"max_terms": "5"}, "max_terms must be int or None"),
            ({"guarantee_level": "bogus"}, "guarantee_level must be one of"),
            ({"digits": "12a"}, "digits"),
            ({"lo_num": "007"}, "lo_num"),
        ):
            fields = {
                "algorithm": "continued_fraction",
                "lo_num": "1",
                "hi_num": "2",
                "den": "3",
                **change,
            }
            with self.subTest(change=change), self.assertRaisesRegex(ValueError, message):
                CeexpBlockWriter(**fields)
        # A codec given explicitly refuses what to_ceexp refuses, with its message.
        writer = _writer(cert, 8, "elias_gamma_cf")
        writer.write(cert.terms)
        with self.assertRaises(ValueError) as caught:
            writer.finish()
        with self.assertRaises(ValueError) as expected:
            to_ceexp(cert, codec="elias_gamma_cf", block_size=8)
        self.assertEqual(str(caught.exception), str(expected.exception))
        with self.assertRaisesRegex(ValueError, "CeexpBlockWriter is closed"):
            writer.finish()
        done = _writer(cert, 8)
        done.finish()
        for call in (lambda: done.write([1]), done.finish, lambda: done.finish_into(io.BytesIO())):
            with self.assertRaisesRegex(ValueError, "CeexpBlockWriter is closed"):
                call()

    def test_finish_into_writes_the_same_bytes(self) -> None:
        cert = certify_expansion("pierce", DIGITS)
        writer = _writer(cert, 16)
        writer.write(cert.terms)
        self.assertEqual(writer.term_count, len(cert.terms))
        sink = io.BytesIO()
        self.assertEqual(writer.finish_into(sink), len(sink.getvalue()))
        self.assertEqual(sink.getvalue(), to_ceexp(cert, block_size=16))

    def _pierce_writer(self) -> tuple[CeexpBlockWriter, bytes]:
        cert = certify_expansion("pierce", DIGITS)
        writer = _writer(cert, 16)
        writer.write(cert.terms)
        return writer, to_ceexp(cert, block_size=16)

    def test_finish_into_writes_every_byte_to_a_destination_that_takes_a_few(self) -> None:
        # The audit's case (#498): with seven bytes a call, 4.2.0 reported the whole length and
        # delivered seven bytes of each part.
        for quota in range(1, 8):
            with self.subTest(quota=quota):
                writer, expected = self._pierce_writer()
                sink = _Quota(quota)
                self.assertEqual(writer.finish_into(sink), len(expected))
                self.assertEqual(bytes(sink.data), expected)

    def test_finish_into_and_destinations_that_return_nothing(self) -> None:
        # An object that is not a raw stream and returns None has written all it was given.
        writer, expected = self._pierce_writer()
        sink = _Collector()
        self.assertEqual(writer.finish_into(sink), len(expected))
        self.assertEqual(bytes(sink.data), expected)
        # A raw stream that returns None would block: the error says how much went out.
        writer, expected = self._pierce_writer()
        raw = _Quota(5, block_after=12)
        with self.assertRaises(BlockingIOError) as caught:
            writer.finish_into(raw)
        self.assertEqual(caught.exception.errno, errno.EAGAIN)
        self.assertEqual(caught.exception.characters_written, 15)
        self.assertEqual(bytes(raw.data), expected[:15])
        with self.assertRaises(ValueError):
            writer.finish()

    def test_finish_into_refuses_a_write_without_progress(self) -> None:
        for returned in (0, -1, 1 << 40, 2.0, True, "3"):
            with self.subTest(returned=returned):
                writer, _ = self._pierce_writer()
                with self.assertRaises(OSError) as caught:
                    writer.finish_into(_Returns(returned))
                self.assertNotIsInstance(caught.exception, BlockingIOError)
                with self.assertRaises(ValueError):
                    writer.finish()

    def test_finish_into_passes_on_the_error_of_the_destination(self) -> None:
        writer, expected = self._pierce_writer()
        sink = _FailsOnSecondCall()
        with self.assertRaises(RuntimeError):
            writer.finish_into(sink)
        self.assertEqual(sink.calls, 2)
        self.assertTrue(expected.startswith(bytes(sink.data)))
        with self.assertRaises(ValueError):
            writer.finish()

    def test_the_writer_defaults_to_the_provenance_of_this_ceexp(self) -> None:
        cert = certify_expansion("luroth", DIGITS)
        writer = CeexpBlockWriter(algorithm=cert.algorithm, lo_num=cert.lo_num, hi_num=cert.hi_num, den=cert.den, digits=cert.digits)
        writer.write(cert.terms)
        self.assertEqual(writer.block_size, 8192)
        self.assertEqual(from_ceexp(writer.finish()), cert)

    def test_terms_digest_in_pieces(self) -> None:
        rng = random.Random(4380)
        families = [
            tuple(rng.randrange(-(10**6), 10**6) for _ in range(5000)),
            tuple(rng.randrange(1 << 70) for _ in range(300)),
            (HUGE, -HUGE, 10**700, -(10**1500), 0, 1),
        ]
        old_limit = sys.get_int_max_str_digits()
        try:
            for limit in (0, 640, old_limit):
                sys.set_int_max_str_digits(limit)
                for terms in families:
                    for backend in ("stdlib", *(["rust"] if "rust" in _backend.available_backends() else [])):
                        with self.subTest(limit=limit, n=len(terms), backend=backend), _backend.force_backend(backend):
                            h = hashlib.sha256(b"ceexp:terms:v1:")
                            i = 0
                            while i < len(terms):
                                n = rng.randrange(1, 900)
                                if i:
                                    h.update(b",")
                                h = _update_terms_digest(h, terms[i : i + n])
                                i += n
                            self.assertEqual(h.hexdigest(), _compute_terms_sha256(terms))
        finally:
            sys.set_int_max_str_digits(old_limit)

    def test_memory_does_not_grow_with_the_pending_terms(self) -> None:
        # The writer holds one block of terms; the body of a million continued-fraction terms
        # takes about 0.5 MB. A tuple of the terms alone would take 8 MB.
        rng = random.Random(4381)

        def terms(n: int) -> Iterator[int]:
            yield 0
            for _ in range(n - 1):
                x = 2.0 ** rng.random() - 1.0
                yield min(int(1.0 / x), 10**9) if x > 0.0 else 10**9

        writer = CeexpBlockWriter(algorithm="continued_fraction", lo_num="0", hi_num="1", den="1", block_size=4096)
        tracemalloc.start()
        try:
            writer.write(terms(1_000_000))
            blob = writer.finish()
            peak = tracemalloc.get_traced_memory()[1]
        finally:
            tracemalloc.stop()
        self.assertEqual(CeexpReader(blob).block_count, 245)
        self.assertLess(peak, 4 << 20)


@unittest.skipUnless(verify_ceexp is not None, "scripts/verify_ceexp.py is not packaged in sdist")
class BlockWriterProvenanceTests(unittest.TestCase):
    def test_header_fields_match_the_certificate(self) -> None:
        cert = dataclasses.replace(certify_expansion("engel", DIGITS, guard=5), ceexp_version="9.9.9", engine="rust")
        writer = _writer(cert, 32)
        writer.write(cert.terms)
        decoded = verify_ceexp.decode_ceexp(writer.finish()).certificate
        self.assertEqual((decoded["ceexp_version"], decoded["engine"], decoded["guard"]), ("9.9.9", "rust", 5))


if __name__ == "__main__":
    unittest.main()
