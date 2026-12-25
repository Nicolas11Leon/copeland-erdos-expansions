"""The codec that ``to_ceexp`` chooses when it is given none, and the bytes it writes (#437).

``to_ceexp`` encodes the terms of a Lüroth or continued-fraction expansion in its Elias-gamma
codec without scanning them first, and falls back to the choice of ``_select_ceexp_codec``
when a term is refused. 4.1.0 chose the codec first, so for every certificate and block size
here, ``to_ceexp`` without a codec must give what it gives with the codec that
``_select_ceexp_codec`` returns, or the error that ``_select_ceexp_codec`` raises. The list of
those outcomes is frozen: its SHA-256 is the one that the sources of tag ``v4.1.0`` give on
``stdlib``, ``gmpy2`` and ``rust``, which agreed.
"""

from __future__ import annotations

import hashlib
import json
import struct
import unittest
from collections.abc import Callable
from fractions import Fraction
from typing import Any
from unittest import mock

import ceexp
import ceexp.certificate as ce
from ceexp import _backend
from ceexp.certificate import (
    ExpansionCertificate,
    _compute_interval_sha256,
    _compute_terms_sha256,
    _select_ceexp_codec,
    certify_expansion,
    from_ceexp,
    to_ceexp,
)


class _SubInt(int):
    pass


def _terms() -> dict[str, tuple[Any, ...]]:
    digits = ceexp.copeland_erdos_digits(80)
    cf = tuple(certify_expansion("continued_fraction", digits).terms)
    luroth = tuple(certify_expansion("luroth", digits).terms)
    ten = (3, 1, 4, 1, 5, 9, 2, 6, 5, 3)
    return {
        "cf certified": cf,
        "cf negative first": (-3, 1, 2, 1, 1, 4, 257, 1, 2, 3),
        "cf zero first": (0, *ten[1:]),
        "cf zero at 1": (3, 0, *ten[2:]),
        "cf negative at 1": (3, -2, *ten[2:]),
        "cf zero at 2": (3, 1, 0, *ten[3:]),
        "cf zero at 3": (*ten[:3], 0, *ten[4:]),
        "cf zero at 4": (*ten[:4], 0, *ten[5:]),
        "cf negative at 5": (*ten[:5], -1, *ten[6:]),
        "cf zero at 8": (*ten[:8], 0, ten[9]),
        "cf zero last": (*ten[:9], 0),
        "cf zero after the certified terms": (*cf, 0),
        "cf huge": (-(1 << 200), 1 << 64, (1 << 300) + 7, 1, 2),
        "cf huge then zero": (5, 1 << 64, (1 << 300) + 7, 0, 2),
        "cf bools": (True, True, 2, False),
        "cf bools in the domain": (False, True, 2, True),
        "cf subclass": (1, _SubInt(3), 2, _SubInt(0)),
        "cf float": (1, 2.5, 3),
        "cf float below one": (1, 0.5, 3),
        "cf nan": (1, float("nan"), 3),
        "cf fraction": (1, Fraction(5, 2), 3),
        "cf string": (1, "7", 3),
        "cf none": (1, None, 3),
        "cf empty": (),
        "cf one term": (7,),
        "cf one negative term": (-7,),
        "luroth certified": luroth,
        "luroth one first": (1, *ten[1:]),
        "luroth one at 4": (2, 3, 4, 5, 1, 6, 7, 8, 9, 10),
        "luroth zero at 3": (2, 3, 4, 0, 6, 7, 8, 9, 10, 11),
        "luroth one last": (2, 3, 4, 5, 6, 7, 8, 9, 10, 1),
        "luroth one after the certified terms": (*luroth, 1),
        "luroth huge": (2, 1 << 64, (1 << 300) + 7, 3),
        "luroth bools": (True, 2, 3),
        "luroth subclass": (2, _SubInt(5), 3),
        "luroth float": (2.5, 3),
        "luroth string": ("2", 3),
        "luroth empty": (),
        "luroth one term": (2,),
        "engel terms": (2, 2, 3, 5, 1, -4),
    }


def _algorithms(label: str) -> tuple[str, ...]:
    if label.startswith("cf "):
        return ("continued_fraction", "cf")
    if label.startswith("luroth "):
        return ("luroth",)
    return ("engel", "pierce", "custom_terms")


BLOCK_SIZES = (None, 1, 2, 3, 4, 5, 8, 64)


def _certificate(algorithm: str, terms: tuple[Any, ...]) -> ExpansionCertificate:
    try:
        terms_sha256 = _compute_terms_sha256(terms)
    except Exception:  # noqa: BLE001 - terms that are not ints: to_ceexp copies any digest
        terms_sha256 = "0" * 64
    return ExpansionCertificate(
        algorithm=algorithm,
        base=10,
        digits=None,
        base_digits=None,
        lo_num="1",
        hi_num="2",
        den="3",
        max_terms=None,
        terms=terms,
        terms_sha256=terms_sha256,
        interval_sha256=_compute_interval_sha256(algorithm, 10, "1", "2", "3", None),
        ceexp_version="4.1.0",
        engine="stdlib",
    )


def _outcome(call: Callable[[], bytes]) -> str:
    try:
        blob = call()
    except Exception as exc:  # noqa: BLE001 - any exception is an outcome to compare
        return f"{type(exc).__name__}: {exc}"
    return hashlib.sha256(blob).hexdigest()


def _reference(cert: ExpansionCertificate, block_size: int | None) -> str:
    """The outcome of ``to_ceexp`` in 4.1.0: the codec of ``_select_ceexp_codec``, or its error."""
    try:
        codec = _select_ceexp_codec(cert.algorithm, cert.terms)
    except Exception as exc:  # noqa: BLE001 - any exception is an outcome to compare
        return f"{type(exc).__name__}: {exc}"
    return _outcome(lambda: to_ceexp(cert, codec=codec, block_size=block_size))


def _cases() -> list[tuple[str, ExpansionCertificate, int | None]]:
    return [
        (f"{label} [{algorithm}] block_size={block_size}", _certificate(algorithm, terms), block_size)
        for label, terms in _terms().items()
        for algorithm in _algorithms(label)
        for block_size in BLOCK_SIZES
    ]


def _header_codec(blob: bytes) -> str:
    (header_len,) = struct.unpack(">I", blob[8:12])
    codec: str = json.loads(blob[12 : 12 + header_len])["codec"]
    return codec


# 128 elias_gamma_cf and 40 elias_gamma_luroth containers, 264 in varlen_zigzag, and 112 errors:
# 36 AttributeError and 76 TypeError, from terms that are not ints.
FROZEN_CASES = 544
FROZEN_OUTCOMES_SHA256 = "f87d10d05cae443370858b384652f747bdf7f8270aa896d8a8cbf1311c29949a"


class CodecChoiceTests(unittest.TestCase):
    def test_containers_and_errors_are_those_of_4_1_0(self) -> None:
        lines = []
        for key, cert, block_size in _cases():
            got = _outcome(lambda: to_ceexp(cert, block_size=block_size))
            with self.subTest(case=key):
                self.assertEqual(got, _reference(cert, block_size))
            lines.append(f"{key}: {got}")
        self.assertEqual(len(lines), FROZEN_CASES)
        self.assertEqual(hashlib.sha256("\n".join(lines).encode()).hexdigest(), FROZEN_OUTCOMES_SHA256)

    def test_exact_terms_read_back(self) -> None:
        for key, cert, block_size in _cases():
            if not all(type(t) is int for t in cert.terms):
                continue
            with self.subTest(case=key):
                self.assertEqual(from_ceexp(to_ceexp(cert, block_size=block_size)).terms, cert.terms)

    def test_a_block_that_starts_below_one_keeps_varlen_zigzag(self) -> None:
        # Each block of an elias_gamma_cf body writes its first term without the check of the
        # codec, so the zero at index 4 would fit if to_ceexp only tried the codec.
        cert = _certificate("continued_fraction", _terms()["cf zero at 4"])
        for block_size in (1, 2, 4):
            with self.subTest(block_size=block_size):
                self.assertEqual(_header_codec(to_ceexp(cert, block_size=block_size)), "varlen_zigzag")
        self.assertEqual(_header_codec(to_ceexp(cert, block_size=3)), "varlen_zigzag")
        cert = _certificate("continued_fraction", _terms()["cf certified"])
        self.assertEqual(_header_codec(to_ceexp(cert, block_size=4)), "elias_gamma_cf")

    def test_terms_in_the_domain_are_not_scanned_first(self) -> None:
        terms = _terms()
        for label, algorithm in (
            ("cf certified", "continued_fraction"),
            ("cf negative first", "cf"),
            ("cf huge", "continued_fraction"),
            ("luroth certified", "luroth"),
        ):
            cert = _certificate(algorithm, terms[label])
            for block_size in (None, 4):
                with self.subTest(label=label, block_size=block_size):
                    with (
                        mock.patch.object(ce, "_select_ceexp_codec", wraps=_select_ceexp_codec) as spy,
                        mock.patch.object(ce, "_encode_ceexp_body", wraps=ce._encode_ceexp_body) as body,
                    ):
                        to_ceexp(cert, block_size=block_size)
                    spy.assert_not_called()
                    # The blocks are written with the bounds checked before them, not computed again.
                    (call,) = body.call_args_list
                    expected = None if block_size is None else ce._ceexp_block_bounds(cert.terms, block_size)
                    self.assertEqual(call.args[4], expected)

    def test_a_term_outside_the_domain_costs_no_block(self) -> None:
        # The least term of each block is checked before any block is written; the path of
        # 4.1.0 then takes the bounds of the blocks without computing them again.
        terms = _terms()
        for label, algorithm in (
            ("cf zero last", "continued_fraction"),
            ("cf zero at 1", "cf"),
            ("cf zero at 4", "continued_fraction"),
            ("luroth one at 4", "luroth"),
            ("luroth one last", "luroth"),
        ):
            cert = _certificate(algorithm, terms[label])
            for block_size in (1, 2, 4, 64):
                with self.subTest(label=label, block_size=block_size):
                    with (
                        mock.patch.object(ce, "_encode_ceexp_terms_or_refuse", wraps=ce._encode_ceexp_terms_or_refuse) as attempt,
                        mock.patch.object(ce, "_select_ceexp_codec", wraps=_select_ceexp_codec) as scan,
                        mock.patch.object(ce, "_encode_ceexp_body", wraps=ce._encode_ceexp_body) as body,
                    ):
                        blob = to_ceexp(cert, block_size=block_size)
                    attempt.assert_not_called()
                    scan.assert_called_once()
                    self.assertEqual(_header_codec(blob), "varlen_zigzag")
                    (call,) = body.call_args_list
                    self.assertEqual(call.args[4], ce._ceexp_block_bounds(cert.terms, block_size))

    def test_the_bounds_of_the_blocks_are_written_as_given(self) -> None:
        terms = (5, 1, 2, 3, 4, 1, 9)
        _, checkpoints = ce._encode_ceexp_body(terms, "varlen_zigzag", 3, ce._encode_ceexp_terms, [(-1, 10), (-2, 20), (-3, 30)])
        assert checkpoints is not None
        self.assertEqual([(b["min_term"], b["max_term"]) for b in checkpoints["blocks"]], [("-1", "10"), ("-2", "20"), ("-3", "30")])

    @unittest.skipUnless("rust" in _backend.available_backends(), "needs ceexp-core")
    def test_a_term_the_bridge_refuses_for_the_domain_is_not_scanned(self) -> None:
        # The bridge reads every term before the one it refuses as an exact int: the scan of
        # 4.1.0 would stop at a term outside the domain and choose varlen_zigzag.
        terms = _terms()
        with _backend.force_backend("rust"):
            for label, algorithm in (
                ("cf zero last", "continued_fraction"),
                ("cf zero after the certified terms", "cf"),
                ("cf huge then zero", "continued_fraction"),
                ("luroth one last", "luroth"),
                ("luroth one first", "luroth"),
            ):
                cert = _certificate(algorithm, terms[label])
                with self.subTest(label=label):
                    with (
                        mock.patch.object(ce, "_select_ceexp_codec", wraps=_select_ceexp_codec) as scan,
                        mock.patch.object(ce, "_encode_ceexp_terms", wraps=ce._encode_ceexp_terms) as encode,
                    ):
                        blob = to_ceexp(cert)
                    scan.assert_not_called()
                    self.assertEqual([c.args[1] for c in encode.call_args_list], ["varlen_zigzag"])
                    self.assertEqual(blob, to_ceexp(cert, codec="varlen_zigzag"))
            # Before a term that is not exactly an int the bridge stops without its domain, and
            # the path of 4.1.0 decides, even where Python could encode every term.
            for label in ("cf bools", "cf bools in the domain", "cf subclass", "cf float below one", "cf nan"):
                cert = _certificate("continued_fraction", terms[label])
                with self.subTest(label=label):
                    with mock.patch.object(ce, "_select_ceexp_codec", wraps=_select_ceexp_codec) as scan:
                        _outcome(lambda: to_ceexp(cert))
                    scan.assert_called_once()
        with _backend.force_backend("stdlib"):
            cert = _certificate("continued_fraction", terms["cf zero last"])
            with mock.patch.object(ce, "_select_ceexp_codec", wraps=_select_ceexp_codec) as scan:
                to_ceexp(cert)
            scan.assert_called_once()

    @unittest.skipUnless("rust" in _backend.available_backends(), "needs ceexp-core")
    def test_terms_the_bridge_refuses_are_not_encoded_again_in_python(self) -> None:
        terms = _terms()
        with _backend.force_backend("rust"):
            for label, expected in (("cf zero after the certified terms", ["varlen_zigzag"]), ("cf certified", [])):
                cert = _certificate("continued_fraction", terms[label])
                with self.subTest(label=label):
                    with mock.patch.object(ce, "_encode_ceexp_terms", wraps=ce._encode_ceexp_terms) as spy:
                        blob = to_ceexp(cert)
                    self.assertEqual([call.args[1] for call in spy.call_args_list], expected)
                    self.assertEqual(blob, to_ceexp(cert, codec=_select_ceexp_codec(cert.algorithm, cert.terms)))


if __name__ == "__main__":
    unittest.main()
