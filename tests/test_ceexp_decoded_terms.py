"""Reading ``.ceexp`` v3 through the internal constructor of ``from_ceexp`` (#436).

``from_ceexp`` passes the terms that its codecs decoded, exact ints, and the checked digits of
its interval section to ``ExpansionCertificate._from_fields(..., decoded=True)``, which takes
them as they are and checks every other field as ``from_dict`` does. Every container must read
back the certificate it was written from, with the types that ``from_dict`` gives. A header
whose fields are changed and whose envelope is sealed again, so that only the checks after the
envelope can catch it, must give the outcome of 4.1.0, and so must 150 single-bit flips of
three containers. Both outcomes are frozen here, taken from the sources of tag ``v4.1.0`` on
``stdlib``, ``gmpy2`` and ``rust``, which agreed.
"""

from __future__ import annotations

import dataclasses
import hashlib
import json
import random
import struct
import unittest
from collections.abc import Callable
from fractions import Fraction
from typing import Any

import ceexp
from ceexp.certificate import (
    CEEXP_CODECS,
    CEEXP_MAGIC,
    ExpansionCertificate,
    _compute_interval_sha256,
    _compute_terms_sha256,
    _envelope_sha256,
    certify_expansion,
    certify_rational_interval,
    from_ceexp,
    to_ceexp,
)

EXPANSIONS = ("engel", "pierce", "luroth", "continued_fraction", "greedy_egyptian")


def _fixed(cert: ExpansionCertificate) -> ExpansionCertificate:
    """The certificate with the version and engine of 4.1.0 on ``stdlib``, which no digest
    covers, so that its container is the same bytes under every version and backend."""
    return dataclasses.replace(cert, ceexp_version="4.1.0", engine="stdlib")


def _custom(algorithm: str, terms: tuple[int, ...], lo: str = "0", hi: str = "1", den: str = "1") -> ExpansionCertificate:
    return ExpansionCertificate(
        algorithm=algorithm,
        base=10,
        digits=None,
        base_digits=None,
        lo_num=lo,
        hi_num=hi,
        den=den,
        max_terms=None,
        terms=terms,
        terms_sha256=_compute_terms_sha256(terms),
        interval_sha256=_compute_interval_sha256(algorithm, 10, lo, hi, den, None),
        ceexp_version="4.1.0",
        engine="stdlib",
    )


def _certificates() -> dict[str, ExpansionCertificate]:
    digits = ceexp.copeland_erdos_digits(60)
    certs = {f"{name}/decimal": _fixed(certify_expansion(name, digits)) for name in EXPANSIONS}
    certs["engel/base3"] = _fixed(certify_expansion("engel", [1, 0, 2, 1, 0, 2, 2, 1, 1, 0, 2, 1, 2, 0, 1, 2], base=3))
    certs["luroth/base2"] = _fixed(certify_expansion("luroth", [1, 1, 0, 1] * 20, base=2))
    r = Fraction(355, 113)
    certs["cf/rational"] = _fixed(certify_rational_interval("continued_fraction", r - Fraction(1, 10**30), r + Fraction(1, 10**30)))
    certs["engel/rational"] = _fixed(certify_rational_interval("engel", Fraction(1, 3), Fraction(1, 3) + Fraction(1, 10**25)))
    huge = (1 << 300) + 123456789
    certs["custom/signed"] = _custom("custom_signed", (0, -1, 1, 119, -120, 120, huge, -huge), "-7", "5", "3")
    certs["custom/empty"] = _custom("luroth", ())
    return certs


def _outcome(blob: bytes) -> str:
    """The error of ``from_ceexp``, or the SHA-256 of the JSON of the certificate it reads."""
    try:
        cert = from_ceexp(blob)
    except Exception as exc:  # noqa: BLE001 - any exception is an outcome to compare
        return f"{type(exc).__name__}: {exc}"
    return "OK " + hashlib.sha256(cert.to_json().encode()).hexdigest()


def _reseal(blob: bytes, change: Callable[[dict[str, Any]], None]) -> bytes:
    """``blob`` with its header changed by ``change`` and its envelope SHA-256 computed again."""
    (header_len,) = struct.unpack(">I", blob[8:12])
    header = json.loads(blob[12 : 12 + header_len])
    change(header)
    raw = json.dumps(header, sort_keys=True, separators=(",", ":")).encode("utf-8")
    rest = blob[12 + header_len :]  # lengths (16 bytes), interval SHA-256 (32), envelope SHA-256 (32), ...
    envelope = CEEXP_MAGIC + struct.pack(">I", len(raw)) + raw + rest[:48]
    return envelope + _envelope_sha256(envelope) + rest[80:]


def _set(field: str, value: object) -> Callable[[dict[str, Any]], None]:
    return lambda header: header.__setitem__(field, value)


def _shift(field: str, delta: int) -> Callable[[dict[str, Any]], None]:
    return lambda header: header.__setitem__(field, header[field] + delta)


MUTATIONS: dict[str, Callable[[dict[str, Any]], None]] = {
    "algorithm empty": _set("algorithm", ""),
    "algorithm not a string": _set("algorithm", 7),
    "algorithm of another expansion": _set("algorithm", "engel"),
    "base 1": _set("base", 1),
    "base true": _set("base", True),
    "base 16": _set("base", 16),
    "certificate schema 99": _set("certificate_schema_version", 99),
    "certificate schema true": _set("certificate_schema_version", True),
    "certificate schema 1": _set("certificate_schema_version", 1),
    "max_terms negative": _set("max_terms", -1),
    "max_terms string": _set("max_terms", "5"),
    "max_terms float": _set("max_terms", 2.5),
    "max_terms true": _set("max_terms", True),
    "max_terms other": _set("max_terms", 5),
    "guard negative": _set("guard", -3),
    "guard string": _set("guard", "x"),
    "guard other": _set("guard", 77),
    "guarantee_level unknown": _set("guarantee_level", "bogus"),
    "guarantee_level other": _set("guarantee_level", "custom_certifier"),
    "ceexp_version not a string": _set("ceexp_version", 4),
    "ceexp_version other": _set("ceexp_version", "9.9.9"),
    "engine not a string": _set("engine", None),
    "engine other": _set("engine", "rust"),
    "terms_sha256 zeros": _set("terms_sha256", "0" * 64),
    "terms_sha256 not a string": _set("terms_sha256", 5),
    "interval_sha256 zeros": _set("interval_sha256", "0" * 64),
    "interval_sha256 not a string": _set("interval_sha256", 5),
    "term_count one more": _shift("term_count", 1),
    "term_count one less": _shift("term_count", -1),
    "term_count negative": _set("term_count", -1),
    "codec varlen_zigzag": _set("codec", "varlen_zigzag"),
    "codec elias_gamma_luroth": _set("codec", "elias_gamma_luroth"),
    "codec unknown": _set("codec", "zstd"),
    "binary schema 2": _set("schema_version", 2),
    "extra field": _set("note", 1),
    "missing engine": lambda header: header.pop("engine"),
}
# Containers whose headers are changed: a flat and a checkpointed continued fraction on decimal
# digits, base-3 digits and signed terms in varlen_zigzag.
MUTATED = ("continued_fraction/decimal", "continued_fraction/decimal@4", "engel/base3", "custom/signed")
FLIPPED = ("continued_fraction/decimal@4", "engel/base3", "custom/signed")


def _container(certs: dict[str, ExpansionCertificate], name: str) -> bytes:
    label, _, block = name.partition("@")
    return to_ceexp(certs[label], block_size=int(block) if block else None)


def _mutation_outcomes() -> dict[str, str]:
    certs = _certificates()
    return {
        f"{name}: {label}": _outcome(_reseal(_container(certs, name), change))
        for name in MUTATED
        for label, change in MUTATIONS.items()
    }


def _flip_outcomes() -> list[str]:
    """Outcomes of 50 single-bit flips of each container of ``FLIPPED``, drawn with seed 436."""
    certs = _certificates()
    rng = random.Random(436)
    out = []
    for name in FLIPPED:
        blob = _container(certs, name)
        for pos in sorted(rng.sample(range(8 * len(blob)), 50)):
            raw = bytearray(blob)
            raw[pos // 8] ^= 1 << (pos % 8)
            out.append(f"{name} {pos}: {_outcome(bytes(raw))}")
    return out


def _kind(outcome: str) -> str:
    """The outcome without its details: ``OK``, or the exception and the start of its message."""
    if outcome.startswith("OK "):
        return "OK"
    name, _, message = outcome.partition(": ")
    return f"{name}: {message.split(':')[0][:48]}"


# 4.1.0 accepts 15 of the 144 resealed headers: a version, an engine or the certificate schema 1,
# which no digest covers, and an algorithm or a codec that the container already had.
FROZEN_MUTATIONS_SHA256 = "aedd9816aaeec319084a36a67fb93f096c62c87ff0901ff1510483acd5e57044"
FROZEN_MUTATION_KINDS = {
    "OK": 15,
    "ValueError: .ceexp v3 checkpoint block min_term/max_term mis": 1,
    "ValueError: .ceexp v3 checkpointed body length or total term": 2,
    "ValueError: .ceexp v3 header fields mismatch": 8,
    "ValueError: .ceexp v3 interval_sha256 mismatch": 16,
    "ValueError: .ceexp v3 terms_sha256 mismatch": 9,
    "ValueError: algorithm must be a non-empty string": 8,
    "ValueError: ceexp_version must be a string": 4,
    "ValueError: engine must be a string": 4,
    "ValueError: guarantee_level must be one of (builtin_interval": 8,
    "ValueError: guard must be a non-negative int or None, got 'x": 4,
    "ValueError: guard must be a non-negative int or None, got -3": 4,
    "ValueError: interval_sha256 must be a string": 4,
    "ValueError: invalid .ceexp v3 base": 8,
    "ValueError: invalid .ceexp v3 interval section flags": 2,
    "ValueError: invalid .ceexp v3 term_count": 4,
    "ValueError: max_terms must be int or None, got '5'": 4,
    "ValueError: max_terms must be int or None, got 2.5": 4,
    "ValueError: max_terms must be int or None, got True": 4,
    "ValueError: max_terms must be non-negative or None": 4,
    "ValueError: non-zero trailing padding bits in .ceexp bitstre": 2,
    "ValueError: trailing unconsumed bytes in .ceexp bitstream": 1,
    "ValueError: trailing unconsumed bytes in varlen_zigzag paylo": 2,
    "ValueError: truncated .ceexp bitstream": 1,
    "ValueError: truncated .ceexp v3 interval section": 1,
    "ValueError: truncated varlen_zigzag payload": 4,
    "ValueError: unsupported .ceexp binary schema_version": 4,
    "ValueError: unsupported .ceexp v3 codec": 4,
    "ValueError: unsupported certificate schema_version": 8,
}
FROZEN_FLIPS_SHA256 = "249afb30d19a9fe1045b8d348908a7141e4a22d209f5de55b2864b5994247944"
FROZEN_FLIP_KINDS = {
    "ValueError: .ceexp v3 checkpoint block SHA-256 mismatch": 1,
    "ValueError: .ceexp v3 envelope SHA-256 mismatch": 137,
    "ValueError: .ceexp v3 interval section SHA-256 mismatch": 2,
    "ValueError: .ceexp v3 terms_sha256 mismatch": 9,
    "ValueError: invalid .ceexp v3 magic header": 1,
}


class DecodedTermsTests(unittest.TestCase):
    def test_every_container_reads_back_its_certificate(self) -> None:
        checked = 0
        for label, cert in _certificates().items():
            for codec in (None, *CEEXP_CODECS):
                for block_size in (None, 4):
                    try:
                        blob = to_ceexp(cert, codec=codec, block_size=block_size)
                    except ValueError:
                        continue  # a codec that cannot hold these terms
                    with self.subTest(label=label, codec=codec, block_size=block_size):
                        got = from_ceexp(blob)
                        self.assertEqual(got, cert)
                        self.assertEqual(got, ExpansionCertificate.from_dict(cert.to_dict()))
                        self.assertIs(type(got.terms), tuple)
                        self.assertTrue(all(type(t) is int for t in got.terms))
                        if got.base_digits is not None:
                            self.assertIs(type(got.base_digits), tuple)
                            self.assertTrue(all(type(d) is int for d in got.base_digits))
                        self.assertEqual(to_ceexp(got, codec=codec, block_size=block_size), blob)
                        checked += 1
        self.assertEqual(checked, 82)

    def test_resealed_headers_give_the_outcomes_of_4_1_0(self) -> None:
        got = _mutation_outcomes()
        self.assertEqual(len(got), len(MUTATED) * len(MUTATIONS))
        kinds: dict[str, int] = {}
        for outcome in got.values():
            kinds[_kind(outcome)] = kinds.get(_kind(outcome), 0) + 1
        self.assertEqual(kinds, FROZEN_MUTATION_KINDS)
        self.assertEqual(hashlib.sha256(json.dumps(got, sort_keys=True).encode()).hexdigest(), FROZEN_MUTATIONS_SHA256)

    def test_150_single_bit_flips_give_the_outcomes_of_4_1_0(self) -> None:
        got = _flip_outcomes()
        self.assertEqual(len(got), 150)
        kinds: dict[str, int] = {}
        for line in got:
            kind = _kind(line.split(": ", 1)[1])
            kinds[kind] = kinds.get(kind, 0) + 1
        self.assertEqual(kinds, FROZEN_FLIP_KINDS)
        self.assertEqual(hashlib.sha256("\n".join(got).encode()).hexdigest(), FROZEN_FLIPS_SHA256)

if __name__ == "__main__":
    unittest.main()
