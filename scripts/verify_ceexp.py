#!/usr/bin/env python3
"""Independent verifier of ceexp certificates, `.ceexp` v3 and JSON v2 (phase gate G-E3).

Implements the `.ceexp` v3 container of ADR-0014 and the JSON certificate
(`schema_version = 2`) from their specification, with the Python standard library
alone. It never imports `ceexp`, so a certificate can be checked on any Python 3.11
or later with nothing installed; CI requires it to accept exactly the files that
`ceexp` accepts, and to read them as the same certificates.

For a `.ceexp` v3 container it checks:

* the magic, the lengths and the SHA-256 of the envelope, before reading the header;
* the header: a JSON object without duplicate keys and with exactly its fields, at
  every level;
* the SHA-256 of the interval section, and each of its bytes: the flags, canonical
  LEB128 counts, digit groups below `base**k` (no padding bit set), canonical endpoints
  and no trailing byte;
* the body: every term of the codec, zero padding bits and no trailing byte; for a
  checkpointed body, the block index, the digest, `min_term` and `max_term` of every
  block, and the Merkle root (against a trusted root too, with `--expected-merkle-root`);
* `terms_sha256` and `interval_sha256`.

A JSON certificate is read as `ExpansionCertificate.from_json` reads it. Either way it
then makes the checks of `verify_certificate(cert, recompute=False)`: the schema, the
interval against its digits, and both digests.

It does not compute the expansion again from the interval, which `verify_certificate`
does with `recompute=True`: these checks establish that a file holds exactly what its
writer certified, bit for bit, not that the writer computed the right terms.

Usage::

    python3 scripts/verify_ceexp.py CERT.ceexp [CERT.json ...]
    python3 scripts/verify_ceexp.py --expected-merkle-root HEX CERT.ceexp
    python3 scripts/verify_ceexp.py --json CERT.ceexp > CERT.json

`--json` prints each certificate as `ExpansionCertificate.to_json()` writes it. The exit
status is 0 when every file verifies, 1 when one does not, and 2 on a usage error.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import struct
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any, NoReturn

MAGIC = b"CEEXP\x00\x03\n"
BINARY_SCHEMA_VERSION = 3
SCHEMA_VERSION = 2
CODECS = ("elias_gamma_luroth", "elias_gamma_cf", "varlen_zigzag")
GUARANTEE_BUILTIN = "builtin_interval_cylinder"
GUARANTEE_CUSTOM = "custom_interval_certifier"
GUARANTEE_LEVELS = frozenset({GUARANTEE_BUILTIN, GUARANTEE_CUSTOM, "user_assumed_interval_cylinders"})
BUILTIN_ALGORITHMS = frozenset({"engel", "pierce", "luroth", "continued_fraction", "greedy_egyptian"})
ALGORITHM_ALIASES = {"cf": "continued_fraction", "greedy": "greedy_egyptian"}

# The fields of the header besides `checkpoints`, of `checkpoints` and of a block entry.
HEADER_FIELDS = frozenset(
    {
        "algorithm",
        "base",
        "ceexp_version",
        "certificate_schema_version",
        "codec",
        "engine",
        "guarantee_level",
        "guard",
        "interval_sha256",
        "max_terms",
        "schema_version",
        "term_count",
        "terms_sha256",
    }
)
CHECKPOINT_FIELDS = frozenset({"block_size", "merkle_root_sha256", "blocks"})
BLOCK_FIELDS = frozenset({"offset", "length", "start_index", "term_count", "min_term", "max_term", "sha256"})
# The fields that a JSON certificate must have; the others take their defaults.
JSON_REQUIRED_FIELDS = (
    "algorithm",
    "base",
    "lo_num",
    "hi_num",
    "den",
    "terms",
    "terms_sha256",
    "interval_sha256",
    "ceexp_version",
    "engine",
)

# Magic and header length before the header; interval and body lengths, the SHA-256 of
# the interval section and the SHA-256 of the envelope after it.
BEFORE_HEADER = 12
AFTER_HEADER = 16 + 32 + 32

# `ExpansionCertificate.to_dict` writes the terms as strings when one is at least 10**600.
JSON_INT_THRESHOLD = 10**600
JSON_INT_BITS = JSON_INT_THRESHOLD.bit_length()

# Below these sizes `str` and `int` convert without reaching the digit limit of Python
# (sys.get_int_max_str_digits), whatever it is set to: 4,300 digits by default and never
# below 640. 2,000 bits make at most 603 decimal digits.
_SMALL_BITS = 2_000
_SMALL_DIGITS = 600

_SHA256_HEX = re.compile(r"[0-9a-f]{64}")
_CANONICAL_INT = re.compile(r"-?(?:0|[1-9][0-9]*)")
_DECIMAL_TERM = re.compile(r"-?[0-9]+")


class VerificationError(ValueError):
    """A certificate or container that fails one of the checks."""


def _fail(message: str) -> NoReturn:
    raise VerificationError(message)


# ---------------------------------------------------------------------------
# Integers and their decimal strings, of any size
# ---------------------------------------------------------------------------


def _dec(n: int) -> str:
    """Decimal string of ``n``, whatever its size."""
    if n < 0:
        return "-" + _dec(-n)
    if n.bit_length() <= _SMALL_BITS:
        return str(n)
    k = n.bit_length() * 3 // 20  # about half of the digits of n
    high, low = divmod(n, 10**k)
    return _dec(high) + _dec(low).zfill(k)


def _int(text: str) -> int:
    """Integer of a decimal string (an optional ``-`` and ASCII digits), whatever its length."""
    if len(text) <= _SMALL_DIGITS:
        return int(text)
    negative = text.startswith("-")
    digits = text[1:] if negative else text
    k = len(digits) // 2
    scale: int = 10**k
    value = _int(digits[:-k]) * scale + _int(digits[-k:])
    return -value if negative else value


def _is_int(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def _is_canonical_int(value: Any) -> bool:
    return isinstance(value, str) and _CANONICAL_INT.fullmatch(value) is not None and value != "-0"


def _is_ascii_digits(value: str) -> bool:
    return value.isascii() and value.isdigit()


# ---------------------------------------------------------------------------
# Digests
# ---------------------------------------------------------------------------


def terms_sha256(terms: Sequence[int]) -> str:
    """``terms_sha256``: SHA-256 of ``ceexp:terms:v1:`` and the decimal terms joined by commas."""
    h = hashlib.sha256(b"ceexp:terms:v1:")
    for start in range(0, len(terms), 4096):
        chunk = terms[start : start + 4096]
        if start:
            h.update(b",")
        h.update(",".join([str(t) if t.bit_length() <= _SMALL_BITS else _dec(t) for t in chunk]).encode("ascii"))
    return h.hexdigest()


def interval_sha256(
    algorithm: str,
    base: int,
    lo_num: str,
    hi_num: str,
    den: str,
    max_terms: int | None,
    guarantee_level: str,
    guard: int | None,
) -> str:
    """``interval_sha256``: SHA-256 of ``ceexp:interval:v2:`` and the compact JSON object of
    the eight fields with sorted keys."""

    def number(n: int | None) -> str:
        return "null" if n is None else _dec(n)

    meta = (
        f'{{"algorithm":{json.dumps(algorithm)},"base":{number(base)},"den":{json.dumps(den)},'
        f'"guarantee_level":{json.dumps(guarantee_level)},"guard":{number(guard)},'
        f'"hi_num":{json.dumps(hi_num)},"lo_num":{json.dumps(lo_num)},"max_terms":{number(max_terms)}}}'
    )
    return hashlib.sha256(b"ceexp:interval:v2:" + meta.encode("utf-8")).hexdigest()


def block_sha256(data: bytes, start_index: int, term_count: int, min_term: str, max_term: str) -> str:
    """Leaf digest of a block: its position, count and extremes, then its bytes."""
    h = hashlib.sha256(b"ceexp:block:v3:")
    h.update(f"{start_index}:{term_count}:{min_term}:{max_term}:".encode("ascii"))
    h.update(data)
    return h.hexdigest()


def merkle_root(digests: Sequence[str]) -> str:
    """Merkle root of the leaf digests: leaves ``0x00`` + digest, nodes ``0x01`` + left + right,
    the last node of an odd level paired with itself."""
    if not digests:
        return hashlib.sha256(b"ceexp:merkle:empty:v3").hexdigest()
    level = [hashlib.sha256(b"\x00" + bytes.fromhex(d)).digest() for d in digests]
    while len(level) > 1:
        if len(level) % 2:
            level.append(level[-1])
        level = [hashlib.sha256(b"\x01" + level[i] + level[i + 1]).digest() for i in range(0, len(level), 2)]
    return level[0].hex()


# ---------------------------------------------------------------------------
# Interval section
# ---------------------------------------------------------------------------


def _leb128(data: bytes, pos: int, where: str) -> tuple[int, int]:
    """The canonical unsigned LEB128 integer below 2**64 at ``pos`` (at most 10 bytes, no
    final zero byte after the first), and the position after it."""
    value = 0
    for i in range(10):
        if pos >= len(data):
            _fail(f"truncated {where}")
        byte = data[pos]
        pos += 1
        if i and byte == 0:
            _fail(f"non-canonical LEB128 integer in the {where}")
        value |= (byte & 0x7F) << (7 * i)
        if not byte & 0x80:
            if value >> 64:
                break
            return value, pos
    _fail(f"LEB128 integer of the {where} not below 2**64")


def _uleb128(data: bytes, pos: int) -> tuple[int, int]:
    return _leb128(data, pos, "interval section")


def _group(base: int) -> tuple[int, int]:
    """``(g, base**g)``: the most digits in base ``base`` whose values fit in 64 bits, at least 1."""
    g, power = 1, base
    while power * base <= 1 << 64:
        power *= base
        g += 1
    return g, power


def _width(base: int, k: int) -> int:
    """Bytes of a group of ``k`` digits: those of ``base**k - 1``."""
    largest: int = base**k - 1
    return (largest.bit_length() + 7) // 8


def _decimal_run(data: bytes, pos: int, count: int) -> tuple[str, int]:
    """The ``count`` decimal digits at ``pos``, in groups of 19 below ``10**19`` (8 bytes each)."""
    full, rest = divmod(count, 19)
    end = pos + 8 * full + (_width(10, rest) if rest else 0)
    if end > len(data):
        _fail("truncated interval section")
    groups = struct.unpack_from(f">{full}Q", data, pos)
    if groups and max(groups) >= 10**19:
        _fail("digit group of the interval section out of range: padding bits set")
    text = ("%019d" * full) % groups
    if rest:
        last = int.from_bytes(data[pos + 8 * full : end], "big")
        if last >= 10**rest:
            _fail("digit group of the interval section out of range: padding bits set")
        text += str(last).zfill(rest)
    return text, end


def _combine(values: Sequence[int], radix: int) -> int:
    """``sum(values[i] * radix**(len(values) - 1 - i))``, by halves."""
    if len(values) <= 16:
        total = 0
        for v in values:
            total = total * radix + v
        return total
    half = len(values) // 2
    scale: int = radix ** (len(values) - half)
    return _combine(values[:half], radix) * scale + _combine(values[half:], radix)


def _base_run(data: bytes, pos: int, count: int, base: int) -> tuple[tuple[int, ...], int, int]:
    """The ``count`` digits in base ``base`` at ``pos``, their value, and the position after them."""
    g, power = _group(base)
    full, rest = divmod(count, g)
    width = _width(base, g)
    end = pos + full * width + (_width(base, rest) if rest else 0)
    if end > len(data):
        _fail("truncated interval section")
    digits: list[int] = []
    values: list[int] = []
    for k in range(full + (1 if rest else 0)):
        size, bound, w = (g, power, width) if k < full else (rest, base**rest, _width(base, rest))
        value = int.from_bytes(data[pos : pos + w], "big")
        pos += w
        if value >= bound:
            _fail("digit group of the interval section out of range: padding bits set")
        values.append(value)
        group = []
        for _ in range(size):
            value, d = divmod(value, base)
            group.append(d)
        digits.extend(reversed(group))
    total = _combine(values[:full], power)
    if rest:
        total = total * base**rest + values[-1]
    return tuple(digits), total, end


def _endpoint(data: bytes, pos: int) -> tuple[str, int]:
    """A sign byte, a count of at least 1 and the decimal digits of a canonical integer."""
    if pos >= len(data):
        _fail("truncated interval section")
    sign = data[pos]
    if sign > 1:
        _fail(f"endpoint sign byte {sign} in the interval section")
    count, pos = _uleb128(data, pos + 1)
    if count == 0:
        _fail("empty endpoint in the interval section")
    magnitude, pos = _decimal_run(data, pos, count)
    if (count > 1 and magnitude[0] == "0") or (sign and magnitude == "0"):
        _fail("non-canonical endpoint in the interval section")
    return ("-" if sign else "") + magnitude, pos


def _increment(digits: str) -> str:
    """Decimal string of ``int(digits) + 1``, for a string of ASCII digits."""
    head = digits.rstrip("9")
    nines = len(digits) - len(head)
    if not head:
        return "1" + "0" * nines
    return (head[:-1] + str(int(head[-1]) + 1) + "0" * nines).lstrip("0")


def decimal_interval(digits: str) -> tuple[str, str, str]:
    """``(lo_num, hi_num, den)`` of the decimal digits ``digits``: ``[v, v + 1] / 10**n``."""
    if not digits:
        return "0", "1", "1"
    return digits.lstrip("0") or "0", _increment(digits), "1" + "0" * len(digits)


def base_interval(digits: Sequence[int], base: int, value: int | None = None) -> tuple[str, str, str]:
    """``(lo_num, hi_num, den)`` of the base-``base`` digits ``digits`` of ``value``."""
    if base == 10:
        return decimal_interval("".join(map(str, digits)))
    if not digits:
        return "0", "1", "1"
    if value is None:
        value = _combine(digits, base)
    return _dec(value), _dec(value + 1), _dec(base ** len(digits))


def decode_interval_section(
    data: bytes, base: Any
) -> tuple[str | None, tuple[int, ...] | None, str, str, str]:
    """``(digits, base_digits, lo_num, hi_num, den)`` of an interval section (ADR-0014)."""
    if not _is_int(base) or base < 2:
        _fail(f"base must be an int >= 2, got {base!r}")
    if not data:
        _fail("truncated interval section")
    flags = data[0]
    has_digits, has_base_digits, explicit = bool(flags & 1), bool(flags & 2), bool(flags & 4)
    if flags & 0xF8 or (not explicit and (has_digits == has_base_digits or (has_digits and base != 10))):
        _fail(f"invalid interval section flags {flags:#04x}")
    pos = 1
    digits: str | None = None
    base_digits: tuple[int, ...] | None = None
    value = 0
    if has_digits:
        count, pos = _uleb128(data, pos)
        digits, pos = _decimal_run(data, pos, count)
    if has_base_digits:
        count, pos = _uleb128(data, pos)
        base_digits, value, pos = _base_run(data, pos, count, base)
    if explicit:
        lo_num, pos = _endpoint(data, pos)
        hi_num, pos = _endpoint(data, pos)
        den, pos = _endpoint(data, pos)
    elif digits is not None:
        lo_num, hi_num, den = decimal_interval(digits)
    else:
        assert base_digits is not None
        lo_num, hi_num, den = base_interval(base_digits, base, value)
    if pos != len(data):
        _fail("trailing bytes in the interval section")
    return digits, base_digits, lo_num, hi_num, den


# ---------------------------------------------------------------------------
# Body codecs
# ---------------------------------------------------------------------------


def _elias_gamma(data: bytes, count: int) -> list[int]:
    """``count`` Elias-gamma codes, most significant bit first, then zero padding bits."""
    nbits = 8 * len(data)
    bits = format(int.from_bytes(data, "big"), f"0{nbits}b") if data else ""
    out: list[int] = []
    pos = 0
    find = bits.find
    for _ in range(count):
        one = find("1", pos)
        end = 2 * one - pos + 1
        if one < 0 or end > nbits:
            _fail("truncated Elias-gamma bitstream")
        out.append(int(bits[one:end], 2))
        pos = end
    padded = pos + (-pos % 8)
    if "1" in bits[pos:padded]:
        _fail("padding bits set in the Elias-gamma bitstream")
    if padded != nbits:
        _fail("trailing bytes in the Elias-gamma bitstream")
    return out


def _unzigzag(z: int) -> int:
    return -((z + 1) >> 1) if z & 1 else z >> 1


def _varlen_zigzag(data: bytes, count: int) -> list[int]:
    """``count`` canonical ``varlen_zigzag`` integers and nothing after them."""
    out: list[int] = []
    pos, size = 0, len(data)
    for _ in range(count):
        if pos >= size:
            _fail("truncated varlen_zigzag payload")
        tag = data[pos]
        pos += 1
        if tag < 240:
            out.append(_unzigzag(tag))
            continue
        if tag < 255:
            length = tag - 239
        else:
            # No payload holds 2**64 bytes, so a longer length is rejected as soon as read.
            length, pos = _leb128(data, pos, "varlen_zigzag payload")
            if length < 16:
                _fail("varlen_zigzag length below 16 after tag 255")
        if pos + length > size:
            _fail("truncated varlen_zigzag integer")
        chunk = data[pos : pos + length]
        pos += length
        if chunk[-1] == 0:
            _fail("non-minimal varlen_zigzag integer")
        z = int.from_bytes(chunk, "little")
        if length == 1 and z < 240:
            _fail("varlen_zigzag integer below 240 not inline")
        out.append(_unzigzag(z))
    if pos != size:
        _fail("trailing bytes in the varlen_zigzag payload")
    return out


def decode_terms(data: bytes, count: int, codec: str) -> list[int]:
    """The ``count`` terms of ``data`` in ``codec``, which must use every byte."""
    if codec == "varlen_zigzag":
        return _varlen_zigzag(data, count)
    values = _elias_gamma(data, count)
    if codec == "elias_gamma_luroth":
        return [v + 1 for v in values]
    if values:  # elias_gamma_cf: the first term in ZigZag form, plus 1
        values[0] = _unzigzag(values[0] - 1)
    return values


def _checkpointed_terms(body: bytes, header: dict[str, Any], expected_root: str | None) -> tuple[list[int], str, int]:
    """Terms of a checkpointed body, its Merkle root and number of blocks."""
    checkpoints = header["checkpoints"]
    if not isinstance(checkpoints, dict) or not isinstance(checkpoints.get("blocks"), list):
        _fail("checkpoints must be an object with a list of blocks")
    if checkpoints.keys() != CHECKPOINT_FIELDS:
        _fail(f"checkpoints fields mismatch: {sorted(checkpoints)}")
    block_size, root, blocks = checkpoints["block_size"], checkpoints["merkle_root_sha256"], checkpoints["blocks"]
    if not _is_int(block_size) or block_size <= 0:
        _fail("block_size must be a positive int")
    if not isinstance(root, str) or _SHA256_HEX.fullmatch(root) is None:
        _fail("merkle_root_sha256 must be a 64-character lowercase hex digest")
    total, cursor = 0, 0
    for i, block in enumerate(blocks):
        if not isinstance(block, dict) or block.keys() != BLOCK_FIELDS:
            _fail(f"block {i} must be an object with exactly the fields {sorted(BLOCK_FIELDS)}")
        if not all(_is_int(block[f]) and block[f] >= 0 for f in ("offset", "length", "start_index", "term_count")):
            _fail(f"block {i}: offset, length, start_index and term_count must be non-negative ints")
        if not (_is_canonical_int(block["min_term"]) and _is_canonical_int(block["max_term"])):
            _fail(f"block {i}: min_term and max_term must be canonical decimal integer strings")
        if not isinstance(block["sha256"], str) or _SHA256_HEX.fullmatch(block["sha256"]) is None:
            _fail(f"block {i}: sha256 must be a 64-character lowercase hex digest")
        n = block["term_count"]
        if not (1 <= n <= block_size if i == len(blocks) - 1 else n == block_size):
            _fail(f"block {i} holds {n} terms with block_size {block_size}")
        if block["start_index"] != total:
            _fail(f"block {i} starts at term {block['start_index']}, not {total}")
        if block["offset"] != cursor or block["offset"] + block["length"] > len(body):
            _fail(f"block {i} is not contiguous in the body")
        total += n
        cursor += block["length"]
    term_count = header["term_count"]
    if term_count == 0 and (blocks or body):
        _fail("an empty checkpointed certificate has no block and no body")
    if total != term_count or cursor != len(body):
        _fail("the blocks do not cover the terms and the body exactly")
    if merkle_root([b["sha256"] for b in blocks]) != root:
        _fail("Merkle root mismatch")
    if expected_root is not None and root != expected_root:
        _fail("Merkle root differs from the expected root")
    terms: list[int] = []
    for i, block in enumerate(blocks):
        data = body[block["offset"] : block["offset"] + block["length"]]
        n = block["term_count"]
        if block_sha256(data, block["start_index"], n, block["min_term"], block["max_term"]) != block["sha256"]:
            _fail(f"block {i} SHA-256 mismatch")
        chunk = decode_terms(data, n, header["codec"])
        if _dec(min(chunk)) != block["min_term"] or _dec(max(chunk)) != block["max_term"]:
            _fail(f"block {i} min_term or max_term mismatch")
        terms.extend(chunk)
    return terms, root, len(blocks)


# ---------------------------------------------------------------------------
# Certificates
# ---------------------------------------------------------------------------


def _check_fields(cert: dict[str, Any]) -> None:
    """The field checks of ``ExpansionCertificate.from_dict``."""
    sv = cert["schema_version"]
    if not _is_int(sv) or sv not in (1, SCHEMA_VERSION):
        _fail(f"unsupported certificate schema_version: {sv!r}")
    if not isinstance(cert["algorithm"], str) or not cert["algorithm"]:
        _fail("algorithm must be a non-empty string")
    if not _is_int(cert["base"]) or cert["base"] < 2:
        _fail(f"base must be an int >= 2, got {cert['base']!r}")
    for field in ("max_terms", "guard"):
        if cert[field] is not None and (not _is_int(cert[field]) or cert[field] < 0):
            _fail(f"{field} must be a non-negative int or None")
    for field in ("lo_num", "hi_num", "den", "terms_sha256", "interval_sha256", "ceexp_version", "engine"):
        if not isinstance(cert[field], str):
            _fail(f"{field} must be a string")
    if not isinstance(cert["guarantee_level"], str) or cert["guarantee_level"] not in GUARANTEE_LEVELS:
        _fail(f"guarantee_level must be one of {sorted(GUARANTEE_LEVELS)}")


def _reject_constant(token: str) -> NoReturn:
    _fail(f"invalid JSON constant {token!r}")


def _object_without_duplicates(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    obj = dict(pairs)
    if len(obj) != len(pairs):
        _fail("duplicate key in the header")
    return obj


@dataclass(frozen=True)
class Container:
    """A verified ``.ceexp`` v3 container: its certificate, codec and checkpoints."""

    certificate: dict[str, Any]
    codec: str
    blocks: int | None
    merkle_root_sha256: str | None


def decode_ceexp(payload: bytes, *, expected_merkle_root: str | None = None) -> Container:
    """Verify a ``.ceexp`` v3 container and return its certificate; raise ``VerificationError``
    on exactly the containers that ``ceexp.from_ceexp`` rejects."""
    if expected_merkle_root is not None and (
        not isinstance(expected_merkle_root, str) or _SHA256_HEX.fullmatch(expected_merkle_root) is None
    ):
        _fail("expected Merkle root must be a 64-character lowercase hex digest")
    data = bytes(payload)
    if len(data) < BEFORE_HEADER + AFTER_HEADER or data[:8] != MAGIC:
        _fail("not a .ceexp v3 container: magic")
    (header_len,) = struct.unpack_from(">I", data, 8)
    header_end = BEFORE_HEADER + header_len
    section_start = header_end + AFTER_HEADER
    if section_start > len(data):
        _fail("truncated envelope")
    envelope_digest = hashlib.sha256(b"ceexp:envelope:v3:" + data[: header_end + 48]).digest()
    if envelope_digest != data[header_end + 48 : section_start]:
        _fail("envelope SHA-256 mismatch")
    interval_len, body_len = struct.unpack_from(">QQ", data, header_end)
    if section_start + interval_len + body_len != len(data):
        _fail("the lengths of the interval section and the body do not match the container")
    try:
        header = json.loads(
            data[BEFORE_HEADER:header_end].decode("utf-8"),
            parse_constant=_reject_constant,
            object_pairs_hook=_object_without_duplicates,
        )
    except VerificationError:
        raise
    except (ValueError, RecursionError) as exc:
        _fail(f"header is not valid UTF-8 JSON: {exc}")
    if not isinstance(header, dict):
        _fail("header must be a JSON object")
    if type(header.get("schema_version")) is not int or header["schema_version"] != BINARY_SCHEMA_VERSION:
        _fail(f"unsupported binary schema_version: {header.get('schema_version')!r}")
    if not isinstance(header.get("codec"), str) or header["codec"] not in CODECS:
        _fail(f"unsupported codec: {header.get('codec')!r}")
    if not _is_int(header.get("term_count")) or header["term_count"] < 0:
        _fail(f"invalid term_count: {header.get('term_count')!r}")
    if header.keys() - {"checkpoints"} != HEADER_FIELDS:
        _fail(f"header fields mismatch: {sorted(header)}")
    section = data[section_start : section_start + interval_len]
    body = data[section_start + interval_len :]
    section_digest = hashlib.sha256(b"ceexp:interval-section:v3:" + section).digest()
    if section_digest != data[header_end + 16 : header_end + 48]:
        _fail("interval section SHA-256 mismatch")
    digits, base_digits, lo_num, hi_num, den = decode_interval_section(section, header["base"])
    root: str | None = None
    blocks: int | None = None
    if "checkpoints" in header:
        terms, root, blocks = _checkpointed_terms(body, header, expected_merkle_root)
    else:
        if expected_merkle_root is not None:
            _fail("expected Merkle root given for a container without checkpoints")
        terms = decode_terms(body, header["term_count"], header["codec"])
    if terms_sha256(terms) != header["terms_sha256"]:
        _fail("terms_sha256 mismatch")
    cert = {
        "schema_version": header["certificate_schema_version"],
        "algorithm": header["algorithm"],
        "base": header["base"],
        "digits": digits,
        "base_digits": base_digits,
        "lo_num": lo_num,
        "hi_num": hi_num,
        "den": den,
        "max_terms": header["max_terms"],
        "guard": header["guard"],
        "terms": terms,
        "terms_sha256": header["terms_sha256"],
        "interval_sha256": header["interval_sha256"],
        "ceexp_version": header["ceexp_version"],
        "engine": header["engine"],
        "guarantee_level": header["guarantee_level"],
    }
    _check_fields(cert)
    if _certificate_interval_sha256(cert) != cert["interval_sha256"]:
        _fail("interval_sha256 mismatch")
    return Container(cert, header["codec"], blocks, root)


def _certificate_interval_sha256(cert: dict[str, Any]) -> str:
    return interval_sha256(
        cert["algorithm"],
        cert["base"],
        cert["lo_num"],
        cert["hi_num"],
        cert["den"],
        cert["max_terms"],
        cert["guarantee_level"],
        cert["guard"],
    )


def _json_term(raw: Any) -> int:
    if _is_int(raw):
        return int(raw)
    if isinstance(raw, str) and _DECIMAL_TERM.fullmatch(raw) is not None:
        return _int(raw)
    _fail(f"invalid term value: {raw!r}")


def decode_json(text: str) -> dict[str, Any]:
    """Read a JSON certificate as ``ExpansionCertificate.from_json`` does."""
    try:
        data = json.loads(text, parse_int=_int, parse_constant=_reject_constant)
    except VerificationError:
        raise
    except (ValueError, RecursionError) as exc:
        _fail(f"not valid JSON: {exc}")
    if not isinstance(data, dict):
        _fail("certificate JSON root must be an object")
    missing = [k for k in JSON_REQUIRED_FIELDS if k not in data]
    if missing:
        _fail(f"certificate missing required fields: {', '.join(missing)}")
    algorithm, base = data["algorithm"], data["base"]
    if not isinstance(algorithm, str) or not algorithm:
        _fail("algorithm must be a non-empty string")
    if not _is_int(base) or base < 2:
        _fail(f"base must be an int >= 2, got {base!r}")
    digits = data.get("digits")
    if digits is not None and not isinstance(digits, str):
        _fail("digits must be str or None")
    raw_base_digits = data.get("base_digits")
    base_digits: tuple[int, ...] | None = None
    if raw_base_digits is not None:
        if not isinstance(raw_base_digits, list) or not all(_is_int(d) and 0 <= d < base for d in raw_base_digits):
            _fail("base_digits must be a list of ints in [0, base) or None")
        base_digits = tuple(raw_base_digits)
    if not isinstance(data["terms"], list):
        _fail("terms must be a list")
    if "guarantee_level" in data:
        guarantee_level = data["guarantee_level"]
    elif ALGORITHM_ALIASES.get(algorithm, algorithm) in BUILTIN_ALGORITHMS:
        guarantee_level = GUARANTEE_BUILTIN
    else:
        guarantee_level = GUARANTEE_CUSTOM
    cert = {
        "schema_version": data.get("schema_version", 1),
        "algorithm": algorithm,
        "base": base,
        "digits": digits,
        "base_digits": base_digits,
        "lo_num": data["lo_num"],
        "hi_num": data["hi_num"],
        "den": data["den"],
        "max_terms": data.get("max_terms"),
        "guard": data.get("guard"),
        "terms": [_json_term(t) for t in data["terms"]],
        "terms_sha256": data["terms_sha256"],
        "interval_sha256": data["interval_sha256"],
        "ceexp_version": data["ceexp_version"],
        "engine": data["engine"],
        "guarantee_level": guarantee_level,
    }
    _check_fields(cert)
    return cert


def check_certificate(cert: dict[str, Any], *, digests_checked: bool = False) -> tuple[bool, str, str]:
    """``(ok, status, detail)`` of the checks of ``verify_certificate(cert, recompute=False)``.

    ``digests_checked`` skips computing both digests again for a certificate that
    ``decode_ceexp`` returned, which has checked them already.
    """
    sv = cert["schema_version"]
    if not _is_int(sv):
        return False, "INTERVAL_MISMATCH", f"unsupported certificate schema_version: {sv!r}"
    if sv == 1:
        return False, "LEGACY_SCHEMA_V1", "certificate uses legacy schema_version=1"
    if sv != SCHEMA_VERSION:
        return False, "INTERVAL_MISMATCH", f"unsupported certificate schema_version: {sv!r}"
    try:
        _check_fields(cert)
        endpoints = (cert["lo_num"], cert["hi_num"], cert["den"])
        if cert["digits"] is not None:
            if cert["base"] != 10:
                _fail("digits field requires base == 10")
            if cert["digits"] and not _is_ascii_digits(cert["digits"]):
                _fail("digits must contain only ASCII decimal digits")
            if endpoints != decimal_interval(cert["digits"]):
                _fail("digits do not match interval endpoints (lo_num, hi_num, den)")
        if cert["base_digits"] is not None and endpoints != base_interval(cert["base_digits"], cert["base"]):
            _fail("base_digits do not match interval endpoints (lo_num, hi_num, den)")
        if cert["digits"] is None and cert["base_digits"] is None:
            for value in endpoints:
                if not value or not _is_ascii_digits(value) or value != (value.lstrip("0") or "0"):
                    _fail("lo_num, hi_num, and den must be canonical decimal strings")
            lo, hi, den = endpoints
            if den == "0" or (len(hi), hi) < (len(lo), lo):
                _fail("invalid rational interval endpoints")
    except VerificationError as exc:
        return False, "INTERVAL_MISMATCH", str(exc)
    if digests_checked:
        return True, "OK", "hashes verified (recompute=False)"
    if _certificate_interval_sha256(cert) != cert["interval_sha256"]:
        return False, "HASH_MISMATCH", "interval_sha256 does not match canonical interval metadata"
    if terms_sha256(cert["terms"]) != cert["terms_sha256"]:
        return False, "HASH_MISMATCH", "terms_sha256 does not match certified terms"
    return True, "OK", "hashes verified (recompute=False)"


def certificate_json(cert: dict[str, Any]) -> str:
    """The certificate as ``ExpansionCertificate.to_json()`` writes it."""
    terms = cert["terms"]
    if all(t.bit_length() < JSON_INT_BITS or abs(t) < JSON_INT_THRESHOLD for t in terms):
        written: list[int] | list[str] = list(terms)
    else:
        written = [_dec(t) for t in terms]
    base_digits = cert["base_digits"]
    return json.dumps(
        {
            "schema_version": cert["schema_version"],
            "algorithm": cert["algorithm"],
            "base": cert["base"],
            "digits": cert["digits"],
            "base_digits": list(base_digits) if base_digits is not None else None,
            "lo_num": cert["lo_num"],
            "hi_num": cert["hi_num"],
            "den": cert["den"],
            "max_terms": cert["max_terms"],
            "guard": cert["guard"],
            "terms": written,
            "terms_sha256": cert["terms_sha256"],
            "interval_sha256": cert["interval_sha256"],
            "ceexp_version": cert["ceexp_version"],
            "engine": cert["engine"],
            "guarantee_level": cert["guarantee_level"],
        },
        sort_keys=True,
    )


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Verify ceexp certificates (.ceexp v3 containers and JSON v2) without ceexp."
    )
    parser.add_argument("files", nargs="+", metavar="FILE", help=".ceexp v3 containers or JSON certificates")
    parser.add_argument(
        "--expected-merkle-root",
        metavar="HEX",
        help="Merkle root, obtained from a trusted channel, that every file must have (only checkpointed containers have one)",
    )
    parser.add_argument("--json", action="store_true", help="print each certificate as ceexp's to_json() writes it")
    args = parser.parse_args(argv)
    failed = False
    for path in args.files:
        try:
            line = _verify_file(path, args.expected_merkle_root, as_json=args.json)
        except (OSError, ValueError, RecursionError) as exc:
            print(f"FAIL {path}: {exc}", file=sys.stderr)
            failed = True
        else:
            print(line)
    return 1 if failed else 0


def _verify_file(path: str, expected_merkle_root: str | None, *, as_json: bool) -> str:
    """The line to print for a file that verifies; raise ``ValueError`` for one that does not."""
    with open(path, "rb") as f:
        data = f.read()
    container = data.startswith(MAGIC)
    if container:
        decoded = decode_ceexp(data, expected_merkle_root=expected_merkle_root)
        cert = decoded.certificate
        kind = f".ceexp v3, {decoded.codec}"
        if decoded.blocks is not None:
            kind += f", {decoded.blocks} blocks, Merkle root {decoded.merkle_root_sha256}"
    else:
        if expected_merkle_root is not None:
            _fail("--expected-merkle-root applies to checkpointed .ceexp containers only")
        cert = decode_json(data.decode("utf-8"))
        kind = "JSON"
    ok, status, detail = check_certificate(cert, digests_checked=container)
    if not ok:
        _fail(f"{kind}: {status}: {detail}")
    if as_json:
        return certificate_json(cert)
    return f"OK {path}: {kind}, {cert['algorithm']}, {len(cert['terms'])} terms, terms_sha256 {cert['terms_sha256']}"


if __name__ == "__main__":
    sys.exit(main())
