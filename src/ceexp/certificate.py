"""Exportable, independently verifiable interval-certification certificates.

Implements a lightweight, pure-stdlib certificate artifact (``ExpansionCertificate``)
recording the mathematical provenance of a certified expansion prefix over an exact
rational interval ``[lo_num / den, hi_num / den]``, together with SHA-256 digests of
both the interval specification and the certified term sequence, JSON serialization,
and stateless independent verification (``verify_certificate``).
"""
from __future__ import annotations

# Portable SHA-256 verifiable certificate container (non-personal workshop alias: "Sello .ceexp").
import concurrent.futures
import errno
import functools
import hashlib
import io
import itertools
import json
import math
import operator
import re
import struct
import sys
from collections.abc import Callable, Collection, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, replace
from fractions import Fraction
from typing import Any, BinaryIO, NamedTuple, NoReturn, Protocol

from . import _backend
from .constant import (
    _int_from_checked_base_digits,
    _plain_digits_below,
    int_from_digits,
    int_to_digits,
)
from . import expansions as _expansions
from .expansions import (
    _ceil_div_rem,
    _ExactPointUnresolved,
    _certified_block_recursive,
    _certified_cf_block_recursive,
    _certified_greedy_digits,
    _certify_greedy_interval,
    _certify_greedy_interval_runs,
    _certify_rec,
    _certify_rec_runs,
    _certified_base_tuple,
    _certify_rec_cf,
    _digits,
    _digits_to_mpz_or_int,
    _floor_div_rem,
    _LUROTH_PERIODIC,
    _luroth_periodic,
    _luroth_point_brent,
    _luroth_point_terms,
    _validate_base_digits,
    _validate_certifier_args,
    _validate_decimal_digits,
    _validate_max_terms,
    _warn_custom_expander,
    certified_base_interval,
    certified_interval,
    common_prefix,
    continued_fraction,
    engel,
    greedy_egyptian,
    luroth,
    pierce,
)

SCHEMA_VERSION = 2
BINARY_SCHEMA_VERSION = 3
CEEXP_MAGIC = b"CEEXP\x00\x03\n"
CEEXP_CODECS: tuple[str, ...] = (
    "elias_gamma_luroth",
    "elias_gamma_cf",
    "varlen_zigzag",
)

GUARANTEE_BUILTIN = "builtin_interval_cylinder"
GUARANTEE_CUSTOM_CERTIFIER = "custom_interval_certifier"
GUARANTEE_USER_ASSUMED = "user_assumed_interval_cylinders"
_VALID_GUARANTEE_LEVELS = frozenset({
    GUARANTEE_BUILTIN,
    GUARANTEE_CUSTOM_CERTIFIER,
    GUARANTEE_USER_ASSUMED,
})

_BUILTIN_ALGORITHMS: dict[str, Callable[..., list[int]]] = {
    "engel": engel,
    "pierce": pierce,
    "luroth": luroth,
    "continued_fraction": continued_fraction,
    "greedy_egyptian": greedy_egyptian,
}

_ALGORITHM_ALIASES: dict[str, str] = {
    "cf": "continued_fraction",
    "greedy": "greedy_egyptian",
}

_FUNC_TO_NAME: dict[Callable[..., list[int]], str] = {
    fn: name for name, fn in _BUILTIN_ALGORITHMS.items()
}


_PORTABLE_JSON_INT_DIGITS = 600
_PORTABLE_JSON_INT_THRESHOLD = 10**_PORTABLE_JSON_INT_DIGITS
_PORTABLE_JSON_INT_BITS = _PORTABLE_JSON_INT_THRESHOLD.bit_length()


def _active_engine() -> str:
    return "gmpy2" if _backend.gmpy2 is not None else "stdlib"


def _canonical_int_str(value: int) -> str:
    """Format an arbitrary-size integer as canonical decimal ASCII without str-digit limits."""
    if value.bit_length() < _PORTABLE_JSON_INT_BITS:
        return str(value)
    gmpy2_mod = _backend.gmpy2
    if gmpy2_mod is not None:
        return str(gmpy2_mod.mpz(value))
    return f"-{int_to_digits(-value)}" if value < 0 else int_to_digits(value)


def _reject_json_constant(token: str) -> NoReturn:
    raise ValueError(f"invalid JSON constant: {token!r}")


def _parse_json_int_token(token: str) -> int:
    """Parse an arbitrary-size JSON integer token without mutating global limits."""
    limit = sys.get_int_max_str_digits()
    is_neg = token[0] == "-"
    digit_len = len(token) - (1 if is_neg else 0)
    if limit == 0 or digit_len <= limit:
        return int(token)
    gmpy2_mod = _backend.gmpy2
    if gmpy2_mod is not None:
        return int(gmpy2_mod.mpz(token))
    if is_neg:
        return -int_from_digits(token[1:])
    return int_from_digits(token)


def _parse_nonneg_decimal(raw: Any, field: str) -> str:
    if not isinstance(raw, str) or not raw:
        raise ValueError(f"{field} must be a non-empty ASCII decimal string")
    _validate_decimal_digits(raw)
    return raw.lstrip("0") or "0"


# The type set of terms that _parse_int_term returns unchanged (#509).
_EXACT_INT_TYPE = frozenset((int,))


def _parse_int_term(raw: Any) -> int:
    if isinstance(raw, bool):
        raise ValueError("term must be an integer, not bool")
    if isinstance(raw, int):
        return raw
    if isinstance(raw, str) and raw:
        if raw[0] == "-":
            if len(raw) == 1:
                raise ValueError("invalid integer term '-'")
            _validate_decimal_digits(raw[1:])
            return -int_from_digits(raw[1:])
        _validate_decimal_digits(raw)
        return int_from_digits(raw)
    raise ValueError(f"invalid term value: {raw!r}")


def _increment_decimal_str(digits: str) -> str:
    """Exact decimal string for int(digits) + 1 in O(N) without big-int conversion."""
    if not digits:
        return "1"
    if digits[-1] != "9":
        return (digits[:-1] + chr(ord(digits[-1]) + 1)).lstrip("0") or "0"
    prefix = digits.rstrip("9")
    nines = len(digits) - len(prefix)
    if not prefix:
        return "1" + "0" * nines
    return (prefix[:-1] + chr(ord(prefix[-1]) + 1) + "0" * nines).lstrip("0") or "0"


def _add_to_decimal_str(digits: str, k: int) -> str:
    """Exact decimal text of ``int(digits) + k`` for a canonical decimal text and
    ``0 <= k < 10**18``: only the last 19 digits change, and a run of nines before them on a
    carry, so no integer of the size of ``digits`` is converted (#435)."""
    if len(digits) <= 19:
        return str(int(digits) + k)
    head, tail = digits[:-19], int(digits[-19:]) + k
    if tail < 10**19:
        return f"{head}{tail:019d}"
    return f"{_increment_decimal_str(head)}{tail - 10**19:019d}"


_TERMS_HASH_CHUNK_SIZE = 4096
# The Rust bridge of ceexp-core (contract version 17) writes the decimal text of up to this
# many terms at a time (terms_ascii). The pieces join with commas, so hashlib reads the
# same bytes as from the chunks of the Python join below, and the digest is the same.
_NATIVE_TERMS_BLOCK = 1 << 16
# With gmpy2 and the auto backend, the bridge hands the terms above this size back to
# _canonical_int_str, whose gmpy2 conversion is faster than the engine's from about 1,000
# digits (docs/native/contract.md, version 12). The explicit rust backend writes every
# term in Rust.
_NATIVE_TERMS_GMPY2_MAX_BITS = 1 << 12


class _RunningDigest(Protocol):
    """A SHA-256 being fed, as ``hashlib.sha256()`` returns it."""

    def update(self, data: bytes, /) -> None: ...

    def copy(self) -> _RunningDigest: ...

    def hexdigest(self) -> str: ...


def _native_terms_digest(h: _RunningDigest, terms: Sequence[int]) -> _RunningDigest | None:
    """``h`` after the text that the Rust bridge writes for ``terms``, or None to run the
    Python join (a bool, an int subclass, or a refused kernel)."""
    gmpy2_terms = _backend.gmpy2 is not None and _backend.current_backend() == "auto"
    max_bits = _NATIVE_TERMS_GMPY2_MAX_BITS if gmpy2_terms else _backend.U64_MAX
    for start in range(0, len(terms), _NATIVE_TERMS_BLOCK):
        block = _backend.call_native(
            "terms_ascii", terms, start, start + _NATIVE_TERMS_BLOCK, max_bits, _canonical_int_str
        )
        if block is None:
            return None
        if start > 0:
            h.update(b",")
        h.update(block)
    return h


# The terms_sha256 of no terms, a placeholder of the right form while a writer has none (#438).
_EMPTY_TERMS_SHA256 = hashlib.sha256(b"ceexp:terms:v1:").hexdigest()


def _compute_terms_sha256(terms: Sequence[int]) -> str:
    return _update_terms_digest(hashlib.sha256(b"ceexp:terms:v1:"), terms).hexdigest()


def _update_terms_digest(h: _RunningDigest, terms: Sequence[int]) -> _RunningDigest:
    """``h`` after the text that ``_compute_terms_sha256`` hashes for ``terms``: their canonical
    decimal texts joined by commas, so ``terms`` may come in pieces, with a comma between two
    pieces (#438). The text of the bridge goes into a copy of ``h``, which a refused kernel
    leaves to the Python join."""
    if type(terms) in (tuple, list) and _backend.native() is not None:
        native_h = _native_terms_digest(h.copy(), terms)
        if native_h is not None:
            return native_h
    limit = sys.get_int_max_str_digits()
    safe_bits = 0 if limit == 0 else max(1, int((limit - 1) * 3.321928) - 2)
    gmpy2_mod = _backend.gmpy2
    for start in range(0, len(terms), _TERMS_HASH_CHUNK_SIZE):
        chunk = terms[start : start + _TERMS_HASH_CHUNK_SIZE]
        if limit == 0:
            if gmpy2_mod is not None:
                if chunk and min(chunk) >= 0 and max(chunk).bit_length() < _PORTABLE_JSON_INT_BITS:
                    chunk_str = ",".join(map(str, chunk))
                else:
                    chunk_str = ",".join(
                        str(gmpy2_mod.mpz(t))
                        if t.bit_length() >= _PORTABLE_JSON_INT_BITS
                        else str(int(t))
                        for t in chunk
                    )
            else:
                chunk_str = ",".join(map(str, chunk))
        else:
            if chunk and min(chunk) >= 0 and max(chunk).bit_length() <= safe_bits:
                chunk_str = ",".join(map(str, chunk))
            else:
                parts: list[str] = []
                for raw_t in chunk:
                    t = int(raw_t)
                    if t.bit_length() <= safe_bits:
                        parts.append(str(t))
                    else:
                        parts.append(_canonical_int_str(t))
                chunk_str = ",".join(parts)
        if start > 0:
            h.update(b",")
        h.update(chunk_str.encode("ascii"))
    return h


def _int_or_none_json(value: int | None) -> str:
    return "null" if value is None else _canonical_int_str(value)


def _compute_interval_sha256(
    algorithm: str,
    base: int,
    lo_num: str,
    hi_num: str,
    den: str,
    max_terms: int | None,
    guarantee_level: str = GUARANTEE_BUILTIN,
    guard: int | None = None,
) -> str:
    if (
        base.bit_length() < _PORTABLE_JSON_INT_BITS
        and (max_terms is None or max_terms.bit_length() < _PORTABLE_JSON_INT_BITS)
        and (guard is None or guard.bit_length() < _PORTABLE_JSON_INT_BITS)
    ):
        meta_str = json.dumps(
            {
                "algorithm": algorithm,
                "base": base,
                "den": den,
                "guarantee_level": guarantee_level,
                "guard": guard,
                "hi_num": hi_num,
                "lo_num": lo_num,
                "max_terms": max_terms,
            },
            sort_keys=True,
            separators=(",", ":"),
        )
    else:
        meta_str = (
            f'{{"algorithm":{json.dumps(algorithm)},'
            f'"base":{_canonical_int_str(base)},'
            f'"den":{json.dumps(den)},'
            f'"guarantee_level":{json.dumps(guarantee_level)},'
            f'"guard":{_int_or_none_json(guard)},'
            f'"hi_num":{json.dumps(hi_num)},'
            f'"lo_num":{json.dumps(lo_num)},'
            f'"max_terms":{_int_or_none_json(max_terms)}}}'
        )
    return hashlib.sha256(b"ceexp:interval:v2:" + meta_str.encode("utf-8")).hexdigest()


def _validate_guard(guard: int | None) -> int | None:
    if guard is not None:
        if isinstance(guard, bool) or not isinstance(guard, int) or guard < 0:
            raise ValueError(f"guard must be a non-negative int or None, got {guard!r}")
    return guard


def _unwrap_partial_chain(
    expansion: Callable[..., list[int]],
) -> tuple[Callable[..., list[int]], dict[str, Any], bool]:
    """Unwrap nested functools.partial layers, returning (base_fn, merged_kw, has_args)."""
    target: Callable[..., list[int]] = expansion
    chain: list[functools.partial[Any]] = []
    has_args = False
    while isinstance(target, functools.partial):
        if target.args:
            has_args = True
        chain.append(target)
        target = target.func
    merged_kw: dict[str, Any] = {}
    for layer in reversed(chain):
        if layer.keywords:
            merged_kw.update(layer.keywords)
    return target, merged_kw, has_args


def _resolve_expander(
    expansion: str | Callable[..., list[int]] | None,
    interval_certifier: Callable[[Fraction, Fraction, int | None], list[int]] | None,
    algorithm: str | None,
    max_terms: int | None,
    guard: int | None = None,
) -> tuple[str, Callable[..., list[int]] | None, int | None, int | None, str, str | None]:
    """Resolve (algo_name, fn, effective_max_terms, effective_guard, guarantee_level, builtin_key)."""
    if expansion is not None and interval_certifier is not None:
        raise ValueError("pass either expansion or interval_certifier, not both")
    if expansion is None and interval_certifier is None:
        raise ValueError("either expansion or interval_certifier must be provided")
    max_terms = _validate_max_terms(max_terms)
    guard = _validate_guard(guard)

    if interval_certifier is not None:
        if guard is not None:
            raise ValueError("guard is not supported with interval_certifier")
        algo_name = algorithm or getattr(interval_certifier, "__name__", "custom")
        return str(algo_name), None, max_terms, None, GUARANTEE_CUSTOM_CERTIFIER, None

    assert expansion is not None
    if isinstance(expansion, str):
        key = _ALGORITHM_ALIASES.get(expansion, expansion)
        if key not in _BUILTIN_ALGORITHMS:
            valid = ", ".join(sorted(_BUILTIN_ALGORITHMS))
            raise ValueError(f"unknown algorithm {expansion!r}; expected one of: {valid}")
        if algorithm is not None and algorithm != key:
            raise ValueError(
                f"built-in expansion {key!r} must use its canonical identifier {key!r}, "
                f"got algorithm={algorithm!r}"
            )
        return key, _BUILTIN_ALGORITHMS[key], max_terms, guard, GUARANTEE_BUILTIN, key

    target, merged_partial_kw, has_partial_args = _unwrap_partial_chain(expansion)
    if "max_terms" in merged_partial_kw:
        raw_p_max = merged_partial_kw["max_terms"]
        if raw_p_max is not None and (isinstance(raw_p_max, bool) or not isinstance(raw_p_max, int)):
            raise ValueError(f"partial max_terms must be int or None, got {raw_p_max!r}")
        partial_max = _validate_max_terms(raw_p_max)
        if max_terms is not None and partial_max != max_terms:
            raise ValueError(
                f"conflicting max_terms: partial binds max_terms={partial_max}, "
                f"while explicit max_terms={max_terms} was also passed"
            )
        effective_max_terms = max_terms if max_terms is not None else partial_max
    else:
        effective_max_terms = max_terms

    if "guard" in merged_partial_kw:
        raw_p_guard = merged_partial_kw["guard"]
        if raw_p_guard is None and target in _FUNC_TO_NAME:
            raise ValueError("partial guard for built-in expansion must be a non-negative int")
        partial_guard = _validate_guard(raw_p_guard)
        if guard is not None and partial_guard != guard:
            raise ValueError(
                f"conflicting guard: partial binds guard={partial_guard}, "
                f"while explicit guard={guard} was also passed"
            )
        effective_guard = guard if guard is not None else partial_guard
    else:
        effective_guard = guard

    if not has_partial_args and target in _FUNC_TO_NAME:
        builtin_key = _FUNC_TO_NAME[target]
        if algorithm is not None and algorithm != builtin_key:
            raise ValueError(
                f"built-in expansion {builtin_key!r} must use its canonical identifier "
                f"{builtin_key!r}, got algorithm={algorithm!r}"
            )
        return (
            builtin_key,
            expansion,
            effective_max_terms,
            effective_guard,
            GUARANTEE_BUILTIN,
            builtin_key,
        )

    inferred = getattr(target, "__name__", type(target).__name__)
    return (
        algorithm or str(inferred),
        expansion,
        effective_max_terms,
        effective_guard,
        GUARANTEE_USER_ASSUMED,
        None,
    )


@dataclass(frozen=True)
class ExpansionCertificate:
    """Self-contained, JSON-serializable interval certification artifact.

    Records the exact rational interval ``[lo_num / den, hi_num / den]``, the
    certified expansion terms, deterministic SHA-256 digests (engine-independent
    across ``stdlib`` and ``gmpy2``), and provenance metadata (``ceexp_version``,
    ``engine``).
    """

    algorithm: str
    base: int
    digits: str | None
    base_digits: tuple[int, ...] | None
    lo_num: str
    hi_num: str
    den: str
    max_terms: int | None
    terms: tuple[int, ...]
    terms_sha256: str
    interval_sha256: str
    ceexp_version: str
    engine: str
    guarantee_level: str = GUARANTEE_BUILTIN
    guard: int | None = None
    schema_version: int = SCHEMA_VERSION

    @property
    def interval(self) -> tuple[Fraction, Fraction]:
        """Exact rational interval ``(lo, hi)`` as ``fractions.Fraction`` endpoints."""
        den_int = int_from_digits(self.den)
        return (
            Fraction(int_from_digits(self.lo_num), den_int),
            Fraction(int_from_digits(self.hi_num), den_int),
        )

    def to_dict(self) -> dict[str, Any]:
        """Serialize the certificate to a JSON-compatible dictionary."""
        # Emit terms as canonical decimal strings whenever any term exceeds the
        # fixed portable threshold (_PORTABLE_JSON_INT_DIGITS = 600 < Python's min 640),
        # regardless of the emitter's sys.get_int_max_str_digits().
        if all(
            t.bit_length() < _PORTABLE_JSON_INT_BITS or abs(t) < _PORTABLE_JSON_INT_THRESHOLD
            for t in self.terms
        ):
            serialized_terms: list[int] | list[str] = list(self.terms)
        else:
            serialized_terms = [_canonical_int_str(t) for t in self.terms]
        return {
            "schema_version": self.schema_version,
            "algorithm": self.algorithm,
            "base": self.base,
            "digits": self.digits,
            "base_digits": list(self.base_digits) if self.base_digits is not None else None,
            "lo_num": self.lo_num,
            "hi_num": self.hi_num,
            "den": self.den,
            "max_terms": self.max_terms,
            "guard": self.guard,
            "terms": serialized_terms,
            "terms_sha256": self.terms_sha256,
            "interval_sha256": self.interval_sha256,
            "ceexp_version": self.ceexp_version,
            "engine": self.engine,
            "guarantee_level": self.guarantee_level,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> ExpansionCertificate:
        """Deserialize an ``ExpansionCertificate`` from a dictionary."""
        return cls._from_fields(data, decoded=False)

    @classmethod
    def _from_fields(cls, data: Mapping[str, Any], *, decoded: bool) -> ExpansionCertificate:
        """``from_dict``, and with ``decoded=True`` the constructor of ``from_ceexp`` (#436).

        ``from_ceexp`` passes the terms that its codecs decoded, a tuple of exact ``int``, and
        the base digits of its interval section, a tuple of ``int`` in ``[0, base)`` or
        ``None``: both are taken as they are instead of being read again one by one. Every
        other field goes through the checks of ``from_dict``, in the same order and with the
        same errors.
        """
        required = (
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
        missing = [k for k in required if k not in data]
        if missing:
            raise ValueError(f"certificate missing required fields: {', '.join(missing)}")
        schema_version = data.get("schema_version", 1)
        if (
            isinstance(schema_version, bool)
            or not isinstance(schema_version, int)
            or schema_version not in (1, SCHEMA_VERSION)
        ):
            raise ValueError(f"unsupported certificate schema_version: {schema_version!r}")
        algorithm = data["algorithm"]
        if not isinstance(algorithm, str) or not algorithm:
            raise ValueError("algorithm must be a non-empty string")
        base = data["base"]
        if isinstance(base, bool) or not isinstance(base, int) or base < 2:
            raise ValueError(f"base must be an int >= 2, got {base!r}")
        digits = data.get("digits", None)
        if digits is not None and not isinstance(digits, str):
            raise ValueError("digits must be str or None")
        raw_base_digits = data.get("base_digits", None)
        if raw_base_digits is None:
            base_digits: tuple[int, ...] | None = None
        elif decoded:
            base_digits = raw_base_digits
        elif isinstance(raw_base_digits, list | tuple):
            parsed_bd: list[int] = []
            for d in raw_base_digits:
                if isinstance(d, bool) or not isinstance(d, int):
                    raise ValueError(f"base_digits must contain integers, got {d!r}")
                if not (0 <= d < base):
                    raise ValueError(f"base_digits entry {d!r} out of range for base {base}")
                parsed_bd.append(d)
            base_digits = tuple(parsed_bd)
        else:
            raise ValueError("base_digits must be a sequence of ints or None")
        raw_max_terms = data.get("max_terms", None)
        try:
            max_terms = _validate_max_terms(raw_max_terms)
        except TypeError as exc:
            raise ValueError(f"max_terms must be int or None, got {raw_max_terms!r}") from exc
        guard = _validate_guard(data.get("guard", None))
        raw_terms = data["terms"]
        if decoded:
            terms: tuple[int, ...] = raw_terms
        else:
            if not isinstance(raw_terms, list | tuple):
                raise ValueError("terms must be a sequence")
            if set(map(type, raw_terms)) <= _EXACT_INT_TYPE:
                # _parse_int_term returns an exact int as it is: when every term is one, a
                # single pass over their types replaces a call per term (#509).
                terms = tuple(raw_terms)
            else:
                terms = tuple(_parse_int_term(t) for t in raw_terms)
        for fld in (
            "lo_num",
            "hi_num",
            "den",
            "terms_sha256",
            "interval_sha256",
            "ceexp_version",
            "engine",
        ):
            if not isinstance(data[fld], str):
                raise ValueError(f"{fld} must be a string")
        if "guarantee_level" in data:
            guarantee_level = data["guarantee_level"]
            if (
                not isinstance(guarantee_level, str)
                or guarantee_level not in _VALID_GUARANTEE_LEVELS
            ):
                valid_gl = ", ".join(sorted(_VALID_GUARANTEE_LEVELS))
                raise ValueError(
                    f"guarantee_level must be one of ({valid_gl}), got {guarantee_level!r}"
                )
        else:
            canonical_algo = _ALGORITHM_ALIASES.get(algorithm, algorithm)
            guarantee_level = (
                GUARANTEE_BUILTIN
                if canonical_algo in _BUILTIN_ALGORITHMS
                else GUARANTEE_CUSTOM_CERTIFIER
            )
        return cls(
            algorithm=algorithm,
            base=base,
            digits=digits,
            base_digits=base_digits,
            lo_num=str(data["lo_num"]),
            hi_num=str(data["hi_num"]),
            den=str(data["den"]),
            max_terms=max_terms,
            terms=terms,
            terms_sha256=data["terms_sha256"],
            interval_sha256=data["interval_sha256"],
            ceexp_version=data["ceexp_version"],
            engine=data["engine"],
            guarantee_level=guarantee_level,
            guard=guard,
            schema_version=schema_version,
        )

    def to_json(self, *, indent: int | None = None) -> str:
        """Serialize the certificate to a deterministic JSON string."""
        return json.dumps(self.to_dict(), sort_keys=True, indent=indent)

    @classmethod
    def from_json(cls, payload: str) -> ExpansionCertificate:
        """Deserialize an ``ExpansionCertificate`` from a JSON string."""
        try:
            data = json.loads(payload, parse_constant=_reject_json_constant)
        except ValueError as exc:
            msg = str(exc)
            if "int_max_str_digits" not in msg and "Exceeds the limit" not in msg:
                raise
            data = json.loads(
                payload,
                parse_int=_parse_json_int_token,
                parse_constant=_reject_json_constant,
            )
        if not isinstance(data, dict):
            raise ValueError("certificate JSON root must be an object")
        return cls.from_dict(data)

    def to_ceexp(self, *, codec: str | None = None, block_size: int | None = None) -> bytes:
        """Serialize the certificate into the binary entropic ``.ceexp`` v3 container (ADR-0014)."""
        return to_ceexp(self, codec=codec, block_size=block_size)

    @classmethod
    def from_ceexp(
        cls,
        payload: bytes | bytearray | memoryview,
        *,
        expected_merkle_root: str | None = None,
    ) -> ExpansionCertificate:
        """Deserialize and integrity-check a ``.ceexp`` v3 binary container (ADR-0014)."""
        return from_ceexp(payload, expected_merkle_root=expected_merkle_root)


def _zigzag_encode(t: int) -> int:
    return (t << 1) if t >= 0 else ((-t) << 1) - 1


def _zigzag_decode(z: int) -> int:
    return -((z + 1) >> 1) if (z & 1) else (z >> 1)


def _select_ceexp_codec(algorithm: str, terms: Sequence[int]) -> str:
    canonical = _ALGORITHM_ALIASES.get(algorithm, algorithm)
    if canonical == "luroth" and all(t >= 2 for t in terms):
        return "elias_gamma_luroth"
    # islice, not terms[1:]: a slice of a tuple copies it (76 MiB at 10**7 terms).
    if canonical == "continued_fraction" and all(t >= 1 for t in itertools.islice(terms, 1, None)):
        return "elias_gamma_cf"
    return "varlen_zigzag"


def _encode_elias_gamma_stream(values: Sequence[int]) -> bytes:
    """Encode strictly positive integers with universal Elias-gamma (MSB-first, zero-padded)."""
    out = bytearray()
    acc = 0
    nbits = 0
    for v in values:
        if v <= 0:
            raise ValueError(f"Elias-gamma requires strictly positive integers, got {v!r}")
        bit_len = v.bit_length()
        code_len = (bit_len << 1) - 1
        acc = (acc << code_len) | v
        nbits += code_len
        if nbits >= 64:
            full_bytes = nbits >> 3
            shift = nbits & 7
            out.extend((acc >> shift).to_bytes(full_bytes, "big"))
            acc &= (1 << shift) - 1
            nbits = shift
    if nbits > 0:
        full_bytes = (nbits + 7) >> 3
        pad = (full_bytes << 3) - nbits
        out.extend((acc << pad).to_bytes(full_bytes, "big"))
    return bytes(out)


@functools.lru_cache(maxsize=1)
def _elias_gamma_table12() -> tuple[tuple[int, tuple[int, ...]], ...]:
    """Build 4,096-entry 12-bit prefix table for fast pure-stdlib Elias-gamma decoding."""
    table: list[tuple[int, tuple[int, ...]]] = []
    for v in range(4096):
        bits = f"{v:012b}"
        i = 0
        vals: list[int] = []
        while i < 12:
            k = bits.find("1", i)
            if k < 0:
                break
            end = 2 * k - i + 1
            if end > 12:
                break
            vals.append(int(bits[k:end], 2))
            i = end
        table.append((i, tuple(vals)))
    return tuple(table)


def _decode_elias_gamma_stream_reference(body: bytes | memoryview, count: int) -> list[int]:
    """Bit-by-bit reference Elias-gamma decoder (retained for differential testing)."""
    out: list[int] = []
    nbytes = len(body)
    byte_idx = 0
    bit_idx = 0

    def _read_bit() -> int:
        nonlocal byte_idx, bit_idx
        if byte_idx >= nbytes:
            raise ValueError("truncated .ceexp bitstream")
        bit = (body[byte_idx] >> (7 - bit_idx)) & 1
        bit_idx += 1
        if bit_idx == 8:
            bit_idx = 0
            byte_idx += 1
        return bit

    for _ in range(count):
        zeros = 0
        while _read_bit() == 0:
            zeros += 1
        val = 1
        for _ in range(zeros):
            val = (val << 1) | _read_bit()
        out.append(val)

    if bit_idx != 0:
        while bit_idx != 0:
            if _read_bit() != 0:
                raise ValueError("non-zero trailing padding bits in .ceexp bitstream")
    if byte_idx != nbytes:
        raise ValueError("trailing unconsumed bytes in .ceexp bitstream")
    return out


def _decode_elias_gamma_stream(body: bytes | memoryview, count: int) -> list[int]:
    """Decode ``count`` strictly positive integers from an MSB-first Elias-gamma bitstream.

    Uses a 4,096-entry 12-bit prefix lookup table (pure ``stdlib``) with an exact fallback
    for long codes (>12 bits) and stream tail, preserving exact error checks for truncation,
    non-zero trailing padding bits, and unconsumed bytes.
    """
    raw = bytes(body)
    n_bits = len(raw) * 8
    padded = raw + b"\x00\x00"
    table = _elias_gamma_table12()
    out: list[int] = []
    p = 0
    while len(out) < count:
        if n_bits - p >= 12:
            i = p >> 3
            w = ((padded[i] << 16 | padded[i + 1] << 8 | padded[i + 2]) >> (12 - (p & 7))) & 4095
            used, values = table[w]
            if used and len(out) + len(values) <= count:
                out.extend(values)
                p += used
                continue
        q = p
        while p < n_bits and ((padded[p >> 3] >> (7 - (p & 7))) & 1) == 0:
            p += 1
        if p >= n_bits:
            raise ValueError("truncated .ceexp bitstream")
        end = 2 * p - q + 1
        if end > n_bits:
            raise ValueError("truncated .ceexp bitstream")
        word = int.from_bytes(padded[p >> 3 : (end + 7) >> 3], "big") >> (-end & 7)
        out.append(word & ((1 << (end - p)) - 1))
        p = end

    if p & 7:
        rem = 8 - (p & 7)
        if padded[p >> 3] & ((1 << rem) - 1):
            raise ValueError("non-zero trailing padding bits in .ceexp bitstream")
        p += rem
    if p != n_bits:
        raise ValueError("trailing unconsumed bytes in .ceexp bitstream")
    return out


def _encode_varlen_zigzag(terms: Sequence[int]) -> bytes:
    """Encode arbitrary signed integers with byte-aligned variable-length ZigZag."""
    out = bytearray()
    for t in terms:
        z = _zigzag_encode(t)
        if z < 240:
            out.append(z)
            continue
        raw = z.to_bytes((z.bit_length() + 7) >> 3, "little")
        n = len(raw)
        if n <= 15:
            out.append(239 + n)
        else:
            out.append(255)
            rem = n
            while True:
                b = rem & 0x7F
                rem >>= 7
                if rem:
                    out.append(b | 0x80)
                else:
                    out.append(b)
                    break
        out.extend(raw)
    return bytes(out)


def _decode_varlen_zigzag(body: bytes | memoryview, count: int) -> list[int]:
    """Decode ``count`` arbitrary signed integers from a ``varlen_zigzag`` payload."""
    out: list[int] = []
    pos = 0
    nbytes = len(body)
    for _ in range(count):
        if pos >= nbytes:
            raise ValueError("truncated varlen_zigzag payload")
        tag = body[pos]
        pos += 1
        if tag < 240:
            z = tag
        else:
            if tag < 255:
                length = tag - 239
            else:
                length = 0
                shift = 0
                while True:
                    if pos >= nbytes:
                        raise ValueError("truncated LEB128 length in varlen_zigzag payload")
                    b = body[pos]
                    pos += 1
                    if shift > 0 and b == 0:
                        raise ValueError("non-canonical LEB128 length in varlen_zigzag payload")
                    length |= (b & 0x7F) << shift
                    if (b & 0x80) == 0:
                        break
                    shift += 7
                if length < 16:
                    raise ValueError("non-canonical LEB128 length (< 16) in varlen_zigzag payload")
            if pos + length > nbytes:
                raise ValueError("truncated integer payload in varlen_zigzag body")
            chunk = body[pos : pos + length]
            if chunk[-1] == 0:
                raise ValueError("non-canonical leading zero byte in varlen_zigzag payload")
            z = int.from_bytes(chunk, "little")
            if length == 1 and z < 240:
                raise ValueError("non-canonical 1-byte varlen_zigzag encoding for value < 240")
            pos += length
        out.append(_zigzag_decode(z))
    if pos != nbytes:
        raise ValueError("trailing unconsumed bytes in varlen_zigzag payload")
    return out


# The Rust bridge of ceexp-core (contract version 17) encodes and decodes the terms of a
# .ceexp v3 body: encode_ceexp_terms reads a tuple or list of exact ints, and
# decode_ceexp_terms returns the list, decoded with the GIL released (docs/native/contract.md,
# version 13). They give the bytes and the terms of the Python code below, which runs when
# the bridge refuses: a term that is not exactly an int (encode_ceexp_terms returns None),
# a malformed body or an unknown codec (both raise, and the Python code raises its own error).


def _encode_ceexp_terms(terms: Sequence[int], codec: str) -> bytes:
    if type(terms) in (tuple, list):
        encoded: bytes | None = _backend.call_native("encode_ceexp_terms", terms, codec)
        if encoded is not None:
            return encoded
    if codec == "elias_gamma_luroth":
        vals: list[int] = []
        for t in terms:
            if t < 2:
                raise ValueError(f"elias_gamma_luroth requires all terms >= 2, got {t!r}")
            vals.append(t - 1)
        return _encode_elias_gamma_stream(vals)
    if codec == "elias_gamma_cf":
        vals = []
        for idx, t in enumerate(terms):
            if idx == 0:
                vals.append(_zigzag_encode(t) + 1)
            else:
                if t < 1:
                    raise ValueError(f"elias_gamma_cf requires terms[1:] >= 1, got {t!r}")
                vals.append(t)
        return _encode_elias_gamma_stream(vals)
    if codec == "varlen_zigzag":
        return _encode_varlen_zigzag(terms)
    valid = ", ".join(CEEXP_CODECS)
    raise ValueError(f"unknown .ceexp v3 codec {codec!r}; expected one of: {valid}")


def _encode_ceexp_body(
    terms: Sequence[int],
    codec: str,
    block_size: int | None,
    encode: Callable[[Sequence[int], str], bytes],
    bounds: Sequence[tuple[Any, Any]] | None = None,
) -> tuple[bytes, dict[str, Any] | None]:
    """The body of a ``.ceexp`` v3 container for ``terms`` in ``codec``, and its checkpoints
    when ``block_size`` is given (B3.2, #357): ``encode`` writes the body, or each block.
    ``bounds``, when given, holds the least and greatest term of each block (#437)."""
    if block_size is None:
        return encode(terms, codec), None
    body_parts = bytearray()
    blocks_meta: list[dict[str, Any]] = []
    block_digests: list[str] = []
    total = len(terms)
    for index, start in enumerate(range(0, total, block_size)):
        chunk = terms[start : start + block_size]
        encoded = encode(chunk, codec)
        offset = len(body_parts)
        body_parts.extend(encoded)
        if bounds is None:
            min_str = _canonical_int_str(min(chunk))
            max_str = _canonical_int_str(max(chunk))
        else:
            min_str = _canonical_int_str(bounds[index][0])
            max_str = _canonical_int_str(bounds[index][1])
        digest = _hash_block_bytes(
            encoded,
            start_index=start,
            term_count=len(chunk),
            min_term=min_str,
            max_term=max_str,
        )
        block_digests.append(digest)
        blocks_meta.append(
            {
                "offset": offset,
                "length": len(encoded),
                "start_index": start,
                "term_count": len(chunk),
                "min_term": min_str,
                "max_term": max_str,
                "sha256": digest,
            }
        )
    checkpoints: dict[str, Any] = {
        "block_size": block_size,
        "merkle_root_sha256": _compute_merkle_root(block_digests),
        "blocks": blocks_meta,
    }
    return bytes(body_parts), checkpoints


class _OutsideCodecDomain(ValueError):
    """A term that the bridge refused for the domain of the codec (#437). The bridge reads
    the terms in order and stops with None at the first one that is not exactly an ``int``,
    so every term before it is an exact ``int``."""


def _encode_ceexp_terms_or_refuse(terms: Sequence[int], codec: str) -> bytes:
    """``_encode_ceexp_terms``, except that terms the bridge refuses raise ``ValueError``
    instead of being encoded again in Python: ``_OutsideCodecDomain`` for a term outside the
    domain of the codec, the only ``ValueError`` of the bridge for a known codec."""
    kernel = getattr(_backend.native(), "encode_ceexp_terms", None)
    if type(terms) in (tuple, list) and kernel is not None:
        try:
            encoded: bytes | None = kernel(terms, codec)
        except ValueError as exc:
            raise _OutsideCodecDomain(str(exc)) from None
        except _backend.NATIVE_ERRORS:
            encoded = None
        if encoded is None:
            raise ValueError(f"the bridge refused these terms in {codec}")
        return encoded
    return _encode_ceexp_terms(terms, codec)


# The codec that _select_ceexp_codec chooses for these expansions when every term lies in its domain.
_ELIAS_GAMMA_CODECS = {"luroth": "elias_gamma_luroth", "continued_fraction": "elias_gamma_cf"}


def _ceexp_block_bounds(terms: Sequence[int], block_size: int) -> list[tuple[Any, Any]]:
    """The least and greatest term of each block of ``terms``, as the checkpoints record them."""
    bounds = []
    for start in range(0, len(terms), block_size):
        chunk = terms[start : start + block_size]
        bounds.append((min(chunk), max(chunk)))
    return bounds


def _elias_gamma_domain_holds(
    codec: str, terms: Sequence[int], block_size: int, bounds: Sequence[tuple[Any, Any]]
) -> bool:
    """The predicate that ``_select_ceexp_codec`` scans for, from the least term of each
    block: every term at least 2 for ``elias_gamma_luroth``, and every term after the first at
    least 1 for ``elias_gamma_cf``, whose first block is checked without its first term."""
    if codec == "elias_gamma_luroth":
        return all(least >= 2 for least, _ in bounds)
    head = terms[1:block_size]
    return (not head or min(head) >= 1) and all(least >= 1 for least, _ in bounds[1:])


def _choose_and_encode_ceexp_body(
    algorithm: str, terms: Sequence[int], block_size: int | None
) -> tuple[str, bytes, dict[str, Any] | None]:
    """The codec that ``_select_ceexp_codec`` chooses for ``terms``, with their body and
    checkpoints in it, the work of ``to_ceexp`` without a codec (#437).

    The terms of a Lüroth or continued-fraction expansion are encoded in its Elias-gamma
    codec without the scan of ``_select_ceexp_codec``:
    - A flat body is encoded at once. The encoders, in Python and in the bridge, check every
      term against the predicate of the scan before they write it, so when they write every
      term the scan would have chosen that codec, and the bytes are the same.
    - In blocks, the least and greatest term of each block, which its entry records anyway,
      are computed first and checked against the predicate (an ``elias_gamma_cf`` block writes
      its first term without the check). A term outside the domain then costs no block.
    When the bridge refuses a term for the domain, every term before it is an exact ``int``,
    so the scan would stop at the first term outside the domain without an error and choose
    ``varlen_zigzag``, in which the terms are encoded. After any other error of the attempt,
    the codec is chosen and the terms are encoded as in 4.1.0, which give its bytes or its
    error; the bounds of the blocks, once computed, are not computed again.
    """
    elias = _ELIAS_GAMMA_CODECS.get(_ALGORITHM_ALIASES.get(algorithm, algorithm))
    codec: str | None = None
    bounds: list[tuple[Any, Any]] | None = None
    if elias is not None:
        try:
            if block_size is None:
                in_domain = True
            else:
                bounds = _ceexp_block_bounds(terms, block_size)
                in_domain = _elias_gamma_domain_holds(elias, terms, block_size, bounds)
            if in_domain:
                body, checkpoints = _encode_ceexp_body(
                    terms, elias, block_size, _encode_ceexp_terms_or_refuse, bounds
                )
                return elias, body, checkpoints
        except _OutsideCodecDomain:
            codec = "varlen_zigzag"
        except Exception:  # the path of 4.1.0 below decides, with its bytes or its error
            pass
    if codec is None:
        codec = _select_ceexp_codec(algorithm, terms)
    body, checkpoints = _encode_ceexp_body(terms, codec, block_size, _encode_ceexp_terms, bounds)
    return codec, body, checkpoints


def _decode_ceexp_terms(body: bytes | memoryview, count: int, codec: str) -> list[int]:
    if _backend.native() is not None:
        payload = body if type(body) is bytes else bytes(body)
        decoded: list[int] | None = _backend.call_native("decode_ceexp_terms", payload, count, codec)
        if decoded is not None:
            return decoded
    if codec == "elias_gamma_luroth":
        return [v + 1 for v in _decode_elias_gamma_stream(body, count)]
    if codec == "elias_gamma_cf":
        raw = _decode_elias_gamma_stream(body, count)
        if raw:
            raw[0] = _zigzag_decode(raw[0] - 1)
        return raw
    if codec == "varlen_zigzag":
        return _decode_varlen_zigzag(body, count)
    valid = ", ".join(CEEXP_CODECS)
    raise ValueError(f"unknown .ceexp v3 codec {codec!r}; expected one of: {valid}")


def _decimal_endpoints(digits: str) -> tuple[str, str, str]:
    """``(lo_num, hi_num, den)`` of the checked decimal digits ``digits``: the digits without
    their leading zeros, their decimal successor, and a one followed by a zero per digit, so
    ``"000999"`` gives ``("999", "1000", "1000000")``. No integer is converted."""
    if not digits:
        return ("0", "1", "1")
    return (digits.lstrip("0") or "0", _increment_decimal_str(digits), "1" + "0" * len(digits))


def _canonical_decimal_endpoints(digits: str) -> tuple[str, str, str]:
    """Reconstruct canonical ``(lo_num, hi_num, den)`` from a base-10 prefix string."""
    _validate_decimal_digits(digits)
    return _decimal_endpoints(digits)


@dataclass(frozen=True)
class BlockVerification:
    """Result of random-access Merkle block verification on a checkpointed ``.ceexp`` v3 container."""

    ok: bool
    block_index: int
    start_index: int
    term_count: int
    block_sha256: str
    merkle_root_sha256: str
    terms: tuple[int, ...] = ()
    detail: str = ""

    def __bool__(self) -> bool:
        return self.ok


def _hash_block_bytes(
    block_bytes: bytes | memoryview,
    *,
    start_index: int,
    term_count: int,
    min_term: str,
    max_term: str,
) -> str:
    """Bind block payload AND its mathematical position/statistics into the leaf digest."""
    meta = f"{start_index}:{term_count}:{min_term}:{max_term}:".encode("ascii")
    h = hashlib.sha256(b"ceexp:block:v3:")
    h.update(meta)
    h.update(block_bytes)
    return h.hexdigest()


def _compute_merkle_root(block_hex_digests: Sequence[str]) -> str:
    """Domain-separated binary SHA-256 Merkle root (0x00/0x01; last node duplicated on odd levels)."""
    if not block_hex_digests:
        return hashlib.sha256(b"ceexp:merkle:empty:v3").hexdigest()
    level = [hashlib.sha256(b"\x00" + bytes.fromhex(d)).digest() for d in block_hex_digests]
    while len(level) > 1:
        next_level: list[bytes] = []
        n = len(level)
        for i in range(0, n, 2):
            left = level[i]
            right = level[i + 1] if i + 1 < n else left
            next_level.append(hashlib.sha256(b"\x01" + left + right).digest())
        level = next_level
    return level[0].hex()


# Fixed-size fields of a `.ceexp` v3 container around its header (ADR-0014, Wire layout):
# magic (8 bytes) and header length (4) before it; interval and body lengths (8 each), the
# SHA-256 of the interval section (32) and the SHA-256 of the envelope (32) after it.
_SHA256_SIZE = 32
_CEEXP_FIXED_SIZE = 12 + 16 + 2 * _SHA256_SIZE

# The keys of a `.ceexp` v3 header: every one of these, and `checkpoints` when the body
# is checkpointed (B3.2). The interval travels in the interval section.
_CEEXP_HEADER_FIELDS = frozenset(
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


# The keys of `header["checkpoints"]` and of each of its block entries (B3.2).
_CHECKPOINT_FIELDS = frozenset({"block_size", "merkle_root_sha256", "blocks"})
_CHECKPOINT_BLOCK_FIELDS = frozenset(
    {"offset", "length", "start_index", "term_count", "min_term", "max_term", "sha256"}
)


def _envelope_sha256(envelope: bytes | memoryview) -> bytes:
    """Domain-separated SHA-256 of the envelope of a ``.ceexp`` v3 container (ADR-0014).

    The envelope is every byte before this digest: magic, header length, header JSON,
    interval and body lengths, and the SHA-256 of the interval section. The interval
    section is covered by that digest and the body by ``terms_sha256`` (and, when
    checkpointed, by the block digests under ``merkle_root_sha256``), so no bit of a
    container can change without one of these digests disagreeing, including the provenance fields
    ``ceexp_version`` and ``engine`` that ``interval_sha256`` does not cover.
    """
    h = hashlib.sha256(b"ceexp:envelope:v3:")
    h.update(envelope)
    return h.digest()


def _interval_section_sha256(section: bytes | memoryview) -> bytes:
    """Domain-separated SHA-256 of the interval section of a ``.ceexp`` v3 container."""
    h = hashlib.sha256(b"ceexp:interval-section:v3:")
    h.update(section)
    return h.digest()


# Flags of the interval section (ADR-0014, Interval section). Without
# _INTERVAL_ENDPOINTS, exactly one of the two digit fields is present, and the endpoints
# are its canonical interval, as certify_expansion writes them.
_INTERVAL_DIGITS = 0x01
_INTERVAL_BASE_DIGITS = 0x02
_INTERVAL_ENDPOINTS = 0x04
_INTERVAL_FLAGS = _INTERVAL_DIGITS | _INTERVAL_BASE_DIGITS | _INTERVAL_ENDPOINTS

_CANONICAL_INT_RE = re.compile(r"\A-?(?:0|[1-9][0-9]*)\Z")


def _is_canonical_int_str(value: Any) -> bool:
    """Whether ``value`` is the decimal string ``str(n)`` of some integer ``n``."""
    return isinstance(value, str) and _CANONICAL_INT_RE.fullmatch(value) is not None and value != "-0"


def _object_without_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    """JSON object hook of the ``.ceexp`` v3 header: a key may appear only once.

    ``json.loads`` keeps the last of two equal keys and other parsers may keep the first,
    so a header with a duplicate key could mean two things.
    """
    obj = dict(pairs)
    if len(obj) != len(pairs):
        seen: set[str] = set()
        for key, _ in pairs:
            if key in seen:
                raise ValueError(f"duplicate key in .ceexp v3 header: {key!r}")
            seen.add(key)
    return obj


# ASCII decimal digits to their values and back, for base-10 digit tuples.
_DIGIT_CHARS = bytes.maketrans(bytes(range(10)), b"0123456789")
_DIGIT_VALUES = bytes.maketrans(b"0123456789", bytes(range(10)))


def _uleb128(value: int) -> bytes:
    out = bytearray()
    while True:
        byte = value & 0x7F
        value >>= 7
        if value:
            out.append(byte | 0x80)
        else:
            out.append(byte)
            return bytes(out)


def _read_uleb128(section: memoryview, pos: int) -> tuple[int, int]:
    """The canonical unsigned LEB128 integer below ``2**64`` at ``pos``, and the position after it."""
    value = 0
    shift = 0
    while True:
        if pos >= len(section):
            raise ValueError("truncated .ceexp v3 interval section")
        byte = section[pos]
        pos += 1
        if shift and byte == 0:
            raise ValueError("non-canonical LEB128 count in .ceexp v3 interval section")
        value |= (byte & 0x7F) << shift
        if not byte & 0x80:
            break
        shift += 7
        if shift > 63:
            raise ValueError("LEB128 count overflow in .ceexp v3 interval section")
    if value >> 64:
        raise ValueError("LEB128 count overflow in .ceexp v3 interval section")
    return value, pos


@functools.lru_cache(maxsize=64)
def _digit_groups(base: int) -> tuple[int, int, int]:
    """``(g, base**g, width)`` of the digit runs in ``base`` (ADR-0014, Interval section).

    A run stores its digits in groups of ``g``: the most digits whose values fit in 64
    bits (19 in base 10, 64 in base 2), and at least 1. A full group is the big-endian
    integer of its digits in ``width`` bytes, below ``base**g``.
    """
    g = 1
    power = base
    while power * base <= 1 << 64:
        power *= base
        g += 1
    return g, power, ((power - 1).bit_length() + 7) >> 3


def _group_width(base: int, count: int) -> int:
    """Bytes of a group of ``count`` digits in ``base``: those of ``base**count - 1``."""
    largest: int = base**count - 1
    return (largest.bit_length() + 7) >> 3


def _digit_run_size(base: int, count: int) -> int:
    """Bytes of a run of ``count`` digits in ``base``: full groups, then the last digits."""
    g, _, width = _digit_groups(base)
    full, rest = divmod(count, g)
    return full * width + (_group_width(base, rest) if rest else 0)


def _encode_decimal_run(digits: str) -> bytes:
    """Digit run of the ASCII decimal digits ``digits``: groups of 19 in 8 bytes each."""
    full, rest = divmod(len(digits), 19)
    run = struct.pack(f">{full}Q", *[int(digits[i : i + 19]) for i in range(0, 19 * full, 19)])
    if rest:
        run += int(digits[19 * full :]).to_bytes(_group_width(10, rest), "big")
    return run


def _decode_decimal_run(run: memoryview, count: int) -> str:
    """The ``count`` ASCII decimal digits of a digit run; a group of k digits must be below ``10**k``."""
    full, rest = divmod(count, 19)
    values = struct.unpack_from(f">{full}Q", run)
    if full and max(values) >= 10**19:
        raise ValueError("invalid digit group in .ceexp v3 interval section")
    text = ("%019d" * full) % values  # one formatting call: 3x faster than a join
    if rest:
        value = int.from_bytes(run[8 * full :], "big")
        if value >= 10**rest:
            raise ValueError("invalid digit group in .ceexp v3 interval section")
        text += f"{value:0{rest}d}"
    return text


def _encode_digit_run(digits: Sequence[int], base: int) -> bytes:
    """Digit run of ``digits`` (each in ``[0, base)``) in ``base``."""
    if base == 10:
        return _encode_decimal_run(bytes(digits).translate(_DIGIT_CHARS).decode("ascii"))
    g, _, width = _digit_groups(base)
    full, rest = divmod(len(digits), g)
    out = bytearray()
    for k, start in enumerate(range(0, len(digits), g)):
        value = 0
        for d in digits[start : start + g]:
            value = value * base + d
        out += value.to_bytes(width if k < full else _group_width(base, rest), "big")
    return bytes(out)


def _decode_digit_run(run: memoryview, count: int, base: int) -> tuple[int, ...]:
    """The ``count`` digits of a digit run in ``base``; a group of k digits must be below ``base**k``."""
    if base == 10:
        return tuple(_decode_decimal_run(run, count).encode("ascii").translate(_DIGIT_VALUES))
    g, power, width = _digit_groups(base)
    full, rest = divmod(count, g)
    out: list[int] = []
    pos = 0
    for k in range(full + (1 if rest else 0)):
        size, bound, w = (g, power, width) if k < full else (rest, base**rest, _group_width(base, rest))
        value = int.from_bytes(run[pos : pos + w], "big")
        pos += w
        if value >= bound:
            raise ValueError("invalid digit group in .ceexp v3 interval section")
        group = [0] * size
        for j in range(size - 1, -1, -1):
            value, group[j] = divmod(value, base)
        out += group
    return tuple(out)


def _canonical_base_endpoints(base_digits: Sequence[int], base: int) -> tuple[str, str, str]:
    """``(lo_num, hi_num, den)`` of ``[v / base**n, (v + 1) / base**n]`` for the ``n`` digits
    ``base_digits`` of value ``v``, as ``certify_expansion`` writes them.

    The digits must already be checked to be ints in ``[0, base)``. In base 10 the endpoints
    come from their text, with no integer conversion; in the other bases ``v`` and
    ``base**n`` are converted to decimal once each, and ``hi_num`` is the decimal successor of
    the text of ``v``. Creation, verification and the ``.ceexp`` v3 interval section share it.
    """
    if not base_digits:
        return ("0", "1", "1")
    if base == 10:
        return _decimal_endpoints(bytes(base_digits).translate(_DIGIT_CHARS).decode("ascii"))
    lo_num = _canonical_int_str(_int_from_checked_base_digits(base_digits, base))
    return (lo_num, _increment_decimal_str(lo_num), _canonical_int_str(base ** len(base_digits)))


def _encode_endpoint(value: str, field: str) -> bytes:
    """Sign byte, digit count and decimal digit run of the canonical integer string ``value``."""
    if not _is_canonical_int_str(value):
        raise ValueError(
            f"{field} must be a canonical decimal integer string to be written to .ceexp v3, "
            f"got {str(value)[:32]!r}"
        )
    magnitude = value.removeprefix("-")
    return bytes([value != magnitude]) + _uleb128(len(magnitude)) + _encode_decimal_run(magnitude)


def _take_digit_run(section: memoryview, pos: int, base: int, count: int) -> tuple[memoryview, int]:
    """The bytes of a run of ``count`` digits in ``base`` at ``pos``, and the position after it."""
    end = pos + _digit_run_size(base, count)
    if end > len(section):
        raise ValueError("truncated .ceexp v3 interval section")
    return section[pos:end], end


def _decode_endpoint(section: memoryview, pos: int) -> tuple[str, int]:
    """The canonical integer string of the endpoint at ``pos``, and the position after it."""
    if pos >= len(section):
        raise ValueError("truncated .ceexp v3 interval section")
    negative = section[pos]
    if negative > 1:
        raise ValueError(f"invalid endpoint sign byte in .ceexp v3 interval section: {negative}")
    count, pos = _read_uleb128(section, pos + 1)
    if count == 0:
        raise ValueError("empty endpoint in .ceexp v3 interval section")
    run, pos = _take_digit_run(section, pos, 10, count)
    magnitude = _decode_decimal_run(run, count)
    if (count > 1 and magnitude[0] == "0") or (negative and magnitude == "0"):
        raise ValueError("non-canonical endpoint in .ceexp v3 interval section")
    return ("-" + magnitude if negative else magnitude), pos


def _encode_interval_section(cert: ExpansionCertificate, *, derive: bool = True) -> bytes:
    """The interval section of ``cert`` (ADR-0014, Interval section).

    When ``derive`` is true and ``digits`` (in base 10) or ``base_digits`` generates the
    endpoints as ``certify_expansion`` writes them, only that field is written. Otherwise
    the endpoints are written, after whichever digit fields the certificate carries.
    """
    base, digits, base_digits = cert.base, cert.digits, cert.base_digits
    if isinstance(base, bool) or not isinstance(base, int) or base < 2:
        raise ValueError(f"base must be an int >= 2, got {base!r}")
    if digits is not None:
        _validate_decimal_digits(digits)
    if base_digits is not None and not _plain_digits_below(base_digits, base):
        for d in base_digits:
            if isinstance(d, bool) or not isinstance(d, int) or not 0 <= d < base:
                raise ValueError(f"base_digits entry {d!r} out of range for base {base}")
    endpoints = (cert.lo_num, cert.hi_num, cert.den)
    if derive and base_digits is None and digits is not None and base == 10 and (
        _canonical_decimal_endpoints(digits) == endpoints
    ):
        flags = _INTERVAL_DIGITS
    elif derive and digits is None and base_digits is not None and (
        _canonical_base_endpoints(base_digits, base) == endpoints
    ):
        flags = _INTERVAL_BASE_DIGITS
    else:
        flags = _INTERVAL_ENDPOINTS
        flags |= _INTERVAL_DIGITS if digits is not None else 0
        flags |= _INTERVAL_BASE_DIGITS if base_digits is not None else 0
    parts = [bytes([flags])]
    if digits is not None and flags & _INTERVAL_DIGITS:
        parts += (_uleb128(len(digits)), _encode_decimal_run(digits))
    if base_digits is not None and flags & _INTERVAL_BASE_DIGITS:
        parts += (_uleb128(len(base_digits)), _encode_digit_run(base_digits, base))
    if flags & _INTERVAL_ENDPOINTS:
        parts += [_encode_endpoint(v, f) for f, v in zip(("lo_num", "hi_num", "den"), endpoints)]
    return b"".join(parts)


def _decode_interval_section(
    section: memoryview, base: Any
) -> tuple[str | None, tuple[int, ...] | None, str, str, str]:
    """``(digits, base_digits, lo_num, hi_num, den)`` of an interval section.

    Every byte is checked: the flags, canonical LEB128 counts, every digit group below
    ``base**k`` (so no padding bit may be set), canonical endpoints, and no trailing byte.
    """
    if isinstance(base, bool) or not isinstance(base, int) or base < 2:
        raise ValueError(f"invalid .ceexp v3 base: {base!r}")
    if not section:
        raise ValueError("truncated .ceexp v3 interval section")
    flags = section[0]
    explicit = bool(flags & _INTERVAL_ENDPOINTS)
    has_digits = bool(flags & _INTERVAL_DIGITS)
    has_base_digits = bool(flags & _INTERVAL_BASE_DIGITS)
    if flags & ~_INTERVAL_FLAGS or (
        not explicit and (has_digits == has_base_digits or (has_digits and base != 10))
    ):
        raise ValueError(f"invalid .ceexp v3 interval section flags: {flags:#04x}")
    pos = 1
    digits: str | None = None
    base_digits: tuple[int, ...] | None = None
    if has_digits:
        count, pos = _read_uleb128(section, pos)
        run, pos = _take_digit_run(section, pos, 10, count)
        digits = _decode_decimal_run(run, count)
    if has_base_digits:
        count, pos = _read_uleb128(section, pos)
        run, pos = _take_digit_run(section, pos, base, count)
        base_digits = _decode_digit_run(run, count, base)
    if explicit:
        lo_num, pos = _decode_endpoint(section, pos)
        hi_num, pos = _decode_endpoint(section, pos)
        den, pos = _decode_endpoint(section, pos)
    elif digits is not None:
        lo_num, hi_num, den = _canonical_decimal_endpoints(digits)
    elif base_digits is not None:
        lo_num, hi_num, den = _canonical_base_endpoints(base_digits, base)
    else:  # excluded by the check of the flags above
        raise ValueError(f"invalid .ceexp v3 interval section flags: {flags:#04x}")
    if pos != len(section):
        raise ValueError("trailing bytes in .ceexp v3 interval section")
    return digits, base_digits, lo_num, hi_num, den


def _ceexp_container_parts(
    cert: ExpansionCertificate,
    *,
    codec: str,
    term_count: int,
    terms_sha256: str,
    checkpoints: dict[str, Any] | None,
    body: bytes | bytearray,
    section: bytes | None = None,
) -> tuple[bytes, bytes, bytes | bytearray]:
    """The ``.ceexp`` v3 container of the fields of ``cert`` other than its terms, around
    ``body``, the terms in ``codec`` (ADR-0014, Wire layout), in three parts: the envelope
    with its SHA-256, the interval section and ``body``. ``to_ceexp`` and ``CeexpBlockWriter``
    both write through it (#438). The interval section is encoded from ``cert`` unless it is
    given."""
    header: dict[str, Any] = {
        "schema_version": BINARY_SCHEMA_VERSION,
        "certificate_schema_version": cert.schema_version,
        "codec": codec,
        "term_count": term_count,
        "algorithm": cert.algorithm,
        "base": cert.base,
        "max_terms": cert.max_terms,
        "guard": cert.guard,
        "terms_sha256": terms_sha256,
        "interval_sha256": cert.interval_sha256,
        "ceexp_version": cert.ceexp_version,
        "engine": cert.engine,
        "guarantee_level": cert.guarantee_level,
    }
    if checkpoints is not None:
        header["checkpoints"] = checkpoints
    header_bytes = json.dumps(header, sort_keys=True, separators=(",", ":")).encode("utf-8")
    if section is None:
        section = _encode_interval_section(cert)
    envelope = (
        CEEXP_MAGIC
        + struct.pack(">I", len(header_bytes))
        + header_bytes
        + struct.pack(">QQ", len(section), len(body))
        + _interval_section_sha256(section)
    )
    return envelope + _envelope_sha256(envelope), section, body


def to_ceexp(
    cert: ExpansionCertificate,
    *,
    codec: str | None = None,
    block_size: int | None = None,
) -> bytes:
    """Serialize an ``ExpansionCertificate`` to the binary ``.ceexp`` v3 format (ADR-0014).

    Uses pure-stdlib zero-dependency entropic coding (Elias-gamma for Lüroth/CF,
    byte-aligned variable-length ZigZag for Engel/Pierce/Greedy/custom) and preserves
    the exact ``terms_sha256`` and ``interval_sha256`` digests of JSON ``schema_version = 2``.

    The interval (``digits``, ``base_digits``, ``lo_num``, ``hi_num``, ``den``) is written
    to a compact binary interval section after the header, which keeps the header near
    0.4 KB plus 0.19 KB per checkpoint block: when ``digits`` (in base 10) or ``base_digits``
    generates the endpoints, only those digits are written, 19 decimal digits in 8 bytes,
    and the endpoints are reconstructed on decode before verifying ``interval_sha256``.

    When ``block_size`` is a positive integer, the body is partitioned into independently
    encoded blocks with position-bound SHA-256 digests, exact min/max statistics, and a
    domain-separated ``merkle_root_sha256`` stored in ``header["checkpoints"]`` (B3.2, #357).

    The envelope (magic, header length, header JSON, section lengths and the SHA-256 of
    the interval section) ends with its own domain-separated SHA-256, which every reader
    checks before it parses the header. ``from_ceexp`` rejects a container with any bit
    changed (G-E3). ``CeexpReader`` and ``verify_ceexp_block`` reject a changed envelope
    and report a changed block as failed when it is verified; they never read the
    interval section.
    """
    if block_size is not None and (
        isinstance(block_size, bool) or not isinstance(block_size, int) or block_size <= 0
    ):
        raise ValueError(f"block_size must be a positive int or None, got {block_size!r}")

    if codec is None:
        chosen_codec, body, checkpoints = _choose_and_encode_ceexp_body(
            cert.algorithm, cert.terms, block_size
        )
    else:
        chosen_codec = codec
        body, checkpoints = _encode_ceexp_body(cert.terms, codec, block_size, _encode_ceexp_terms)

    return b"".join(
        _ceexp_container_parts(
            cert,
            codec=chosen_codec,
            term_count=len(cert.terms),
            terms_sha256=cert.terms_sha256,
            checkpoints=checkpoints,
            body=body,
        )
    )


class CeexpBlockWriter:
    """Writes a checkpointed ``.ceexp`` v3 container from terms that arrive in pieces (#438).

    ``to_ceexp(cert, block_size=...)`` needs every term in one tuple. The writer takes the
    fields of a certificate other than its terms and their digest, which every field passes
    through the checks of ``from_dict``, then the terms in any number of calls to ``write``.
    It keeps the terms of one block at a time, the encoded body, the metadata of each block
    and a running ``terms_sha256``. ``finish`` returns the container and ``finish_into``
    writes it to a binary file: for the same fields, terms, ``block_size`` and ``codec``, the
    bytes that ``to_ceexp`` writes for the certificate whose ``terms_sha256`` is that of the
    terms, so ``from_ceexp``, ``CeexpReader`` and ``scripts/verify_ceexp.py`` read it as any
    other container.

    Without ``codec`` the writer chooses as ``to_ceexp`` does: the Elias-gamma codec of a
    Lüroth or continued-fraction expansion while every term lies in its domain, and
    ``varlen_zigzag`` otherwise. When a term leaves the domain, the blocks already written are
    decoded and written again in ``varlen_zigzag``. The terms must be ``int``, not ``bool`` or
    a subclass: another term raises ``TypeError`` when its block is encoded, in ``write`` or in
    ``finish``. ``guarantee_level`` defaults as in ``from_dict``, from the algorithm, and
    ``ceexp_version`` and ``engine`` as in ``certify_expansion``. After an error, or once the
    container is written, the writer is closed and every call raises ``ValueError``. It is not
    safe to share between threads.
    """

    def __init__(
        self,
        *,
        algorithm: str,
        lo_num: str,
        hi_num: str,
        den: str,
        base: int = 10,
        digits: str | None = None,
        base_digits: Sequence[int] | None = None,
        max_terms: int | None = None,
        guard: int | None = None,
        guarantee_level: str | None = None,
        block_size: int = 8192,
        codec: str | None = None,
        ceexp_version: str | None = None,
        engine: str | None = None,
    ) -> None:
        if isinstance(block_size, bool) or not isinstance(block_size, int) or block_size <= 0:
            raise ValueError(f"block_size must be a positive int, got {block_size!r}")
        if codec is not None and codec not in CEEXP_CODECS:
            valid = ", ".join(CEEXP_CODECS)
            raise ValueError(f"unknown .ceexp v3 codec {codec!r}; expected one of: {valid}")
        if ceexp_version is None:
            from . import __version__

            ceexp_version = __version__
        fields: dict[str, Any] = {
            "schema_version": SCHEMA_VERSION,
            "algorithm": algorithm,
            "base": base,
            "digits": digits,
            "base_digits": None if base_digits is None else list(base_digits),
            "lo_num": lo_num,
            "hi_num": hi_num,
            "den": den,
            "max_terms": max_terms,
            "guard": guard,
            "terms": [],
            "terms_sha256": _EMPTY_TERMS_SHA256,
            "interval_sha256": _EMPTY_TERMS_SHA256,
            "ceexp_version": ceexp_version,
            "engine": _active_engine() if engine is None else engine,
        }
        if guarantee_level is not None:  # without it, from_dict infers it from the algorithm
            fields["guarantee_level"] = guarantee_level
        # from_dict checks every field, and the interval section the digits and endpoints,
        # before any term arrives. interval_sha256 is computed from the checked fields.
        template = ExpansionCertificate.from_dict(fields)
        self._cert = replace(
            template,
            interval_sha256=_compute_interval_sha256(
                template.algorithm,
                template.base,
                template.lo_num,
                template.hi_num,
                template.den,
                template.max_terms,
                template.guarantee_level,
                template.guard,
            ),
        )
        self._section = _encode_interval_section(self._cert)
        self._block_size = block_size
        self._chosen = codec is None
        if codec is None:
            canonical = _ALGORITHM_ALIASES.get(self._cert.algorithm, self._cert.algorithm)
            codec = _ELIAS_GAMMA_CODECS.get(canonical, "varlen_zigzag")
        self._codec = codec
        self._pending: list[int] = []
        self._body = bytearray()
        self._blocks: list[dict[str, Any]] = []
        self._digests: list[str] = []
        self._terms_digest: _RunningDigest = hashlib.sha256(b"ceexp:terms:v1:")
        self._written = 0
        self._closed = False

    @property
    def block_size(self) -> int:
        return self._block_size

    @property
    def codec(self) -> str:
        """The codec of the blocks written so far."""
        return self._codec

    @property
    def term_count(self) -> int:
        """The terms received so far, the last block not yet encoded included."""
        return self._written + len(self._pending)

    def write(self, terms: Iterable[int]) -> None:
        """Append ``terms``, an iterable of ``int``; every block they fill is encoded at once."""
        self._check_open()
        pending = self._pending
        try:
            iterator = iter(terms)
            while True:
                pending.extend(itertools.islice(iterator, self._block_size - len(pending)))
                if len(pending) < self._block_size:
                    return
                self._write_block(tuple(pending))
                pending.clear()
        except BaseException:
            self._closed = True
            raise

    def finish(self) -> bytes:
        """Encode the last block and return the container; the writer is then closed."""
        return b"".join(self._finish())

    def finish_into(self, fp: BinaryIO) -> int:
        """Encode the last block, write the container to ``fp`` and return its length in bytes;
        the writer is then closed. The body is written as it is held, without a copy.

        Every byte is written: when ``fp.write`` takes fewer bytes than offered, as a pipe, a
        socket or a raw file may, the rest goes in the next calls. A raw stream
        (``io.RawIOBase``) that returns ``None`` would block: :class:`BlockingIOError` is raised
        with the bytes already written in ``characters_written``. A return of ``0``, or one that
        is not an ``int`` from 1 to the bytes offered, raises :class:`OSError` without a retry.
        Any other destination whose ``write`` returns ``None`` is taken to have written all it was
        given, as objects that return nothing do. After an error ``fp`` may hold part of the
        container, and the writer is closed all the same."""
        raw = isinstance(fp, io.RawIOBase)
        length = 0
        for part in self._finish():
            view = memoryview(part)
            while view:
                taken = fp.write(view)
                if taken is None:
                    if raw:
                        raise BlockingIOError(errno.EAGAIN, "the destination would block", length)
                    taken = len(view)
                elif type(taken) is not int or not 0 < taken <= len(view):
                    raise OSError(f"write() returned {taken!r} for {len(view)} bytes offered")
                length += taken
                view = view[taken:]
        return length

    def _check_open(self) -> None:
        if self._closed:
            raise ValueError("CeexpBlockWriter is closed")

    def _finish(self) -> tuple[bytes, bytes, bytes | bytearray]:
        self._check_open()
        self._closed = True
        if self._pending:
            self._write_block(tuple(self._pending))
            self._pending.clear()
        checkpoints = {
            "block_size": self._block_size,
            "merkle_root_sha256": _compute_merkle_root(self._digests),
            "blocks": self._blocks,
        }
        parts = _ceexp_container_parts(
            self._cert,
            codec=self._codec,
            term_count=self._written,
            terms_sha256=self._terms_digest.hexdigest(),
            checkpoints=checkpoints,
            body=self._body,
            section=self._section,
        )
        # The parts hold the body; a closed writer keeps none of it.
        self._body, self._blocks, self._digests = bytearray(), [], []
        return parts

    def _write_block(self, block: tuple[int, ...]) -> None:
        start = self._written
        # The scan of to_ceexp checks the first term of every block after the first, which an
        # elias_gamma_cf block writes without the check of the codec (#437).
        first = block[0]
        if self._chosen and self._codec == "elias_gamma_cf" and start and type(first) is int and first < 1:
            self._write_again_in_varlen_zigzag()
        encoded = self._encode(block)
        min_term = _canonical_int_str(min(block))
        max_term = _canonical_int_str(max(block))
        digest = _hash_block_bytes(
            encoded,
            start_index=start,
            term_count=len(block),
            min_term=min_term,
            max_term=max_term,
        )
        if start:
            self._terms_digest.update(b",")
        self._terms_digest = _update_terms_digest(self._terms_digest, block)
        self._blocks.append(
            {
                "offset": len(self._body),
                "length": len(encoded),
                "start_index": start,
                "term_count": len(block),
                "min_term": min_term,
                "max_term": max_term,
                "sha256": digest,
            }
        )
        self._digests.append(digest)
        self._body += encoded
        self._written += len(block)

    def _encode(self, block: tuple[int, ...]) -> bytes:
        # The bridge returns None for a term that is not exactly an int, a term outside the
        # domain of the codec and a term past its size limit; Python then decides.
        encoded: bytes | None = _backend.call_native("encode_ceexp_terms", block, self._codec)
        if encoded is not None:
            return encoded
        for term in block:
            if type(term) is not int:
                raise TypeError(f"CeexpBlockWriter takes int terms, got {term!r}")
        try:
            return _encode_ceexp_terms(block, self._codec)
        except ValueError:
            if not self._chosen or self._codec == "varlen_zigzag":
                raise
        self._write_again_in_varlen_zigzag()
        return _encode_ceexp_terms(block, self._codec)

    def _write_again_in_varlen_zigzag(self) -> None:
        """Decode the blocks written so far and write them again in ``varlen_zigzag``, which
        ``to_ceexp`` chooses once a term leaves the domain of the Elias-gamma codec."""
        old_codec, old_body = self._codec, memoryview(self._body)
        self._codec, self._body = "varlen_zigzag", bytearray()
        for index, meta in enumerate(self._blocks):
            piece = old_body[meta["offset"] : meta["offset"] + meta["length"]]
            terms = _decode_ceexp_terms(piece, meta["term_count"], old_codec)
            encoded = _encode_ceexp_terms(terms, self._codec)
            digest = _hash_block_bytes(
                encoded,
                start_index=meta["start_index"],
                term_count=meta["term_count"],
                min_term=meta["min_term"],
                max_term=meta["max_term"],
            )
            meta.update(offset=len(self._body), length=len(encoded), sha256=digest)
            self._digests[index] = digest
            self._body += encoded


class _CeexpEnvelope(NamedTuple):
    header: dict[str, Any]
    interval: memoryview
    interval_section_sha256: bytes
    body: memoryview
    codec: str
    term_count: int


def _parse_ceexp_envelope(payload: bytes | bytearray | memoryview) -> _CeexpEnvelope:
    """Check the envelope of a ``.ceexp`` v3 container and split it (ADR-0014, Wire layout).

    The envelope SHA-256 is checked before the header is parsed, so a header that fails
    it is never read. The interval section is returned with its declared SHA-256 but not
    checked: only ``from_ceexp`` reads it.
    """
    mv = memoryview(payload)
    if len(mv) < _CEEXP_FIXED_SIZE or bytes(mv[:8]) != CEEXP_MAGIC:
        raise ValueError("invalid .ceexp v3 magic header")
    (header_len,) = struct.unpack(">I", mv[8:12])
    header_end = 12 + header_len
    digest_start = header_end + 16 + _SHA256_SIZE
    section_start = digest_start + _SHA256_SIZE
    if section_start > len(mv):
        raise ValueError("truncated .ceexp v3 header")
    if _envelope_sha256(mv[:digest_start]) != bytes(mv[digest_start:section_start]):
        raise ValueError(".ceexp v3 envelope SHA-256 mismatch")
    header_raw = bytes(mv[12:header_end]).decode("utf-8")
    try:
        header = json.loads(
            header_raw,
            parse_constant=_reject_json_constant,
            object_pairs_hook=_object_without_duplicate_keys,
        )
    except RecursionError as exc:  # nested deeper than the parser goes: never a header
        raise ValueError(".ceexp v3 header JSON nested too deeply") from exc
    if not isinstance(header, dict):
        raise ValueError(".ceexp v3 header must be a JSON object")
    sv = header.get("schema_version")
    if type(sv) is not int or sv != BINARY_SCHEMA_VERSION:
        raise ValueError(f"unsupported .ceexp binary schema_version: {sv!r}")
    codec = header.get("codec")
    if not isinstance(codec, str) or codec not in CEEXP_CODECS:
        raise ValueError(f"unsupported .ceexp v3 codec: {codec!r}")
    term_count = header.get("term_count")
    if isinstance(term_count, bool) or not isinstance(term_count, int) or term_count < 0:
        raise ValueError(f"invalid .ceexp v3 term_count: {term_count!r}")
    fields = header.keys() - {"checkpoints"}
    if fields != _CEEXP_HEADER_FIELDS:
        raise ValueError(
            f".ceexp v3 header fields mismatch: missing {sorted(_CEEXP_HEADER_FIELDS - fields)}, "
            f"unexpected {sorted(fields - _CEEXP_HEADER_FIELDS)}"
        )
    interval_len, body_len = struct.unpack(">QQ", mv[header_end : header_end + 16])
    body_start = section_start + interval_len
    body_end = body_start + body_len
    if body_end != len(mv):
        raise ValueError(
            f".ceexp v3 body length mismatch: header declares {interval_len} + {body_len} "
            f"bytes of interval section and body, got {len(mv) - section_start}"
        )
    return _CeexpEnvelope(
        header=header,
        interval=mv[section_start:body_start],
        interval_section_sha256=bytes(mv[header_end + 16 : digest_start]),
        body=mv[body_start:body_end],
        codec=codec,
        term_count=term_count,
    )


def _require_exact_nonneg_int(val: Any, field: str) -> int:
    if isinstance(val, bool) or not isinstance(val, int) or val < 0:
        raise ValueError(f".ceexp v3 checkpoint {field} must be a non-negative int, got {val!r}")
    return val


def _require_exact_pos_int(val: Any, field: str) -> int:
    if isinstance(val, bool) or not isinstance(val, int) or val <= 0:
        raise ValueError(f".ceexp v3 checkpoint {field} must be a positive int, got {val!r}")
    return val


_SHA256_HEX_RE = re.compile(r"\A[0-9a-f]{64}\Z")


def _require_sha256_hex(val: Any, field: str) -> str:
    if not isinstance(val, str) or _SHA256_HEX_RE.fullmatch(val) is None:
        raise ValueError(
            f".ceexp v3 checkpoint {field} must be a 64-character lowercase hex SHA-256 digest"
        )
    return val


def _validate_checkpoints_structure(
    checkpoints: Any,
    body_len: int,
    term_count: int,
) -> tuple[int, tuple[dict[str, Any], ...], str, str, str | None]:
    """Validate checkpoint metadata types, digest syntax, block_size rules, contiguity, bounds, and Merkle root.

    Error classification:
    1. Invalid envelope/metadata types or malformed hex SHA-256 digests always raise ``ValueError``.
    2. Structural / contiguity / Merkle mismatches on well-formed metadata return a descriptive
       ``structure_error`` string (or mismatched ``recomputed_root``) so callers either raise
       ``ValueError`` (``CeexpReader``, ``from_ceexp``) or report ``BlockVerification(ok=False)``
       (``verify_ceexp_block``).
    """
    if not isinstance(checkpoints, dict) or not isinstance(checkpoints.get("blocks"), list):
        raise ValueError(".ceexp v3 container does not contain valid checkpoints")
    if checkpoints.keys() != _CHECKPOINT_FIELDS:
        raise ValueError(f".ceexp v3 checkpoints fields mismatch: {sorted(checkpoints)}")
    block_size = _require_exact_pos_int(checkpoints.get("block_size"), "block_size")
    raw_root = _require_sha256_hex(checkpoints.get("merkle_root_sha256"), "merkle_root_sha256")
    raw_blocks: list[Any] = checkpoints["blocks"]

    validated_blocks: list[dict[str, Any]] = []
    acc_terms = 0
    cursor = 0
    structure_error: str | None = None
    n_blocks = len(raw_blocks)
    for idx, b in enumerate(raw_blocks):
        if not isinstance(b, dict):
            raise ValueError(".ceexp v3 checkpoint block entry must be an object")
        if b.keys() != _CHECKPOINT_BLOCK_FIELDS:
            raise ValueError(f".ceexp v3 checkpoint block {idx} fields mismatch: {sorted(b)}")
        offset = _require_exact_nonneg_int(b.get("offset"), "offset")
        length = _require_exact_nonneg_int(b.get("length"), "length")
        start_index = _require_exact_nonneg_int(b.get("start_index"), "start_index")
        count = _require_exact_nonneg_int(b.get("term_count"), "term_count")
        min_term = b.get("min_term")
        max_term = b.get("max_term")
        sha256 = _require_sha256_hex(b.get("sha256"), "sha256")
        if not _is_canonical_int_str(min_term) or not _is_canonical_int_str(max_term):
            raise ValueError(
                ".ceexp v3 checkpoint min_term/max_term must be canonical decimal integer strings"
            )
        if structure_error is None:
            is_last = idx == n_blocks - 1
            if (not is_last and count != block_size) or (
                is_last and not (1 <= count <= block_size)
            ):
                structure_error = "checkpoint block_size/term_count mismatch"
            elif start_index != acc_terms:
                structure_error = "checkpoint block start_index contiguity mismatch"
            elif offset != cursor or offset + length > body_len:
                structure_error = "checkpoint block byte offset/length contiguity mismatch"
        acc_terms += count
        cursor += length
        validated_blocks.append(
            {
                "offset": offset,
                "length": length,
                "start_index": start_index,
                "term_count": count,
                "min_term": min_term,
                "max_term": max_term,
                "sha256": sha256,
            }
        )

    if structure_error is None:
        if term_count == 0 and (n_blocks != 0 or body_len != 0):
            structure_error = "empty checkpointed certificate must have zero blocks and body"
        elif acc_terms != term_count or cursor != body_len:
            structure_error = "checkpointed body length or total term_count mismatch"

    recomputed_root = _compute_merkle_root([b["sha256"] for b in validated_blocks])
    return block_size, tuple(validated_blocks), raw_root, recomputed_root, structure_error


class CeexpReader:
    """Reusable immutable reader for checkpointed ``.ceexp`` v3 containers (B3.2, #357).

    Checks the envelope SHA-256, parses the JSON header and validates exact integer
    metadata types, ``block_size`` invariants, block contiguity, bounds, and the Merkle root
    once at construction time so repeated random-access ``verify_block(i)`` calls decode
    only the target block slice. It never reads the interval section, which only
    ``from_ceexp`` needs.
    """

    def __init__(
        self,
        payload: bytes | bytearray | memoryview,
        *,
        expected_merkle_root: str | None = None,
        _strict: bool = True,
    ) -> None:
        if expected_merkle_root is not None:
            expected_merkle_root = _require_sha256_hex(
                expected_merkle_root, "expected_merkle_root"
            )
        self._payload = bytes(payload)
        envelope = _parse_ceexp_envelope(self._payload)
        header, body_mv, codec, term_count = (
            envelope.header,
            envelope.body,
            envelope.codec,
            envelope.term_count,
        )
        (
            block_size,
            blocks,
            declared_root,
            recomputed_root,
            structure_error,
        ) = _validate_checkpoints_structure(header.get("checkpoints"), len(body_mv), term_count)
        self._header = header
        self._body_mv = body_mv
        self._codec = codec
        self._term_count = term_count
        self._block_size = block_size
        self._blocks = blocks
        self._declared_root = declared_root
        self._recomputed_root = recomputed_root
        self._expected_root = expected_merkle_root
        self._structure_error = structure_error

        if _strict:
            if self._structure_error is not None:
                raise ValueError(f".ceexp v3 {self._structure_error}")
            if self._recomputed_root != self._declared_root:
                raise ValueError(".ceexp v3 Merkle root SHA-256 mismatch")
            if self._expected_root is not None and self._recomputed_root != self._expected_root:
                raise ValueError(".ceexp v3 expected Merkle root SHA-256 mismatch")

    @property
    def block_count(self) -> int:
        return len(self._blocks)

    @property
    def merkle_root_sha256(self) -> str:
        return self._declared_root

    @property
    def term_count(self) -> int:
        """The number of terms in the container, over all its blocks (#439)."""
        return self._term_count

    @property
    def block_size(self) -> int:
        """The terms of every block but the last, which holds 1 to ``block_size`` of them: the
        term of index ``k`` is in block ``k // block_size`` (#439)."""
        return self._block_size

    def iter_blocks(self) -> Iterator[BlockVerification]:
        """``verify_block(i)`` for every block in order: the terms of one block at a time (#438)."""
        for block_index in range(len(self._blocks)):
            yield self.verify_block(block_index)

    def read_terms(self, start: int = 0, stop: int | None = None) -> tuple[int, ...]:
        """The terms of indices ``start`` to ``stop - 1``, decoded from the blocks that hold
        them and from no other (#439).

        ``stop`` defaults to ``term_count``, and ``0 <= start <= stop <= term_count``, or
        ``IndexError``. Each of those blocks is verified as by ``verify_block``; one that
        fails raises ``ValueError`` with its detail. ``read_terms()`` decodes every block.
        """
        if stop is None:
            stop = self._term_count
        for name, value in (("start", start), ("stop", stop)):
            if isinstance(value, bool) or not isinstance(value, int):
                raise TypeError(f"{name} must be an int, got {type(value).__name__}")
        if not 0 <= start <= stop <= self._term_count:
            raise IndexError(f"terms {start} to {stop} out of range for {self._term_count} terms")
        if start == stop:
            return ()
        terms: list[int] = []
        for block_index in range(start // self._block_size, (stop - 1) // self._block_size + 1):
            block = self.verify_block(block_index)
            if not block.ok:
                raise ValueError(f".ceexp v3 block {block_index}: {block.detail}")
            first = block.start_index
            terms.extend(block.terms[max(start - first, 0) : stop - first])
        return tuple(terms)

    def verify_block(self, block_index: int) -> BlockVerification:
        """Verify and decode a single block by index against its position-bound Merkle leaf."""
        if (
            isinstance(block_index, bool)
            or not isinstance(block_index, int)
            or not (0 <= block_index < len(self._blocks))
        ):
            raise IndexError(
                f"block_index {block_index!r} out of range for {len(self._blocks)} blocks"
            )

        blk = self._blocks[block_index]
        offset = int(blk["offset"])
        length = int(blk["length"])
        start_index = int(blk["start_index"])
        count = int(blk["term_count"])
        min_str = str(blk["min_term"])
        max_str = str(blk["max_term"])
        declared_blk_sha = str(blk["sha256"])

        if self._structure_error is not None:
            return BlockVerification(
                ok=False,
                block_index=block_index,
                start_index=start_index,
                term_count=count,
                block_sha256="",
                merkle_root_sha256=self._declared_root,
                detail=self._structure_error,
            )

        slice_mv = self._body_mv[offset : offset + length]
        actual_blk_sha = _hash_block_bytes(
            slice_mv,
            start_index=start_index,
            term_count=count,
            min_term=min_str,
            max_term=max_str,
        )
        if actual_blk_sha != declared_blk_sha:
            return BlockVerification(
                ok=False,
                block_index=block_index,
                start_index=start_index,
                term_count=count,
                block_sha256=actual_blk_sha,
                merkle_root_sha256=self._declared_root,
                detail="block SHA-256 mismatch",
            )

        if self._recomputed_root != self._declared_root:
            return BlockVerification(
                ok=False,
                block_index=block_index,
                start_index=start_index,
                term_count=count,
                block_sha256=actual_blk_sha,
                merkle_root_sha256=self._recomputed_root,
                detail="Merkle root SHA-256 mismatch",
            )

        if self._expected_root is not None and self._recomputed_root != self._expected_root:
            return BlockVerification(
                ok=False,
                block_index=block_index,
                start_index=start_index,
                term_count=count,
                block_sha256=actual_blk_sha,
                merkle_root_sha256=self._recomputed_root,
                detail="expected Merkle root SHA-256 mismatch",
            )

        try:
            decoded = _decode_ceexp_terms(slice_mv, count, self._codec)
        except ValueError as exc:
            return BlockVerification(
                ok=False,
                block_index=block_index,
                start_index=start_index,
                term_count=count,
                block_sha256=actual_blk_sha,
                merkle_root_sha256=self._recomputed_root,
                detail=f"block decode error: {exc}",
            )

        if decoded:
            exp_min = _parse_json_int_token(min_str)
            exp_max = _parse_json_int_token(max_str)
            if min(decoded) != exp_min or max(decoded) != exp_max:
                return BlockVerification(
                    ok=False,
                    block_index=block_index,
                    start_index=start_index,
                    term_count=count,
                    block_sha256=actual_blk_sha,
                    merkle_root_sha256=self._recomputed_root,
                    detail="block min_term/max_term metadata mismatch",
                )

        return BlockVerification(
            ok=True,
            block_index=block_index,
            start_index=start_index,
            term_count=count,
            block_sha256=actual_blk_sha,
            merkle_root_sha256=self._recomputed_root,
            terms=tuple(decoded),
            detail="OK",
        )


def verify_ceexp_block(
    payload: bytes | bytearray | memoryview,
    block_index: int,
    *,
    expected_merkle_root: str | None = None,
) -> BlockVerification:
    """Verify a single block of a checkpointed ``.ceexp`` v3 container against its Merkle root.

    Checks the envelope SHA-256 and applies the exact same structural validation as
    ``CeexpReader`` and ``from_ceexp``; like ``CeexpReader``, it never reads the interval
    section. When ``expected_merkle_root`` is supplied, pins the container's recomputed Merkle root
    against that externally trusted digest (preventing self-consistent container forgery).
    For repeated queries against the same container, prefer ``CeexpReader(payload)`` to
    parse the JSON header once.
    """
    return CeexpReader(
        payload,
        expected_merkle_root=expected_merkle_root,
        _strict=False,
    ).verify_block(block_index)


def from_ceexp(
    payload: bytes | bytearray | memoryview,
    *,
    expected_merkle_root: str | None = None,
) -> ExpansionCertificate:
    """Deserialize and verify integrity of a ``.ceexp`` v3 binary container (ADR-0014).

    Checks the envelope SHA-256, the SHA-256 and the canonical encoding of the interval
    section, the body against ``terms_sha256`` (and the block digests and Merkle root when
    checkpointed), and the endpoints against ``interval_sha256``: a container with any bit
    changed raises ``ValueError`` (G-E3).
    """
    if expected_merkle_root is not None:
        expected_merkle_root = _require_sha256_hex(expected_merkle_root, "expected_merkle_root")
    envelope = _parse_ceexp_envelope(payload)
    header, body_mv, codec, term_count = (
        envelope.header,
        envelope.body,
        envelope.codec,
        envelope.term_count,
    )
    if _interval_section_sha256(envelope.interval) != envelope.interval_section_sha256:
        raise ValueError(".ceexp v3 interval section SHA-256 mismatch")
    digits, base_digits, lo_num, hi_num, den = _decode_interval_section(
        envelope.interval, header["base"]
    )
    if "checkpoints" not in header:
        if expected_merkle_root is not None:
            raise ValueError(".ceexp v3 expected_merkle_root requires a checkpointed container")
        terms = _decode_ceexp_terms(body_mv, term_count, codec)
    else:
        (
            _block_size,
            blocks,
            declared_root,
            recomputed_root,
            structure_error,
        ) = _validate_checkpoints_structure(header["checkpoints"], len(body_mv), term_count)
        if structure_error is not None:
            raise ValueError(f".ceexp v3 {structure_error}")
        if recomputed_root != declared_root:
            raise ValueError(".ceexp v3 Merkle root SHA-256 mismatch")
        if expected_merkle_root is not None and recomputed_root != expected_merkle_root:
            raise ValueError(".ceexp v3 expected Merkle root SHA-256 mismatch")
        terms = []
        for blk in blocks:
            offset = int(blk["offset"])
            length = int(blk["length"])
            start_index = int(blk["start_index"])
            count = int(blk["term_count"])
            min_str = str(blk["min_term"])
            max_str = str(blk["max_term"])
            slice_mv = body_mv[offset : offset + length]
            actual_sha = _hash_block_bytes(
                slice_mv,
                start_index=start_index,
                term_count=count,
                min_term=min_str,
                max_term=max_str,
            )
            if actual_sha != str(blk["sha256"]):
                raise ValueError(".ceexp v3 checkpoint block SHA-256 mismatch")
            decoded_chunk = _decode_ceexp_terms(slice_mv, count, codec)
            if decoded_chunk:
                if min(decoded_chunk) != _parse_json_int_token(min_str) or max(
                    decoded_chunk
                ) != _parse_json_int_token(max_str):
                    raise ValueError(".ceexp v3 checkpoint block min_term/max_term mismatch")
            terms.extend(decoded_chunk)

    expected_sha = header["terms_sha256"]
    actual_sha = _compute_terms_sha256(terms)
    if expected_sha != actual_sha:
        raise ValueError(
            f".ceexp v3 terms_sha256 mismatch: header={expected_sha!r}, decoded={actual_sha!r}"
        )
    # The codecs give exact ints and the interval section checked digits: the constructor
    # takes them as they are and checks every other field as from_dict does (#436).
    cert = ExpansionCertificate._from_fields(
        {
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
            "terms": tuple(terms),
            "terms_sha256": header["terms_sha256"],
            "interval_sha256": header["interval_sha256"],
            "ceexp_version": header["ceexp_version"],
            "engine": header["engine"],
            "guarantee_level": header["guarantee_level"],
        },
        decoded=True,
    )
    expected_interval_sha = _compute_interval_sha256(
        algorithm=cert.algorithm,
        base=cert.base,
        lo_num=cert.lo_num,
        hi_num=cert.hi_num,
        den=cert.den,
        max_terms=cert.max_terms,
        guarantee_level=cert.guarantee_level,
        guard=cert.guard,
    )
    if cert.interval_sha256 != expected_interval_sha:
        raise ValueError(
            f".ceexp v3 interval_sha256 mismatch: header={cert.interval_sha256!r}, "
            f"computed={expected_interval_sha!r}"
        )
    return cert


@dataclass(frozen=True)
class CertificateVerification:
    """Result of stateless independent verification via ``verify_certificate``."""

    ok: bool
    status: str  # "OK", "OK_PREFIX_CERTIFIED", "NON_MAXIMAL_PREFIX", "HASH_MISMATCH", "INTERVAL_MISMATCH", "TERMS_MISMATCH", "UNSUPPORTED_ALGORITHM", "LEGACY_SCHEMA_V1"
    detail: str = ""
    expected_terms_sha256: str = ""
    expected_interval_sha256: str = ""

    def __bool__(self) -> bool:
        return self.ok


def certify_expansion(
    expansion: str | Callable[..., list[int]] | None,
    digits: str | Sequence[int],
    *,
    base: int = 10,
    max_terms: int | None = None,
    guard: int | None = None,
    interval_certifier: Callable[[Fraction, Fraction, int | None], list[int]] | None = None,
    assume_interval_cylinders: bool = False,
    algorithm: str | None = None,
) -> ExpansionCertificate:
    """Certify an expansion prefix and return an exportable ``ExpansionCertificate``.

    Accepts either a built-in algorithm name (``"engel"``, ``"pierce"``, ``"luroth"``,
    ``"continued_fraction"``, ``"greedy_egyptian"``), a callable expansion function, or
    ``expansion=None`` together with an exact ``interval_certifier(lo, hi, max_terms)``.

    Guarantee: Certified (for built-in maps and ``interval_certifier``); Heuristic
    when passing a custom ``expansion`` callable without ``interval_certifier``.
    """
    from . import __version__

    if isinstance(base, bool) or not isinstance(base, int) or base < 2:
        raise ValueError(f"base must be >= 2, got {base}")
    max_terms = _validate_max_terms(max_terms)

    algo_name, fn, effective_max_terms, effective_guard, guarantee_level, _ = _resolve_expander(
        expansion, interval_certifier, algorithm, max_terms, guard
    )

    kw: dict[str, Any] = {}
    if effective_max_terms is not None:
        kw["max_terms"] = effective_max_terms
    if effective_guard is not None:
        kw["guard"] = effective_guard

    if isinstance(digits, str):
        if base != 10:
            raise ValueError(
                "string digits are only supported for base=10; pass a Sequence[int] for base != 10"
            )
        _validate_decimal_digits(digits)
        terms_list = certified_interval(
            fn,
            digits,
            interval_certifier=interval_certifier,
            assume_interval_cylinders=assume_interval_cylinders,
            **kw,
        )
        lo_num, hi_num, den = _decimal_endpoints(digits)
        digits_field: str | None = digits
        base_digits_field: tuple[int, ...] | None = None
    else:
        _validate_certifier_args(fn, interval_certifier)
        bd_tuple = _validate_base_digits(digits, base)
        terms_list = _certified_base_tuple(
            fn,
            bd_tuple,
            base,
            interval_certifier=interval_certifier,
            assume_interval_cylinders=assume_interval_cylinders,
            **kw,
        )
        lo_num, hi_num, den = _canonical_base_endpoints(bd_tuple, base)
        digits_field = None
        base_digits_field = bd_tuple

    terms_tuple = tuple(map(int, terms_list))
    return ExpansionCertificate(
        algorithm=algo_name,
        base=base,
        digits=digits_field,
        base_digits=base_digits_field,
        lo_num=lo_num,
        hi_num=hi_num,
        den=den,
        max_terms=effective_max_terms,
        terms=terms_tuple,
        terms_sha256=_compute_terms_sha256(terms_tuple),
        interval_sha256=_compute_interval_sha256(
            algo_name,
            base,
            lo_num,
            hi_num,
            den,
            effective_max_terms,
            guarantee_level,
            effective_guard,
        ),
        ceexp_version=__version__,
        engine=_active_engine(),
        guarantee_level=guarantee_level,
        guard=effective_guard,
        schema_version=SCHEMA_VERSION,
    )


def certify_rational_interval(
    expansion: str | Callable[..., list[int]] | None,
    lo: Fraction | int,
    hi: Fraction | int,
    *,
    max_terms: int | None = None,
    guard: int | None = None,
    interval_certifier: Callable[[Fraction, Fraction, int | None], list[int]] | None = None,
    assume_interval_cylinders: bool = False,
    algorithm: str | None = None,
) -> ExpansionCertificate:
    """Certify an expansion prefix directly over an exact rational interval ``[lo, hi]``.

    Stores exact canonical rational bounds ``[lo_num / den, hi_num / den]`` (with
    ``digits=None`` and ``base_digits=None``) in the returned ``ExpansionCertificate``,
    allowing ``verify_certificate`` to verify built-in maps strictly from the stored JSON
    rational bounds without any external callback.

    Guarantee: Certified (for built-in maps and ``interval_certifier``); Heuristic
    when passing a custom ``expansion`` callable without ``interval_certifier``.

    An exact point (``lo == hi``) of ``greedy_egyptian``, and one of ``luroth`` without
    ``max_terms``, raises ``ValueError`` past the bounds that ``docs/api.md`` gives (#537): the
    message names the ``max_terms`` that certifies a finite prefix.
    """
    from . import __version__

    max_terms = _validate_max_terms(max_terms)
    if isinstance(lo, bool) or not isinstance(lo, Fraction | int):
        raise TypeError(f"lo must be Fraction or int, got {type(lo).__name__}")
    if isinstance(hi, bool) or not isinstance(hi, Fraction | int):
        raise TypeError(f"hi must be Fraction or int, got {type(hi).__name__}")
    lo_f = Fraction(lo)
    hi_f = Fraction(hi)
    lo_int, hi_int, den_int = _check_rational_bounds(lo_f, hi_f)

    algo_name, fn, effective_max_terms, effective_guard, guarantee_level, builtin_key = (
        _resolve_expander(expansion, interval_certifier, algorithm, max_terms, guard)
    )

    lo_num, hi_num, den_str = _rational_endpoint_texts(lo_int, hi_int, den_int)

    if interval_certifier is not None:
        if effective_max_terms == 0:
            terms_list: list[int] = []
        else:
            raw = interval_certifier(lo_f, hi_f, effective_max_terms)
            terms_list = [
                int(t) for t in (raw[:effective_max_terms] if effective_max_terms is not None else raw)
            ]
    elif builtin_key is not None:
        assert fn is not None
        terms_list = _builtin_terms(
            builtin_key, fn, lo_int, hi_int, den_int, effective_max_terms, effective_guard
        )
    else:
        assert fn is not None
        if not assume_interval_cylinders:
            _warn_custom_expander()
        kw_c: dict[str, Any] = {}
        if effective_max_terms is not None:
            kw_c["max_terms"] = effective_max_terms
        if effective_guard is not None:
            kw_c["guard"] = effective_guard
        lo_vc = _backend.gmpy2.mpz(lo_int) if _backend.gmpy2 is not None else lo_int
        hi_vc = _backend.gmpy2.mpz(hi_int) if _backend.gmpy2 is not None else hi_int
        den_vc = _backend.gmpy2.mpz(den_int) if _backend.gmpy2 is not None else den_int
        terms_list = [
            int(t) for t in common_prefix(fn(lo_vc, den_vc, **kw_c), fn(hi_vc, den_vc, **kw_c))
        ]

    terms_tuple = tuple(map(int, terms_list))
    return ExpansionCertificate(
        algorithm=algo_name,
        base=10,
        digits=None,
        base_digits=None,
        lo_num=lo_num,
        hi_num=hi_num,
        den=den_str,
        max_terms=effective_max_terms,
        terms=terms_tuple,
        terms_sha256=_compute_terms_sha256(terms_tuple),
        interval_sha256=_compute_interval_sha256(
            algo_name,
            10,
            lo_num,
            hi_num,
            den_str,
            effective_max_terms,
            guarantee_level,
            effective_guard,
        ),
        ceexp_version=__version__,
        engine=_active_engine(),
        guarantee_level=guarantee_level,
        guard=effective_guard,
        schema_version=SCHEMA_VERSION,
    )


def _common_denominator(lo: Fraction, hi: Fraction) -> tuple[int, int, int]:
    """``(lo_int, hi_int, den_int)`` with ``lo = lo_int / den_int`` and ``hi = hi_int / den_int``
    over the least common denominator. When both reduced denominators are powers of two, that
    is the larger one and the other numerator is shifted (#435); otherwise ``math.lcm``."""
    a, b = lo.denominator, hi.denominator
    if not (a & (a - 1) or b & (b - 1)):
        if a >= b:
            return lo.numerator, hi.numerator << (a.bit_length() - b.bit_length()), a
        return lo.numerator << (b.bit_length() - a.bit_length()), hi.numerator, b
    den = math.lcm(a, b)
    return lo.numerator * (den // a), hi.numerator * (den // b), den


# Below this distance the text of hi_num is the text of lo_num plus the distance.
_TEXT_STEP_LIMIT = 10**18


def _rational_endpoint_texts(lo: int, hi: int, den: int) -> tuple[str, str, str]:
    """The canonical texts of ``0 <= lo <= hi`` and ``den`` in a rational certificate: ``hi``
    reuses the text of ``lo`` when they are equal and adds their distance to it when it is
    below ``10**18``, so close endpoints cost one conversion instead of two (#435)."""
    lo_num = _canonical_int_str(lo)
    step = hi - lo
    if step == 0:
        hi_num = lo_num
    elif step < _TEXT_STEP_LIMIT:
        hi_num = _add_to_decimal_str(lo_num, step)
    else:
        hi_num = _canonical_int_str(hi)
    return lo_num, hi_num, _canonical_int_str(den)


def _builtin_terms(
    builtin_key: str,
    fn: Callable[..., list[int]],
    lo_int: int,
    hi_int: int,
    den_int: int,
    max_terms: int | None,
    guard: int | None,
) -> list[int]:
    """The terms ``certify_rational_interval`` certifies for a built-in map on
    ``[lo_int / den_int, hi_int / den_int]``."""
    _, merged_partial_kw, _ = _unwrap_partial_chain(fn)
    has_extra_kw = any(k not in ("max_terms", "guard") for k in merged_partial_kw)
    try:
        return _certify_builtin_rational_interval(
            builtin_key,
            fn,
            lo_int,
            hi_int,
            den_int,
            max_terms,
            guard,
            allow_fast=not has_extra_kw,
        )
    except _ExactPointUnresolved as exc:
        # An exact point stopped at its bounds (#537) raises a plain ValueError, the class of the
        # error of a periodic Lüroth point in 4.2.0.
        raise ValueError(str(exc)) from None


def _check_rational_bounds(lo: Fraction, hi: Fraction) -> tuple[int, int, int]:
    """The checks of ``certify_rational_interval`` on the values of its bounds, which
    ``_rational_interval_terms`` takes as done; ``NLPReal``'s expansions share them (#502).

    Returns ``_common_denominator(lo, hi)``, whose numerators it compares: ``hi < lo`` on the
    fractions multiplies each numerator by the other denominator (#517).
    """
    lo_int, hi_int, den_int = _common_denominator(lo, hi)
    if lo_int < 0:
        raise ValueError(f"lo must be non-negative, got {lo}")
    if hi_int < lo_int:
        raise ValueError(f"hi must be >= lo, got lo={lo}, hi={hi}")
    return lo_int, hi_int, den_int


def _rational_interval_terms(
    expansion: str,
    lo: Fraction,
    hi: Fraction,
    *,
    max_terms: int | None = None,
    guard: int | None = None,
) -> list[int]:
    """The terms of ``certify_rational_interval(expansion, lo, hi, max_terms=max_terms,
    guard=guard)`` for a built-in ``expansion``, without the digests and decimal texts of the
    certificate (#431).

    For an interval inside one that ``certify_rational_interval`` accepted with the same
    arguments, as ``certify_algebraic`` counts the cells of its bisection.
    """
    _, fn, effective_max_terms, effective_guard, _, builtin_key = _resolve_expander(
        expansion, None, None, max_terms, guard
    )
    assert fn is not None and builtin_key is not None
    lo_int, hi_int, den_int = _common_denominator(lo, hi)
    return _builtin_terms(
        builtin_key, fn, lo_int, hi_int, den_int, effective_max_terms, effective_guard
    )


# A point of (0, 1) takes the exact recurrence of its map in _rational_point_terms while the bits
# of its denominator times the terms asked stay within _POINT_RECURRENCE_MAX_WORK, and with
# ceexp-core only up to _POINT_RECURRENCE_NATIVE_MAX_TERMS terms: past them the recursive
# algorithms of the general path, and its native kernels, are faster. Measured on x86_64 for the
# four maps on stdlib, gmpy2 and rust (#502): inside both bounds the recurrence is 1.3 to 13
# times faster; past 32 terms the native continued-fraction kernel overtakes it.
_POINT_RECURRENCE_MAX_WORK = 16384
_POINT_RECURRENCE_NATIVE_MAX_TERMS = 32


def _rational_point_terms(expansion: str, x: Fraction, max_terms: int) -> list[int]:
    """The terms of ``_rational_interval_terms(expansion, x, x, max_terms=max_terms)`` (#502).

    A point ``x = p/q`` of ``(0, 1)``, when few terms of a small denominator are asked, takes the
    exact recurrence of the built-in map: Engel and Luroth ``a = ceil(1/x)``, so that Luroth writes ``1/n`` as ``[n]``,
    Pierce ``a = floor(1/x)``, and the continued fraction ``a_0 = 0`` then ``floor(1/x)``.
    Every other point, and every other expansion, takes the general path, whose terms these
    are.
    """
    p, q = x.numerator, x.denominator
    if (
        not 0 < p < q
        or q.bit_length() * max_terms > _POINT_RECURRENCE_MAX_WORK
        or (max_terms > _POINT_RECURRENCE_NATIVE_MAX_TERMS and _backend.native() is not None)
    ):
        return _rational_interval_terms(expansion, x, x, max_terms=max_terms)
    out: list[int] = []
    if expansion == "continued_fraction":
        out.append(0)
        while p and len(out) < max_terms:
            a, r = divmod(q, p)
            out.append(a)
            p, q = r, p
    elif expansion == "engel":
        while p and len(out) < max_terms:
            a = -(-q // p)
            out.append(a)
            p = a * p - q
    elif expansion == "pierce":
        while p and len(out) < max_terms:
            a, p = divmod(q, p)
            out.append(a)
    elif expansion == "luroth":
        while p and len(out) < max_terms:
            a = -(-q // p)
            out.append(a)
            p = (a - 1) * (a * p - q)
    else:
        return _rational_interval_terms(expansion, x, x, max_terms=max_terms)
    return out[:max_terms]


def _builtin_domain_empty(algo: str, lo_v: int, hi_v: int, den_v: int) -> bool:
    """Return True when [lo_v/den_v, hi_v/den_v] extends outside a built-in map's domain."""
    if algo == "pierce":
        return lo_v <= 0 or hi_v >= den_v
    if algo == "luroth":
        return lo_v <= 0 or hi_v > den_v
    if algo in ("engel", "greedy_egyptian"):
        return lo_v <= 0
    return False


class _OnesThenTerms(Collection[int]):
    """The terms ``[1] * ones + rest``, without the list of ones (#535).

    An Engel or greedy Egyptian interval above 1 starts with about ``lo // den`` terms 1.
    ``verify_certificate`` needs only the number of the terms it recomputes and their values in
    order, which this gives without a reference per term 1.
    """

    __slots__ = ("ones", "rest")

    def __init__(self, ones: int, rest: list[int]) -> None:
        self.ones = int(ones)
        self.rest = rest

    def __len__(self) -> int:
        return self.ones + len(self.rest)

    def __iter__(self) -> Iterator[int]:
        if not self.ones:
            # The list's own iterator: a chain would cost a step per term (#535).
            return iter(self.rest)
        # Past sys.maxsize ones no iteration can reach the rest.
        ones = itertools.repeat(1, self.ones) if self.ones <= sys.maxsize else itertools.repeat(1)
        return itertools.chain(ones, self.rest)

    def __contains__(self, value: object) -> bool:
        return (self.ones > 0 and value == 1) or value in self.rest

    def materialize(self, algo: str) -> list[int]:
        """The terms as a list, or ``MemoryError`` when no list could hold them."""
        if not self.ones:
            return self.rest
        if self.ones > sys.maxsize // 8:
            raise MemoryError(
                f"the {algo} expansion of this interval starts with "
                f"{_canonical_int_str(self.ones)} terms equal to 1, "
                "more than a list can hold; pass max_terms=... to certify a prefix"
            )
        return [1] * self.ones + self.rest


def _term_count(terms: Collection[int]) -> int:
    """``len(terms)``, also for more terms 1 than ``len`` can return (#535)."""
    if isinstance(terms, _OnesThenTerms):
        return terms.ones + len(terms.rest)
    return len(terms)


def _recertify_rational_interval_runs(
    algo: str,
    lo: int,
    hi: int,
    den: int,
    max_terms: int | None,
    *,
    archived: Sequence[int] | None = None,
) -> _OnesThenTerms:
    """``_recertify_rational_interval`` with the leading terms 1 counted (#535)."""
    if max_terms == 0 or algo not in ("engel", "greedy_egyptian") or den <= 0 or lo < den:
        return _OnesThenTerms(
            0, _recertify_rational_interval(algo, lo, hi, den, max_terms, archived=archived)
        )
    if _backend.gmpy2 is not None:
        lo_v: int = _backend.gmpy2.mpz(lo)
        hi_v: int = _backend.gmpy2.mpz(hi)
        den_v: int = _backend.gmpy2.mpz(den)
    else:
        lo_v, hi_v, den_v = lo, hi, den
    if algo == "greedy_egyptian":
        return _OnesThenTerms(
            *_certify_greedy_interval_runs(lo_v, hi_v, den_v, max_terms, archived=archived)
        )
    if lo_v == hi_v:
        # The exact point recurrence takes a = 1 and n - den while n >= den.
        k = int(lo_v // den_v)
        if max_terms is not None and k > max_terms:
            k = max_terms
        n = lo_v - k * den_v
        rem = None if max_terms is None else max_terms - k
        if n == 0 or rem == 0:
            return _OnesThenTerms(k, [])
        return _OnesThenTerms(k, _recertify_rational_interval("engel", n, n, den_v, rem))
    return _OnesThenTerms(*_certify_rec_runs("engel", lo_v, hi_v, den_v, max_terms, 4096))


def _expansion_prefix_runs(
    algo: str,
    fn: Callable[..., list[int]],
    lo: int,
    hi: int,
    den: int,
    max_terms: int | None,
    guard: int | None,
    allow_fast: bool,
) -> _OnesThenTerms:
    """The general path of ``_certify_builtin_rational_interval``, ``common_prefix(fn(lo),
    fn(hi))``, with the leading terms 1 counted (#535).

    ``engel`` and ``greedy_egyptian`` take a term 1 and ``n - den`` while ``n >= den``. Their
    budget either refuses the first term 1, and then they return nothing, or accepts all of
    them, since it depends on ``den`` alone and a term 1 adds nothing to Engel's ``used``. So
    each expansion is ``[1] * k`` then the expansion of ``n - k * den``. The common prefix is
    the shorter run of ones, then the common prefix of the rests when the runs are equal.
    A callable that binds anything else than these two functions with ``max_terms`` and
    ``guard`` takes the general path as it is.
    """
    target, partial_kw, has_args = _unwrap_partial_chain(fn)
    expected = engel if algo == "engel" else greedy_egyptian
    if has_args or target is not expected or any(k not in ("max_terms", "guard") for k in partial_kw):
        return _OnesThenTerms(
            0,
            _certify_builtin_rational_interval_steps(
                algo, fn, lo, hi, den, max_terms, guard, allow_fast=allow_fast
            ),
        )
    if _backend.gmpy2 is not None:
        lo_v: int = _backend.gmpy2.mpz(lo)
        hi_v: int = _backend.gmpy2.mpz(hi)
        den_v: int = _backend.gmpy2.mpz(den)
    else:
        lo_v, hi_v, den_v = lo, hi, den
    kw: dict[str, Any] = {}
    if max_terms is not None:
        kw["max_terms"] = max_terms
    if guard is not None:
        kw["guard"] = guard
    eff_max: int | None = kw.get("max_terms", partial_kw.get("max_terms", None if algo == "engel" else 64))
    eff_guard = kw.get("guard", partial_kw.get("guard", 40))
    budget = _digits(den_v) - eff_guard
    # engel: `used` stays 0.0 on a term 1, then `used > budget`; greedy: `2 * _digits(g) > budget`.
    refused = 0.0 > budget if algo == "engel" else 2 * _digits(1) > budget
    if refused:
        return _OnesThenTerms(0, [])

    def run_and_rest(n: int) -> tuple[int, list[int]]:
        k = int(n // den_v)
        if eff_max is not None and k > eff_max:
            k = eff_max
        n_rest = n - k * den_v
        if n_rest == 0 or (eff_max is not None and k == eff_max):
            return k, []
        return k, fn(n_rest, den_v, **dict(kw, max_terms=None if eff_max is None else eff_max - k))

    k_lo, rest_lo = run_and_rest(lo_v)
    k_hi, rest_hi = run_and_rest(hi_v)
    if k_lo != k_hi:
        return _OnesThenTerms(min(k_lo, k_hi), [])
    return _OnesThenTerms(k_lo, [int(t) for t in common_prefix(rest_lo, rest_hi)])


def _starts_with_ones(algo: str, lo: int, den: int, max_terms: int | None) -> bool:
    """Whether the terms of a built-in map from ``lo / den`` start with a run of ones that
    ``_builtin_rational_interval_runs`` counts (#535)."""
    return lo >= den > 0 and algo in ("engel", "greedy_egyptian") and max_terms != 0


def _builtin_rational_interval_runs(
    algo: str,
    fn: Callable[..., list[int]],
    lo: int,
    hi: int,
    den: int,
    max_terms: int | None,
    guard: int | None,
    *,
    allow_fast: bool = True,
    archived: Sequence[int] | None = None,
) -> _OnesThenTerms:
    """The terms of ``_certify_builtin_rational_interval``, with the leading terms 1 that an Engel
    or greedy Egyptian interval above 1 starts with counted rather than listed (#535).

    ``archived`` are the terms of a certificate being verified (#537), as in
    ``_recertify_rational_interval``.
    """
    if not _starts_with_ones(algo, lo, den, max_terms):
        return _OnesThenTerms(
            0,
            _certify_builtin_rational_interval_steps(
                algo, fn, lo, hi, den, max_terms, guard, allow_fast=allow_fast, archived=archived
            ),
        )
    if allow_fast and (guard is None or guard == 40):
        return _recertify_rational_interval_runs(algo, lo, hi, den, max_terms, archived=archived)
    return _expansion_prefix_runs(algo, fn, lo, hi, den, max_terms, guard, allow_fast)


def _certify_builtin_rational_interval(
    algo: str,
    fn: Callable[..., list[int]],
    lo: int,
    hi: int,
    den: int,
    max_terms: int | None,
    guard: int | None,
    *,
    allow_fast: bool = True,
) -> list[int]:
    """Certify a built-in map over [lo/den, hi/den], honoring domain boundaries for all guards.

    The terms of ``_certify_builtin_rational_interval_steps``; the leading terms 1 of an Engel
    or greedy Egyptian interval above 1 are counted, not taken one at a time (#535).
    """
    if not _starts_with_ones(algo, lo, den, max_terms):
        return _certify_builtin_rational_interval_steps(
            algo, fn, lo, hi, den, max_terms, guard, allow_fast=allow_fast
        )
    return _builtin_rational_interval_runs(
        algo, fn, lo, hi, den, max_terms, guard, allow_fast=allow_fast
    ).materialize(algo)


def _certify_builtin_rational_interval_steps(
    algo: str,
    fn: Callable[..., list[int]],
    lo: int,
    hi: int,
    den: int,
    max_terms: int | None,
    guard: int | None,
    *,
    allow_fast: bool = True,
    archived: Sequence[int] | None = None,
) -> list[int]:
    """Certify a built-in map over [lo/den, hi/den], honoring domain boundaries for all guards,
    one term at a time (the path of 4.2.0), with the bounds of exact points of #537."""
    if max_terms == 0:
        return []
    if _backend.gmpy2 is not None:
        lo_v: int = _backend.gmpy2.mpz(lo)
        hi_v: int = _backend.gmpy2.mpz(hi)
        den_v: int = _backend.gmpy2.mpz(den)
    else:
        lo_v, hi_v, den_v = lo, hi, den
    if _builtin_domain_empty(algo, lo_v, hi_v, den_v):
        return []
    if allow_fast and (guard is None or guard == 40):
        return _recertify_rational_interval(algo, lo_v, hi_v, den_v, max_terms, archived=archived)
    kw: dict[str, Any] = {}
    if max_terms is not None:
        kw["max_terms"] = max_terms
    if guard is not None:
        kw["guard"] = guard
    return [int(t) for t in common_prefix(fn(lo_v, den_v, **kw), fn(hi_v, den_v, **kw))]


# Continued fractions of at most this many terms first try a short outer interval (#435).
_CF_SHORT_MAX_TERMS = 128


def _certify_cf_interval(lo: int, hi: int, den: int, max_terms: int | None) -> list[int]:
    """``_certify_rec_cf`` on ``[lo / den, hi / den]``, first on an outer interval of about
    ``6 n + 64`` bits when ``n <= 128`` terms are asked of an interval of more than twice as
    many bits, with ``0 <= lo`` (#435).

    The outer interval rounds ``lo`` down and ``hi`` up, so it holds every ``x`` of the
    interval, and the terms it certifies are a prefix of the terms of the interval. When it
    certifies all ``n`` they are the answer; otherwise the interval itself is certified. The
    result never depends on the attempt: ``6 n + 64`` bits, about six per term, is a guess at
    the cost, not a hypothesis of the proof.
    """
    if max_terms is not None and 0 < max_terms <= _CF_SHORT_MAX_TERMS and lo >= 0:
        bits = 6 * max_terms + 64
        shift = den.bit_length() - bits
        if shift > bits:
            short = _certify_rec_cf(lo >> shift, (den >> shift) + 1, -(-hi >> shift), den >> shift, max_terms)
            if len(short) == max_terms:
                return short
    return _certify_rec_cf(lo, den, hi, den, max_terms)


def _recertify_rational_interval(
    algo: str,
    lo: int,
    hi: int,
    den: int,
    max_terms: int | None,
    *,
    archived: Sequence[int] | None = None,
) -> list[int]:
    """Re-certify a built-in expansion directly on the rational interval [lo/den, hi/den].

    A greedy Egyptian point, and a Lüroth point without ``max_terms``, may raise
    ``_ExactPointUnresolved`` (#537). ``archived``, the terms of a certificate being verified,
    widens their bounds to the size of the certificate, and bounds a Lüroth point with
    ``max_terms`` to one term more than the certificate.
    """
    if max_terms == 0:
        return []
    if _backend.gmpy2 is not None:
        lo_v: int = _backend.gmpy2.mpz(lo)
        hi_v: int = _backend.gmpy2.mpz(hi)
        den_v: int = _backend.gmpy2.mpz(den)
    else:
        lo_v, hi_v, den_v = lo, hi, den
    if algo == "continued_fraction":
        return _certify_cf_interval(lo_v, hi_v, den_v, max_terms)
    if algo == "engel":
        if lo_v <= 0:
            return []
        if lo_v == hi_v:
            out_e: list[int] = []
            n_cur = lo_v
            while n_cur > 0 and (max_terms is None or len(out_e) < max_terms):
                a, n_cur = _ceil_div_rem(den_v, n_cur)
                out_e.append(int(a))
            return out_e
        return _certify_rec("engel", lo_v, hi_v, den_v, max_terms, 4096)
    if algo == "pierce":
        if lo_v <= 0 or hi_v >= den_v:
            return []
        if lo_v == hi_v:
            out_p: list[int] = []
            n_cur = lo_v
            while n_cur > 0 and (max_terms is None or len(out_p) < max_terms):
                b, n_cur = _floor_div_rem(den_v, n_cur)
                out_p.append(int(b))
            return out_p
        return _certify_rec("pierce", lo_v, hi_v, den_v, max_terms, 4096)
    if algo == "luroth":
        if lo_v <= 0 or hi_v > den_v:
            return []
        if lo_v == hi_v:
            # A verifier computes at most one term more than the certificate holds, or the budget
            # of a point without max_terms when that is more, whatever max_terms the certificate
            # asks for; certify_rational_interval computes all the terms max_terms asks for, as
            # 4.2.0 (#537).
            allowance = None if archived is None else len(archived)
            stop = _expansions._LUROTH_POINT_SET_STATES
            if max_terms is not None or den_v.bit_length() * stop > _expansions._LUROTH_POINT_MAX_WORK:
                return _luroth_point_terms(lo_v, den_v, max_terms, allowance)
            # The set of 4.2.0 for the first states of the orbit, as in _luroth_point_terms, here
            # to spare a call to the short orbits; Brent's algorithm takes over past them.
            out_l: list[int] = []
            n_cur = lo_v
            seen: set[int] = set()
            key = 0
            for _ in itertools.repeat(None, stop):
                if n_cur <= 0:
                    return out_l
                key = int(n_cur)
                if key in seen:
                    if allowance is None:
                        raise ValueError(_LUROTH_PERIODIC)
                    _luroth_periodic(out_l, n_cur, den_v, allowance)
                seen.add(key)
                if n_cur == den_v:
                    a_l, rem_l = 2, den_v
                else:
                    a_l, rem_l = _ceil_div_rem(den_v, n_cur)
                out_l.append(int(a_l))
                n_cur = (a_l - 1) * rem_l
            if n_cur == 0:
                return out_l
            if int(n_cur) in seen:
                _luroth_periodic(out_l, n_cur, den_v, allowance)
            return _luroth_point_brent(out_l, n_cur, den_v, key, allowance)
        return _certify_rec("luroth", lo_v, hi_v, den_v, max_terms, 4096)
    if algo == "greedy_egyptian":
        return _certify_greedy_interval(lo_v, hi_v, den_v, max_terms, archived=archived)
    raise ValueError(f"unsupported built-in algorithm: {algo!r}")


def _unresolved_point_verdict(
    cert: ExpansionCertificate,
    exc: _ExactPointUnresolved,
    strict_maximal: bool,
    expected_terms_sha: str,
    expected_interval_sha: str,
) -> CertificateVerification:
    """The verdict on a certificate of an exact point whose re-certification stopped before the
    end of its expansion (#537).

    ``exc`` holds the first terms of the expansion, which has more. Its bounds grow with the
    certificate: a greedy Egyptian point stops only past the bits of the denominator and of the
    certificate's terms, and a Lüroth point only after one term more than the certificate, or
    once found periodic with at least as many terms. So the certificate's terms, when they are
    right, are a strict prefix of the expansion, as the verdict says; otherwise they do not match.
    """
    known: Collection[int] = _OnesThenTerms(exc.ones, exc.terms) if exc.ones else exc.terms
    cert_terms = cert.terms
    n_cert = len(cert_terms)
    user = cert.guarantee_level == GUARANTEE_USER_ASSUMED
    if n_cert <= _term_count(known) and all(map(operator.eq, cert_terms, known)):
        if strict_maximal:
            return CertificateVerification(
                ok=False,
                status="NON_MAXIMAL_PREFIX",
                detail=(
                    f"archived {n_cert} terms form a strict {'' if user else 'certified '}prefix "
                    f"of the expansion of this exact point, which {exc.reason} (strict_maximal=True)"
                ),
                expected_terms_sha256=expected_terms_sha,
                expected_interval_sha256=expected_interval_sha,
            )
        return CertificateVerification(
            ok=True,
            status="OK_PREFIX_CERTIFIED",
            detail=(
                (
                    f"verified {n_cert} archived terms for {cert.algorithm}; archived prefix "
                    f"matches under the user-assumed interval-cylinder hypothesis (not "
                    f"independently proved for custom expanders), while the expansion of this "
                    f"exact point {exc.reason}"
                )
                if user
                else (
                    f"verified {n_cert} archived certified terms for {cert.algorithm}; all "
                    f"archived terms remain mathematically certified (the expansion of this "
                    f"exact point {exc.reason})"
                )
            ),
            expected_terms_sha256=expected_terms_sha,
            expected_interval_sha256=expected_interval_sha,
        )
    return CertificateVerification(
        ok=False,
        status="TERMS_MISMATCH",
        detail=(
            f"re-certified terms do not match certificate ({n_cert} terms; the expansion of "
            f"this exact point {exc.reason})"
        ),
        expected_terms_sha256=expected_terms_sha,
        expected_interval_sha256=expected_interval_sha,
    )


def verify_certificate(
    cert: ExpansionCertificate,
    *,
    recompute: bool = True,
    strict_maximal: bool = False,
    expansion: Callable[..., list[int]] | None = None,
    interval_certifier: Callable[[Fraction, Fraction, int | None], list[int]] | None = None,
    assume_interval_cylinders: bool = False,
) -> CertificateVerification:
    """Independently verify an ``ExpansionCertificate`` without mutating state.

    Checks:
      1. Schema version compatibility (explicitly diagnosing legacy ``schema_version=1``
         artifacts with ``status="LEGACY_SCHEMA_V1"``).
      2. Structural consistency of ``base``, ``lo_num``, ``hi_num``, ``den``,
         ``guarantee_level``, ``guard``, and ``digits`` / ``base_digits`` (when present).
      3. Deterministic SHA-256 integrity of ``interval_sha256`` and ``terms_sha256``.
      4. When ``recompute=True`` (default), independently re-certifies the interval
         and compares ``cert.terms`` against the re-certified prefix ``expected_terms``:
         exact equality yields ``"OK"``; a strict certified prefix
         (``len(cert.terms) < len(expected_terms)`` with
         ``expected_terms[:len(cert.terms)] == list(cert.terms)``) yields
         ``ok=True, status="OK_PREFIX_CERTIFIED"`` when ``strict_maximal=False``
         (default, preserving compatibility with older engines that emitted shorter
         certified prefixes) or ``ok=False, status="NON_MAXIMAL_PREFIX"`` when
         ``strict_maximal=True``; any differing or excess term yields
         ``"TERMS_MISMATCH"``.

    Guarantee: Certified (stateless cryptographic and interval re-certification).
    """
    if expansion is not None and interval_certifier is not None:
        raise ValueError("pass either expansion or interval_certifier, not both")

    if isinstance(cert.schema_version, bool) or not isinstance(cert.schema_version, int):
        return CertificateVerification(
            ok=False,
            status="INTERVAL_MISMATCH",
            detail=f"unsupported certificate schema_version: {cert.schema_version!r}",
        )
    if cert.schema_version == 1:
        return CertificateVerification(
            ok=False,
            status="LEGACY_SCHEMA_V1",
            detail=(
                "certificate uses legacy schema_version=1 (pre-release format without "
                "guarantee_level/guard in interval_sha256); re-emit under schema_version=2 "
                "with certify_expansion() or certify_rational_interval()"
            ),
        )
    if cert.schema_version != SCHEMA_VERSION:
        return CertificateVerification(
            ok=False,
            status="INTERVAL_MISMATCH",
            detail=f"unsupported certificate schema_version: {cert.schema_version!r}",
        )

    try:
        if isinstance(cert.base, bool) or not isinstance(cert.base, int) or cert.base < 2:
            raise ValueError(f"base must be >= 2, got {cert.base}")
        if cert.guarantee_level not in _VALID_GUARANTEE_LEVELS:
            valid_gl = ", ".join(sorted(_VALID_GUARANTEE_LEVELS))
            raise ValueError(
                f"guarantee_level must be one of ({valid_gl}), got {cert.guarantee_level!r}"
            )
        try:
            _validate_max_terms(cert.max_terms)
        except TypeError as exc:
            raise ValueError("max_terms must be non-negative or None") from exc
        if cert.guard is not None:
            _validate_guard(cert.guard)

        if cert.digits is not None:
            if cert.base != 10:
                raise ValueError("digits field requires base == 10")
            _validate_decimal_digits(cert.digits)
            if (cert.lo_num, cert.hi_num, cert.den) != _decimal_endpoints(cert.digits):
                raise ValueError("digits do not match interval endpoints (lo_num, hi_num, den)")

        if cert.base_digits is not None:
            if not _plain_digits_below(cert.base_digits, cert.base):
                for d in cert.base_digits:
                    if isinstance(d, bool) or not isinstance(d, int):
                        raise ValueError(f"base_digits must contain integers, got {d!r}")
                    if not (0 <= d < cert.base):
                        raise ValueError("base_digits out of range for base")
            expected = _canonical_base_endpoints(cert.base_digits, cert.base)
            if (cert.lo_num, cert.hi_num, cert.den) != expected:
                raise ValueError(
                    "base_digits do not match interval endpoints (lo_num, hi_num, den)"
                )

        if cert.digits is None and cert.base_digits is None:
            lo_norm = _parse_nonneg_decimal(cert.lo_num, "lo_num")
            hi_norm = _parse_nonneg_decimal(cert.hi_num, "hi_num")
            den_norm = _parse_nonneg_decimal(cert.den, "den")
            if cert.lo_num != lo_norm or cert.hi_num != hi_norm or cert.den != den_norm:
                raise ValueError("lo_num, hi_num, and den must be canonical decimal strings")
            if cert.den == "0" or (
                len(cert.hi_num) < len(cert.lo_num)
                or (len(cert.hi_num) == len(cert.lo_num) and cert.hi_num < cert.lo_num)
            ):
                raise ValueError("invalid rational interval endpoints")
    except ValueError as exc:
        return CertificateVerification(ok=False, status="INTERVAL_MISMATCH", detail=str(exc))

    expected_interval_sha = _compute_interval_sha256(
        cert.algorithm,
        cert.base,
        cert.lo_num,
        cert.hi_num,
        cert.den,
        cert.max_terms,
        cert.guarantee_level,
        cert.guard,
    )
    expected_terms_sha = _compute_terms_sha256(cert.terms)

    if cert.interval_sha256 != expected_interval_sha:
        return CertificateVerification(
            ok=False,
            status="HASH_MISMATCH",
            detail="interval_sha256 does not match canonical interval metadata",
            expected_terms_sha256=expected_terms_sha,
            expected_interval_sha256=expected_interval_sha,
        )
    if cert.terms_sha256 != expected_terms_sha:
        return CertificateVerification(
            ok=False,
            status="HASH_MISMATCH",
            detail="terms_sha256 does not match certified terms",
            expected_terms_sha256=expected_terms_sha,
            expected_interval_sha256=expected_interval_sha,
        )

    if not recompute:
        return CertificateVerification(
            ok=True,
            status="OK",
            detail="hashes verified (recompute=False)",
            expected_terms_sha256=expected_terms_sha,
            expected_interval_sha256=expected_interval_sha,
        )

    kw: dict[str, Any] = {}
    if cert.max_terms is not None:
        kw["max_terms"] = cert.max_terms
    if cert.guard is not None:
        kw["guard"] = cert.guard

    # A list, or for a rational interval of a built-in map the count of its leading terms 1 and
    # the rest: an Engel or greedy Egyptian interval far above 1 would not fit in a list (#535).
    recomputed: Collection[int]
    # The re-certification of a greedy Egyptian or Lüroth point that stops before the end of
    # its expansion, past bounds that the certificate's own terms widen (#537).
    unresolved: _ExactPointUnresolved | None = None
    if interval_certifier is not None:
        if cert.digits is not None:
            recomputed = certified_interval(
                None, cert.digits, interval_certifier=interval_certifier, **kw
            )
        elif cert.base_digits is not None:
            recomputed = certified_base_interval(
                None, cert.base_digits, base=cert.base, interval_certifier=interval_certifier, **kw
            )
        elif cert.max_terms == 0:
            recomputed = []
        else:
            lo_p = int_from_digits(cert.lo_num)
            hi_p = int_from_digits(cert.hi_num)
            den_p = int_from_digits(cert.den)
            raw = interval_certifier(
                Fraction(lo_p, den_p), Fraction(hi_p, den_p), cert.max_terms
            )
            recomputed = [
                int(t) for t in (raw[: cert.max_terms] if cert.max_terms is not None else raw)
            ]
    elif expansion is not None:
        if cert.digits is not None:
            recomputed = certified_interval(
                expansion,
                cert.digits,
                assume_interval_cylinders=assume_interval_cylinders,
                **kw,
            )
        elif cert.base_digits is not None:
            recomputed = certified_base_interval(
                expansion,
                cert.base_digits,
                base=cert.base,
                assume_interval_cylinders=assume_interval_cylinders,
                **kw,
            )
        else:
            lo_v = _digits_to_mpz_or_int(cert.lo_num)
            hi_v = _digits_to_mpz_or_int(cert.hi_num)
            den_v = _digits_to_mpz_or_int(cert.den)
            target_e, partial_kw_e, has_args_e = _unwrap_partial_chain(expansion)
            extra_kw_e = {
                k: v for k, v in partial_kw_e.items() if k not in ("max_terms", "guard")
            }
            eff_guard_e = (
                cert.guard if cert.guard is not None else partial_kw_e.get("guard", 40)
            )
            if not has_args_e and target_e in _FUNC_TO_NAME and not extra_kw_e:
                try:
                    recomputed = _builtin_rational_interval_runs(
                        _FUNC_TO_NAME[target_e],
                        expansion,
                        lo_v,
                        hi_v,
                        den_v,
                        cert.max_terms,
                        cert.guard,
                        allow_fast=(eff_guard_e == 40),
                        archived=cert.terms,
                    )
                except _ExactPointUnresolved as exc:
                    unresolved, recomputed = exc, ()
            else:
                recomputed = [
                    int(t)
                    for t in common_prefix(
                        expansion(lo_v, den_v, **kw),
                        expansion(hi_v, den_v, **kw),
                    )
                ]
    else:
        if cert.guarantee_level != GUARANTEE_BUILTIN:
            return CertificateVerification(
                ok=False,
                status="UNSUPPORTED_ALGORITHM",
                detail=(
                    f"certificate guarantee_level is {cert.guarantee_level!r}; pass "
                    "expansion=... or interval_certifier=... to verify_certificate()"
                ),
                expected_terms_sha256=expected_terms_sha,
                expected_interval_sha256=expected_interval_sha,
            )
        canonical_algo = _ALGORITHM_ALIASES.get(cert.algorithm, cert.algorithm)
        if canonical_algo not in _BUILTIN_ALGORITHMS:
            return CertificateVerification(
                ok=False,
                status="UNSUPPORTED_ALGORITHM",
                detail=(
                    f"algorithm {cert.algorithm!r} is not built-in; pass expansion=... or "
                    "interval_certifier=... to verify_certificate()"
                ),
                expected_terms_sha256=expected_terms_sha,
                expected_interval_sha256=expected_interval_sha,
            )
        fn = _BUILTIN_ALGORITHMS[canonical_algo]
        if cert.digits is not None:
            recomputed = certified_interval(fn, cert.digits, **kw)
        elif cert.base_digits is not None:
            recomputed = certified_base_interval(fn, cert.base_digits, base=cert.base, **kw)
        else:
            lo_v = _digits_to_mpz_or_int(cert.lo_num)
            hi_v = _digits_to_mpz_or_int(cert.hi_num)
            den_v = _digits_to_mpz_or_int(cert.den)
            try:
                recomputed = _builtin_rational_interval_runs(
                    canonical_algo, fn, lo_v, hi_v, den_v, cert.max_terms, cert.guard,
                    archived=cert.terms,
                )
            except _ExactPointUnresolved as exc:
                unresolved, recomputed = exc, ()

    if unresolved is not None:
        return _unresolved_point_verdict(
            cert, unresolved, strict_maximal, expected_terms_sha, expected_interval_sha
        )
    cert_terms = cert.terms
    n_cert = len(cert_terms)
    n_exp = _term_count(recomputed)

    # The calls of `all(a == b for a, b in zip(cert_terms, recomputed))`, in the same order
    # and stopping at the same term, without a Python frame per term (#509).
    if n_cert <= n_exp and all(map(operator.eq, cert_terms, recomputed)):
        if n_cert == n_exp:
            ok_detail = (
                (
                    f"verified {n_cert} terms for {cert.algorithm} under the "
                    f"user-assumed interval-cylinder hypothesis "
                    f"(not independently proved for custom expanders)"
                )
                if cert.guarantee_level == GUARANTEE_USER_ASSUMED
                else f"verified {n_cert} certified terms for {cert.algorithm}"
            )
            return CertificateVerification(
                ok=True,
                status="OK",
                detail=ok_detail,
                expected_terms_sha256=expected_terms_sha,
                expected_interval_sha256=expected_interval_sha,
            )
        if strict_maximal:
            return CertificateVerification(
                ok=False,
                status="NON_MAXIMAL_PREFIX",
                detail=(
                    (
                        f"archived {n_cert} terms form a strict prefix of the "
                        f"{_canonical_int_str(n_exp)} maximal terms returned by the current engine "
                        f"(strict_maximal=True)"
                    )
                    if cert.guarantee_level == GUARANTEE_USER_ASSUMED
                    else (
                        f"archived {n_cert} terms form a strict certified prefix of the "
                        f"{_canonical_int_str(n_exp)} maximal terms certified by the current engine "
                        f"(strict_maximal=True)"
                    )
                ),
                expected_terms_sha256=expected_terms_sha,
                expected_interval_sha256=expected_interval_sha,
            )
        prefix_detail = (
            (
                f"verified {n_cert} archived terms for {cert.algorithm}; "
                f"archived prefix matches under the user-assumed interval-cylinder hypothesis "
                f"(not independently proved for custom expanders), while the current engine "
                f"returns a longer prefix of length {_canonical_int_str(n_exp)}"
            )
            if cert.guarantee_level == GUARANTEE_USER_ASSUMED
            else (
                f"verified {n_cert} archived certified terms for {cert.algorithm}; "
                f"all archived terms remain mathematically certified (current engine certifies "
                f"a longer maximal prefix of length {_canonical_int_str(n_exp)})"
            )
        )
        return CertificateVerification(
            ok=True,
            status="OK_PREFIX_CERTIFIED",
            detail=prefix_detail,
            expected_terms_sha256=expected_terms_sha,
            expected_interval_sha256=expected_interval_sha,
        )

    return CertificateVerification(
        ok=False,
        status="TERMS_MISMATCH",
        detail=(
            f"re-certified {_canonical_int_str(n_exp)} terms do not match certificate "
            f"({n_cert} terms)"
        ),
        expected_terms_sha256=expected_terms_sha,
        expected_interval_sha256=expected_interval_sha,
    )


def _certify_decimal_prefix_or_full(
    algo_name: str,
    digits: str,
    max_terms: int,
    get_bounds: Callable[[], tuple[int, int, int]],
) -> list[int]:
    """Use prefix-doubling for finite ``max_terms``, falling back to shared parsed bounds."""
    k = 32
    n_len = len(digits)
    while k * 16 < n_len * 15:
        prefix = digits[:k]
        if algo_name == "continued_fraction":
            res = _certified_cf_block_recursive(prefix, max_terms=max_terms)
        elif algo_name == "greedy_egyptian":
            res = _certified_greedy_digits(prefix, max_terms=max_terms)
        else:
            res = _certified_block_recursive(algo_name, prefix, max_terms=max_terms)
        if len(res) >= max_terms:
            return res[:max_terms]
        k *= 2
    lo_v, hi_v, den_v = get_bounds()
    return _recertify_rational_interval(algo_name, lo_v, hi_v, den_v, max_terms)


def certify_decimal_maps(
    digits: str,
    maps: Sequence[str] | None = None,
    *,
    base: int = 10,
    max_terms: int | None = None,
) -> dict[str, ExpansionCertificate]:
    """Certify multiple built-in maps over the same decimal interval in a single pass.

    Parses ``digits`` into an exact integer and computes ``base ** len(digits)`` at
    most once, reusing the shared rational interval ``(lo, lo + 1, den)`` and
    canonical interval strings across every requested map instead of re-parsing
    ``digits`` for each map.

    Guarantee: Certified (builtin_interval_cylinder for all built-in maps).
    """
    from . import __version__

    if isinstance(base, bool) or not isinstance(base, int) or base < 2:
        raise ValueError(f"base must be >= 2, got {base}")
    if not isinstance(digits, str):
        raise TypeError(f"digits must be str, got {type(digits).__name__}")
    if base != 10:
        raise ValueError(
            "string digits are only supported for base=10; pass a Sequence[int] to certify_expansion"
        )
    _validate_decimal_digits(digits)
    max_terms = _validate_max_terms(max_terms)

    if maps is None:
        selected_maps = tuple(_BUILTIN_ALGORITHMS.keys())
    else:
        if isinstance(maps, (str, bytes)):
            raise TypeError("maps must be a sequence of algorithm names, not str/bytes")
        resolved: list[str] = []
        seen: set[str] = set()
        for raw_name in maps:
            if not isinstance(raw_name, str):
                raise TypeError(f"map name must be str, got {type(raw_name).__name__}")
            key = _ALGORITHM_ALIASES.get(raw_name, raw_name)
            if key not in _BUILTIN_ALGORITHMS:
                valid = ", ".join(sorted(_BUILTIN_ALGORITHMS))
                raise ValueError(f"unknown algorithm {raw_name!r}; expected one of: {valid}")
            if key not in seen:
                seen.add(key)
                resolved.append(key)
        selected_maps = tuple(resolved)

    if not selected_maps:
        return {}

    n_len = len(digits)
    if n_len == 0:
        lo_num, hi_num, den_str = "0", "1", "1"
    else:
        lo_num = digits.lstrip("0") or "0"
        hi_num = _increment_decimal_str(digits)
        den_str = "1" + "0" * n_len

    engine = _active_engine()
    parsed_bounds: tuple[int, int, int] | None = None

    def _get_bounds() -> tuple[int, int, int]:
        nonlocal parsed_bounds
        if parsed_bounds is None:
            if _backend.gmpy2 is not None:
                lo_v = _digits_to_mpz_or_int(digits)
                den_v = _backend.gmpy2.mpz(base) ** n_len
            else:
                lo_v = int_from_digits(digits)
                den_v = base ** n_len
            parsed_bounds = (lo_v, lo_v + 1, den_v)
        return parsed_bounds

    results: dict[str, ExpansionCertificate] = {}
    for algo_name in selected_maps:
        if n_len == 0 or max_terms == 0:
            terms_list: list[int] = []
        elif max_terms is not None and max_terms > 0 and n_len > 64:
            terms_list = _certify_decimal_prefix_or_full(
                algo_name, digits, max_terms, _get_bounds
            )
        else:
            lo_v, hi_v, den_v = _get_bounds()
            terms_list = _recertify_rational_interval(algo_name, lo_v, hi_v, den_v, max_terms)

        terms_tuple = tuple(map(int, terms_list))
        results[algo_name] = ExpansionCertificate(
            algorithm=algo_name,
            base=base,
            digits=digits,
            base_digits=None,
            lo_num=lo_num,
            hi_num=hi_num,
            den=den_str,
            max_terms=max_terms,
            terms=terms_tuple,
            terms_sha256=_compute_terms_sha256(terms_tuple),
            interval_sha256=_compute_interval_sha256(
                algo_name,
                base,
                lo_num,
                hi_num,
                den_str,
                max_terms,
                GUARANTEE_BUILTIN,
                None,
            ),
            ceexp_version=__version__,
            engine=engine,
            guarantee_level=GUARANTEE_BUILTIN,
            guard=None,
            schema_version=SCHEMA_VERSION,
        )
    return results


def _certify_batch_worker(task: tuple[str, str]) -> ExpansionCertificate:
    """Module-level picklable worker for ``certify_batch``."""
    expansion, digits = task
    return certify_expansion(expansion, digits)


def certify_batch(
    tasks: Sequence[tuple[str, str]],
    *,
    max_workers: int | None = None,
) -> list[ExpansionCertificate]:
    """Certify a batch of ``(expansion, digits)`` tasks, optionally in parallel processes.

    Uses ``concurrent.futures.ProcessPoolExecutor`` when ``len(tasks) > 1`` and
    ``max_workers != 1``, falling back cleanly to in-process execution when
    ``len(tasks) <= 1`` or ``max_workers == 1``.

    Guarantee: Certified (builtin_interval_cylinder for built-in maps).
    """
    if max_workers is not None:
        if isinstance(max_workers, bool) or not isinstance(max_workers, int):
            raise TypeError(f"max_workers must be int or None, got {type(max_workers).__name__}")
        if max_workers < 1:
            raise ValueError(f"max_workers must be >= 1, got {max_workers}")

    task_list: list[tuple[str, str]] = []
    for item in tasks:
        if not isinstance(item, tuple) or len(item) != 2:
            raise ValueError("each task must be a (expansion, digits) 2-tuple")
        expansion, digits = item
        if not isinstance(expansion, str) or not isinstance(digits, str):
            raise TypeError("each task must be a (str, str) tuple of (expansion, digits)")
        _resolve_expander(expansion, None, None, None, None)
        _validate_decimal_digits(digits)
        task_list.append((expansion, digits))

    if not task_list:
        return []
    if len(task_list) <= 1 or max_workers == 1:
        return [_certify_batch_worker(task) for task in task_list]

    with concurrent.futures.ProcessPoolExecutor(max_workers=max_workers) as executor:
        return list(executor.map(_certify_batch_worker, task_list))


__all__ = [
    "CertificateVerification",
    "ExpansionCertificate",
    "certify_batch",
    "certify_decimal_maps",
    "certify_expansion",
    "certify_rational_interval",
    "verify_certificate",
]
