"""Exportable, independently verifiable interval-certification certificates.

Implements a lightweight, pure-stdlib certificate artifact (``ExpansionCertificate``)
recording the mathematical provenance of a certified expansion prefix over an exact
rational interval ``[lo_num / den, hi_num / den]``, together with SHA-256 digests of
both the interval specification and the certified term sequence, JSON serialization,
and stateless independent verification (``verify_certificate``).
"""
from __future__ import annotations

import functools
import hashlib
import json
import sys
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction
from typing import Any

from . import expansions as _exp
from .constant import int_from_base_digits, int_from_digits, int_to_digits
from .expansions import (
    _certify_rec,
    _certify_rec_cf,
    _validate_decimal_digits,
    _validate_max_terms,
    certified_base_interval,
    certified_interval,
    common_prefix,
    continued_fraction,
    engel,
    greedy_egyptian,
    luroth,
    pierce,
)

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


def _active_engine() -> str:
    return "gmpy2" if _exp.gmpy2 is not None else "stdlib"


def _canonical_int_str(value: int) -> str:
    """Format an arbitrary-size integer as canonical decimal ASCII without str-digit limits."""
    return f"-{int_to_digits(-value)}" if value < 0 else int_to_digits(value)


def _parse_nonneg_decimal(raw: Any, field: str) -> str:
    if not isinstance(raw, str) or not raw:
        raise ValueError(f"{field} must be a non-empty ASCII decimal string")
    _validate_decimal_digits(raw)
    return raw.lstrip("0") or "0"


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
    chars = list(digits)
    i = len(chars) - 1
    while i >= 0 and chars[i] == "9":
        chars[i] = "0"
        i -= 1
    if i >= 0:
        chars[i] = chr(ord(chars[i]) + 1)
        return "".join(chars).lstrip("0") or "0"
    return "1" + "".join(chars)


def _compute_terms_sha256(terms: Sequence[int]) -> str:
    payload = ",".join(_canonical_int_str(int(t)) for t in terms).encode("ascii")
    return hashlib.sha256(b"ceexp:terms:v1:" + payload).hexdigest()


def _compute_interval_sha256(
    algorithm: str,
    base: int,
    lo_num: str,
    hi_num: str,
    den: str,
    max_terms: int | None,
) -> str:
    meta = json.dumps(
        {
            "algorithm": algorithm,
            "base": base,
            "den": den,
            "hi_num": hi_num,
            "lo_num": lo_num,
            "max_terms": max_terms,
        },
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")
    return hashlib.sha256(b"ceexp:interval:v1:" + meta).hexdigest()


def _resolve_algorithm_arg(
    expansion: str | Callable[..., list[int]] | None,
    algorithm: str | None,
) -> tuple[str, Callable[..., list[int]] | None]:
    if expansion is None:
        return algorithm or "custom", None
    if isinstance(expansion, str):
        key = _ALGORITHM_ALIASES.get(expansion, expansion)
        if key not in _BUILTIN_ALGORITHMS:
            valid = ", ".join(sorted(_BUILTIN_ALGORITHMS))
            raise ValueError(f"unknown algorithm {expansion!r}; expected one of: {valid}")
        return algorithm or key, _BUILTIN_ALGORITHMS[key]
    target: Callable[..., list[int]] = expansion
    if isinstance(target, functools.partial) and not target.args:
        target = target.func
    if target in _FUNC_TO_NAME:
        return algorithm or _FUNC_TO_NAME[target], expansion
    inferred = getattr(expansion, "__name__", type(expansion).__name__)
    return algorithm or str(inferred), expansion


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
        limit = sys.get_int_max_str_digits()
        # Keep standard JSON ints when within Python's str-digit limit; fall back to
        # exact decimal strings for huge denominators (e.g. deep greedy Egyptian terms).
        if limit == 0 or all(abs(t).bit_length() * _exp.LOG10_2 < limit - 16 for t in self.terms):
            serialized_terms: list[int] | list[str] = list(self.terms)
        else:
            serialized_terms = [_canonical_int_str(t) for t in self.terms]
        return {
            "schema_version": 1,
            "algorithm": self.algorithm,
            "base": self.base,
            "digits": self.digits,
            "base_digits": list(self.base_digits) if self.base_digits is not None else None,
            "lo_num": self.lo_num,
            "hi_num": self.hi_num,
            "den": self.den,
            "max_terms": self.max_terms,
            "terms": serialized_terms,
            "terms_sha256": self.terms_sha256,
            "interval_sha256": self.interval_sha256,
            "ceexp_version": self.ceexp_version,
            "engine": self.engine,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> ExpansionCertificate:
        """Deserialize an ``ExpansionCertificate`` from a dictionary."""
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
        if schema_version != 1:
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
        elif isinstance(raw_base_digits, list | tuple):
            parsed_bd: list[int] = []
            for d in raw_base_digits:
                if isinstance(d, bool) or not isinstance(d, int):
                    raise ValueError(f"base_digits must contain integers, got {d!r}")
                parsed_bd.append(d)
            base_digits = tuple(parsed_bd)
        else:
            raise ValueError("base_digits must be a sequence of ints or None")
        max_terms = data.get("max_terms", None)
        if max_terms is not None:
            if isinstance(max_terms, bool) or not isinstance(max_terms, int):
                raise ValueError(f"max_terms must be int or None, got {max_terms!r}")
            _validate_max_terms(max_terms)
        raw_terms = data["terms"]
        if not isinstance(raw_terms, list | tuple):
            raise ValueError("terms must be a sequence")
        terms = tuple(_parse_int_term(t) for t in raw_terms)
        for fld in ("terms_sha256", "interval_sha256", "ceexp_version", "engine"):
            if not isinstance(data[fld], str):
                raise ValueError(f"{fld} must be a string")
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
        )

    def to_json(self, *, indent: int | None = None) -> str:
        """Serialize the certificate to a deterministic JSON string."""
        return json.dumps(self.to_dict(), sort_keys=True, indent=indent)

    @classmethod
    def from_json(cls, payload: str) -> ExpansionCertificate:
        """Deserialize an ``ExpansionCertificate`` from a JSON string."""
        data = json.loads(payload)
        if not isinstance(data, dict):
            raise ValueError("certificate JSON root must be an object")
        return cls.from_dict(data)


@dataclass(frozen=True)
class CertificateVerification:
    """Result of stateless independent verification via ``verify_certificate``."""

    ok: bool
    status: str  # "OK", "HASH_MISMATCH", "INTERVAL_MISMATCH", "TERMS_MISMATCH", "UNSUPPORTED_ALGORITHM"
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
    interval_certifier: Callable[[Fraction, Fraction, int | None], list[int]] | None = None,
    assume_interval_cylinders: bool = False,
    algorithm: str | None = None,
) -> ExpansionCertificate:
    """Certify an expansion prefix and return an exportable ``ExpansionCertificate``.

    Accepts either a built-in algorithm name (``"engel"``, ``"pierce"``, ``"luroth"``,
    ``"continued_fraction"``, ``"greedy_egyptian"``), a callable expansion function, or
    ``expansion=None`` together with an exact ``interval_certifier(lo, hi, max_terms)``.
    """
    from . import __version__

    if expansion is not None and interval_certifier is not None:
        raise ValueError("pass either expansion or interval_certifier, not both")
    if expansion is None and interval_certifier is None:
        raise ValueError("either expansion or interval_certifier must be provided")
    max_terms = _validate_max_terms(max_terms)
    if base < 2:
        raise ValueError(f"base must be >= 2, got {base}")

    algo_name, fn = _resolve_algorithm_arg(expansion, algorithm)
    if expansion is None and interval_certifier is not None and algorithm is None:
        algo_name = getattr(interval_certifier, "__name__", "custom")

    kw: dict[str, Any] = {}
    if max_terms is not None:
        kw["max_terms"] = max_terms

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
        if not digits:
            lo_num, hi_num, den = "0", "1", "1"
        else:
            lo_num = digits.lstrip("0") or "0"
            hi_num = _increment_decimal_str(digits)
            den = "1" + "0" * len(digits)
        digits_field: str | None = digits
        base_digits_field: tuple[int, ...] | None = None
    else:
        bd_tuple = tuple(int(d) for d in digits)
        terms_list = certified_base_interval(
            fn,
            bd_tuple,
            base=base,
            interval_certifier=interval_certifier,
            assume_interval_cylinders=assume_interval_cylinders,
            **kw,
        )
        if not bd_tuple:
            lo_num, hi_num, den = "0", "1", "1"
        else:
            lo_int = int_from_base_digits(bd_tuple, base)
            den_int = base ** len(bd_tuple)
            lo_num = int_to_digits(lo_int)
            hi_num = int_to_digits(lo_int + 1)
            den = int_to_digits(den_int)
        digits_field = None
        base_digits_field = bd_tuple

    terms_tuple = tuple(int(t) for t in terms_list)
    return ExpansionCertificate(
        algorithm=algo_name,
        base=base,
        digits=digits_field,
        base_digits=base_digits_field,
        lo_num=lo_num,
        hi_num=hi_num,
        den=den,
        max_terms=max_terms,
        terms=terms_tuple,
        terms_sha256=_compute_terms_sha256(terms_tuple),
        interval_sha256=_compute_interval_sha256(
            algo_name, base, lo_num, hi_num, den, max_terms
        ),
        ceexp_version=__version__,
        engine=_active_engine(),
    )


def _recertify_rational_interval(
    algo: str,
    lo: int,
    hi: int,
    den: int,
    max_terms: int | None,
) -> list[int]:
    """Re-certify a built-in expansion directly on the rational interval [lo/den, hi/den]."""
    if max_terms == 0:
        return []
    if _exp.gmpy2 is not None:
        lo_v: int = _exp.gmpy2.mpz(lo)
        hi_v: int = _exp.gmpy2.mpz(hi)
        den_v: int = _exp.gmpy2.mpz(den)
    else:
        lo_v, hi_v, den_v = lo, hi, den
    if algo == "continued_fraction":
        return _certify_rec_cf(lo_v, den_v, hi_v, den_v, max_terms)
    if algo in ("engel", "pierce", "luroth"):
        if lo_v <= 0 or hi_v <= lo_v:
            return []
        if algo == "pierce" and hi_v >= den_v:
            return []
        return _certify_rec(algo, lo_v, hi_v, den_v, max_terms, 4096)
    if algo == "greedy_egyptian":
        kw: dict[str, Any] = {"max_terms": max_terms} if max_terms is not None else {}
        return [
            int(t)
            for t in common_prefix(
                greedy_egyptian(lo_v, den_v, **kw),
                greedy_egyptian(hi_v, den_v, **kw),
            )
        ]
    raise ValueError(f"unsupported built-in algorithm: {algo!r}")


def verify_certificate(
    cert: ExpansionCertificate,
    *,
    recompute: bool = True,
    expansion: Callable[..., list[int]] | None = None,
    interval_certifier: Callable[[Fraction, Fraction, int | None], list[int]] | None = None,
    assume_interval_cylinders: bool = False,
) -> CertificateVerification:
    """Independently verify an ``ExpansionCertificate`` without mutating state.

    Checks:
      1. Structural consistency of ``base``, ``lo_num``, ``hi_num``, ``den``, and
         ``digits`` / ``base_digits`` (when present).
      2. Deterministic SHA-256 integrity of ``interval_sha256`` and ``terms_sha256``.
      3. When ``recompute=True`` (default), independently re-certifies the interval
         and verifies exact equality with ``cert.terms``.
    """
    if expansion is not None and interval_certifier is not None:
        raise ValueError("pass either expansion or interval_certifier, not both")

    try:
        if cert.base < 2:
            raise ValueError(f"base must be >= 2, got {cert.base}")
        lo_norm = _parse_nonneg_decimal(cert.lo_num, "lo_num")
        hi_norm = _parse_nonneg_decimal(cert.hi_num, "hi_num")
        den_norm = _parse_nonneg_decimal(cert.den, "den")
        if cert.lo_num != lo_norm or cert.hi_num != hi_norm or cert.den != den_norm:
            raise ValueError("lo_num, hi_num, and den must be canonical decimal strings")
        lo_int = int_from_digits(cert.lo_num)
        hi_int = int_from_digits(cert.hi_num)
        den_int = int_from_digits(cert.den)
        if den_int <= 0 or hi_int < lo_int:
            raise ValueError("invalid rational interval endpoints")
        if cert.max_terms is not None and cert.max_terms < 0:
            raise ValueError("max_terms must be non-negative or None")
        if cert.digits is not None:
            if cert.base != 10:
                raise ValueError("digits field requires base == 10")
            _validate_decimal_digits(cert.digits)
            if cert.digits == "":
                exp_lo, exp_hi, exp_den = "0", "1", "1"
            else:
                exp_lo = cert.digits.lstrip("0") or "0"
                exp_hi = _increment_decimal_str(cert.digits)
                exp_den = "1" + "0" * len(cert.digits)
            if (cert.lo_num, cert.hi_num, cert.den) != (exp_lo, exp_hi, exp_den):
                raise ValueError("digits do not match interval endpoints (lo_num, hi_num, den)")
        if cert.base_digits is not None:
            if any(d < 0 or d >= cert.base for d in cert.base_digits):
                raise ValueError("base_digits out of range for base")
            if len(cert.base_digits) == 0:
                exp_lo_b, exp_hi_b, exp_den_b = "0", "1", "1"
            else:
                lo_b = int_from_base_digits(cert.base_digits, cert.base)
                den_b = cert.base ** len(cert.base_digits)
                exp_lo_b = int_to_digits(lo_b)
                exp_hi_b = int_to_digits(lo_b + 1)
                exp_den_b = int_to_digits(den_b)
            if (cert.lo_num, cert.hi_num, cert.den) != (exp_lo_b, exp_hi_b, exp_den_b):
                raise ValueError(
                    "base_digits do not match interval endpoints (lo_num, hi_num, den)"
                )
    except ValueError as exc:
        return CertificateVerification(ok=False, status="INTERVAL_MISMATCH", detail=str(exc))

    expected_interval_sha = _compute_interval_sha256(
        cert.algorithm, cert.base, cert.lo_num, cert.hi_num, cert.den, cert.max_terms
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

    if interval_certifier is not None:
        if cert.digits is not None:
            recomputed = certified_interval(
                None, cert.digits, interval_certifier=interval_certifier, **kw
            )
        elif cert.base_digits is not None:
            recomputed = certified_base_interval(
                None, cert.base_digits, base=cert.base, interval_certifier=interval_certifier, **kw
            )
        else:
            raw = interval_certifier(
                Fraction(lo_int, den_int), Fraction(hi_int, den_int), cert.max_terms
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
            recomputed = [
                int(t)
                for t in common_prefix(
                    expansion(lo_int, den_int, **kw),
                    expansion(hi_int, den_int, **kw),
                )
            ]
    else:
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
            recomputed = _recertify_rational_interval(
                canonical_algo, lo_int, hi_int, den_int, cert.max_terms
            )

    if tuple(recomputed) != cert.terms:
        return CertificateVerification(
            ok=False,
            status="TERMS_MISMATCH",
            detail=(
                f"re-certified {len(recomputed)} terms do not match certificate "
                f"({len(cert.terms)} terms)"
            ),
            expected_terms_sha256=expected_terms_sha,
            expected_interval_sha256=expected_interval_sha,
        )

    return CertificateVerification(
        ok=True,
        status="OK",
        detail=f"verified {len(cert.terms)} certified terms for {cert.algorithm}",
        expected_terms_sha256=expected_terms_sha,
        expected_interval_sha256=expected_interval_sha,
    )


__all__ = [
    "CertificateVerification",
    "ExpansionCertificate",
    "certify_expansion",
    "verify_certificate",
]
