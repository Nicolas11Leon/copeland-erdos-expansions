"""Unified exact and interval-certified Oppenheim expansion engine.

Implements general Oppenheim expansions on ``(0, 1]`` for any positive rational
parameter pair ``(h(a), g(a))`` satisfying ``0 < h(a) / g(a) <= a - 1`` (for
``a >= 2``):

    a_k = ceil(1 / x_k)   (with optional closed-cylinder rule a(1) = 2 for Luroth),
    x_{k+1} = (a_k * x_k - 1) * h(a_k) / g(a_k).

Classical special cases are provided as preset :class:`OppenheimScheme` objects:

- :data:`ENGEL`: ``h(a) = 1, g(a) = 1, unit_term = 1``
- :data:`LUROTH`: ``h(a) = a - 1, g(a) = 1, unit_term = 2``
- :data:`SYLVESTER`: ``h(a) = 1, g(a) = a, unit_term = 1`` (greedy Egyptian)
- :data:`CANTOR_PRODUCT`: ``h(a) = 1, g(a) = a + 1, unit_term = 1``

All point expansions and interval certifications use exact integer and
``fractions.Fraction`` arithmetic only (zero IEEE-754 ``float64``) and produce
bit-for-bit identical results under both ``gmpy2`` and pure-Python ``stdlib``
backends.
"""
from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from fractions import Fraction
import math

from . import _backend
from .certificate import ExpansionCertificate, certify_rational_interval
from .expansions import _ceil_div_rem, _luroth_unit_endpoint_count, _validate_max_terms


def _const_one(a: int) -> int:
    return 1


def _identity(a: int) -> int:
    return a


def _minus_one(a: int) -> int:
    return a - 1


def _plus_one(a: int) -> int:
    return a + 1


@dataclass(frozen=True)
class OppenheimScheme:
    """Parameterization of a generalized Oppenheim expansion on ``(0, 1]``.

    Attributes:
        name: Human-readable canonical scheme identifier.
        h: Numerator multiplier ``h(a) > 0`` returning an exact ``int`` or ``Fraction``.
        g: Denominator multiplier ``g(a) > 0`` returning an exact ``int`` or ``Fraction``.
        unit_term: Term assigned at ``x = 1``: ``1`` for the standard
            ``ceil(1 / x)`` rule (terminating at ``[1]``, as in Engel/Sylvester),
            or ``2`` for the closed cylinder ``I_2 = [1/2, 1]`` (as in Luroth).
    """

    name: str
    h: Callable[[int], int | Fraction]
    g: Callable[[int], int | Fraction] = _const_one
    unit_term: int = 1

    def __post_init__(self) -> None:
        if not isinstance(self.name, str) or not self.name:
            raise ValueError("scheme name must be a non-empty string")
        if not callable(self.h):
            raise TypeError("scheme.h must be callable")
        if not callable(self.g):
            raise TypeError("scheme.g must be callable")
        if isinstance(self.unit_term, bool) or self.unit_term not in (1, 2):
            raise ValueError(f"unit_term must be 1 or 2, got {self.unit_term!r}")

    def interval_certifier(self) -> Callable[[Fraction, Fraction, int | None], list[int]]:
        """Return a 3-argument ``interval_certifier(lo, hi, max_terms)`` bound to this scheme.

        Guarantee: Certified (exact integer/Fraction outward-rounded interval arithmetic).
        """
        return make_oppenheim_certifier(self)


ENGEL = OppenheimScheme(name="engel", h=_const_one, g=_const_one, unit_term=1)
LUROTH = OppenheimScheme(name="luroth", h=_minus_one, g=_const_one, unit_term=2)
SYLVESTER = OppenheimScheme(name="sylvester", h=_const_one, g=_identity, unit_term=1)
CANTOR_PRODUCT = OppenheimScheme(name="cantor_product", h=_const_one, g=_plus_one, unit_term=1)


def _to_positive_rational(val: int | Fraction, label: str, a: int) -> tuple[int, int]:
    if isinstance(val, bool) or not isinstance(val, int | Fraction):
        raise TypeError(f"{label}({a}) must return int or Fraction, got {type(val).__name__}")
    if isinstance(val, int):
        if val <= 0:
            raise ValueError(f"{label}({a}) must be positive, got {val}")
        return val, 1
    if val <= 0:
        raise ValueError(f"{label}({a}) must be positive, got {val}")
    return val.numerator, val.denominator


def _eval_scheme_ratio(scheme: OppenheimScheme, a: int) -> tuple[int, int]:
    """Return reduced positive ``(num, den)`` for ``h(a) / g(a)`` and check ``<= a - 1``."""
    h_num, h_den = _to_positive_rational(scheme.h(a), "h", a)
    g_num, g_den = _to_positive_rational(scheme.g(a), "g", a)
    num = h_num * g_den
    den = g_num * h_den
    if a >= 2 and num > (a - 1) * den:
        raise ValueError(
            f"Oppenheim scheme {scheme.name!r} violates h(a)/g(a) <= a - 1 at a={a}: "
            f"{Fraction(num, den)} > {a - 1}"
        )
    divisor = math.gcd(num, den)
    return num // divisor, den // divisor


def _to_backend_int(value: int) -> int:
    if _backend.gmpy2 is not None:
        out: int = _backend.gmpy2.mpz(value)
        return out
    return int(value)


def _gcd_int(a: int, b: int) -> int:
    if _backend.gmpy2 is not None:
        out: int = _backend.gmpy2.gcd(a, b)
        return out
    return math.gcd(a, b)


# The Rust kernels of ceexp-core (contract version 15) run the loops of
# oppenheim_expansion and oppenheim_interval_certifier for the schemes whose h and g are
# among the four functions below, which include ENGEL, LUROTH, SYLVESTER and
# CANTOR_PRODUCT. They evaluate h(a)/g(a) and check it as _eval_scheme_ratio does; when
# a check fails, or the orbit of an exact rational is periodic, they raise and the
# Python loop runs, which raises its own message. With gmpy2 installed and the auto
# backend, a call keeps the gmpy2 path above the size of the denominator from which
# GMP's arithmetic is faster than the kernels' (ADR-0005 §4; docs/native/contract.md,
# measured again in 4.2.0 on the integer engine of 4.1.0, #426): 2**12 bits for points
# when g is not 1. The interval kernel was faster at every size measured, by a margin that
# held up to the largest, 1,262,612 digits (4,194,307 bits), and when g is 1 the point
# kernel keeps the denominator unreduced and is faster at every size measured: neither has
# a threshold (None).
_NATIVE_FACTORS: tuple[tuple[Callable[[int], int], str], ...] = (
    (_const_one, "1"),
    (_identity, "a"),
    (_minus_one, "a-1"),
    (_plus_one, "a+1"),
)
_NATIVE_GMPY2_MAX_BITS_INTERVAL: int | None = None
_NATIVE_GMPY2_MAX_BITS_POINT = 1 << 12


def _native_factor(fn: object) -> str | None:
    for known, code in _NATIVE_FACTORS:
        if fn is known:
            return code
    return None


def _native_oppenheim(
    kernel: str, scheme: OppenheimScheme, gmpy2_max_bits: int | None, bits: int, *args: int | None
) -> list[int] | None:
    """Terms from the native loop ``kernel``, or None to run the Python loop.

    ``args`` are exact ints (or None for ``max_terms``) and ``bits`` the size of the
    denominator; above ``gmpy2_max_bits`` (None: no limit) the auto backend keeps gmpy2.
    """
    h = _native_factor(scheme.h)
    g = _native_factor(scheme.g)
    if h is None or g is None or _backend.native() is None:
        return None
    if (
        gmpy2_max_bits is not None
        and bits > gmpy2_max_bits
        and _backend.gmpy2 is not None
        and _backend.current_backend() == "auto"
    ):
        return None
    out: list[int] | None = _backend.call_native(kernel, *args, h, g, scheme.unit_term)
    return out


def _validate_rational(value: Fraction | int, label: str) -> Fraction:
    if isinstance(value, bool) or not isinstance(value, Fraction | int):
        raise TypeError(f"{label} must be Fraction or int, got {type(value).__name__}")
    return Fraction(value)


def _validate_scheme(scheme: OppenheimScheme) -> None:
    if not isinstance(scheme, OppenheimScheme):
        raise TypeError(f"scheme must be OppenheimScheme, got {type(scheme).__name__}")


def oppenheim_expansion(
    x: Fraction | int,
    scheme: OppenheimScheme = ENGEL,
    max_terms: int | None = None,
) -> list[int]:
    """Compute the exact Oppenheim expansion of rational ``x`` in ``(0, 1]``.

    Raises ``ValueError`` if ``x`` is outside ``(0, 1]``, if ``scheme`` violates
    positivity or ``h(a) / g(a) <= a - 1``, or if the rational orbit is periodic
    when ``max_terms is None``.

    Guarantee: Exact (exact integer/Fraction arithmetic, zero float64).
    """
    _validate_scheme(scheme)
    max_terms = _validate_max_terms(max_terms)
    x_f = _validate_rational(x, "x")
    if x_f <= 0 or x_f > 1:
        raise ValueError(f"x must be in (0, 1], got {x_f}")
    if max_terms == 0:
        return []
    native = _native_oppenheim(
        "oppenheim_expansion",
        scheme,
        None if scheme.g is _const_one else _NATIVE_GMPY2_MAX_BITS_POINT,
        x_f.denominator.bit_length(),
        x_f.numerator,
        x_f.denominator,
        max_terms,
    )
    if native is not None:
        return native

    num = _to_backend_int(x_f.numerator)
    den = _to_backend_int(x_f.denominator)
    seen: set[tuple[int, int]] | None = set() if max_terms is None else None
    out: list[int] = []

    while num > 0 and (max_terms is None or len(out) < max_terms):
        if seen is not None:
            state = (int(num), int(den))
            if state in seen:
                raise ValueError(
                    f"{scheme.name} expansion of exact rational {x_f} is periodic; "
                    "pass max_terms=... to compute a finite prefix"
                )
            seen.add(state)

        if num == den:
            if scheme.unit_term == 1:
                out.append(1)
                break
            a_v = _to_backend_int(2)
            rem = den
        else:
            a_v, rem = _ceil_div_rem(den, num)

        a = int(a_v)
        r_num, r_den = _eval_scheme_ratio(scheme, a)
        out.append(a)
        if rem == 0:
            break

        # The next point is (rem r_num) / (den r_den), in (0, 1]. When r_den is 1, as in every
        # step of ENGEL and LUROTH, the denominator stays and bounds the numerator: no gcd
        # is needed to keep them small (V421-5.1), and a periodic orbit still repeats one of
        # its states, since the next pair depends on the pair alone.
        num = rem * _to_backend_int(r_num)
        if r_den != 1:
            den *= _to_backend_int(r_den)
            g = _gcd_int(num, den)
            num //= g
            den //= g

    return out


def oppenheim_interval_certifier(
    lo: Fraction | int,
    hi: Fraction | int,
    max_terms: int | None = None,
    *,
    scheme: OppenheimScheme = ENGEL,
) -> list[int]:
    """Certify the longest common Oppenheim prefix over the exact interval ``[lo, hi]``.

    Uses only exact integer/``Fraction`` cylinder containment checks and outward-rounded
    bit-pruning (zero IEEE-754 ``float64``). Returns ``[]`` if ``[lo, hi]`` extends
    outside ``(0, 1]``.

    Guarantee: Certified (exact outward-rounded rational interval arithmetic).
    """
    _validate_scheme(scheme)
    max_terms = _validate_max_terms(max_terms)
    lo_f = _validate_rational(lo, "lo")
    hi_f = _validate_rational(hi, "hi")
    if lo_f < 0:
        raise ValueError(f"lo must be non-negative, got {lo_f}")
    if hi_f < lo_f:
        raise ValueError(f"hi must be >= lo, got lo={lo_f}, hi={hi_f}")
    if max_terms == 0 or lo_f <= 0 or hi_f > 1:
        return []
    if lo_f == hi_f:
        return oppenheim_expansion(lo_f, scheme=scheme, max_terms=max_terms)

    den_int = math.lcm(lo_f.denominator, hi_f.denominator)
    lo_int = lo_f.numerator * (den_int // lo_f.denominator)
    hi_int = hi_f.numerator * (den_int // hi_f.denominator)
    native = _native_oppenheim(
        "oppenheim_interval_certifier",
        scheme,
        _NATIVE_GMPY2_MAX_BITS_INTERVAL,
        den_int.bit_length(),
        lo_int,
        hi_int,
        den_int,
        max_terms,
    )
    if native is not None:
        return native
    lo_v = _to_backend_int(lo_int)
    hi_v = _to_backend_int(hi_int)
    den_v = _to_backend_int(den_int)
    out: list[int] = []

    while lo_v > 0 and hi_v > lo_v and (max_terms is None or len(out) < max_terms):
        if hi_v == den_v:
            if scheme.unit_term == 1:
                break
            if 2 * lo_v < den_v:
                break
            r_num, r_den = _eval_scheme_ratio(scheme, 2)
            if r_num == r_den:
                k = _luroth_unit_endpoint_count(lo_v, den_v)
                if max_terms is not None:
                    k = min(k, max_terms - len(out))
                if k > 0:
                    out.extend([2] * k)
                break
            out.append(2)
            r_num_v = _to_backend_int(r_num)
            r_den_v = _to_backend_int(r_den)
            lo_v = (2 * lo_v - den_v) * r_num_v
            hi_v = den_v * r_num_v
            den_v = den_v * r_den_v
        else:
            a_v, lo_rem = _ceil_div_rem(den_v, lo_v)
            if (a_v - 1) * hi_v >= den_v:
                break
            a = int(a_v)
            r_num, r_den = _eval_scheme_ratio(scheme, a)
            out.append(a)
            if lo_rem == 0:
                break
            hi_rem = lo_rem + a_v * (hi_v - lo_v)
            if r_num == 1 and r_den == 1:
                lo_v, hi_v = lo_rem, hi_rem
            else:
                r_num_v = _to_backend_int(r_num)
                r_den_v = _to_backend_int(r_den)
                lo_v = lo_rem * r_num_v
                hi_v = hi_rem * r_num_v
                den_v = den_v * r_den_v
                if r_den != 1 and den_v.bit_length() <= 2048:
                    g = _gcd_int(_gcd_int(lo_v, hi_v), den_v)
                    if g > 1:
                        lo_v //= g
                        hi_v //= g
                        den_v //= g

        w = (hi_v - lo_v).bit_length()
        d_bits = den_v.bit_length()
        if w > 128 and d_bits > 256:
            s = min(w - 96, d_bits - 128)
            if (lo_v >> s) > 1:
                was_le_one = hi_v <= den_v
                lo_v = (lo_v >> s) - 1
                hi_v = -(-hi_v >> s)
                den_v >>= s
                if was_le_one and hi_v > den_v:
                    hi_v = den_v

    return out


def make_oppenheim_certifier(
    scheme: OppenheimScheme,
) -> Callable[[Fraction, Fraction, int | None], list[int]]:
    """Create a 3-arg ``interval_certifier(lo, hi, max_terms)`` for ``scheme``.

    Guarantee: Certified (exact outward-rounded rational interval arithmetic).
    """
    _validate_scheme(scheme)

    def _certifier(
        lo: Fraction, hi: Fraction, max_terms: int | None = None
    ) -> list[int]:
        return oppenheim_interval_certifier(lo, hi, max_terms, scheme=scheme)

    _certifier.__name__ = f"oppenheim_{scheme.name}"
    _certifier.__qualname__ = f"oppenheim_{scheme.name}"
    return _certifier


def certify_oppenheim(
    lo: Fraction | int,
    hi: Fraction | int | None = None,
    scheme: OppenheimScheme = ENGEL,
    *,
    max_terms: int | None = None,
    algorithm: str | None = None,
) -> ExpansionCertificate:
    """Certify an Oppenheim expansion prefix on ``[lo, hi]`` (or point ``[lo, lo]``).

    Delegates to :func:`ceexp.certificate.certify_rational_interval` using
    ``interval_certifier=make_oppenheim_certifier(scheme)`` so the returned
    :class:`ceexp.certificate.ExpansionCertificate` is JSON-serializable and
    verifiable via ``verify_certificate(cert, interval_certifier=...)``.

    Guarantee: Certified (custom_interval_certifier via exact Oppenheim interval arithmetic).
    """
    _validate_scheme(scheme)
    if algorithm is not None and (not isinstance(algorithm, str) or not algorithm):
        raise ValueError("algorithm must be a non-empty string or None")
    hi_eff = lo if hi is None else hi
    algo_name = algorithm if algorithm is not None else f"oppenheim:{scheme.name}"
    certifier = make_oppenheim_certifier(scheme)
    return certify_rational_interval(
        None,
        lo,
        hi_eff,
        max_terms=max_terms,
        interval_certifier=certifier,
        algorithm=algo_name,
    )


def reconstruct_oppenheim(
    terms: Sequence[int],
    scheme: OppenheimScheme = ENGEL,
) -> Fraction:
    """Reconstruct the exact rational sum of a finite Oppenheim prefix under ``scheme``.

    Guarantee: Exact (Horner summation in exact integers, reduced once at the end).
    """
    _validate_scheme(scheme)
    # The sum is num / den, reduced once at the end: a gcd per term took most of the time
    # (V421-5.1). It is 0 only before the first term, when den is 1.
    num, den = 0, 1
    for idx in range(len(terms) - 1, -1, -1):
        t = terms[idx]
        if isinstance(t, bool) or not isinstance(t, int):
            raise TypeError(f"terms must contain integers, got {type(t).__name__}")
        if t < 1:
            raise ValueError(f"Oppenheim terms must be >= 1, got {t}")
        if t == 1:
            if scheme.unit_term != 1:
                raise ValueError(f"term 1 is invalid for scheme {scheme.name!r} with unit_term={scheme.unit_term}")
            if num != 0:
                raise ValueError("term 1 can only appear as the final terminating term")
            num = 1
        else:
            # 1/t + (num/den) * (r_den / (t * r_num))
            r_num, r_den = _eval_scheme_ratio(scheme, t)
            num, den = den * r_num + num * r_den, den * t * r_num
    return Fraction(num, den)


__all__ = [
    "CANTOR_PRODUCT",
    "ENGEL",
    "LUROTH",
    "OppenheimScheme",
    "SYLVESTER",
    "certify_oppenheim",
    "make_oppenheim_certifier",
    "oppenheim_expansion",
    "oppenheim_interval_certifier",
    "reconstruct_oppenheim",
]
