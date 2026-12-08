"""Modular residue operators, partial/vectorial lattices, and discriminant bridge.

Implements the five-member modular residue operator family from Paper 7:
  - Standard operator:    N_b(n)       = (b^n mod n) / n
  - Inverse operator:     N_b^{(-1)}(n)= ((b^{-1})^n mod n) / n
  - k-th Power operator:  N_b^{[k]}(n) = (b^{n^k} mod n) / n
  - Half-order operator:  N_b^{(1/2)}(n)= (b^{floor(n/2)} mod n) / n
  - Fractional operator:  N_b^{(1/x)}(n)= (b^{floor((n-1)/x)} mod n) / n

Also provides fractional-linear, continuous-power, 2D bivariate, GL_2(Z/pZ)
matrix, and iterated-inverse modular residue operators, partial and vectorial
lattices in [0, 1)^d, the exact full-product lattice criterion
gcd(b_i, b_j) in {1, 2}, the F_2 hypercube-corner rank law, the Papers 6x7
discriminant bridge (Delta = C^2 - 4), and fast Legendre bit-stream generation
plus ceexp certification.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
import math

from ..certificate import ExpansionCertificate, certify_rational_interval
from ..constant import first_primes
from ..residue import legendre
from .rootchains import _iroot

__all__ = [
    "DiscriminantBridgeResult",
    "bivariate_residue",
    "certify_legendre_constant",
    "discriminant_bridge",
    "fractional_linear_residue",
    "fractional_modular_residue",
    "half_modular_residue",
    "hypercube_corner_rank",
    "inverse_modular_residue",
    "is_full_product_lattice",
    "iterated_inverse_residue",
    "kth_power_modular_residue",
    "legendre_bitstream",
    "matrix_residue_gl2",
    "modular_residue_operator",
    "partial_modular_residue",
    "power_residue",
]

# Quadratic-reciprocity residue tables for fast Legendre bit-stream generation:
# For odd prime p, N_b^(1/2)(p) > 1/2 iff (b/p) = -1 (i.e. p mod M in S_b).
_LEGENDRE_RESIDUE_TABLES: dict[int, tuple[int, tuple[int, ...]]] = {
    2: (8, tuple(1 if r in (3, 5) else 0 for r in range(8))),
    3: (12, tuple(1 if r in (5, 7) else 0 for r in range(12))),
    5: (5, tuple(1 if r in (2, 3) else 0 for r in range(5))),
    10: (
        40,
        tuple(
            1 if r in (7, 11, 17, 19, 21, 23, 29, 33) else 0
            for r in range(40)
        ),
    ),
}


def _require_int(value: object, name: str, *, min_value: int | None = None) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError(f"{name} must be an int, got {type(value).__name__}")
    if min_value is not None and value < min_value:
        raise ValueError(f"{name} must be >= {min_value}, got {value}")
    return value


def _linear_exponent(
    order: int, alpha: int | Fraction | float, name: str = "alpha"
) -> int:
    """Compute floor(order * alpha) for alpha in [0, 1].

    Exact via integer multiplication and floor division when ``alpha`` is a
    ``Fraction`` or ``int``. Uses IEEE-754 floating-point approximation
    ``math.floor(order * alpha)`` when ``alpha`` is a ``float``.
    """
    if isinstance(alpha, bool):
        raise TypeError(f"{name} must be an int, Fraction, or float, got bool")
    if isinstance(alpha, Fraction):
        if alpha < 0 or alpha > 1:
            raise ValueError(f"{name} must satisfy 0 <= {name} <= 1, got {alpha}")
        return (order * alpha.numerator) // alpha.denominator
    if isinstance(alpha, int):
        if alpha < 0 or alpha > 1:
            raise ValueError(f"{name} must satisfy 0 <= {name} <= 1, got {alpha}")
        return order * alpha
    if isinstance(alpha, float):
        if not math.isfinite(alpha) or alpha < 0.0 or alpha > 1.0:
            raise ValueError(f"{name} must satisfy 0 <= {name} <= 1, got {alpha}")
        return math.floor(order * alpha)
    raise TypeError(
        f"{name} must be an int, Fraction, or float, got {type(alpha).__name__}"
    )


def _power_exponent(
    n: int, alpha: int | Fraction | float, name: str = "alpha"
) -> int:
    """Compute floor(n**alpha) for alpha > 0.

    Exact when ``alpha`` is an ``int`` or ``Fraction``, using ``n**alpha`` for
    integers and exact integer root ``_iroot(n**alpha.numerator, alpha.denominator)``
    for ``Fraction`` inputs. When ``alpha`` is a ``float``, evaluates
    ``math.floor(n**alpha)`` as a floating-point approximation (not exact).
    """
    if isinstance(alpha, bool):
        raise TypeError(f"{name} must be an int, Fraction, or float, got bool")
    if isinstance(alpha, Fraction):
        if alpha <= 0:
            raise ValueError(f"{name} must be > 0, got {alpha}")
        if alpha.denominator == 1:
            return int(n**alpha.numerator)
        root, _ = _iroot(n**alpha.numerator, alpha.denominator)
        return root
    if isinstance(alpha, int):
        if alpha <= 0:
            raise ValueError(f"{name} must be > 0, got {alpha}")
        return int(n**alpha)
    if isinstance(alpha, float):
        if not math.isfinite(alpha) or alpha <= 0.0:
            raise ValueError(f"{name} must be > 0, got {alpha}")
        return int(math.floor(n**alpha))
    raise TypeError(
        f"{name} must be an int, Fraction, or float, got {type(alpha).__name__}"
    )


def _mat2_mul_mod(
    a: tuple[int, int, int, int],
    b: tuple[int, int, int, int],
    mod: int,
) -> tuple[int, int, int, int]:
    """Multiply two 2x2 matrices (m00, m01, m10, m11) modulo `mod`."""
    return (
        (a[0] * b[0] + a[1] * b[2]) % mod,
        (a[0] * b[1] + a[1] * b[3]) % mod,
        (a[2] * b[0] + a[3] * b[2]) % mod,
        (a[2] * b[1] + a[3] * b[3]) % mod,
    )


def _mat2_pow_mod(
    matrix: tuple[int, int, int, int],
    exp: int,
    mod: int,
) -> tuple[int, int, int, int]:
    """Compute `matrix^exp mod mod` via exact integer binary exponentiation."""
    res = (1 % mod, 0, 0, 1 % mod)
    cur = (matrix[0] % mod, matrix[1] % mod, matrix[2] % mod, matrix[3] % mod)
    e = exp
    while e > 0:
        if e & 1:
            res = _mat2_mul_mod(res, cur, mod)
        cur = _mat2_mul_mod(cur, cur, mod)
        e >>= 1
    return res


def _squarefree_prime_factors(n: int) -> list[int]:
    """Return sorted list of primes dividing positive integer n with odd exponent."""
    factors: list[int] = []
    x = n
    d = 2
    while d * d <= x:
        if x % d == 0:
            exp = 0
            while x % d == 0:
                x //= d
                exp += 1
            if exp % 2 == 1:
                factors.append(d)
        d += 1
    if x > 1:
        factors.append(x)
    return factors


def _dickson_first_kind_mod(n: int, x: int, mod: int) -> int:
    """Compute Dickson polynomial D_n(x, 1) mod `mod` in O(log n) via Lucas chains.

    Satisfies D_0(x, 1) = 2, D_1(x, 1) = x, D_{k+1} = x*D_k - D_{k-1},
    and D_n(t + t^{-1}, 1) = t^n + t^{-n}.
    """
    if n == 0:
        return 2 % mod
    if n == 1:
        return x % mod
    # Binary Lucas-chain ladder: maintains (u_k, u_{k+1}) = (D_k, D_{k+1}) mod mod
    u0 = 2 % mod
    u1 = x % mod
    for bit in bin(n)[2:]:
        if bit == "0":
            # (k, k+1) -> (2k, 2k+1)
            new_u1 = (u0 * u1 - x) % mod
            new_u0 = (u0 * u0 - 2) % mod
            u0, u1 = new_u0, new_u1
        else:
            # (k, k+1) -> (2k+1, 2k+2)
            new_u0 = (u0 * u1 - x) % mod
            new_u1 = (u1 * u1 - 2) % mod
            u0, u1 = new_u0, new_u1
    return u0


def _fp2_mul(
    a: tuple[int, int], b: tuple[int, int], delta: int, p: int
) -> tuple[int, int]:
    """Multiply (a0 + a1*w)(b0 + b1*w) in F_p[w]/(w^2 - delta)."""
    return (
        (a[0] * b[0] + a[1] * b[1] * delta) % p,
        (a[0] * b[1] + a[1] * b[0]) % p,
    )


def _fp2_pow(
    base: tuple[int, int], exp: int, delta: int, p: int
) -> tuple[int, int]:
    """Compute base^exp in F_p[w]/(w^2 - delta) via binary exponentiation."""
    res = (1 % p, 0)
    cur = (base[0] % p, base[1] % p)
    e = exp
    while e > 0:
        if e & 1:
            res = _fp2_mul(res, cur, delta, p)
        cur = _fp2_mul(cur, cur, delta, p)
        e >>= 1
    return res


# Original colloquial lab name by the author: "Nicolian" operator family (source-only easter egg).
def modular_residue_operator(b: int, n: int) -> Fraction:
    """Exact standard modular residue operator N_b(n) = (b^n mod n) / n.

    Guarantee: Exact.
    """
    b_i = _require_int(b, "b", min_value=2)
    n_i = _require_int(n, "n", min_value=1)
    if n_i == 1:
        return Fraction(0)
    return Fraction(pow(b_i, n_i, n_i), n_i)


# Lab alias: "inverse Nicolian" operator N_b^{(-1)}(n) (source-only).
def inverse_modular_residue(b: int, n: int) -> Fraction:
    """Exact inverse modular residue operator N_b^{(-1)}(n) = ((b^{-1})^n mod n) / n.

    Requires gcd(b, n) == 1.

    Guarantee: Exact.
    """
    b_i = _require_int(b, "b", min_value=2)
    n_i = _require_int(n, "n", min_value=1)
    if math.gcd(b_i, n_i) != 1:
        raise ValueError(
            f"inverse_modular_residue requires gcd(b, n) == 1, got gcd({b_i}, {n_i}) != 1"
        )
    if n_i == 1:
        return Fraction(0)
    b_inv = pow(b_i, -1, n_i)
    return Fraction(pow(b_inv, n_i, n_i), n_i)


def kth_power_modular_residue(b: int, k: int, n: int) -> Fraction:
    """Exact k-th power modular residue operator N_b^{[k]}(n) = (b^{n^k} mod n) / n.

    Guarantee: Exact.
    """
    b_i = _require_int(b, "b", min_value=2)
    k_i = _require_int(k, "k", min_value=1)
    n_i = _require_int(n, "n", min_value=1)
    if n_i == 1:
        return Fraction(0)
    return Fraction(pow(b_i, pow(n_i, k_i), n_i), n_i)


# Lab alias: "half-Nicolian" operator N_b^{(1/2)}(n) (source-only).
def half_modular_residue(b: int, n: int) -> Fraction:
    """Exact half-order modular residue operator N_b^{(1/2)}(n) = (b^{floor(n/2)} mod n) / n.

    Guarantee: Exact.
    """
    b_i = _require_int(b, "b", min_value=2)
    n_i = _require_int(n, "n", min_value=1)
    if n_i == 1:
        return Fraction(0)
    return Fraction(pow(b_i, n_i // 2, n_i), n_i)


# Lab alias: "fractional Nicolian" operator N_b^{(1/x)}(n) (source-only).
def fractional_modular_residue(b: int, x: int, n: int) -> Fraction:
    """Exact fractional modular residue operator N_b^{(1/x)}(n) = (b^{floor((n-1)/x)} mod n) / n.

    Guarantee: Exact.
    """
    b_i = _require_int(b, "b", min_value=2)
    x_i = _require_int(x, "x", min_value=1)
    n_i = _require_int(n, "n", min_value=1)
    if n_i == 1:
        return Fraction(0)
    return Fraction(pow(b_i, (n_i - 1) // x_i, n_i), n_i)


# Lab alias: "partial / vectorial Nicolian" operator in [0, 1)^d (source-only).
def partial_modular_residue(
    bases: Sequence[int],
    n: int,
    *,
    active_axes: Sequence[int] | None = None,
    mode: str = "standard",
    k: int = 1,
    x: int = 2,
) -> tuple[Fraction, ...]:
    """Evaluate a vectorial or partial modular residue operator in [0, 1)^d.

    Parameters
    ----------
    bases:
        Non-empty sequence of integer bases (b_1, ..., b_d) with each b_i >= 2.
    n:
        Modulus n >= 1.
    active_axes:
        Optional subset of 0-based axis indices on which the operator acts.
        Inactive axes return Fraction(0). When None, all axes are active
        (full vectorial operator).
    mode:
        One of "standard", "inverse", "kth_power", "half", "fractional".
    k:
        Exponent parameter used when mode == "kth_power" (k >= 1).
    x:
        Root parameter used when mode == "fractional" (x >= 1).

    Guarantee: Exact.
    """
    if not bases:
        raise ValueError("bases must be non-empty")
    validated_bases = tuple(_require_int(b, "base", min_value=2) for b in bases)
    n_i = _require_int(n, "n", min_value=1)
    d = len(validated_bases)

    if active_axes is None:
        active_set = set(range(d))
    else:
        active_set = set()
        for ax in active_axes:
            ax_i = _require_int(ax, "axis", min_value=0)
            if ax_i >= d:
                raise ValueError(f"axis {ax_i} out of range for dimension {d}")
            active_set.add(ax_i)

    if mode not in ("standard", "inverse", "kth_power", "half", "fractional"):
        raise ValueError(
            f"mode must be one of 'standard', 'inverse', 'kth_power', 'half', 'fractional'; got {mode!r}"
        )

    out: list[Fraction] = []
    for idx, b_val in enumerate(validated_bases):
        if idx not in active_set:
            out.append(Fraction(0))
        elif mode == "standard":
            out.append(modular_residue_operator(b_val, n_i))
        elif mode == "inverse":
            out.append(inverse_modular_residue(b_val, n_i))
        elif mode == "kth_power":
            out.append(kth_power_modular_residue(b_val, k, n_i))
        elif mode == "half":
            out.append(half_modular_residue(b_val, n_i))
        else:
            out.append(fractional_modular_residue(b_val, x, n_i))
    return tuple(out)


def is_full_product_lattice(bases: Sequence[int]) -> bool:
    """Return True iff the vectorial inverse-residue lattice equals the full product.

    By Theorem 5(c) of Paper 7, Lambda_b = prod_i Lambda_{b_i} holds if and only if
    gcd(b_i, b_j) in {1, 2} for every pair 1 <= i < j <= d.

    Guarantee: Exact.
    """
    if not bases:
        raise ValueError("bases must be non-empty")
    validated = tuple(_require_int(b, "base", min_value=2) for b in bases)
    d = len(validated)
    for i in range(d):
        for j in range(i + 1, d):
            if math.gcd(validated[i], validated[j]) > 2:
                return False
    return True


def hypercube_corner_rank(
    bases: Sequence[int],
) -> tuple[int, frozenset[tuple[int, ...]]]:
    """Compute the F_2-rank r of `bases` in Q*/(Q*)^2 and allowed corner set W_b <= F_2^d.

    By Theorem 5(b) of Paper 7, the vectorial half-order residue operator concentrates
    on exactly 2^r corners of {0, 1}^d, where r is the F_2-rank of the
    squarefree prime-factor incidence matrix of `bases`.

    Guarantee: Exact.
    """
    if not bases:
        raise ValueError("bases must be non-empty")
    validated = tuple(_require_int(b, "base", min_value=2) for b in bases)
    d = len(validated)
    sf_lists = [_squarefree_prime_factors(b) for b in validated]
    all_primes = sorted({q for qs in sf_lists for q in qs})
    prime_idx = {q: idx for idx, q in enumerate(all_primes)}

    col_masks: list[int] = []
    for qs in sf_lists:
        mask = 0
        for q in qs:
            mask |= 1 << prime_idx[q]
        col_masks.append(mask)

    # Gaussian elimination over F_2 for rank r
    basis: list[int] = []
    for m in col_masks:
        x = m
        for b_vec in basis:
            x = min(x, x ^ b_vec)
        if x:
            basis.append(x)
    rank = len(basis)

    # Row space in F_2^d yields the exact 2^r allowed corners
    row_masks: list[int] = []
    for j in range(len(all_primes)):
        rmask = 0
        for i, cm in enumerate(col_masks):
            if (cm >> j) & 1:
                rmask |= 1 << i
        row_masks.append(rmask)

    span_masks = {0}
    for rm in row_masks:
        span_masks |= {s ^ rm for s in span_masks}

    corners = frozenset(
        tuple((mask >> i) & 1 for i in range(d))
        for mask in span_masks
    )
    return rank, corners


@dataclass(frozen=True)
class DiscriminantBridgeResult:
    """Exact classification of quadratic unit t + t^{-1} = C modulo odd prime p."""

    C: int
    p: int
    discriminant: int
    legendre_symbol: int
    half_modular_residue_value: Fraction
    regime: str
    order_modulus: int
    dickson_trace_mod_p: int
    unit_power_is_one: bool


def discriminant_bridge(C: int, p: int) -> DiscriminantBridgeResult:
    """Evaluate the Papers 6x7 discriminant bridge for trace C >= 3 and odd prime p.

    For the quadratic unit t satisfying t + t^{-1} = C (discriminant Delta = C^2 - 4)
    and any odd prime p not dividing 2*Delta:
      - Half-order residue N_Delta^{(1/2)}(p) detects (Delta / p) in {+1, -1}.
      - In F_{p^2}^*, t^{p - (Delta/p)} = 1 and D_{p - (Delta/p)}(C, 1) == 2 (mod p).
      - Regime is "split" when (Delta/p) = +1 (order divides p - 1) and
        "inert" when (Delta/p) = -1 (order divides p + 1).

    Guarantee: Exact.
    """
    c_i = _require_int(C, "C", min_value=3)
    p_i = _require_int(p, "p", min_value=3)
    delta = c_i * c_i - 4
    leg = legendre(delta, p_i)
    if leg == 0:
        raise ValueError(
            f"p={p_i} divides discriminant Delta=C^2-4={delta} (ramified prime)"
        )
    hn = half_modular_residue(delta, p_i)
    regime = "split" if leg == 1 else "inert"
    order_mod = p_i - leg
    dickson_val = _dickson_first_kind_mod(order_mod, c_i, p_i)

    # Exact verification in F_p[w]/(w^2 - delta): t = (C - w)/2
    inv2 = (p_i + 1) // 2
    t_elem = ((c_i * inv2) % p_i, (-inv2) % p_i)
    t_pow = _fp2_pow(t_elem, order_mod, delta % p_i, p_i)
    unit_ok = t_pow == (1, 0)

    return DiscriminantBridgeResult(
        C=c_i,
        p=p_i,
        discriminant=delta,
        legendre_symbol=leg,
        half_modular_residue_value=hn,
        regime=regime,
        order_modulus=order_mod,
        dickson_trace_mod_p=dickson_val,
        unit_power_is_one=unit_ok,
    )


def legendre_bitstream(b: int, n_primes: int) -> tuple[int, int]:
    """Compute the N-bit integer numerator of the half-order Legendre constant L_b.

    For odd primes p_1 = 3, p_2 = 5, ..., p_N, bit j is 1 iff N_b^{(1/2)}(p_j) > 1/2
    (equivalently (b/p_j) = -1), so L_b lies in [num / 2^N, (num + 1) / 2^N].

    Packs bits into bytes (`bytearray` + `int.from_bytes`) to avoid O(N^2) big-int
    shifts on long prefixes, using O(1) quadratic-reciprocity residue tables for
    b in {2, 3, 5, 10} and direct integer Euler exponentiation for general bases b >= 2.

    Guarantee: Exact.
    """
    b_i = _require_int(b, "b", min_value=2)
    n_i = _require_int(n_primes, "n_primes", min_value=1)
    odd_primes = first_primes(n_i + 1)[1:]
    full_bytes = n_i >> 3
    full_len = full_bytes << 3
    buf = bytearray(full_bytes)

    if b_i in _LEGENDRE_RESIDUE_TABLES:
        mod, tbl = _LEGENDRE_RESIDUE_TABLES[b_i]
        for byte_idx in range(full_bytes):
            i = byte_idx << 3
            buf[byte_idx] = (
                (tbl[odd_primes[i] % mod] << 7)
                | (tbl[odd_primes[i + 1] % mod] << 6)
                | (tbl[odd_primes[i + 2] % mod] << 5)
                | (tbl[odd_primes[i + 3] % mod] << 4)
                | (tbl[odd_primes[i + 4] % mod] << 3)
                | (tbl[odd_primes[i + 5] % mod] << 2)
                | (tbl[odd_primes[i + 6] % mod] << 1)
                | tbl[odd_primes[i + 7] % mod]
            )
        num = int.from_bytes(buf, "big") if full_bytes else 0
        for p in odd_primes[full_len:]:
            num = (num << 1) | tbl[p % mod]
    else:
        for byte_idx in range(full_bytes):
            i = byte_idx << 3
            p0 = odd_primes[i]
            p1 = odd_primes[i + 1]
            p2 = odd_primes[i + 2]
            p3 = odd_primes[i + 3]
            p4 = odd_primes[i + 4]
            p5 = odd_primes[i + 5]
            p6 = odd_primes[i + 6]
            p7 = odd_primes[i + 7]
            buf[byte_idx] = (
                ((1 if (pow(b_i, p0 >> 1, p0) << 1) > p0 else 0) << 7)
                | ((1 if (pow(b_i, p1 >> 1, p1) << 1) > p1 else 0) << 6)
                | ((1 if (pow(b_i, p2 >> 1, p2) << 1) > p2 else 0) << 5)
                | ((1 if (pow(b_i, p3 >> 1, p3) << 1) > p3 else 0) << 4)
                | ((1 if (pow(b_i, p4 >> 1, p4) << 1) > p4 else 0) << 3)
                | ((1 if (pow(b_i, p5 >> 1, p5) << 1) > p5 else 0) << 2)
                | ((1 if (pow(b_i, p6 >> 1, p6) << 1) > p6 else 0) << 1)
                | (1 if (pow(b_i, p7 >> 1, p7) << 1) > p7 else 0)
            )
        num = int.from_bytes(buf, "big") if full_bytes else 0
        for p in odd_primes[full_len:]:
            num = (num << 1) | (1 if (pow(b_i, p >> 1, p) << 1) > p else 0)
    return num, n_i


def certify_legendre_constant(
    b: int,
    n_primes: int,
    algorithm: str = "continued_fraction",
    *,
    max_terms: int | None = None,
) -> ExpansionCertificate:
    """Certify an expansion prefix of the half-order Legendre constant L_b.

    Constructs the exact dyadic interval [num / 2^N, (num + 1) / 2^N] from the
    first `n_primes` odd primes and returns an `ExpansionCertificate` via
    `ceexp.certify_rational_interval`.

    Guarantee: Certified.
    """
    num, n_bits = legendre_bitstream(b, n_primes)
    den = 1 << n_bits
    lo = Fraction(num, den)
    hi = Fraction(num + 1, den)
    return certify_rational_interval(algorithm, lo, hi, max_terms=max_terms)


def fractional_linear_residue(
    p: int,
    base: int = 2,
    alpha: int | Fraction | float = Fraction(1, 2),
) -> Fraction:
    """Fractional linear modular residue operator N_b^{(alpha, lin)}(p).

    Computes ``Fraction(pow(base, floor((p - 1) * alpha), p), p)`` for
    ``p >= 2``, ``base >= 2``, and ``0 <= alpha <= 1``.

    Exact via integer arithmetic ``((p - 1) * num) // den`` when ``alpha`` is
    a ``Fraction`` or ``int``. When ``alpha`` is a ``float``, uses IEEE-754
    floating-point approximation ``math.floor((p - 1) * alpha)`` (not exact).

    Guarantee: Exact (for ``int``/``Fraction``); Heuristic (for ``float``).
    """
    p_i = _require_int(p, "p", min_value=2)
    b_i = _require_int(base, "base", min_value=2)
    exp = _linear_exponent(p_i - 1, alpha, "alpha")
    return Fraction(pow(b_i, exp, p_i), p_i)


def power_residue(
    n: int,
    base: int = 2,
    alpha: int | Fraction | float = Fraction(3, 2),
) -> Fraction:
    """Continuous-power modular residue operator N_b^{[alpha]}(n).

    Computes ``Fraction(pow(base, floor(n**alpha), n), n)`` for ``n >= 2``,
    ``base >= 2``, and ``alpha > 0``.

    Exact via integer exponentiation and exact integer root
    ``_iroot(n**alpha.numerator, alpha.denominator)`` when ``alpha`` is an
    ``int`` or ``Fraction``. When ``alpha`` is a ``float``, uses floating-point
    approximation ``math.floor(n**alpha)`` (not exact).

    Guarantee: Exact (for ``int``/``Fraction``); Heuristic (for ``float``).
    """
    n_i = _require_int(n, "n", min_value=2)
    b_i = _require_int(base, "base", min_value=2)
    exp = _power_exponent(n_i, alpha, "alpha")
    return Fraction(pow(b_i, exp, n_i), n_i)


def bivariate_residue(
    p: int,
    b1: int = 2,
    b2: int = 3,
    alpha: int | Fraction | float = Fraction(1, 2),
    beta: int | Fraction | float = Fraction(1, 2),
) -> Fraction:
    """2D bivariate modular residue operator N_{b1, b2}^{(alpha, beta)}(p).

    Computes ``Fraction((pow(b1, e1, p) * pow(b2, e2, p)) % p, p)`` where
    ``e1 = floor((p - 1) * alpha)`` and ``e2 = floor((p - 1) * beta)``.

    Exact when ``alpha`` and ``beta`` are ``Fraction`` or ``int``; uses IEEE-754
    floating-point approximation for ``float`` parameters.

    Guarantee: Exact (for ``int``/``Fraction``); Heuristic (for ``float``).
    """
    p_i = _require_int(p, "p", min_value=2)
    b1_i = _require_int(b1, "b1", min_value=2)
    b2_i = _require_int(b2, "b2", min_value=2)
    e1 = _linear_exponent(p_i - 1, alpha, "alpha")
    e2 = _linear_exponent(p_i - 1, beta, "beta")
    return Fraction((pow(b1_i, e1, p_i) * pow(b2_i, e2, p_i)) % p_i, p_i)


# Lab alias: "matrix Nicolian" operator in GL_2(Z/pZ) (source-only).
def matrix_residue_gl2(
    matrix: tuple[int, int, int, int],
    p: int,
    alpha: int | Fraction | float = Fraction(1, 2),
    *,
    use_p_plus_1: bool = False,
) -> dict[str, object]:
    """Matrix modular residue operator in GL_2(Z/pZ).

    Raises the 2x2 matrix ``(a, b, c, d)`` modulo ``p`` to the exponent
    ``floor(order_base * alpha)``, where ``order_base`` is ``p + 1`` if
    ``use_p_plus_1`` is True and ``p - 1`` otherwise, using integer binary
    exponentiation.

    Exact when ``alpha`` is a ``Fraction`` or ``int``; uses IEEE-754
    floating-point approximation for ``order_base * alpha`` when ``alpha`` is
    a ``float``.

    Guarantee: Exact (for ``int``/``Fraction``); Heuristic (for ``float``).
    """
    if isinstance(matrix, (str, bytes)) or not isinstance(matrix, Sequence):
        raise TypeError(f"matrix must be a 4-tuple of ints, got {type(matrix).__name__}")
    if len(matrix) != 4:
        raise ValueError(f"matrix must have 4 entries (a, b, c, d), got {len(matrix)}")
    a0 = _require_int(matrix[0], "matrix[0]")
    b0 = _require_int(matrix[1], "matrix[1]")
    c0 = _require_int(matrix[2], "matrix[2]")
    d0 = _require_int(matrix[3], "matrix[3]")

    p_i = _require_int(p, "p", min_value=2)
    if not isinstance(use_p_plus_1, bool):
        raise TypeError(f"use_p_plus_1 must be a bool, got {type(use_p_plus_1).__name__}")

    det0 = (a0 * d0 - b0 * c0) % p_i
    if math.gcd(det0, p_i) != 1:
        raise ValueError(
            f"matrix must lie in GL_2(Z/{p_i}Z) (gcd(det, p) == 1), got det={det0} mod {p_i}"
        )

    order_base = (p_i + 1) if use_p_plus_1 else (p_i - 1)
    exp = _linear_exponent(order_base, alpha, "alpha")
    ra, rb, rc, rd = _mat2_pow_mod((a0, b0, c0, d0), exp, p_i)
    det_res = (ra * rd - rb * rc) % p_i
    neg_one = p_i - 1
    return {
        "matrix": (ra, rb, rc, rd),
        "trace": Fraction((ra + rd) % p_i, p_i),
        "det": det_res,
        "is_identity": (ra, rb, rc, rd) == (1, 0, 0, 1),
        "is_neg_identity": (ra, rb, rc, rd) == (neg_one, 0, 0, neg_one),
        "exponent": exp,
    }


def iterated_inverse_residue(
    p: int,
    base: int = 2,
    steps: int = 5,
) -> list[Fraction]:
    """Compute the exact iterated orbit of ``inverse_modular_residue(base, x)``.

    Starting from ``x_0 = p`` (requiring ``p >= 2``, ``base >= 2``,
    ``steps >= 1``, and ``gcd(base, p) == 1``), each step evaluates
    ``r_k = inverse_modular_residue(base, x_k)`` and advances
    ``x_{k+1} = r_k.numerator`` until ``steps`` values are collected or the
    orbit hits ``x_k < 2`` or a modulus not coprime to ``base``.

    Guarantee: Exact.
    """
    cur = _require_int(p, "p", min_value=2)
    b_i = _require_int(base, "base", min_value=2)
    steps_i = _require_int(steps, "steps", min_value=1)
    if math.gcd(b_i, cur) != 1:
        raise ValueError(
            f"iterated_inverse_residue requires gcd(base, p) == 1, got gcd({b_i}, {cur}) != 1"
        )

    orbit: list[Fraction] = []
    for _ in range(steps_i):
        if cur < 2 or math.gcd(b_i, cur) != 1:
            break
        val = inverse_modular_residue(b_i, cur)
        orbit.append(val)
        cur = val.numerator
    return orbit
