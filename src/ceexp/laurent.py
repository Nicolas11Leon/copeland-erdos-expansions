"""Formal Laurent series branching engine in Q((t)) (t = 1/b) for concatenation constants.

Implements the constructive quasipolynomial-jump dichotomy algorithm of Paper 2 for
Pierce, Engel, and Luroth expansions of formal power series F(t) = sum_{n>=1} u_n t^n
with u_1 > 0 over Q((t)). Uses only Python's standard library (fractions.Fraction) with
exact rational arithmetic.

Note on coefficient domains: the symbolic branching engine operates algebraically in
general Q((t)) (allowing arbitrary rational coefficients u_n for n >= 2), while the
asymptotic concatenation guarantees of Paper 2 (such as x_b < F(1/b) and the carry-side
jump/run exponents of Theorem 3) apply specifically to nonnegative integer sequences (u_n).
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
import math
from typing import Any, Literal

from . import _backend

# Doubly-exponential Luroth trap & t -> i*t Laurent duality (Nicolean traps & Leon duality);
# dual three-regime perturbation & unified order-2 sharp thresholds (Leon-Parra threshold laws).
ExpansionKind = Literal["pierce", "engel", "luroth"]


@dataclass(frozen=True)
class LaurentBranch:
    """One congruence branch of the formal Laurent expansion tree in Q((t)).

    ``terminated=True`` is only emitted when the input is specified exactly
    (via ``exact=True`` for a finite polynomial or :func:`formal_rational_tree`
    for an exact rational generating function ``N(t)/D(t)``). For truncated
    prefixes (``exact=False``), an indeterminate boundary raises ``ValueError``.
    """

    modulus: int
    residue: int
    polynomials: tuple[tuple[Fraction, ...], ...]
    degrees: tuple[int, ...]
    gammas: tuple[Fraction, ...]
    terminated: bool
    termination_step: int | None
    next_order: int | None

    def evaluate(self, base: int) -> list[int]:
        """Evaluate the branch's integer-valued polynomials at a matching ``base``."""
        if base % self.modulus != self.residue:
            raise ValueError(
                f"base {base} does not match congruence class {self.residue} (mod {self.modulus})"
            )
        out: list[int] = []
        for poly in self.polynomials:
            val = eval_poly(poly, base)
            if val.denominator != 1:
                raise ValueError(f"polynomial {poly} is non-integer at base={base}: {val}")
            out.append(val.numerator)
        return out


@dataclass(frozen=True)
class FormalStep:
    """Single step recorded by :func:`trace_formal_branch`."""

    step: int
    degree: int
    polynomial: tuple[Fraction, ...]
    leading_coeff: Fraction
    gamma: Fraction
    boundary_hit: bool
    tail_order: int | None
    tail_leading: Fraction | None
    modulus_bound: int
    terminated: bool


def eval_poly(coeffs: Sequence[Fraction], base: int) -> Fraction:
    """Evaluate sum_{m=0}^{d} coeffs[m] * base^m exactly."""
    val = Fraction(0)
    pw = 1
    for a in coeffs:
        val += a * pw
        pw *= base
    return val


def _eval_poly_mod1(coeffs: Sequence[Fraction], base: int) -> Fraction:
    val = eval_poly(coeffs, base)
    return val - math.floor(val)


def _lcm(a: int, b: int) -> int:
    return a * b // math.gcd(a, b)


# The Rust kernels of ceexp-core (contract version 13) compute the coefficient loops of
# _ls_inv, _ls_mul and _rational_series_coeffs when the Rust backend is active and every
# coefficient is an exact Fraction or int. They pass rationals as (numerator, denominator)
# pairs and compute with the same exact normalized rationals, so each coefficient equals
# the Fraction that the Python loop computes. This module does not use gmpy2, so the
# kernels have no size threshold.


def _native_pairs(coeffs: Sequence[Fraction | int]) -> list[tuple[int, int]] | None:
    """``coeffs`` as ``(numerator, denominator)`` pairs, or None when one is not exact."""
    out: list[tuple[int, int]] = []
    for value in coeffs:
        kind = type(value)
        if kind is not Fraction and kind is not int:
            return None
        out.append((value.numerator, value.denominator))
    return out


def _native_series(kernel: str, *args: Any) -> Any:
    """Result of the Laurent kernel ``kernel``, or None to run the Python loop."""
    if _backend.native() is None:
        return None
    plain: list[Any] = []
    for arg in args:
        if isinstance(arg, list):
            pairs = _native_pairs(arg)
            if pairs is None:
                return None
            plain.append(pairs)
        else:
            plain.append(arg)
    return _backend.call_native(kernel, *plain)


# The kernels return normalized fractions. Python 3.12+ can build them without a second
# gcd through this private constructor; elsewhere the public one gives the same value.
_FROM_COPRIME: Any = getattr(Fraction, "_from_coprime_ints", None)


def _fraction(num: int, den: int) -> Fraction:
    """``Fraction(num, den)`` for coprime ``num`` and ``den > 0``."""
    if _FROM_COPRIME is not None:
        q: Fraction = _FROM_COPRIME(num, den)
        return q
    return Fraction(num, den)


def _fractions(pairs: Sequence[tuple[int, int]]) -> list[Fraction]:
    return [_fraction(num, den) for num, den in pairs]


def _ls_trim(d: int, c: Sequence[Fraction]) -> tuple[int, list[Fraction]] | None:
    i = 0
    n = len(c)
    while i < n and c[i] == 0:
        i += 1
    if i == n:
        return None
    return (d + i, list(c[i:]))


def _ls_inv(d: int, c: Sequence[Fraction], max_len: int) -> tuple[int, list[Fraction]]:
    if type(max_len) is int:
        native = _native_series("series_inverse", list(c), max_len)
        if native is not None:
            return (-d, _fractions(native))
    c0 = c[0]
    inv: list[Fraction] = [Fraction(1) / c0]
    n_c = len(c)
    for k in range(1, max_len):
        s = Fraction(0)
        lim = min(k + 1, n_c)
        for j in range(1, lim):
            s += c[j] * inv[k - j]
        inv.append(-s / c0)
    return (-d, inv)


def _ls_mul(
    d1: int, c1: Sequence[Fraction], d2: int, c2: Sequence[Fraction], max_len: int
) -> tuple[int, list[Fraction]] | None:
    if type(max_len) is int:
        native = _native_series("series_product", list(c1), list(c2), max_len)
        if native is not None:
            lead, tail = native
            return (d1 + d2 + lead, _fractions(tail)) if tail else None
    n = min(max_len, len(c1) + len(c2) - 1)
    if n <= 0:
        return None
    out = [Fraction(0)] * n
    n2 = len(c2)
    for i in range(min(len(c1), n)):
        a = c1[i]
        if a == 0:
            continue
        lim = min(n2, n - i)
        for j in range(lim):
            out[i + j] += a * c2[j]
    return _ls_trim(d1 + d2, out)


def _shift_poly_affine(coeffs: Sequence[Fraction], mod: int, res: int) -> list[Fraction]:
    """Return coefficients of Q(k) = P(mod * k + res) - P(res) = sum_{m=1}^d c_m k^m."""
    d = len(coeffs) - 1
    shifted = [Fraction(0)] * (d + 1)
    # Accumulate coeffs[i] * (res + mod * k)^i
    pow_poly: list[Fraction] = [Fraction(1)]
    linear = [Fraction(res), Fraction(mod)]
    for a in coeffs:
        if a != 0:
            for idx, c_val in enumerate(pow_poly):
                shifted[idx] += a * c_val
        # Multiply pow_poly by (res + mod * k)
        nxt = [Fraction(0)] * (len(pow_poly) + 1)
        for idx, c_val in enumerate(pow_poly):
            nxt[idx] += c_val * linear[0]
            nxt[idx + 1] += c_val * linear[1]
        pow_poly = nxt
    shifted[0] = Fraction(0)
    return shifted


def _poly_period_in_class(
    coeffs: Sequence[Fraction], mod: int, res: int, max_period: int
) -> int | None:
    """Return minimal period m <= max_period of {P(mod*k + res)}, or None if m > max_period.

    Uses O(d) polynomial evaluation per candidate divisor via the finite-difference criterion:
    deg(Q(j + m) - Q(j)) <= d - 1, so Q(j + m) - Q(j) in Z for all j iff it holds for
    j = 0, 1, ..., d - 1. Memory usage is O(d) regardless of denominator size.
    """
    d = len(coeffs) - 1
    if d <= 0:
        return 1
    q_coeffs = _shift_poly_affine(coeffs, mod, res)
    if d == 1:
        den = q_coeffs[1].denominator
        return den if den <= max_period else None
    bound = 1
    for a in q_coeffs[1:]:
        bound = _lcm(bound, a.denominator)
    if bound == 1:
        return 1

    # Necessary condition from leading d-th difference: denom(c_d) | d! * m^d
    lead_den = q_coeffs[d].denominator
    if lead_den > 1:
        reduced = lead_den // math.gcd(math.factorial(d), lead_den)
        if reduced > max_period**d:
            return None

    limit = min(bound, max_period)
    q_base = [eval_poly(q_coeffs, j) for j in range(d)]
    for m in range(1, limit + 1):
        if bound % m != 0:
            continue
        if all((eval_poly(q_coeffs, j + m) - q_base[j]).denominator == 1 for j in range(d)):
            return m
    return None


def _init_series(coeffs: Sequence[int | Fraction]) -> tuple[int, list[Fraction]]:
    if not coeffs:
        raise ValueError("coeffs must be a non-empty sequence")
    fracs = [Fraction(v) for v in coeffs]
    if fracs[0] <= 0:
        raise ValueError("leading coefficient u_1 must be positive")
    return (1, fracs)


def _poly_trim_t(p: Sequence[Fraction]) -> list[Fraction]:
    out = list(p)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def _poly_add_t(a: Sequence[Fraction], b: Sequence[Fraction]) -> list[Fraction]:
    n = max(len(a), len(b))
    return _poly_trim_t(
        [(a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0)) for i in range(n)]
    )


def _poly_mul_t(a: Sequence[Fraction], b: Sequence[Fraction]) -> list[Fraction]:
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return _poly_trim_t(out)


def _rational_series_coeffs(
    num: Sequence[int | Fraction], den: Sequence[int | Fraction], n_terms: int
) -> list[Fraction]:
    """Expand N(t)/D(t) = sum_{n>=1} u_n t^n into exact Taylor coefficients [u_1, ..., u_{n_terms}]."""
    if not num or not den:
        raise ValueError("num and den must be non-empty polynomial coefficient sequences")
    n_p = [Fraction(v) for v in num]
    d_p = [Fraction(v) for v in den]
    if d_p[0] == 0:
        raise ValueError("den[0] must be nonzero")
    if n_p[0] != 0:
        raise ValueError("num[0] must be 0 so that F(t) = N(t)/D(t) has zero constant term")
    if type(n_terms) is int:
        native = _native_series("rational_series", n_p, d_p, n_terms)
        if native is not None:
            return _fractions(native)
    d0 = d_p[0]
    series: list[Fraction] = []
    for k in range(n_terms + 1):
        rhs = n_p[k] if k < len(n_p) else Fraction(0)
        for j in range(1, min(k + 1, len(d_p))):
            rhs -= d_p[j] * series[k - j]
        series.append(rhs / d0)
    return series[1:]


def _verify_rational_termination(
    num: Sequence[Fraction],
    den: Sequence[Fraction],
    kind: ExpansionKind,
    polys: Sequence[tuple[Fraction, ...]],
) -> bool:
    """Verify exact identity N(t)/D(t) == finite formal expansion [q_1(t^{-1}), ..., q_j(t^{-1})] in Q(t).

    Each q_i(b) = sum_{m=0}^{d_i} c_m b^m equals t^{-d_i} * Q_i(t), where Q_i(t) = sum c_m t^{d_i - m}.
    Thus 1 / q_i(t^{-1}) = t^{d_i} / Q_i(t).
    """
    # Build exact rational sum S(t) = s_num(t) / s_den(t)
    # Pierce: sum_{i=1}^j (-1)^{i-1} / prod_{l=1}^i q_l(t^{-1})
    # Engel:  sum_{i=1}^j (+1)^{i-1} / prod_{l=1}^i q_l(t^{-1})
    # Luroth: sum_{i=1}^j 1 / (q_i * prod_{l=1}^{i-1} q_l(q_l - 1))
    s_num: list[Fraction] = [Fraction(0)]
    s_den: list[Fraction] = [Fraction(1)]
    # Running product denominator for term i: prod_num(t) / prod_den(t)
    # For Pierce/Engel: term_i = sign_i * (t^{D_i} / prod_{l<=i} Q_l(t))
    # For Luroth: term_i = (t^{d_i + 2*D_{i-1}} / (Q_i(t) * prod_{l<i} Q_l(t) * Qm1_l(t)))
    pref_deg = 0
    pref_den: list[Fraction] = [Fraction(1)]
    for idx, q in enumerate(polys):
        d_i = len(q) - 1
        q_t = _poly_trim_t([q[d_i - m] for m in range(d_i + 1)])
        if kind in ("pierce", "engel"):
            sign = Fraction(-1) if (kind == "pierce" and idx % 2 == 1) else Fraction(1)
            pref_deg += d_i
            pref_den = _poly_mul_t(pref_den, q_t)
            t_num = [Fraction(0)] * pref_deg + [sign]
            t_den = pref_den
        else:
            t_deg = pref_deg + d_i
            t_num = [Fraction(0)] * t_deg + [Fraction(1)]
            t_den = _poly_mul_t(pref_den, q_t)
            qm1 = list(q)
            qm1[0] -= 1
            qm1_t = _poly_trim_t([qm1[d_i - m] for m in range(d_i + 1)])
            pref_deg += 2 * d_i
            pref_den = _poly_mul_t(t_den, qm1_t)
        # s_num/s_den + t_num/t_den = (s_num*t_den + t_num*s_den) / (s_den*t_den)
        s_num = _poly_add_t(_poly_mul_t(s_num, t_den), _poly_mul_t(t_num, s_den))
        s_den = _poly_mul_t(s_den, t_den)
    # Check N(t) * s_den(t) == D(t) * s_num(t) identically
    lhs = _poly_mul_t(num, s_den)
    rhs = _poly_mul_t(den, s_num)
    return lhs == rhs


class _NeedMoreRationalPrecision(Exception):
    """Internal signal to expand an exact rational generating function to higher order."""


def _step_series(
    kind: ExpansionKind,
    d: int,
    c: list[Fraction],
    p_coeffs: list[Fraction],
    inv_c: list[Fraction],
    r_tail: tuple[int, list[Fraction]] | None,
    frac: Fraction,
    *,
    step_k: int,
    exact: bool = False,
    exact_rational: tuple[list[Fraction], list[Fraction]] | None = None,
    prior_polys: Sequence[tuple[Fraction, ...]] = (),
) -> tuple[list[Fraction], Fraction, bool, tuple[int, list[Fraction]] | None]:
    """Advance one formal step on a fixed congruence subclass.

    Returns (q_coeffs, gamma_or_eta, terminated, next_series).
    """
    if frac == 0 and r_tail is None:
        cand_polys = list(prior_polys) + [tuple(p_coeffs)]
        if exact_rational is not None:
            if _verify_rational_termination(exact_rational[0], exact_rational[1], kind, cand_polys):
                return list(p_coeffs), Fraction(0), True, None
            raise _NeedMoreRationalPrecision()
        raise ValueError(
            f"Indeterminate boundary at step {step_k}: formal remainder vanishes up to supplied "
            "truncation precision. Provide more coefficients, pass exact=True for an exact finite "
            "polynomial, or use formal_rational_tree(num, den, ...) for an exact rational series."
        )

    if kind == "pierce":
        if frac != 0:
            gamma = frac
            q = list(p_coeffs)
            q[0] -= gamma
            g_plus_r: tuple[int, list[Fraction]] = (0, [gamma] + inv_c[d + 1 :])
            prec = min(len(g_plus_r[1]), len(c))
            return q, gamma, False, _ls_mul(g_plus_r[0], g_plus_r[1], d, c, prec)
        assert r_tail is not None
        alpha_s = r_tail[1][0]
        gamma = Fraction(0) if alpha_s > 0 else Fraction(1)
        q = list(p_coeffs)
        q[0] -= gamma
        factor = (0, [gamma] + inv_c[d + 1 :]) if gamma != 0 else r_tail
        prec = min(len(factor[1]), len(c))
        return q, gamma, False, _ls_mul(factor[0], factor[1], d, c, prec)

    # Engel and Luroth both take the ceiling ceil(1/x)
    if frac != 0:
        eta = Fraction(1) - frac
    else:
        assert r_tail is not None
        alpha_s = r_tail[1][0]
        eta = Fraction(1) if alpha_s > 0 else Fraction(0)

    q = list(p_coeffs)
    q[0] += eta
    neg_r = [-x for x in inv_c[d + 1 :]]
    factor_el = (0, [eta] + neg_r) if eta != 0 else _ls_trim(1, neg_r)
    if factor_el is None:
        raise ValueError(f"Indeterminate boundary at step {step_k}: insufficient series precision.")
    prec_el = min(len(factor_el[1]), len(c))
    y_step = _ls_mul(factor_el[0], factor_el[1], d, c, prec_el)
    if y_step is None:
        raise ValueError(f"Indeterminate boundary at step {step_k}: insufficient series precision.")

    if kind == "engel":
        return q, eta, False, y_step

    # Luroth: z_next = (q(t^{-1}) - 1) * y_step; q - 1 is an exact polynomial, so
    # all len(y_step[1]) leading terms of the product are exact.
    qm1_coeffs = [q[d - m] for m in range(d + 1)]
    qm1_coeffs[-1] -= 1
    qm1_ls = _ls_trim(-d, qm1_coeffs)
    if qm1_ls is None:
        return q, eta, True, None
    z_next = _ls_mul(qm1_ls[0], qm1_ls[1], y_step[0], y_step[1], len(y_step[1]))
    return q, eta, False, z_next


def _formal_tree(
    kind: ExpansionKind,
    coeffs: Sequence[int | Fraction],
    steps: int,
    *,
    max_branches: int = 4096,
    exact: bool = False,
    exact_rational: tuple[list[Fraction], list[Fraction]] | None = None,
) -> list[LaurentBranch]:
    if steps < 1:
        raise ValueError("steps must be >= 1")
    if max_branches < 1:
        raise ValueError("max_branches must be >= 1")
    init = _init_series(coeffs)

    # Internal node state:
    # (mod, res, series_or_None, polys, degs, gammas, terminated, term_step)
    State = tuple[
        int,
        int,
        tuple[int, list[Fraction]] | None,
        list[tuple[Fraction, ...]],
        list[int],
        list[Fraction],
        bool,
        int | None,
    ]
    nodes: list[State] = [(1, 0, init, [], [], [], False, None)]

    for k in range(1, steps + 1):
        # Phase 1: invert each active branch and check total branch budget BEFORE
        # allocating child Laurent series (avoids wasting O(max_branches) series products
        # when the step is guaranteed to exceed max_branches).
        prepared: list[
            tuple[
                State,
                list[Fraction] | None,
                list[Fraction] | None,
                tuple[int, list[Fraction]] | None,
                int,
            ]
        ] = []
        planned_total = 0
        for node in nodes:
            mod, res, series, _, _, _, terminated, _ = node
            if terminated or series is None:
                planned_total += 1
                if planned_total > max_branches:
                    raise ValueError(
                        f"Branch count exceeded max_branches={max_branches} at step {k}; "
                        "increase max_branches or use trace_formal_branch() for a single congruence class."
                    )
                prepared.append((node, None, None, None, 0))
                continue
            d, c = series
            if len(c) <= d + 2:
                if exact_rational is not None:
                    raise _NeedMoreRationalPrecision()
                raise ValueError(
                    f"Insufficient series precision at step {k} (order d={d}, remaining terms={len(c)}): "
                    "supply more coefficients of F(t)."
                )
            _, inv_c = _ls_inv(d, c, len(c))
            p_coeffs = [inv_c[d - m] for m in range(d + 1)]
            r_tail = _ls_trim(1, inv_c[d + 1 :])
            remaining_budget = max_branches - planned_total
            m_sub = _poly_period_in_class(p_coeffs, mod, res, remaining_budget) if d >= 1 else 1
            if m_sub is None or planned_total + m_sub > max_branches:
                raise ValueError(
                    f"Branch count exceeded max_branches={max_branches} at step {k}; "
                    "increase max_branches or use trace_formal_branch() for a single congruence class."
                )
            planned_total += m_sub
            prepared.append((node, p_coeffs, inv_c, r_tail, m_sub))

        # Phase 2: step fits within max_branches; construct child branches.
        next_nodes: list[State] = []
        for node, p_opt, inv_opt, r_opt, m_sub_p2 in prepared:
            mod, res, series, polys, degs, gammas, terminated, term_step = node
            if terminated or series is None or p_opt is None or inv_opt is None:
                next_nodes.append((mod, res, None, polys, degs, gammas, True, term_step))
                continue
            d, c = series
            new_mod = mod * m_sub_p2
            for j in range(m_sub_p2):
                r_sub = res + j * mod
                frac = _eval_poly_mod1(p_opt, r_sub)
                q, g, did_term, nxt = _step_series(
                    kind,
                    d,
                    c,
                    p_opt,
                    inv_opt,
                    r_opt,
                    frac,
                    step_k=k,
                    exact=exact,
                    exact_rational=exact_rational,
                    prior_polys=polys,
                )
                next_nodes.append(
                    (
                        new_mod,
                        r_sub,
                        nxt,
                        polys + [tuple(q)],
                        degs + [d],
                        gammas + [g],
                        did_term,
                        k if did_term else None,
                    )
                )
        nodes = next_nodes

    return [
        LaurentBranch(
            modulus=mod,
            residue=res,
            polynomials=tuple(polys),
            degrees=tuple(degs),
            gammas=tuple(gammas),
            terminated=terminated,
            termination_step=term_step,
            next_order=None if series is None else series[0],
        )
        for mod, res, series, polys, degs, gammas, terminated, term_step in nodes
    ]


def formal_pierce_tree(
    coeffs: Sequence[int | Fraction], steps: int, *, max_branches: int = 4096, exact: bool = False
) -> list[LaurentBranch]:
    """Compute the formal Laurent branching tree for the Pierce expansion in Q((t)).

    When ``exact=False`` (default), ``coeffs`` is treated as a truncated prefix of
    an infinite series and any vanishing boundary remainder raises ``ValueError``.
    When ``exact=True``, ``coeffs`` is treated as the exact finite polynomial
    ``sum_{n=1}^N u_n t^n`` and delegated to :func:`formal_rational_tree` with
    denominator ``[1]``, certifying termination algebraically in ``Q(t)``.
    """
    if exact:
        _init_series(coeffs)
        return formal_rational_tree([0, *coeffs], [1], "pierce", steps, max_branches=max_branches)
    return _formal_tree("pierce", coeffs, steps, max_branches=max_branches)


def formal_engel_tree(
    coeffs: Sequence[int | Fraction], steps: int, *, max_branches: int = 4096, exact: bool = False
) -> list[LaurentBranch]:
    """Compute the formal Laurent branching tree for the Engel expansion in Q((t)).

    When ``exact=False`` (default), ``coeffs`` is treated as a truncated prefix and
    any vanishing boundary remainder raises ``ValueError``. When ``exact=True``,
    delegates to :func:`formal_rational_tree` with denominator ``[1]``.
    """
    if exact:
        _init_series(coeffs)
        return formal_rational_tree([0, *coeffs], [1], "engel", steps, max_branches=max_branches)
    return _formal_tree("engel", coeffs, steps, max_branches=max_branches)


def formal_luroth_tree(
    coeffs: Sequence[int | Fraction], steps: int, *, max_branches: int = 4096, exact: bool = False
) -> list[LaurentBranch]:
    """Compute the formal Laurent branching tree for the Luroth expansion in Q((t)).

    When ``exact=False`` (default), ``coeffs`` is treated as a truncated prefix and
    any vanishing boundary remainder raises ``ValueError``. When ``exact=True``,
    delegates to :func:`formal_rational_tree` with denominator ``[1]``.
    """
    if exact:
        _init_series(coeffs)
        return formal_rational_tree([0, *coeffs], [1], "luroth", steps, max_branches=max_branches)
    return _formal_tree("luroth", coeffs, steps, max_branches=max_branches)


def formal_rational_tree(
    num: Sequence[int | Fraction],
    den: Sequence[int | Fraction],
    expansion: ExpansionKind,
    steps: int,
    *,
    max_branches: int = 4096,
) -> list[LaurentBranch]:
    """Compute the certified formal Laurent tree for an exact rational function ``N(t)/D(t)``.

    Formal termination (``branch.terminated=True``) is algebraically certified in
    ``Q(t)`` against ``num(t)/den(t)`` with zero truncation ambiguity; if a boundary
    remainder vanishes only up to the working truncation order, precision is doubled
    automatically.
    """
    if expansion not in ("pierce", "engel", "luroth"):
        raise ValueError(
            f"Unsupported expansion {expansion!r}; expected 'pierce', 'engel', or 'luroth'"
        )
    num_p = _poly_trim_t([Fraction(v) for v in num])
    den_p = _poly_trim_t([Fraction(v) for v in den])
    prec = max(32, 4 * steps + len(num_p) + len(den_p))
    for _ in range(8):
        coeffs = _rational_series_coeffs(num_p, den_p, prec)
        try:
            return _formal_tree(
                expansion,
                coeffs,
                steps,
                max_branches=max_branches,
                exact_rational=(num_p, den_p),
            )
        except _NeedMoreRationalPrecision:
            prec *= 2
    raise ValueError(f"Exceeded maximum automatic rational expansion precision ({prec} terms)")


def trace_formal_branch(
    coeffs: Sequence[int | Fraction],
    expansion: ExpansionKind,
    steps: int,
    *,
    residue: int = 0,
    exact: bool = False,
) -> list[FormalStep]:
    """Trace a single residue trajectory ``b ≡ residue (mod M_k)`` up to ``steps``.

    Avoids exponential branching explosion when inspecting deep indices (e.g. k = 1..8
    along b ≡ 0 (mod M_k) or b ≡ 0, 6, 12 (mod 18)).
    """
    if expansion not in ("pierce", "engel", "luroth"):
        raise ValueError(f"Unsupported expansion {expansion!r}; expected 'pierce', 'engel', or 'luroth'")
    if steps < 1:
        raise ValueError("steps must be >= 1")
    _init_series(coeffs)

    exact_rational: tuple[list[Fraction], list[Fraction]] | None = None
    if exact:
        num_p = _poly_trim_t([Fraction(0)] + [Fraction(v) for v in coeffs])
        den_p = [Fraction(1)]
        exact_rational = (num_p, den_p)
        prec = max(32, 4 * steps + len(num_p) + 1)
        attempts = 8
    else:
        prec = len(coeffs)
        attempts = 1

    for _ in range(attempts):
        work_coeffs: Sequence[int | Fraction] = (
            _rational_series_coeffs(exact_rational[0], exact_rational[1], prec)
            if exact_rational is not None
            else coeffs
        )
        d, c = _init_series(work_coeffs)
        mod_bound = 1
        out: list[FormalStep] = []
        prior_polys: list[tuple[Fraction, ...]] = []
        try:
            for k in range(1, steps + 1):
                if len(c) <= d + 2:
                    if exact_rational is not None:
                        raise _NeedMoreRationalPrecision()
                    raise ValueError(
                        f"Insufficient series precision at step {k} (order d={d}, remaining terms={len(c)}): "
                        "supply more coefficients of F(t)."
                    )
                _, inv_c = _ls_inv(d, c, len(c))
                p_coeffs = [inv_c[d - m] for m in range(d + 1)]
                r_tail = _ls_trim(1, inv_c[d + 1 :])
                for a in p_coeffs[1:]:
                    mod_bound = _lcm(mod_bound, a.denominator)
                frac = _eval_poly_mod1(p_coeffs, residue)
                q, g, did_term, nxt = _step_series(
                    expansion,
                    d,
                    c,
                    p_coeffs,
                    inv_c,
                    r_tail,
                    frac,
                    step_k=k,
                    exact_rational=exact_rational,
                    prior_polys=prior_polys,
                )
                prior_polys.append(tuple(q))
                out.append(
                    FormalStep(
                        step=k,
                        degree=d,
                        polynomial=tuple(q),
                        leading_coeff=p_coeffs[d],
                        gamma=g,
                        boundary_hit=(frac == 0),
                        tail_order=None if r_tail is None else r_tail[0],
                        tail_leading=None if r_tail is None else r_tail[1][0],
                        modulus_bound=mod_bound,
                        terminated=did_term,
                    )
                )
                if did_term or nxt is None:
                    break
                d, c = nxt
            return out
        except _NeedMoreRationalPrecision:
            prec *= 2
    raise ValueError(f"Exceeded maximum automatic polynomial expansion precision ({prec} terms)")
