"""Formal Laurent series branching engine in Q((t)) (t = 1/b) for concatenation constants.

Implements the constructive quasipolynomial-jump dichotomy algorithm of Paper 2 for
Pierce, Engel, and Luroth expansions of base-b concatenations F(t) = sum_{n>=1} u_n t^n.
Uses only Python's standard library (fractions.Fraction) with exact rational arithmetic.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
import math
from typing import Literal, Sequence

ExpansionKind = Literal["pierce", "engel", "luroth"]


@dataclass(frozen=True)
class LaurentBranch:
    """One congruence branch of the formal Laurent expansion tree in Q((t)).

    Note: ``terminated=True`` certifies that the formal remainder vanishes
    (``r_j(t) == 0``) up to the truncation precision of the supplied ``coeffs``.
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


def _ls_trim(d: int, c: Sequence[Fraction]) -> tuple[int, list[Fraction]] | None:
    i = 0
    n = len(c)
    while i < n and c[i] == 0:
        i += 1
    if i == n:
        return None
    return (d + i, list(c[i:]))


def _ls_inv(d: int, c: Sequence[Fraction], max_len: int) -> tuple[int, list[Fraction]]:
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


def _step_series(
    kind: ExpansionKind,
    d: int,
    c: list[Fraction],
    p_coeffs: list[Fraction],
    inv_c: list[Fraction],
    r_tail: tuple[int, list[Fraction]] | None,
    frac: Fraction,
) -> tuple[list[Fraction], Fraction, bool, tuple[int, list[Fraction]] | None]:
    """Advance one formal step on a fixed congruence subclass.

    Returns (q_coeffs, gamma_or_eta, terminated, next_series).
    """
    if kind == "pierce":
        if frac != 0:
            gamma = frac
            q = list(p_coeffs)
            q[0] -= gamma
            g_plus_r: tuple[int, list[Fraction]] = (0, [gamma] + inv_c[d + 1 :])
            prec = min(len(g_plus_r[1]), len(c))
            return q, gamma, False, _ls_mul(g_plus_r[0], g_plus_r[1], d, c, prec)
        if r_tail is None:
            return list(p_coeffs), Fraction(0), True, None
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
        terminated = False
    elif r_tail is None:
        return list(p_coeffs), Fraction(0), True, None
    else:
        alpha_s = r_tail[1][0]
        eta = Fraction(1) if alpha_s > 0 else Fraction(0)
        terminated = False

    q = list(p_coeffs)
    q[0] += eta
    neg_r = [-x for x in inv_c[d + 1 :]]
    factor_el = (0, [eta] + neg_r) if eta != 0 else _ls_trim(1, neg_r)
    if factor_el is None:
        return q, eta, True, None
    prec_el = min(len(factor_el[1]), len(c))
    y_step = _ls_mul(factor_el[0], factor_el[1], d, c, prec_el)
    if y_step is None:
        return q, eta, True, None

    if kind == "engel":
        return q, eta, terminated, y_step

    # Luroth: z_next = (q(t^{-1}) - 1) * y_step; q - 1 is an exact polynomial, so
    # all len(y_step[1]) leading terms of the product are exact.
    qm1_coeffs = [q[d - m] for m in range(d + 1)]
    qm1_coeffs[-1] -= 1
    qm1_ls = _ls_trim(-d, qm1_coeffs)
    if qm1_ls is None:
        return q, eta, True, None
    z_next = _ls_mul(qm1_ls[0], qm1_ls[1], y_step[0], y_step[1], len(y_step[1]))
    return q, eta, terminated, z_next


def _formal_tree(
    kind: ExpansionKind,
    coeffs: Sequence[int | Fraction],
    steps: int,
    *,
    max_branches: int = 4096,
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
                q, g, did_term, nxt = _step_series(kind, d, c, p_opt, inv_opt, r_opt, frac)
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
    coeffs: Sequence[int | Fraction], steps: int, *, max_branches: int = 4096
) -> list[LaurentBranch]:
    """Compute the formal Laurent branching tree for the Pierce expansion in Q((t)).

    Formal termination (``branch.terminated``) is certified up to the truncation
    precision of ``coeffs``; pass enough leading coefficients to exceed ``steps``
    plus any degree lifts.
    """
    return _formal_tree("pierce", coeffs, steps, max_branches=max_branches)


def formal_engel_tree(
    coeffs: Sequence[int | Fraction], steps: int, *, max_branches: int = 4096
) -> list[LaurentBranch]:
    """Compute the formal Laurent branching tree for the Engel expansion in Q((t)).

    Formal termination (``branch.terminated``) is certified up to the truncation
    precision of ``coeffs``.
    """
    return _formal_tree("engel", coeffs, steps, max_branches=max_branches)


def formal_luroth_tree(
    coeffs: Sequence[int | Fraction], steps: int, *, max_branches: int = 4096
) -> list[LaurentBranch]:
    """Compute the formal Laurent branching tree for the Luroth expansion in Q((t)).

    Formal termination (``branch.terminated``) is certified up to the truncation
    precision of ``coeffs``.
    """
    return _formal_tree("luroth", coeffs, steps, max_branches=max_branches)


def trace_formal_branch(
    coeffs: Sequence[int | Fraction],
    expansion: ExpansionKind,
    steps: int,
    *,
    residue: int = 0,
) -> list[FormalStep]:
    """Trace a single residue trajectory ``b ≡ residue (mod M_k)`` up to ``steps``.

    Avoids exponential branching explosion when inspecting deep indices (e.g. k = 1..8
    along b ≡ 0 (mod M_k) or b ≡ 0, 6, 12 (mod 18)).
    """
    if expansion not in ("pierce", "engel", "luroth"):
        raise ValueError(f"Unsupported expansion {expansion!r}; expected 'pierce', 'engel', or 'luroth'")
    if steps < 1:
        raise ValueError("steps must be >= 1")
    d, c = _init_series(coeffs)
    mod_bound = 1
    out: list[FormalStep] = []

    for k in range(1, steps + 1):
        if len(c) <= d + 2:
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
        q, g, did_term, nxt = _step_series(expansion, d, c, p_coeffs, inv_c, r_tail, frac)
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
