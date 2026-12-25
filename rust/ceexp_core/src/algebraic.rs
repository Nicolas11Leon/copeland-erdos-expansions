//! Exact polynomials in `Z[x]`, Sturm sequences, real-root isolation and root
//! bisection, as `ceexp.algebraic`.
//!
//! A polynomial is its list of coefficients in ascending powers, with no trailing zero;
//! the zero polynomial is the empty list. Each function follows its Python twin step by
//! step: [`eval_homogeneous`] is `_eval_homogeneous` (with its special cases),
//! [`pseudo_rem`] the sign-preserving pseudo-remainder of `IntPolynomial.pseudo_rem`,
//! [`poly_gcd`] the primitive remainder sequence of `IntPolynomial.gcd`,
//! [`sturm_sequence`] the sequence of `sturm_sequence`, [`isolate_roots`] the stack
//! bisection of `isolate_roots`, [`simplest_rational_between`] the continued-fraction
//! search of `_simplest_rational_between`, and [`bisect`] the integer-scaled sign
//! bisection of `_bisect_loop`.

use std::cmp::Ordering;

use crate::KernelError;
use crate::bigint::Int;
use crate::exact_interval::Rational;

type Res<T> = Result<T, KernelError>;

const POLY_DIV_ZERO: KernelError = KernelError::DivisionByZero("polynomial division by zero");
const NOT_DIVISIBLE: KernelError =
    KernelError::InvalidArgument("polynomial is not divisible by divisor in Z[x]");
const ZERO_POLY: KernelError =
    KernelError::InvalidArgument("the zero polynomial has infinitely many roots");
const EMPTY_INTERVAL: KernelError = KernelError::InvalidArgument("require lo < hi");
const REVERSED: KernelError = KernelError::InvalidArgument("hi must be >= lo");
const UNBOUNDED: KernelError =
    KernelError::InvalidArgument("bisection needs a width target or a step limit");
const DIV_ZERO: KernelError = KernelError::DivisionByZero("integer division or modulo by zero");

fn strip(mut p: Vec<Int>) -> Vec<Int> {
    while p.last().is_some_and(Int::is_zero) {
        p.pop();
    }
    p
}

fn sign(v: &Int) -> i8 {
    if v.is_positive() {
        1
    } else if v.is_negative() {
        -1
    } else {
        0
    }
}

fn floor_divmod(a: &Int, b: &Int) -> Res<(Int, Int)> {
    a.divmod_floor(b).ok_or(DIV_ZERO)
}

fn exact_quotient(a: &Int, b: &Int) -> Res<Int> {
    let (q, r) = floor_divmod(a, b)?;
    if r.is_zero() {
        Ok(q)
    } else {
        Err(NOT_DIVISIBLE)
    }
}

// ---------------------------------------------------------------------------
// Evaluation
// ---------------------------------------------------------------------------

/// `(acc, den^deg)` with `P(num / den) = acc / den^deg`, as `_eval_homogeneous`,
/// including its special cases: `(0, 1)` for the zero polynomial, `(c_0, 1)` for a
/// constant or for `num == 0`, and `(acc, 1)` for `den == 1`.
pub fn eval_homogeneous(coeffs: &[Int], num: &Int, den: &Int) -> Res<(Int, Int)> {
    let Some((last, rest)) = coeffs.split_last() else {
        return Ok((Int::ZERO, Int::ONE));
    };
    if rest.is_empty() || num.is_zero() {
        return Ok((coeffs[0].clone(), Int::ONE));
    }
    let mut acc = last.clone();
    if *den == Int::ONE {
        for c in rest.iter().rev() {
            acc = acc.checked_mul(num)? + c;
        }
        return Ok((acc, Int::ONE));
    }
    let mut q_pow = Int::ONE;
    for c in rest.iter().rev() {
        q_pow = q_pow.checked_mul(den)?;
        acc = acc.checked_mul(num)? + c.checked_mul(&q_pow)?;
    }
    Ok((acc, q_pow))
}

/// The sign of `P(num / den)` for `den > 0`, as `_sign_at_ratio`.
pub fn sign_at_ratio(coeffs: &[Int], num: &Int, den: &Int) -> Res<i8> {
    if coeffs.len() <= 1 || num.is_zero() {
        return Ok(coeffs.first().map_or(0, sign));
    }
    Ok(sign(&eval_homogeneous(coeffs, num, den)?.0))
}

fn sign_at(coeffs: &[Int], x: &Rational) -> Res<i8> {
    sign_at_ratio(coeffs, x.numer(), x.denom())
}

// ---------------------------------------------------------------------------
// Arithmetic in Z[x]
// ---------------------------------------------------------------------------

/// The formal derivative, as `IntPolynomial.derivative`.
pub fn derivative(p: &[Int]) -> Res<Vec<Int>> {
    if p.len() <= 1 {
        return Ok(Vec::new());
    }
    let mut out = Vec::new();
    out.try_reserve_exact(p.len() - 1)
        .map_err(|_| KernelError::Alloc)?;
    for (i, c) in (1u64..).zip(&p[1..]) {
        out.push(c.checked_mul(&Int::from(i))?);
    }
    Ok(strip(out))
}

/// `gcd(|c_0|, ..., |c_d|)`, `0` for the zero polynomial, as `IntPolynomial.content`.
pub fn content(p: &[Int]) -> Int {
    let mut g = Int::ZERO;
    for c in p {
        g = g.gcd(c);
        if g == Int::ONE {
            return g;
        }
    }
    g
}

/// `p / content(p)`, negated when `normalize_sign` and the leading coefficient is
/// negative, as `IntPolynomial.primitive_part`.
pub fn primitive_part(p: &[Int], normalize_sign: bool) -> Res<Vec<Int>> {
    let Some(lead) = p.last() else {
        return Ok(Vec::new());
    };
    let mut cont = content(p);
    if normalize_sign && lead.is_negative() {
        cont = -cont;
    }
    if cont == Int::ONE {
        return Ok(p.to_vec());
    }
    p.iter().map(|c| exact_quotient(c, &cont)).collect()
}

fn scale(p: &[Int], k: &Int) -> Res<Vec<Int>> {
    Ok(strip(
        p.iter()
            .map(|c| c.checked_mul(k).map_err(KernelError::from))
            .collect::<Res<_>>()?,
    ))
}

/// The pseudo-remainder of `a` by `b != 0`, as `IntPolynomial.pseudo_rem`: each step
/// scales the remainder by `|lc(b)| / g` (or by `lc(b) / g` when `!preserve_sign`) with
/// `g = gcd(|lc(b)|, |lc(r)|)`, so the multiplier stays positive in the first case.
pub fn pseudo_rem(a: &[Int], b: &[Int], preserve_sign: bool) -> Res<Vec<Int>> {
    let lc_b = b.last().ok_or(POLY_DIV_ZERO)?;
    if a.len() < b.len() {
        return Ok(a.to_vec());
    }
    let abs_lc_b = lc_b.abs();
    let mut rem = a.to_vec();
    while rem.len() >= b.len() {
        let lc_r = rem[rem.len() - 1].clone();
        if !lc_r.is_zero() {
            let shift = rem.len() - b.len();
            let g = abs_lc_b.gcd(&lc_r);
            let (alpha, scale_b) = if preserve_sign {
                let r = exact_quotient(&lc_r, &g)?;
                (
                    exact_quotient(&abs_lc_b, &g)?,
                    if lc_b.is_positive() { r } else { -r },
                )
            } else {
                (exact_quotient(lc_b, &g)?, exact_quotient(&lc_r, &g)?)
            };
            if alpha != Int::ONE {
                for c in &mut rem {
                    *c = c.checked_mul(&alpha)?;
                }
            }
            for (i, bi) in b.iter().enumerate() {
                let term = scale_b.checked_mul(bi)?;
                rem[i + shift] = &rem[i + shift] - &term;
            }
        }
        rem.pop();
        rem = strip(rem);
    }
    Ok(rem)
}

/// The exact quotient `a / b` in `Z[x]`, as `IntPolynomial.exact_div`. Refuses a
/// remainder, which Python reports with `ValueError`.
pub fn exact_div(a: &[Int], b: &[Int]) -> Res<Vec<Int>> {
    let lc_b = b.last().ok_or(POLY_DIV_ZERO)?;
    if a.is_empty() {
        return Ok(Vec::new());
    }
    if a.len() < b.len() {
        return Err(NOT_DIVISIBLE);
    }
    let deg_b = b.len() - 1;
    let mut rem = a.to_vec();
    let mut quot = vec![Int::ZERO; a.len() - deg_b];
    for deg_r in (deg_b..a.len()).rev() {
        if rem[deg_r].is_zero() {
            continue;
        }
        let q_i = exact_quotient(&rem[deg_r], lc_b)?;
        let shift = deg_r - deg_b;
        for (i, bi) in b.iter().enumerate() {
            let term = q_i.checked_mul(bi)?;
            rem[i + shift] = &rem[i + shift] - &term;
        }
        quot[shift] = q_i;
    }
    if rem.iter().any(|c| !c.is_zero()) {
        return Err(NOT_DIVISIBLE);
    }
    Ok(strip(quot))
}

/// The content-preserving gcd with a non-negative leading coefficient, as
/// `IntPolynomial.gcd`.
pub fn poly_gcd(a: &[Int], b: &[Int]) -> Res<Vec<Int>> {
    if a.is_empty() {
        return scale(&primitive_part(b, true)?, &content(b));
    }
    if b.is_empty() {
        return scale(&primitive_part(a, true)?, &content(a));
    }
    let g_cont = content(a).gcd(&content(b));
    let mut x = primitive_part(a, true)?;
    let mut y = primitive_part(b, true)?;
    while !y.is_empty() {
        let rem = pseudo_rem(&x, &y, true)?;
        x = y;
        y = primitive_part(&rem, true)?;
    }
    scale(&primitive_part(&x, true)?, &g_cont)
}

/// The primitive square-free part `p / gcd(p, p')`, as
/// `IntPolynomial.square_free_part`.
pub fn square_free_part(p: &[Int]) -> Res<Vec<Int>> {
    match p {
        [] => Ok(Vec::new()),
        [c] => Ok(vec![if c.is_positive() { Int::ONE } else { -Int::ONE }]),
        _ => {
            let g = poly_gcd(p, &derivative(p)?)?;
            primitive_part(&exact_div(p, &g)?, false)
        }
    }
}

// ---------------------------------------------------------------------------
// Sturm sequences and root isolation
// ---------------------------------------------------------------------------

/// The sign-preserving primitive Sturm sequence of `p != 0`, as `sturm_sequence`.
pub fn sturm_sequence(p: &[Int], square_free: bool) -> Res<Vec<Vec<Int>>> {
    if p.is_empty() {
        return Err(ZERO_POLY);
    }
    let p = if square_free {
        square_free_part(p)?
    } else {
        primitive_part(p, false)?
    };
    if p.len() == 1 {
        return Ok(vec![p]);
    }
    let dp = primitive_part(&derivative(&p)?, false)?;
    let mut seq = vec![p, dp];
    while seq[seq.len() - 1].len() > 1 {
        let n = seq.len();
        let rem = pseudo_rem(&seq[n - 2], &seq[n - 1], true)?;
        if rem.is_empty() {
            break;
        }
        let neg: Vec<Int> = rem.iter().map(|c| -c).collect();
        seq.push(primitive_part(&neg, false)?);
    }
    Ok(seq)
}

/// The number of sign changes of `seq` at `num / den` (`den > 0`), zeros skipped, as
/// `sturm_variations_at`.
pub fn sturm_variations(seq: &[Vec<Int>], num: &Int, den: &Int) -> Res<u64> {
    let mut changes = 0;
    let mut prev = 0i8;
    for p in seq {
        let s = sign_at_ratio(p, num, den)?;
        if s == 0 {
            continue;
        }
        if prev != 0 && s != prev {
            changes += 1;
        }
        prev = s;
    }
    Ok(changes)
}

fn variations_at(seq: &[Vec<Int>], x: &Rational) -> Res<i64> {
    sturm_variations(seq, x.numer(), x.denom()).map(|v| v as i64)
}

enum Pending {
    Interval {
        u: Rational,
        v: Rational,
        v_u: i64,
        v_v: i64,
        has_u: bool,
        has_v: bool,
    },
    Point(Rational),
}

/// The isolating intervals of the real roots of the square-free `p_sf` (degree at
/// least 2) in `[a, b]`, in increasing order, as the Sturm bisection of
/// `isolate_roots` after its degree-1 case: a root at a rational endpoint or midpoint
/// is the point interval `(r, r)`.
pub fn isolate_roots(p_sf: &[Int], a: &Rational, b: &Rational) -> Res<Vec<(Rational, Rational)>> {
    if a > b {
        return Err(REVERSED);
    }
    let seq = sturm_sequence(p_sf, false)?;
    let mut roots = Vec::new();
    let has_a = sign_at(p_sf, a)? == 0;
    if has_a {
        roots.push((a.clone(), a.clone()));
    }
    if a == b {
        return Ok(roots);
    }
    let has_b = sign_at(p_sf, b)? == 0;
    let mut stack = vec![Pending::Interval {
        u: a.clone(),
        v: b.clone(),
        v_u: variations_at(&seq, a)?,
        v_v: variations_at(&seq, b)?,
        has_u: has_a,
        has_v: has_b,
    }];
    while let Some(item) = stack.pop() {
        let (u, v, v_u, v_v, has_u, has_v) = match item {
            Pending::Point(r) => {
                roots.push((r.clone(), r));
                continue;
            }
            Pending::Interval {
                u,
                v,
                v_u,
                v_v,
                has_u,
                has_v,
            } => (u, v, v_u, v_v, has_u, has_v),
        };
        let n_open = (v_u - v_v) - i64::from(has_v);
        if n_open <= 0 {
            continue;
        }
        if n_open == 1 && !has_u && !has_v {
            roots.push((u, v));
            continue;
        }
        let mid = u.add(&v)?.half()?;
        let v_mid = variations_at(&seq, &mid)?;
        let has_mid = sign_at(p_sf, &mid)? == 0;
        stack.push(Pending::Interval {
            u: mid.clone(),
            v,
            v_u: v_mid,
            v_v,
            has_u: has_mid,
            has_v,
        });
        if has_mid {
            stack.push(Pending::Point(mid.clone()));
        }
        stack.push(Pending::Interval {
            u,
            v: mid,
            v_u,
            v_v: v_mid,
            has_u,
            has_v: has_mid,
        });
    }
    if has_b {
        roots.push((b.clone(), b.clone()));
    }
    Ok(roots)
}

// ---------------------------------------------------------------------------
// Bisection
// ---------------------------------------------------------------------------

/// The rational with the least denominator in the open interval `(lo, hi)`, as
/// `_simplest_rational_between`.
pub fn simplest_rational_between(lo: &Rational, hi: &Rational) -> Res<Rational> {
    if lo >= hi {
        return Err(EMPTY_INTERVAL);
    }
    if lo.is_negative() && hi.is_positive() {
        return Ok(Rational::from_int(Int::ZERO));
    }
    if !hi.is_positive() {
        return Ok(simplest_rational_between(&hi.neg(), &lo.neg())?.neg());
    }
    let (mut a_n, mut a_d) = (lo.numer().clone(), lo.denom().clone());
    let (mut b_n, mut b_d) = (hi.numer().clone(), hi.denom().clone());
    let (mut p0, mut p1) = (Int::ONE, Int::ZERO);
    let (mut q0, mut q1) = (Int::ZERO, Int::ONE);
    let two = Int::from(2u64);
    loop {
        let (fa, ra) = floor_divmod(&a_n, &a_d)?;
        let (fb, rb) = floor_divmod(&b_n, &b_d)?;
        if fa != fb {
            let fa1 = &fa + &Int::ONE;
            if fb > fa1 || (fb == fa1 && rb.is_positive()) {
                let num = p0.checked_mul(&fa1)? + &p1;
                let den = q0.checked_mul(&fa1)? + &q1;
                return Rational::new(num, den);
            }
            if ra.is_zero() {
                let odd = two.checked_mul(&fa)? + Int::ONE;
                let num = p0.checked_mul(&odd)? + two.checked_mul(&p1)?;
                let den = q0.checked_mul(&odd)? + two.checked_mul(&q1)?;
                return Rational::new(num, den);
            }
            (p0, p1) = (p0.checked_mul(&fa)? + &p1, p0);
            (q0, q1) = (q0.checked_mul(&fa)? + &q1, q0);
            (a_n, a_d, b_n, b_d) = (Int::ONE, Int::ONE, a_d, ra);
            continue;
        }
        if ra.is_zero() {
            let m = floor_divmod(&b_d, &rb)?.0 + Int::ONE;
            let fam1 = fa.checked_mul(&m)? + Int::ONE;
            let num = p0.checked_mul(&fam1)? + p1.checked_mul(&m)?;
            let den = q0.checked_mul(&fam1)? + q1.checked_mul(&m)?;
            return Rational::new(num, den);
        }
        (p0, p1) = (p0.checked_mul(&fa)? + &p1, p0);
        (q0, q1) = (q0.checked_mul(&fa)? + &q1, q0);
        (a_n, a_d, b_n, b_d) = (b_d, rb, a_d, ra);
    }
}

/// The outcome of [`bisect`]: the final interval (a point interval when a root was hit)
/// and the number of bisection steps taken.
pub type Bisection = (Rational, Rational, u64);

/// The integer-scaled sign bisection of `_bisect_loop` on `[lo, hi]`: stops when the
/// width is at most `width_target`, after `max_steps` steps, or at an exact rational
/// root (also found by trying the simplest rational of the interval before and after,
/// when `check_simplest`). At least one stopping rule must be given. The binomials of
/// `binomial_root` take the closed form of `bisect_binomial`, as `_binomial_bisect`.
pub fn bisect(
    coeffs: &[Int],
    lo: &Rational,
    hi: &Rational,
    width_target: Option<&Rational>,
    max_steps: Option<u64>,
    check_simplest: bool,
) -> Res<Bisection> {
    if lo == hi {
        return Ok((lo.clone(), hi.clone(), 0));
    }
    if width_target.is_none() && max_steps.is_none() {
        return Err(UNBOUNDED);
    }
    if let Some(cell) = bisect_binomial(coeffs, lo, hi, width_target, max_steps) {
        return Ok(cell);
    }
    bisect_by_signs(coeffs, lo, hi, width_target, max_steps, check_simplest)
}

/// The loop of [`bisect`]: one sign evaluation per step.
fn bisect_by_signs(
    coeffs: &[Int],
    lo: &Rational,
    hi: &Rational,
    width_target: Option<&Rational>,
    max_steps: Option<u64>,
    check_simplest: bool,
) -> Res<Bisection> {
    if check_simplest {
        let cand = simplest_rational_between(lo, hi)?;
        if sign_at(coeffs, &cand)? == 0 {
            return Ok((cand.clone(), cand, 0));
        }
    }
    let s_lo = sign_at(coeffs, lo)?;
    let g = lo.denom().gcd(hi.denom());
    let den = exact_quotient(lo.denom(), &g)?.checked_mul(hi.denom())?;
    let mut lo_v = lo.numer().checked_mul(&exact_quotient(&den, lo.denom())?)?;
    let mut hi_v = hi.numer().checked_mul(&exact_quotient(&den, hi.denom())?)?;
    let mut den_v = den;
    let (wt_num, wt_den) = match width_target {
        Some(w) => (w.numer().clone(), w.denom().clone()),
        None => (Int::ZERO, Int::ONE),
    };
    let mut steps: u64 = 0;
    loop {
        if width_target.is_some() {
            let width = &hi_v - &lo_v;
            if Int::cmp_products(&width, &wt_den, &wt_num, &den_v) != Ordering::Greater {
                break;
            }
        }
        if max_steps.is_some_and(|limit| steps >= limit) {
            break;
        }
        let mut sum = &lo_v + &hi_v;
        if sum.is_odd() {
            lo_v = lo_v.checked_shl(1)?;
            hi_v = hi_v.checked_shl(1)?;
            den_v = den_v.checked_shl(1)?;
            sum = &lo_v + &hi_v;
        }
        let mid_v = sum.shr_floor(1);
        steps += 1;
        let s_mid = sign_at_ratio(coeffs, &mid_v, &den_v)?;
        if s_mid == 0 {
            let exact = Rational::new(mid_v, den_v)?;
            return Ok((exact.clone(), exact, steps));
        }
        if s_mid == s_lo {
            lo_v = mid_v;
        } else {
            hi_v = mid_v;
        }
    }
    let lo_out = Rational::new(lo_v, den_v.clone())?;
    let hi_out = Rational::new(hi_v, den_v)?;
    if check_simplest && steps > 0 && lo_out < hi_out {
        let cand = simplest_rational_between(&lo_out, &hi_out)?;
        if sign_at(coeffs, &cand)? == 0 {
            return Ok((cand.clone(), cand, steps));
        }
    }
    Ok((lo_out, hi_out, steps))
}

/// `(n, num, den)` when `coeffs` is `c_0 + c_n x^n` with `n >= 2`, real roots and no rational
/// root: every real root `x` then has `|x|^n = num / den` in lowest terms. `None` for every
/// other polynomial, and for coefficients too long for the root test, which keep the loop,
/// as `_binomial_root` (#431).
fn binomial_root(coeffs: &[Int]) -> Option<(u64, Int, Int)> {
    let n = coeffs.len().checked_sub(1)?;
    if n < 2 || coeffs[0].is_zero() || coeffs[1..n].iter().any(|c| !c.is_zero()) {
        return None;
    }
    let (c0, cn) = (&coeffs[0], &coeffs[n]);
    if n % 2 == 0 && c0.is_positive() == cn.is_positive() {
        // c_0 + c_n x^n keeps the sign of c_0: no real root.
        return None;
    }
    let n = u64::try_from(n).ok()?;
    let g = c0.gcd(cn);
    let num = c0.abs().div_floor(&g)?;
    let den = cn.abs().div_floor(&g)?;
    if !root_fits(&num, n) || !root_fits(&den, n) {
        return None;
    }
    // A root p/q in lowest terms has p^n = num and q^n = den (rational root theorem).
    let power = |v: &Int| {
        v.iroot_floor(n)
            .and_then(|r| r.checked_pow(n).ok())
            .is_some_and(|p| &p == v)
    };
    if power(&num) && power(&den) {
        return None;
    }
    Some((n, num, den))
}

/// Whether `v.iroot_floor(n)` stays clear of `bigint::MAX_BITS`, which its Newton steps
/// reach only for `v` within `n` bits of it.
fn root_fits(v: &Int, n: u64) -> bool {
    v.bit_length().saturating_add(n).saturating_add(64) <= crate::bigint::MAX_BITS
}

/// The steps the loop of [`bisect`] takes from an interval of width `width / den` that never
/// meets a root: the least `k` with `width / den / 2^k <= width_target`, capped by
/// `max_steps`, as `_closed_form_steps`. `None` when no rule stops the loop, or when a
/// product would exceed `bigint::MAX_BITS`.
fn steps_to_stop(
    width: &Int,
    den: &Int,
    width_target: Option<&Rational>,
    max_steps: Option<u64>,
) -> Option<u64> {
    let mut by_width = None;
    if let Some(w) = width_target.filter(|w| w.is_positive()) {
        let x = width.checked_mul(w.denom()).ok()?;
        let y = w.numer().checked_mul(den).ok()?;
        let mut k = x.bit_length().saturating_sub(y.bit_length());
        while y.checked_shl(k).ok()? < x {
            k += 1;
        }
        while k > 0 && y.checked_shl(k - 1).ok()? >= x {
            k -= 1;
        }
        by_width = Some(k);
    }
    match (by_width, max_steps) {
        (None, cap) => cap,
        (Some(k), None) => Some(k),
        (Some(k), Some(cap)) => Some(k.min(cap)),
    }
}

/// [`bisect`] in closed form for the binomials of [`binomial_root`], as `_binomial_bisect`
/// (#431).
///
/// Over a common denominator `den`, the loop keeps after `s` steps the cell
/// `[(A + j w) / C, (A + (j + 1) w) / C]` that holds the root `x`, with `C = den 2^s`,
/// `A = lo C` and `w = (hi - lo) den`: no midpoint and no simplest rational of a cell is a
/// root, since `x` is irrational. So `j = (floor(x C) - A) div w`, and `floor(|x| C)` is the
/// integer n-th root of `floor(num C^n / den)`. The signs at both ends of the cell are then
/// checked, which proves it is the cell the loop keeps. `None` hands every other case back
/// to the loop, among them the products that would exceed `bigint::MAX_BITS`.
fn bisect_binomial(
    coeffs: &[Int],
    lo: &Rational,
    hi: &Rational,
    width_target: Option<&Rational>,
    max_steps: Option<u64>,
) -> Option<Bisection> {
    let (n, num, den_x) = binomial_root(coeffs)?;
    let s_lo = sign_at(coeffs, lo).ok()?;
    let s_hi = sign_at(coeffs, hi).ok()?;
    if s_lo * s_hi >= 0 {
        return None;
    }
    let g = lo.denom().gcd(hi.denom());
    let den = exact_quotient(lo.denom(), &g)
        .ok()?
        .checked_mul(hi.denom())
        .ok()?;
    let lo_v = lo
        .numer()
        .checked_mul(&exact_quotient(&den, lo.denom()).ok()?)
        .ok()?;
    let hi_v = hi
        .numer()
        .checked_mul(&exact_quotient(&den, hi.denom()).ok()?)
        .ok()?;
    let width = &hi_v - &lo_v;
    let steps = steps_to_stop(&width, &den, width_target, max_steps)?;
    if steps == 0 {
        return Some((lo.clone(), hi.clone(), 0));
    }
    let scale = den.checked_shl(steps).ok()?;
    let lo_s = lo_v.checked_shl(steps).ok()?;
    // The only root in (lo, hi) is positive when lo >= 0, or when 0 lies inside and
    // p(0) = c_0 has the sign of p(lo).
    let positive = !lo.is_negative() || (hi.is_positive() && sign(&coeffs[0]) == s_lo);
    let radicand = num
        .checked_mul(&scale.checked_pow(n).ok()?)
        .ok()?
        .div_floor(&den_x)?;
    if !root_fits(&radicand, n) {
        return None;
    }
    let r = radicand.iroot_floor(n)?;
    let floor_x = if positive { r } else { -(r + Int::ONE) };
    let j = (&floor_x - &lo_s).div_floor(&width)?;
    if j.is_negative() || j.bit_length() > steps {
        return None;
    }
    let cell_lo = &lo_s + &j.checked_mul(&width).ok()?;
    let cell_hi = &cell_lo + &width;
    if sign_at_ratio(coeffs, &cell_lo, &scale).ok()? != s_lo
        || sign_at_ratio(coeffs, &cell_hi, &scale).ok()? != s_hi
    {
        return None;
    }
    Some((
        Rational::new(cell_lo, scale.clone()).ok()?,
        Rational::new(cell_hi, scale).ok()?,
        steps,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(cs: &[i64]) -> Vec<Int> {
        strip(cs.iter().map(|&c| Int::from(c)).collect())
    }

    fn q(num: i64, den: i64) -> Rational {
        Rational::new(Int::from(num), Int::from(den)).unwrap()
    }

    /// Product of polynomials, as an independent oracle.
    fn mul(a: &[Int], b: &[Int]) -> Vec<Int> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let mut out = vec![Int::ZERO; a.len() + b.len() - 1];
        for (i, x) in a.iter().enumerate() {
            for (j, y) in b.iter().enumerate() {
                out[i + j] = &out[i + j] + &x.checked_mul(y).unwrap();
            }
        }
        strip(out)
    }

    /// `P(x)` by plain rational Horner, as an independent oracle.
    fn eval(coeffs: &[Int], x: &Rational) -> Rational {
        let mut acc = Rational::from_int(Int::ZERO);
        for c in coeffs.iter().rev() {
            acc = acc
                .mul(x)
                .unwrap()
                .add(&Rational::from_int(c.clone()))
                .unwrap();
        }
        acc
    }

    #[test]
    fn homogeneous_evaluation_matches_rational_horner() {
        let polys = [
            p(&[]),
            p(&[7]),
            p(&[-3, 0, 2]),
            p(&[1, -4, 6, -4, 1]),
            p(&[5, 0, 0, 0, 0, -11]),
        ];
        for poly in &polys {
            for (num, den) in [(0i64, 1i64), (3, 1), (-7, 2), (5, 9), (-1, 1_000)] {
                let (acc, qp) = eval_homogeneous(poly, &Int::from(num), &Int::from(den)).unwrap();
                let x = q(num, den);
                assert_eq!(
                    Rational::new(acc.clone(), qp.clone()).unwrap(),
                    eval(poly, &x)
                );
                // The special cases keep Python's representation.
                if poly.len() <= 1 || num == 0 || den == 1 {
                    assert_eq!(qp, Int::ONE);
                } else {
                    assert_eq!(
                        qp,
                        Int::from(den).checked_pow(poly.len() as u64 - 1).unwrap()
                    );
                }
                let want = eval(poly, &x);
                let s = if want.is_positive() {
                    1
                } else if want.is_negative() {
                    -1
                } else {
                    0
                };
                assert_eq!(
                    sign_at_ratio(poly, &Int::from(num), &Int::from(den)).unwrap(),
                    s
                );
            }
        }
    }

    /// The remainder of `a` by `b` over Q, as an independent oracle.
    fn rem_over_q(a: &[Int], b: &[Int]) -> Vec<Rational> {
        let mut r: Vec<Rational> = a.iter().map(|c| Rational::from_int(c.clone())).collect();
        let lb = Rational::from_int(b.last().unwrap().clone());
        while r.len() >= b.len() {
            let f = r.last().unwrap().div(&lb).unwrap();
            let shift = r.len() - b.len();
            for (i, bi) in b.iter().enumerate() {
                let t = f.mul(&Rational::from_int(bi.clone())).unwrap();
                r[i + shift] = r[i + shift].sub(&t).unwrap();
            }
            r.pop();
            while r.last().is_some_and(Rational::is_zero) {
                r.pop();
            }
        }
        r
    }

    #[test]
    fn pseudo_remainders_match_python_and_the_remainder_over_q() {
        // (a, b, sign-preserving remainder, plain remainder), from ceexp.algebraic.
        type Case = (
            &'static [i64],
            &'static [i64],
            &'static [i64],
            &'static [i64],
        );
        let golden: [Case; 7] = [
            (&[1, 2, 3, 4, 5], &[-1, 0, 3], &[23, 30], &[23, 30]),
            (&[0, 0, 0, 0, 0, 0, 7], &[2, -5], &[448], &[448]),
            (&[9, -8, 7], &[1, 1, 1, 1], &[9, -8, 7], &[9, -8, 7]),
            (
                &[3, 1, 4, 1, 5, 9, 2, 6],
                &[-2, 7, 1, 8],
                &[39_110, 71_835, 14_213],
                &[39_110, 71_835, 14_213],
            ),
            (&[1, 2, 3, 4, 5], &[-1, 0, -3], &[5, 6], &[-5, -6]),
            (&[2, 0, -7, 1], &[3, -2], &[-83], &[83]),
            (
                &[5, -4, 3, -2, 1],
                &[1, 1, -6],
                &[1_183, -827],
                &[-1_183, 827],
            ),
        ];
        for (a, b, keep, plain) in golden {
            let (a, b) = (p(a), p(b));
            assert_eq!(pseudo_rem(&a, &b, true).unwrap(), p(keep));
            assert_eq!(pseudo_rem(&a, &b, false).unwrap(), p(plain));
            // The sign-preserving remainder is a positive multiple of the remainder over Q.
            let r_q = rem_over_q(&a, &b);
            let r: Vec<Rational> = p(keep).into_iter().map(Rational::from_int).collect();
            assert_eq!(r.len(), r_q.len());
            if let (Some(x), Some(y)) = (r.last(), r_q.last()) {
                let m = x.div(y).unwrap();
                assert!(m.is_positive());
                for (ri, qi) in r.iter().zip(&r_q) {
                    assert_eq!(*ri, qi.mul(&m).unwrap());
                }
            }
        }
        assert_eq!(pseudo_rem(&p(&[1, 2]), &p(&[]), true), Err(POLY_DIV_ZERO));
        assert_eq!(
            pseudo_rem(&p(&[1, 2]), &p(&[1, 2, 3]), true).unwrap(),
            p(&[1, 2])
        );
        assert_eq!(pseudo_rem(&p(&[]), &p(&[1, 2]), true).unwrap(), p(&[]));
    }

    #[test]
    fn gcd_square_free_and_exact_division() {
        // (x - 1)^2 (x + 2) (2x - 3) and its derivative share (x - 1).
        let f = mul(
            &mul(&mul(&p(&[-1, 1]), &p(&[-1, 1])), &p(&[2, 1])),
            &p(&[-3, 2]),
        );
        let g = poly_gcd(&f, &derivative(&f).unwrap()).unwrap();
        assert_eq!(g, p(&[-1, 1]));
        let sf = square_free_part(&f).unwrap();
        assert_eq!(sf, mul(&mul(&p(&[-1, 1]), &p(&[2, 1])), &p(&[-3, 2])));
        assert_eq!(exact_div(&f, &sf).unwrap(), p(&[-1, 1]));
        assert_eq!(exact_div(&f, &p(&[5, 1])), Err(NOT_DIVISIBLE));
        assert_eq!(exact_div(&f, &p(&[])), Err(POLY_DIV_ZERO));
        // Contents: gcd(6x + 6, 4x + 4) = 2x + 2; signs normalize to a positive lead.
        assert_eq!(poly_gcd(&p(&[6, 6]), &p(&[-4, -4])).unwrap(), p(&[2, 2]));
        assert_eq!(poly_gcd(&p(&[]), &p(&[-6, -3])).unwrap(), p(&[6, 3]));
        assert_eq!(square_free_part(&p(&[-4])).unwrap(), p(&[-1]));
        assert_eq!(content(&p(&[])), Int::ZERO);
        assert_eq!(
            primitive_part(&p(&[-6, 0, -9]), true).unwrap(),
            p(&[2, 0, 3])
        );
        assert_eq!(
            primitive_part(&p(&[-6, 0, -9]), false).unwrap(),
            p(&[-2, 0, -3])
        );
    }

    #[test]
    fn sturm_counts_and_isolation_match_known_roots() {
        // Roots of (x^2 - 2)(x - 1/3)(x + 5) = 3x^4 + 14x^3 - 11x^2 - 28x + 10.
        let f = mul(&mul(&p(&[-2, 0, 1]), &p(&[-1, 3])), &p(&[5, 1]));
        let seq = sturm_sequence(&f, true).unwrap();
        let v = |x: Rational| variations_at(&seq, &x).unwrap();
        assert_eq!(v(q(-100, 1)) - v(q(100, 1)), 4);
        assert_eq!(v(q(0, 1)) - v(q(2, 1)), 2);
        let roots = isolate_roots(&square_free_part(&f).unwrap(), &q(-10, 1), &q(10, 1)).unwrap();
        assert_eq!(roots.len(), 4);
        let exact_roots = [
            -5.0,
            -std::f64::consts::SQRT_2,
            1.0 / 3.0,
            std::f64::consts::SQRT_2,
        ];
        for ((lo, hi), want) in roots.iter().zip(exact_roots) {
            let to_f = |r: &Rational| {
                r.numer().to_i64().unwrap() as f64 / r.denom().to_i64().unwrap() as f64
            };
            assert!(
                to_f(lo) <= want && want <= to_f(hi),
                "{want} not in [{lo:?}, {hi:?}]"
            );
        }
        // The endpoint root -5 is a point interval at the left end.
        let roots = isolate_roots(&square_free_part(&f).unwrap(), &q(-5, 1), &q(0, 1)).unwrap();
        assert_eq!(roots[0], (q(-5, 1), q(-5, 1)));
        assert_eq!(roots.len(), 2);
        assert_eq!(sturm_sequence(&p(&[]), true), Err(ZERO_POLY));
    }

    #[test]
    fn simplest_rationals_match_a_brute_force_search() {
        let mut cases = Vec::new();
        for a in -12i64..12 {
            for b in 1i64..7 {
                for c in -12i64..12 {
                    for d in 1i64..7 {
                        let (lo, hi) = (q(a, b), q(c, d));
                        if lo < hi {
                            cases.push((lo, hi));
                        }
                    }
                }
            }
        }
        for (lo, hi) in cases {
            let got = simplest_rational_between(&lo, &hi).unwrap();
            // Brute force: least denominator, then least absolute numerator.
            let want = (1i64..)
                .find_map(|den| {
                    let mut best: Option<Rational> = None;
                    for num in -200i64..=200 {
                        let x = q(num, den);
                        if lo < x
                            && x < hi
                            && best
                                .as_ref()
                                .is_none_or(|b| x.numer().abs() < b.numer().abs())
                        {
                            best = Some(x);
                        }
                    }
                    best
                })
                .unwrap();
            assert_eq!(got, want, "({lo:?}, {hi:?})");
        }
        assert_eq!(
            simplest_rational_between(&q(1, 2), &q(1, 2)),
            Err(EMPTY_INTERVAL)
        );
    }

    #[test]
    fn bisection_brackets_roots_and_snaps_rational_ones() {
        // x^2 - 2 on [1, 2] to width 2^-64: the bracket holds sqrt 2.
        let f = p(&[-2, 0, 1]);
        let width = q(1, 1)
            .div(&Rational::from_int(Int::ONE.checked_shl(64).unwrap()))
            .unwrap();
        let (lo, hi, steps) = bisect(&f, &q(1, 1), &q(2, 1), Some(&width), None, true).unwrap();
        assert!(steps >= 64);
        assert!(hi.sub(&lo).unwrap() <= width);
        assert!(eval(&f, &lo).is_negative() && eval(&f, &hi).is_positive());
        // A rational root is hit by the simplest-rational test: before any step on
        // [1/4, 1/2], whose simplest rational is 1/3, and after the steps on [0, 1],
        // whose simplest rational is 1/2 (values from ceexp.algebraic._bisect_loop).
        let g = p(&[-1, 3]); // 3x - 1
        assert_eq!(
            bisect(&g, &q(1, 4), &q(1, 2), None, Some(5), true).unwrap(),
            (q(1, 3), q(1, 3), 0)
        );
        assert_eq!(
            bisect(&g, &q(0, 1), &q(1, 1), None, Some(5), true).unwrap(),
            (q(1, 3), q(1, 3), 5)
        );
        // Without it, bisection on [0, 1] never lands on 1/3 and stops after 5 steps.
        let (lo, hi, steps) = bisect(&g, &q(0, 1), &q(1, 1), None, Some(5), false).unwrap();
        assert_eq!(steps, 5);
        assert_eq!(hi.sub(&lo).unwrap(), q(1, 32));
        assert!(lo < q(1, 3) && q(1, 3) < hi);
        // A midpoint root: 2x - 1 on [0, 1] without the simplest-rational test.
        assert_eq!(
            bisect(&p(&[-1, 2]), &q(0, 1), &q(1, 1), None, Some(3), false).unwrap(),
            (q(1, 2), q(1, 2), 1)
        );
        assert_eq!(
            bisect(&f, &q(1, 1), &q(2, 1), None, None, true),
            Err(UNBOUNDED)
        );
    }

    #[test]
    fn binomials_bisect_in_closed_form_as_the_loop() {
        // c_0 + c_n x^n with irrational roots take the closed form, those with rational roots
        // the loop, and both give the loop's cell, steps and exact roots (#431).
        let targets: [(Option<Rational>, Option<u64>); 10] = [
            (None, Some(0)),
            (None, Some(1)),
            (None, Some(8)),
            (None, Some(64)),
            (None, Some(120)),
            (Some(q(1, 1)), None),
            (Some(q(1, 1 << 40)), None),
            (Some(q(3, 1 << 50)), Some(30)),
            (Some(q(1, 1 << 62)), Some(200)),
            (Some(q(-1, 1)), Some(9)),
        ];
        let (mut closed, mut loops) = (0, 0);
        for n in [2usize, 3, 4, 5, 6, 7, 9] {
            for c0 in [-16i64, -7, -2, 1, 8, 27] {
                for cn in [-5i64, 1, 2, 27] {
                    let mut cs = vec![0i64; n + 1];
                    (cs[0], cs[n]) = (c0, cn);
                    let f = p(&cs);
                    let mut starts = vec![(q(-64, 1), q(64, 1)), (q(-1, 2), q(64, 1))];
                    for (lo, hi) in isolate_roots(&f, &q(-64, 1), &q(64, 1)).unwrap() {
                        if lo < hi {
                            let (a, b, _) =
                                bisect_by_signs(&f, &lo, &hi, None, Some(5), true).unwrap();
                            starts.push((lo, hi));
                            if a < b {
                                starts.push((a, b));
                            }
                        }
                    }
                    for (lo, hi) in &starts {
                        for (wt, steps) in &targets {
                            for simplest in [true, false] {
                                let want =
                                    bisect_by_signs(&f, lo, hi, wt.as_ref(), *steps, simplest)
                                        .unwrap();
                                let got =
                                    bisect(&f, lo, hi, wt.as_ref(), *steps, simplest).unwrap();
                                assert_eq!(
                                    got, want,
                                    "{cs:?} on [{lo:?}, {hi:?}], {wt:?}, {steps:?}"
                                );
                                if bisect_binomial(&f, lo, hi, wt.as_ref(), *steps).is_some() {
                                    closed += 1;
                                } else {
                                    loops += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
        assert!(
            closed > 8_000 && loops > 4_000,
            "{closed} closed, {loops} by the loop"
        );
        // Only binomials with real, irrational roots qualify.
        assert!(binomial_root(&p(&[-2, 0, 0, 1])).is_some());
        assert!(binomial_root(&p(&[-8, 0, 0, 1])).is_none()); // root 2
        assert!(binomial_root(&p(&[-27, 0, 0, 8])).is_none()); // root 3/2
        assert!(binomial_root(&p(&[-16, 0, 0, 0, 1])).is_none()); // roots 2 and -2
        assert!(binomial_root(&p(&[-4, 0, 0, 0, 1])).is_some()); // roots sqrt 2 and -sqrt 2
        assert!(binomial_root(&p(&[2, 0, 1])).is_none()); // no real root
        assert!(binomial_root(&p(&[-2, 1, 1])).is_none()); // not a binomial
        assert!(binomial_root(&p(&[0, -2, 0, 1])).is_none()); // root 0
        assert!(binomial_root(&p(&[-2, 1])).is_none()); // degree 1
    }
}
