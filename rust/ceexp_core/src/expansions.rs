//! Certified expansions of rational intervals, as the kernels of `ceexp.expansions`.
//!
//! A kernel takes an exact interval and returns terms that every point of the interval
//! shares. The Python functions are the specification:
//!
//! * Engel and Pierce ([`certify_rec`]) certify half-precision blocks recursively, apply
//!   each block's affine map to the endpoints and round the endpoints outward when they
//!   grow wide. The rounding can end a prefix early, so these kernels follow
//!   `_certify_rec_map` step by step and round at the same points.
//! * Lüroth ([`certify_rec`]) and continued fractions ([`certify_rec_cf`]) never round
//!   the exact endpoints. They return the longest prefix shared by the whole interval,
//!   whichever blocks and batches find it, so their Lehmer-style batches run on 62-bit
//!   machine words where Python uses 240 and 200 bits. That changes only speed.
//! * The greedy Egyptian map ([`certify_greedy_interval`]) steps both endpoints exactly.
//!
//! The kernels refuse, with [`KernelError::InvalidArgument`], arguments outside the
//! domain on which they are known to agree with Python: continued fractions with a
//! negative endpoint or `lo > hi`, Lüroth intervals beyond 1, Pierce intervals that
//! reach 1, non-positive denominators and recursion cutoffs below [`MIN_BASE_BITS`].
//! `ceexp` then runs its Python code. Every multiplication that can grow a number is
//! checked, so a result above [`crate::bigint::MAX_BITS`] gives [`KernelError::TooLarge`].

use crate::KernelError;
use crate::bigint::Int;

type Res<T> = Result<T, KernelError>;

const DIV_ZERO: KernelError = KernelError::DivisionByZero("integer division or modulo by zero");
const CF_NEGATIVE: KernelError =
    KernelError::InvalidArgument("continued-fraction intervals must have non-negative endpoints");
const CF_REVERSED: KernelError =
    KernelError::InvalidArgument("continued-fraction intervals need lo <= hi");
const LUROTH_DOMAIN: KernelError =
    KernelError::InvalidArgument("Luroth intervals must lie in (0, 1]");
const PIERCE_DOMAIN: KernelError =
    KernelError::InvalidArgument("Pierce intervals must lie in (0, 1)");
const SMALL_CUTOFF: KernelError =
    KernelError::InvalidArgument("base_bits must be at least MIN_BASE_BITS");
const DENOMINATOR: KernelError = KernelError::InvalidArgument("the denominator must be positive");

/// The smallest recursion cutoff `base_bits` the kernels accept: the tests compare the
/// kernels with Python from this cutoff up, and `ceexp` always passes [`DEFAULT_BASE_BITS`].
pub const MIN_BASE_BITS: u64 = 64;

/// The default recursion cutoff of `ceexp.expansions`.
pub const DEFAULT_BASE_BITS: u64 = 4096;

/// Machine-word size of the Lüroth and continued-fraction batches. Every word value
/// stays below `2^62`, so products of two of them fit in `i128`.
const WORD_BITS: u64 = 62;

/// The expansions that [`certify_rec`] certifies.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Expansion {
    /// `x = 1/a1 + 1/(a1 a2) + ...`, `a_k = ceil(1/x_k)`, `x_{k+1} = a_k x_k - 1`.
    Engel,
    /// `x = 1/b1 - 1/(b1 b2) + ...`, `b_k = floor(1/x_k)`, `x_{k+1} = 1 - b_k x_k`.
    Pierce,
    /// `a_k = ceil(1/x_k)` (and `a = 2` at `x = 1`), `x_{k+1} = (a_k - 1)(a_k x_k - 1)`.
    Luroth,
}

fn mul(a: &Int, b: &Int) -> Res<Int> {
    a.checked_mul(b)
}

fn two() -> Int {
    Int::from(2u64)
}

fn has_room(out: &[Int], max_terms: Option<usize>) -> bool {
    max_terms.is_none_or(|m| out.len() < m)
}

/// `(a, a * n - d)` with `a = ceil(d / n)`, as `_ceil_div_rem` for `n > 0`.
fn ceil_div_rem(d: &Int, n: &Int) -> Res<(Int, Int)> {
    let (q, r) = d.divmod_floor(n).ok_or(DIV_ZERO)?;
    if r.is_zero() {
        Ok((q, Int::ZERO))
    } else {
        Ok((q + Int::ONE, n - &r))
    }
}

/// `(b, d - b * n)` with `b = floor(d / n)`, as `_floor_div_rem`.
fn floor_div_rem(d: &Int, n: &Int) -> Res<(Int, Int)> {
    d.divmod_floor(n).ok_or(DIV_ZERO)
}

/// Number of leading Lüroth digits 2 shared by `[lo/d, 1]`, `0 < lo < d`, as
/// `_luroth_unit_endpoint_count`: the largest `k` with `2^k (d - lo) <= d`.
fn luroth_unit_endpoint_count(lo: &Int, d: &Int) -> Res<u64> {
    let delta = d - lo;
    let mut k = d
        .bit_length()
        .checked_sub(delta.bit_length())
        .ok_or(LUROTH_DOMAIN)?;
    if delta.checked_shl(k)? > *d {
        k -= 1;
    }
    Ok(k)
}

/// Appends `k` digits 2.
fn push_twos(out: &mut Vec<Int>, k: u64) {
    out.extend(std::iter::repeat_n(two(), k as usize));
}

/// Rounds `[lo/d, hi/d]` outward when it is wide, as the pruning step of
/// `ceexp.expansions`: with more than 128 bits of width and a denominator above 256
/// bits, the low `min(w - 96, bits(d) - 128)` bits go. An interval that ended at or
/// below 1 still does.
fn prune(lo: &mut Int, hi: &mut Int, d: &mut Int) {
    let d_bits = d.bit_length();
    if d_bits <= 256 {
        return;
    }
    let w = (&*hi - &*lo).bit_length();
    if w <= 128 {
        return;
    }
    let s = (w - 96).min(d_bits - 128);
    let was_le_one = *hi <= *d;
    *lo = lo.shr_floor(s) - Int::ONE;
    *hi = hi.shr_ceil(s);
    *d = d.shr_floor(s);
    if was_le_one && *hi > *d {
        *hi = d.clone();
    }
}

/// The interval `[lo/d, hi/d]` rounded outward to `bits(d) - s` bits, as the
/// half-precision copies of the recursive kernels.
fn rounded_copy(lo: &Int, hi: &Int, d: &Int, s: u64) -> (Int, Int, Int) {
    let was_le_one = hi <= d;
    let lo_w = lo.shr_floor(s) - Int::ONE;
    let mut hi_w = hi.shr_ceil(s);
    let d_w = d.shr_floor(s);
    if was_le_one && hi_w > d_w {
        hi_w = d_w.clone();
    }
    (lo_w, hi_w, d_w)
}

// ---------------------------------------------------------------------------
// Engel and Pierce
// ---------------------------------------------------------------------------

/// An affine map `x -> alpha x + beta`, which acts on numerators over a fixed
/// denominator `d` as `n -> alpha n + beta d`.
type Affine = (Int, Int);

/// One Engel or Pierce step on both endpoints, as `_interval_step`: the term and the
/// next endpoints, or `None` when the endpoints have different terms.
fn interval_step(mode: Expansion, lo: &Int, hi: &Int, d: &Int) -> Res<Option<(Int, Int, Int)>> {
    if mode == Expansion::Pierce {
        let (b, hi_next) = floor_div_rem(d, lo)?;
        let lo_next = &hi_next - &mul(&b, &(hi - lo))?;
        if lo_next.is_negative() {
            return Ok(None);
        }
        return Ok(Some((b, lo_next, hi_next)));
    }
    let (a, lo_next) = ceil_div_rem(d, lo)?;
    let hi_next = &lo_next + &mul(&a, &(hi - lo))?;
    if hi_next >= *hi {
        return Ok(None);
    }
    Ok(Some((a, lo_next, hi_next)))
}

/// Engel or Pierce steps with outward pruning, as `_interval_iterate(prune=True)`.
fn interval_iterate(
    mode: Expansion,
    mut lo: Int,
    mut hi: Int,
    mut d: Int,
    out: &mut Vec<Int>,
    max_terms: Option<usize>,
) -> Res<()> {
    while lo.is_positive() && hi > lo && has_room(out, max_terms) {
        let Some((term, lo_next, hi_next)) = interval_step(mode, &lo, &hi, &d)? else {
            break;
        };
        out.push(term);
        lo = lo_next;
        hi = hi_next;
        prune(&mut lo, &mut hi, &mut d);
    }
    Ok(())
}

/// The composed map of the Engel or Pierce steps for `terms`, in order, as
/// `_compose_affine` (a balanced product tree; any order gives the same map).
fn compose_affine(mode: Expansion, terms: &[Int]) -> Res<Affine> {
    match terms {
        [] => Ok((Int::ONE, Int::ZERO)),
        [t] => Ok(match mode {
            Expansion::Pierce => (-t, Int::ONE),
            _ => (t.clone(), -Int::ONE),
        }),
        _ => {
            let (first, second) = terms.split_at(terms.len() / 2);
            let f = compose_affine(mode, first)?;
            let g = compose_affine(mode, second)?;
            merge_affine(Some(f), g)
        }
    }
}

/// `g after f`, as `_merge_affine(f, g)`.
fn merge_affine(f: Option<Affine>, g: Affine) -> Res<Affine> {
    let Some((f0, f1)) = f else {
        return Ok(g);
    };
    let (g0, g1) = g;
    Ok((mul(&g0, &f0)?, &mul(&g0, &f1)? + &g1))
}

/// Applies the map `(alpha, beta)` to `[lo/d, hi/d]`; the images of `lo` and `hi`, in
/// that order (a negative `alpha` reverses them).
fn apply_affine(alpha: &Int, beta: &Int, lo: &Int, hi: &Int, d: &Int) -> Res<(Int, Int)> {
    let a_lo = &mul(alpha, lo)? + &mul(beta, d)?;
    let a_hi = &a_lo + &mul(alpha, &(hi - lo))?;
    Ok((a_lo, a_hi))
}

/// Recursive Engel or Pierce block certification, as `_certify_rec_map`: the terms and,
/// with `need_map`, their composed map.
fn certify_rec_map(
    mode: Expansion,
    mut lo: Int,
    mut hi: Int,
    mut d: Int,
    max_terms: Option<usize>,
    base_bits: u64,
    need_map: bool,
) -> Res<(Vec<Int>, Option<Affine>)> {
    let mut out: Vec<Int> = Vec::new();
    let mut acc: Option<Affine> = None;
    while lo.is_positive() && hi > lo && has_room(&out, max_terms) {
        let bits = d.bit_length();
        let mut block: Option<(Vec<Int>, Affine)> = None;
        if bits > base_bits {
            let (lo_w, hi_w, d_w) = rounded_copy(&lo, &hi, &d, bits / 2);
            let rem = max_terms.map(|m| m - out.len());
            let empty =
                !lo_w.is_positive() || hi_w <= lo_w || (mode == Expansion::Pierce && hi_w >= d_w);
            if !empty {
                let (blk, blk_map) = certify_rec_map(mode, lo_w, hi_w, d_w, rem, base_bits, true)?;
                if let (false, Some(map)) = (blk.is_empty(), blk_map) {
                    block = Some((blk, map));
                }
            }
        }
        let Some((blk, (alpha, beta))) = block else {
            let prev = out.len();
            interval_iterate(mode, lo, hi, d, &mut out, max_terms)?;
            if need_map && out.len() > prev {
                acc = Some(merge_affine(acc, compose_affine(mode, &out[prev..])?)?);
            }
            break;
        };
        let (mut a_lo, mut a_hi) = apply_affine(&alpha, &beta, &lo, &hi, &d)?;
        if alpha.is_negative() {
            core::mem::swap(&mut a_lo, &mut a_hi);
        }
        lo = a_lo;
        hi = a_hi;
        out.extend(blk);
        if need_map {
            acc = Some(merge_affine(acc, (alpha, beta))?);
        }
        prune(&mut lo, &mut hi, &mut d);
    }
    Ok((out, acc))
}

/// Terms of `mode` shared by every point of `[lo/d, hi/d]`, as `_certify_rec`.
///
/// `max_terms` caps the result and `base_bits` is the size below which the recursion
/// stops halving the denominator. Lüroth requires `hi <= d` and Pierce `hi < d`.
pub fn certify_rec(
    mode: Expansion,
    lo: &Int,
    hi: &Int,
    d: &Int,
    max_terms: Option<usize>,
    base_bits: u64,
) -> Res<Vec<Int>> {
    if base_bits < MIN_BASE_BITS {
        return Err(SMALL_CUTOFF);
    }
    if !d.is_positive() {
        return Err(DENOMINATOR);
    }
    match mode {
        Expansion::Luroth => {
            if hi > d {
                return Err(LUROTH_DOMAIN);
            }
            certify_luroth(lo.clone(), hi.clone(), d, max_terms, base_bits)
        }
        Expansion::Pierce if hi >= d && lo.is_positive() && hi > lo => Err(PIERCE_DOMAIN),
        _ => Ok(certify_rec_map(
            mode,
            lo.clone(),
            hi.clone(),
            d.clone(),
            max_terms,
            base_bits,
            false,
        )?
        .0),
    }
}

// ---------------------------------------------------------------------------
// Lüroth
// ---------------------------------------------------------------------------

/// Appends the Lüroth digits shared by every point of `[lw/dw, hw/dw]`, where
/// `0 < lw < hw < dw < 2^62`, at most `limit` of them; returns the final endpoints.
/// The steps are those of `_luroth_word_batch`.
fn luroth_word_batch(
    mut lw: u64,
    mut hw: u64,
    dw: u64,
    limit: usize,
    out: &mut Vec<Int>,
) -> (u64, u64) {
    let start = out.len();
    while out.len() - start < limit {
        let dl = lw << 1;
        if dl >= dw {
            // Digit 2 on [1/2, 1): x -> 2x - 1 (hw < dw holds throughout the batch).
            lw = dl - dw;
            hw = (hw << 1) - dw;
            out.push(two());
            if lw == 0 {
                break;
            }
            continue;
        }
        let (q, r) = (dw / lw, dw % lw);
        // Digit a = ceil(dw / lw) >= 3, shared by hw iff (a - 1) hw < dw, since the
        // cylinder [1/a, 1/(a - 1)) is open on the right. Then x -> (a - 1)(a x - 1).
        let sc = if r == 0 { q - 1 } else { q };
        let t = u128::from(sc) * u128::from(hw);
        if t >= u128::from(dw) {
            break;
        }
        // Both images lie in [0, 1), so they fit in a word again.
        let hw_next = u128::from(sc) * (t + u128::from(hw) - u128::from(dw));
        hw = hw_next as u64;
        if r == 0 {
            out.push(Int::from(q));
            lw = 0;
            break;
        }
        lw = q * (lw - r);
        out.push(Int::from(q + 1));
    }
    (lw, hw)
}

/// The map `x -> alpha x + beta` of the Lüroth steps for `terms`, as `_luroth_compose`.
#[cfg(test)]
fn luroth_compose(terms: &[Int]) -> Res<Affine> {
    let mut alpha = Int::ONE;
    let mut beta = Int::ZERO;
    for t in terms {
        let sc = t - &Int::ONE;
        let m = mul(t, &sc)?;
        alpha = mul(&alpha, &m)?;
        beta = &mul(&m, &beta)? - &sc;
    }
    Ok((alpha, beta))
}

/// A word of a value known to lie in `[0, 2^63)`.
fn word(v: &Int) -> u64 {
    v.to_i64().and_then(|x| u64::try_from(x).ok()).unwrap_or(0)
}

/// Speculative Lüroth block on `[lo/d, hi/d]` with word batches, as `_luroth_lehmer`.
///
/// Each batch rounds the interval outward to a word, certifies digits on it, applies
/// the batch's map to the full endpoints and prunes. When a batch certifies nothing, one
/// exact step decides. Returns the composed map of the appended digits, or `None` when
/// nothing was appended (the interval leaves a cylinder at its first step).
fn luroth_lehmer(
    mut lo: Int,
    mut hi: Int,
    mut d: Int,
    out: &mut Vec<Int>,
    max_terms: Option<usize>,
    max_batches: Option<u32>,
) -> Res<Option<Affine>> {
    let mut acc_a = Int::ONE;
    let mut acc_b = Int::ZERO;
    let mut got = false;
    let mut batches = 0u32;
    while lo.is_positive() && hi > lo {
        let n0 = out.len();
        let room = max_terms.map(|m| m.saturating_sub(n0));
        if room == Some(0) || max_batches.is_some_and(|m| batches >= m) {
            break;
        }
        batches += 1;
        if hi == d {
            // [lo/d, 1]: x = 1 keeps digit 2 for ever, so only the common run of 2s holds.
            let mut k = luroth_unit_endpoint_count(&lo, &d)?;
            if let Some(r) = room {
                k = k.min(r as u64);
            }
            if k > 0 {
                push_twos(out, k);
                let p2 = Int::ONE.checked_shl(k)?;
                acc_b = &mul(&p2, &acc_b)? + &(Int::ONE - &p2);
                acc_a = mul(&p2, &acc_a)?;
                got = true;
            }
            break;
        }
        let d_bits = d.bit_length();
        let s = d_bits.saturating_sub(WORD_BITS);
        let (lw, hw, dw) = if s > 0 {
            rounded_copy(&lo, &hi, &d, s)
        } else {
            (lo.clone(), hi.clone(), d.clone())
        };
        let mut alpha = Int::ZERO;
        let mut beta = Int::ZERO;
        if lw.is_positive() && hw <= dw {
            let (lw, hw, dw) = (word(&lw), word(&hw), word(&dw));
            let limit = room.unwrap_or(usize::MAX);
            if hw == dw {
                let mut k = luroth_unit_endpoint_count(&Int::from(lw), &Int::from(dw))?;
                k = k.min(limit as u64);
                if k > 0 {
                    push_twos(out, k);
                    alpha = Int::ONE.checked_shl(k)?;
                    beta = Int::ONE - &alpha;
                }
            } else {
                let (lw_end, hw_end) = luroth_word_batch(lw, hw, dw, limit, out);
                if out.len() > n0 {
                    // Exact: lw_end = alpha lw + beta dw and hw_end = alpha hw + beta dw.
                    let a = (i128::from(hw_end) - i128::from(lw_end)) / i128::from(hw - lw);
                    let b = (i128::from(lw_end) - a * i128::from(lw)) / i128::from(dw);
                    alpha = Int::from(a);
                    beta = Int::from(b);
                }
            }
        }
        if !alpha.is_zero() {
            let (lo_next, hi_next) = apply_affine(&alpha, &beta, &lo, &hi, &d)?;
            lo = lo_next;
            hi = hi_next;
        } else {
            // The word enclosure is too coarse here: take one exact step instead.
            let dl = lo.checked_shl(1)?;
            if dl >= d {
                lo = &dl - &d;
                hi = &hi.checked_shl(1)? - &d;
                alpha = two();
                beta = -Int::ONE;
                out.push(two());
            } else {
                let (q, r) = d.divmod_floor(&lo).ok_or(DIV_ZERO)?;
                let a = if r.is_zero() { q } else { q + Int::ONE };
                let sc = &a - &Int::ONE;
                let t = mul(&sc, &hi)?;
                if t >= d {
                    break;
                }
                lo = mul(&sc, &(&mul(&a, &lo)? - &d))?;
                hi = mul(&sc, &(&(&t + &hi) - &d))?;
                alpha = mul(&a, &sc)?;
                beta = -sc;
                out.push(a);
            }
        }
        acc_b = &mul(&alpha, &acc_b)? + &beta;
        acc_a = mul(&alpha, &acc_a)?;
        got = true;
        prune(&mut lo, &mut hi, &mut d);
    }
    Ok(got.then_some((acc_a, acc_b)))
}

/// Speculative recursive Lüroth block with its composed map, as `_luroth_rec_map`.
fn luroth_rec_map(
    mut lo: Int,
    mut hi: Int,
    mut d: Int,
    max_terms: Option<usize>,
    base_bits: u64,
) -> Res<(Vec<Int>, Option<Affine>)> {
    let mut out: Vec<Int> = Vec::new();
    let mut acc: Option<Affine> = None;
    while lo.is_positive() && hi > lo && has_room(&out, max_terms) {
        let rem = max_terms.map(|m| m - out.len());
        let bits = d.bit_length();
        let mut blk: Vec<Int> = Vec::new();
        let mut blk_map: Option<Affine> = None;
        if bits > base_bits && hi != d {
            let (lo_w, hi_w, d_w) = rounded_copy(&lo, &hi, &d, bits / 2);
            if lo_w.is_positive() && hi_w > lo_w {
                (blk, blk_map) = luroth_rec_map(lo_w, hi_w, d_w, rem, base_bits)?;
            }
        }
        let leaf = bits <= base_bits;
        let (alpha, beta) = match blk_map {
            Some(map) => map,
            None => {
                let batches = if leaf { None } else { Some(1) };
                let Some(map) =
                    luroth_lehmer(lo.clone(), hi.clone(), d.clone(), &mut blk, rem, batches)?
                else {
                    break;
                };
                if leaf {
                    out.extend(blk);
                    acc = Some(merge_affine(acc, map)?);
                    break;
                }
                map
            }
        };
        let (lo_next, hi_next) = apply_affine(&alpha, &beta, &lo, &hi, &d)?;
        lo = lo_next;
        hi = hi_next;
        out.extend(blk);
        acc = Some(merge_affine(acc, (alpha, beta))?);
        prune(&mut lo, &mut hi, &mut d);
    }
    Ok((out, acc))
}

/// The longest Lüroth prefix shared by `[lo/d, hi/d]` (`0 < lo`, `hi <= d`), as
/// `_certify_luroth`. The exact endpoints are never rounded.
fn certify_luroth(
    mut lo: Int,
    mut hi: Int,
    d: &Int,
    max_terms: Option<usize>,
    base_bits: u64,
) -> Res<Vec<Int>> {
    let mut out: Vec<Int> = Vec::new();
    while lo.is_positive() && hi > lo && has_room(&out, max_terms) {
        let rem = max_terms.map(|m| m - out.len());
        let bits = d.bit_length();
        let mut blk: Vec<Int> = Vec::new();
        let mut blk_map: Option<Affine> = None;
        if bits > base_bits && hi != *d {
            // Half precision on the first pass; afterwards only the bits the width allows.
            let s = (bits / 2).max((&hi - &lo).bit_length().saturating_sub(96));
            let (lo_w, hi_w, d_w) = rounded_copy(&lo, &hi, d, s);
            if lo_w.is_positive() && hi_w > lo_w {
                (blk, blk_map) = luroth_rec_map(lo_w, hi_w, d_w, rem, base_bits)?;
            }
        }
        let (alpha, beta) = match blk_map {
            Some(map) => map,
            None => {
                let batches = if bits <= base_bits { None } else { Some(1) };
                let Some(map) =
                    luroth_lehmer(lo.clone(), hi.clone(), d.clone(), &mut blk, rem, batches)?
                else {
                    break;
                };
                map
            }
        };
        let (lo_next, hi_next) = apply_affine(&alpha, &beta, &lo, &hi, d)?;
        lo = lo_next;
        hi = hi_next;
        out.extend(blk);
    }
    Ok(out)
}

// ---------------------------------------------------------------------------
// Continued fractions
// ---------------------------------------------------------------------------

/// A 2x2 integer matrix `[[m0, m1], [m2, m3]]`, acting on `(numerator, denominator)`.
type Matrix = [Int; 4];

/// `next * acc`, as `_merge_cf_mat(acc, next)`.
fn merge_cf_mat(acc: Option<Matrix>, next: Matrix) -> Res<Matrix> {
    let Some([a0, a1, a2, a3]) = acc else {
        return Ok(next);
    };
    let [b0, b1, b2, b3] = next;
    Ok([
        &mul(&b0, &a0)? + &mul(&b1, &a2)?,
        &mul(&b0, &a1)? + &mul(&b1, &a3)?,
        &mul(&b2, &a0)? + &mul(&b3, &a2)?,
        &mul(&b2, &a1)? + &mul(&b3, &a3)?,
    ])
}

/// Applies `m` to the vector `(n, d)` by its four products, for the oracles of the tests.
#[cfg(test)]
fn apply_mat(m: &Matrix, n: &Int, d: &Int) -> Res<(Int, Int)> {
    Ok((
        &mul(&m[0], n)? + &mul(&m[1], d)?,
        &mul(&m[2], n)? + &mul(&m[3], d)?,
    ))
}

/// Appends the quotients shared by every point of `[a_lo/b_lo, a_hi/b_hi]` (values below
/// `2^63`, `b_lo, b_hi > 0`, `lo < hi`), at most `limit` of them, as `_cf_word_batch`;
/// returns the product `M(q_k) ... M(q_1)` of the step matrices `M(q) = [[0, 1], [1, -q]]`.
/// Its entries are bounded by the word values, so they fit in `i128` with room to spare.
fn cf_word_batch(
    mut a_lo: u64,
    mut b_lo: u64,
    mut a_hi: u64,
    mut b_hi: u64,
    limit: usize,
    out: &mut Vec<Int>,
) -> [i128; 4] {
    let mut u: [i128; 4] = [1, 0, 0, 1];
    let start = out.len();
    while out.len() - start < limit && b_lo > 0 {
        let (q, r_lo) = (a_lo / b_lo, a_lo % b_lo);
        let r_hi = i128::from(a_hi) - i128::from(q) * i128::from(b_hi);
        if r_hi < 0 || r_hi >= i128::from(b_hi) {
            break;
        }
        out.push(Int::from(q));
        let qi = i128::from(q);
        u = [u[2], u[3], u[0] - qi * u[2], u[1] - qi * u[3]];
        // x -> 1/(x - q) reverses the interval; the upper denominator reaches 0 only when
        // the lower endpoint was exactly q, and then the next range test ends the batch.
        (a_lo, b_lo, a_hi, b_hi) = (b_hi, r_hi as u64, b_lo, r_lo);
    }
    u
}

/// Continued-fraction quotients of `[lo_n/lo_d, hi_n/hi_d]` with word batches, as
/// `_cf_iterate`: a batch runs on an outward word enclosure, and when it certifies
/// nothing one exact step decides. With `need_mat`, returns the product of the step
/// matrices of the appended quotients. The numerators are non-negative.
///
/// The endpoints run as limbs (#307), and stay non-negative: each step leaves remainders.
/// A batch of `k` quotients has the continuant `K = [[p_k, p_(k-1)], [q_k, q_(k-1)]]`, of
/// single limbs and determinant `(-1)^k`, whose inverse takes an endpoint to its
/// remainders ([`remainders`]). The product of the step matrices is kept as the continuant
/// of all the appended quotients ([`Continuant`]) and returned as its signed inverse.
fn cf_iterate(
    lo_n: Int,
    lo_d: Int,
    hi_n: Int,
    hi_d: Int,
    out: &mut Vec<Int>,
    max_terms: Option<usize>,
    need_mat: bool,
) -> Res<Option<Matrix>> {
    if !lo_d.is_positive() || !hi_d.is_positive() || !has_room(out, max_terms) {
        return Ok(None);
    }
    if lo_n.is_negative() || hi_n.is_negative() {
        return Err(CF_NEGATIVE);
    }
    let start = out.len();
    let [mut lo_n, mut lo_d, mut hi_n, mut hi_d] =
        [&lo_n, &lo_d, &hi_n, &hi_d].map(|v| v.magnitude_limbs().to_vec());
    let mut acc = need_mat.then(Continuant::identity);
    while !lo_d.is_empty() && !hi_d.is_empty() && has_room(out, max_terms) {
        let n0 = out.len();
        let top = bit_len(&lo_n)
            .max(bit_len(&lo_d))
            .max(bit_len(&hi_n))
            .max(bit_len(&hi_d));
        let s = top.saturating_sub(WORD_BITS);
        let (a_lo, b_lo, a_hi, b_hi) = if s > 0 {
            (
                floor_word(&lo_n, s),
                floor_word(&lo_d, s) + 1,
                ceil_word(&hi_n, s),
                floor_word(&hi_d, s),
            )
        } else {
            (
                floor_word(&lo_n, 0),
                floor_word(&lo_d, 0),
                floor_word(&hi_n, 0),
                floor_word(&hi_d, 0),
            )
        };
        let det = i128::from(a_lo) * i128::from(b_hi) - i128::from(a_hi) * i128::from(b_lo);
        if b_hi > 0 && det < 0 {
            let limit = max_terms.map_or(usize::MAX, |m| m - n0);
            let u = cf_word_batch(a_lo, b_lo, a_hi, b_hi, limit, out);
            let k = out.len() - n0;
            if k > 0 {
                // `u = K^-1` is `[[q_(k-1), -p_(k-1)], [-q_k, p_k]]` for even `k`, its
                // negation for odd `k`; its entries are below the words, so below `2^63`.
                let c = [u[3], u[1], u[2], u[0]].map(|x| x.unsigned_abs() as u64);
                let odd = k % 2 == 1;
                remainders(&mut lo_n, &mut lo_d, c, odd);
                remainders(&mut hi_n, &mut hi_d, c, odd);
                if odd {
                    core::mem::swap(&mut lo_n, &mut hi_n);
                    core::mem::swap(&mut lo_d, &mut hi_d);
                }
                if let Some(acc) = &mut acc {
                    acc.mul_words(c);
                }
                continue;
            }
        }
        let [n_lo, d_lo, n_hi, d_hi] = [&lo_n, &lo_d, &hi_n, &hi_d].map(|v| Int::from_limbs_le(v));
        let (q_lo, r_lo) = n_lo.divmod_floor(&d_lo).ok_or(DIV_ZERO)?;
        let (q_hi, r_hi) = n_hi.divmod_floor(&d_hi).ok_or(DIV_ZERO)?;
        if q_lo != q_hi {
            break;
        }
        if let Some(acc) = &mut acc {
            acc.mul_quotient(&q_lo)?;
        }
        out.push(q_lo);
        if r_lo.is_zero() || r_hi.is_zero() {
            break;
        }
        (lo_n, lo_d, hi_n, hi_d) = (
            hi_d,
            r_hi.magnitude_limbs().to_vec(),
            lo_d,
            r_lo.magnitude_limbs().to_vec(),
        );
    }
    let k = out.len() - start;
    Ok(acc.filter(|_| k > 0).map(|acc| acc.inverse(k)))
}

/// The remainders of an endpoint `(n, d)`, non-negative, after `k` quotients of the
/// continuant `c = [p_k, p_(k-1), q_k, q_(k-1)]`: `(q_(k-1) n - p_(k-1) d, p_k d - q_k n)`
/// for even `k`, and `(p_(k-1) d - q_(k-1) n, q_k n - p_k d)` for odd `k`. `mat2_apply` of
/// `ceexp_asm` takes them in one pass, as the inverse of `[[p_k, p_(k-1)], [q_k,
/// q_(k-1)]]` for even `k` and, with `n` and `d` exchanged, of `[[q_k, q_(k-1)], [p_k,
/// p_(k-1)]]` for odd `k`, both of determinant 1.
fn remainders(n: &mut Vec<u64>, d: &mut Vec<u64>, c: [u64; 4], odd: bool) {
    let len = n.len().max(d.len());
    n.resize(len, 0);
    d.resize(len, 0);
    let [p, p1, q, q1] = c;
    if odd {
        let top = ceexp_asm::scalar::mat2_apply(d, n, [q, q1, p, p1]);
        debug_assert_eq!(top, (0, 0));
        core::mem::swap(n, d);
    } else {
        let top = ceexp_asm::scalar::mat2_apply(n, d, [p, p1, q, q1]);
        debug_assert_eq!(top, (0, 0));
    }
    trim(n);
    trim(d);
}

/// The continuant `K = Q(q_1) ... Q(q_k) = [[p_k, p_(k-1)], [q_k, q_(k-1)]]` of the
/// quotients that a leaf appends, `Q(q) = [[q, 1], [1, 0]]`: non-negative, of
/// determinant `(-1)^k`, and the inverse of the product `M(q_k) ... M(q_1)` of the step
/// matrices, since `M(q) = Q(q)^-1`. Each entry has `size` limbs, the top ones possibly
/// zero.
struct Continuant {
    m: [Vec<u64>; 4],
    size: usize,
    spare: Vec<u64>,
}

impl Continuant {
    fn identity() -> Continuant {
        Continuant {
            m: [vec![1], vec![0], vec![0], vec![1]],
            size: 1,
            spare: Vec::new(),
        }
    }

    /// `self = self S` for `S = [s00, s01, s10, s11]` of single limbs: each row `(x, y)`
    /// becomes `(x s00 + y s10, x s01 + y s11)`, in one pass of `mul_1` and `addmul_1` of
    /// `ceexp_asm` per entry, as the matrices of the gcd do.
    fn mul_words(&mut self, s: [u64; 4]) {
        let n = self.size;
        let [s00, s01, s10, s11] = s;
        self.spare.clear();
        self.spare.resize(n + 2, 0);
        for row in [0, 2] {
            let (left, right) = self.m.split_at_mut(row + 1);
            let (x, y) = (&mut left[row], &mut right[0]);
            x.resize(n + 2, 0);
            y.resize(n + 2, 0);
            // Each sum of two products of `n + 1` limbs takes `n + 2`.
            let c = ceexp_asm::mul_1(&mut self.spare[..n], &x[..n], s00);
            let (top, over) =
                c.overflowing_add(ceexp_asm::addmul_1(&mut self.spare[..n], &y[..n], s10));
            (self.spare[n], self.spare[n + 1]) = (top, u64::from(over));
            let c = ceexp_asm::mul_1_in(&mut y[..n], s11);
            let (top, over) = c.overflowing_add(ceexp_asm::addmul_1(&mut y[..n], &x[..n], s01));
            (y[n], y[n + 1]) = (top, u64::from(over));
            core::mem::swap(x, &mut self.spare);
        }
        self.trim();
    }

    /// `self = self Q(q)`: each row `(x, y)` becomes `(x q + y, x)`.
    fn mul_quotient(&mut self, q: &Int) -> Res<()> {
        if let [w] = q.magnitude_limbs() {
            self.mul_words([*w, 1, 1, 0]);
            return Ok(());
        }
        for row in [0, 2] {
            let x = Int::from_limbs_le(&self.m[row]);
            let y = Int::from_limbs_le(&self.m[row + 1]);
            self.m[row] = (&mul(&x, q)? + &y).magnitude_limbs().to_vec();
            self.m[row + 1] = x.magnitude_limbs().to_vec();
        }
        self.trim();
        Ok(())
    }

    /// Takes the zero top limbs that all entries share away from `size`.
    fn trim(&mut self) {
        let size = self
            .m
            .iter()
            .map(|e| significant(e))
            .max()
            .unwrap_or(0)
            .max(1);
        for e in &mut self.m {
            e.resize(size, 0);
        }
        self.size = size;
    }

    /// The product of the step matrices of the `k` quotients, `K^-1`: `[[q_(k-1),
    /// -p_(k-1)], [-q_k, p_k]]` for even `k`, and its negation for odd `k`.
    fn inverse(&self, k: usize) -> Matrix {
        let [p, p1, q, q1] = [0, 1, 2, 3].map(|i| Int::from_limbs_le(&self.m[i]));
        if k % 2 == 0 {
            [q1, -&p1, -&q, p]
        } else {
            [-&q1, p1, q, -&p]
        }
    }
}

/// The number of limbs of `v` without its zero top limbs.
fn significant(v: &[u64]) -> usize {
    v.iter().rposition(|&x| x != 0).map_or(0, |i| i + 1)
}

/// Drops the zero top limbs of `v`.
fn trim(v: &mut Vec<u64>) {
    v.truncate(significant(v));
}

/// The bit length of the natural number of limbs `v`, which has no zero top limb.
fn bit_len(v: &[u64]) -> u64 {
    v.last().map_or(0, |&top| {
        64 * (v.len() as u64 - 1) + u64::from(64 - top.leading_zeros())
    })
}

/// `floor(v / 2^s)` for the natural number of limbs `v`, when it is below `2^64`.
fn floor_word(v: &[u64], s: u64) -> u64 {
    let (i, o) = ((s / 64) as usize, s % 64);
    let low = v.get(i).map_or(0, |&x| x >> o);
    let high = match o {
        0 => 0,
        _ => v.get(i + 1).map_or(0, |&x| x << (64 - o)),
    };
    low | high
}

/// `ceil(v / 2^s)` for the natural number of limbs `v`, when it is below `2^64`.
fn ceil_word(v: &[u64], s: u64) -> u64 {
    let (i, o) = ((s / 64) as usize, s % 64);
    let below =
        v.iter().take(i).any(|&x| x != 0) || v.get(i).is_some_and(|&x| x & ((1u64 << o) - 1) != 0);
    floor_word(v, s) + u64::from(below)
}

/// Recursive 2x2 half-GCD certification, as `_certify_rec_cf_map`.
fn certify_rec_cf_map(
    mut lo_n: Int,
    mut lo_d: Int,
    mut hi_n: Int,
    mut hi_d: Int,
    max_terms: Option<usize>,
    base_bits: u64,
    need_map: bool,
) -> Res<(Vec<Int>, Option<Matrix>)> {
    let mut out: Vec<Int> = Vec::new();
    let mut acc: Option<Matrix> = None;
    while lo_d.is_positive() && hi_d.is_positive() && has_room(&out, max_terms) {
        let bits = lo_d.bit_length().max(hi_d.bit_length());
        let mut block: Option<(Vec<Int>, Matrix)> = None;
        if bits > base_bits {
            let target = bits / 2;
            let s_lo = lo_d.bit_length().saturating_sub(target);
            let s_hi = hi_d.bit_length().saturating_sub(target);
            if s_lo > 0 && s_hi > 0 {
                let lo_w_n = lo_n.shr_floor(s_lo);
                let lo_w_d = lo_d.shr_floor(s_lo) + Int::ONE;
                let hi_w_n = hi_n.shr_ceil(s_hi);
                let hi_w_d = hi_d.shr_floor(s_hi);
                // hi_w_n lo_w_d - lo_w_n hi_w_d, from the small endpoint differences.
                let cross =
                    &mul(&(&hi_w_n - &lo_w_n), &lo_w_d)? - &mul(&lo_w_n, &(&hi_w_d - &lo_w_d))?;
                if lo_w_d.is_positive() && hi_w_d.is_positive() && cross.is_positive() {
                    let rem = max_terms.map(|m| m - out.len());
                    let (blk, blk_mat) =
                        certify_rec_cf_map(lo_w_n, lo_w_d, hi_w_n, hi_w_d, rem, base_bits, true)?;
                    if let Some(m) = blk_mat {
                        block = Some((blk, m));
                    }
                }
            }
        }
        let Some((blk, m)) = block else {
            let mat = cf_iterate(lo_n, lo_d, hi_n, hi_d, &mut out, max_terms, need_map)?;
            if let (true, Some(mat)) = (need_map, mat) {
                acc = Some(merge_cf_mat(acc, mat)?);
            }
            break;
        };
        // Exact images; the hi endpoint is the lo image plus the image of the difference.
        // The products of all the images, `next * acc` among them, share the transforms of
        // `m` where they go by transforms.
        let dn = &hi_n - &lo_n;
        let dd = &hi_d - &lo_d;
        let entries = [&m[0], &m[1], &m[2], &m[3]];
        let ([mut new_lo_n, mut new_lo_d], [diff_n, diff_d]) = match acc.take() {
            Some([a0, a1, a2, a3]) if need_map => {
                let [lo, diff, c0, c1] = Int::mat2_images(
                    entries,
                    [[&lo_n, &lo_d], [&dn, &dd], [&a0, &a2], [&a1, &a3]],
                )?;
                let [[b0, b2], [b1, b3]] = [c0, c1];
                acc = Some([b0, b1, b2, b3]);
                (lo, diff)
            }
            previous => {
                acc = previous;
                let [lo, diff] = Int::mat2_images(entries, [[&lo_n, &lo_d], [&dn, &dd]])?;
                (lo, diff)
            }
        };
        let mut new_hi_n = &new_lo_n + &diff_n;
        let mut new_hi_d = &new_lo_d + &diff_d;
        if blk.len() % 2 == 1 {
            core::mem::swap(&mut new_lo_n, &mut new_hi_n);
            core::mem::swap(&mut new_lo_d, &mut new_hi_d);
        }
        out.extend(blk);
        if need_map && acc.is_none() {
            acc = Some(m);
        }
        (lo_n, lo_d, hi_n, hi_d) = (new_lo_n, new_lo_d, new_hi_n, new_hi_d);
    }
    Ok((out, acc))
}

/// Continued-fraction quotients shared by every point of `[lo_n/lo_d, hi_n/hi_d]`, as
/// `_certify_rec_cf`, for non-negative endpoints with `lo <= hi`.
pub fn certify_rec_cf(
    lo_n: &Int,
    lo_d: &Int,
    hi_n: &Int,
    hi_d: &Int,
    max_terms: Option<usize>,
    base_bits: Option<u64>,
) -> Res<Vec<Int>> {
    let base_bits = base_bits.unwrap_or(DEFAULT_BASE_BITS);
    if base_bits < MIN_BASE_BITS {
        return Err(SMALL_CUTOFF);
    }
    if !lo_d.is_positive() || !hi_d.is_positive() {
        return Ok(Vec::new());
    }
    if lo_n.is_negative() || hi_n.is_negative() {
        return Err(CF_NEGATIVE);
    }
    if Int::cmp_products(lo_n, hi_d, hi_n, lo_d).is_gt() {
        return Err(CF_REVERSED);
    }
    // A short shared prefix can end at a small rational even for very long inputs.
    if max_terms.is_none() && lo_d.bit_length().max(hi_d.bit_length()) > DEFAULT_BASE_BITS {
        let mut prefix = Vec::new();
        cf_iterate(
            lo_n.clone(),
            lo_d.clone(),
            hi_n.clone(),
            hi_d.clone(),
            &mut prefix,
            Some(4),
            false,
        )?;
        if prefix.len() < 4 {
            return Ok(prefix);
        }
    }
    Ok(certify_rec_cf_map(
        lo_n.clone(),
        lo_d.clone(),
        hi_n.clone(),
        hi_d.clone(),
        max_terms,
        base_bits,
        false,
    )?
    .0)
}

// ---------------------------------------------------------------------------
// Greedy Egyptian fractions
// ---------------------------------------------------------------------------

/// Greedy Egyptian (Fibonacci–Sylvester) terms shared by every point of
/// `[lo/d, hi/d]`, as `_certify_greedy_interval` (whose argument checks Python makes).
/// A point (`lo == hi`) gets at most 64 terms when `max_terms` is `None`.
pub fn certify_greedy_interval(
    lo: &Int,
    hi: &Int,
    d: &Int,
    max_terms: Option<usize>,
) -> Res<Vec<Int>> {
    if max_terms == Some(0) || !lo.is_positive() || hi < lo || !d.is_positive() {
        return Ok(Vec::new());
    }
    let mut lo = lo.clone();
    let mut d = d.clone();
    let mut out: Vec<Int> = Vec::new();
    if lo == *hi {
        let cap = max_terms.unwrap_or(64);
        while lo.is_positive() && out.len() < cap {
            let (a, rem) = ceil_div_rem(&d, &lo)?;
            if rem.is_zero() {
                out.push(a);
                break;
            }
            d = mul(&d, &a)?;
            out.push(a);
            lo = rem;
        }
        return Ok(out);
    }
    let mut hi = hi.clone();
    while lo.is_positive() && has_room(&out, max_terms) {
        let (a_lo, lo_next) = ceil_div_rem(&d, &lo)?;
        // ceil(d / hi) == a_lo iff (a_lo - 1) hi < d, that is
        // (a_lo - 1)(hi - lo) < lo - lo_next since d = a_lo lo - lo_next.
        let delta = &hi - &lo;
        let prod = mul(&(&a_lo - &Int::ONE), &delta)?;
        if prod >= &lo - &lo_next {
            break;
        }
        if lo_next.is_zero() {
            out.push(a_lo);
            break;
        }
        hi = &(&lo_next + &prod) + &delta;
        lo = lo_next;
        d = mul(&d, &a_lo)?;
        out.push(a_lo);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn int(v: u64) -> Int {
        Int::from(v)
    }

    fn big(digits: &str) -> Int {
        Int::from_decimal_digits(digits).unwrap()
    }

    /// Deterministic pseudo-random words (xorshift64*).
    struct Rng(u64);

    impl Rng {
        fn word(&mut self) -> u64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
        }

        fn below(&mut self, n: u64) -> u64 {
            self.word() % n
        }

        /// A random integer of exactly `bits` bits.
        fn bits(&mut self, bits: u64) -> Int {
            let mut n = Int::ONE;
            let mut filled = 1;
            while filled < bits {
                let take = (bits - filled).min(60);
                n = n.checked_shl(take).unwrap() + Int::from(self.word() >> (64 - take));
                filled += take;
            }
            n
        }

        /// `0 < lo < hi <= d` with `d` of `bits` bits.
        fn interval(&mut self, bits: u64) -> (Int, Int, Int) {
            let d = self.bits(bits);
            let lo_bits = bits - 1 - self.below(bits.min(8));
            let lo = self.bits(lo_bits);
            let width_bits = 1 + self.below(bits / 2);
            let width = self.bits(width_bits);
            let hi = (&lo + &width).min(d.clone());
            (lo, hi, d)
        }
    }

    // Independent oracles: both endpoints, one exact step at a time.

    fn luroth_oracle(lo: &Int, hi: &Int, d: &Int, max_terms: Option<usize>) -> Vec<Int> {
        let (mut lo, mut hi) = (lo.clone(), hi.clone());
        let digit = |x: &Int| {
            if x == d {
                two()
            } else {
                d.div_ceil(x).unwrap()
            }
        };
        let mut out = Vec::new();
        while lo.is_positive() && hi > lo && has_room(&out, max_terms) {
            let a = digit(&lo);
            if a != digit(&hi) {
                break;
            }
            let sc = &a - &Int::ONE;
            lo = mul(&sc, &(&mul(&a, &lo).unwrap() - d)).unwrap();
            hi = mul(&sc, &(&mul(&a, &hi).unwrap() - d)).unwrap();
            out.push(a);
        }
        out
    }

    fn cf_oracle(lo: (&Int, &Int), hi: (&Int, &Int), max_terms: Option<usize>) -> Vec<Int> {
        let (mut lo_n, mut lo_d) = (lo.0.clone(), lo.1.clone());
        let (mut hi_n, mut hi_d) = (hi.0.clone(), hi.1.clone());
        let mut out = Vec::new();
        while lo_d.is_positive() && hi_d.is_positive() && has_room(&out, max_terms) {
            let (q_lo, r_lo) = lo_n.divmod_floor(&lo_d).unwrap();
            let (q_hi, r_hi) = hi_n.divmod_floor(&hi_d).unwrap();
            if q_lo != q_hi {
                break;
            }
            out.push(q_lo);
            if r_lo.is_zero() || r_hi.is_zero() {
                break;
            }
            (lo_n, lo_d, hi_n, hi_d) = (hi_d, r_hi, lo_d, r_lo);
        }
        out
    }

    /// Engel or Pierce terms of both endpoints, without rounding.
    fn affine_oracle(mode: Expansion, lo: &Int, hi: &Int, d: &Int) -> Vec<Int> {
        let (mut lo, mut hi) = (lo.clone(), hi.clone());
        let mut out = Vec::new();
        while lo.is_positive() && hi > lo {
            if mode == Expansion::Engel {
                let a = d.div_ceil(&lo).unwrap();
                if a != d.div_ceil(&hi).unwrap() {
                    break;
                }
                lo = &mul(&a, &lo).unwrap() - d;
                hi = &mul(&a, &hi).unwrap() - d;
                out.push(a);
            } else {
                let b = d.div_floor(&lo).unwrap();
                if b != d.div_floor(&hi).unwrap() {
                    break;
                }
                (lo, hi) = (d - &mul(&b, &hi).unwrap(), d - &mul(&b, &lo).unwrap());
                out.push(b);
            }
        }
        out
    }

    fn greedy_oracle(lo: &Int, hi: &Int, d: &Int, max_terms: Option<usize>) -> Vec<Int> {
        let (mut lo, mut hi, mut d) = (lo.clone(), hi.clone(), d.clone());
        let mut out = Vec::new();
        while lo.is_positive() && has_room(&out, max_terms) {
            let g = d.div_ceil(&lo).unwrap();
            if g != d.div_ceil(&hi).unwrap() {
                break;
            }
            lo = &mul(&g, &lo).unwrap() - &d;
            hi = &mul(&g, &hi).unwrap() - &d;
            d = mul(&d, &g).unwrap();
            out.push(g);
        }
        out
    }

    // The leaves as they ran on `Int` up to #339, verbatim but for the name: the oracle of
    // the leaves on limbs.
    fn cf_iterate_ints(
        mut lo_n: Int,
        mut lo_d: Int,
        mut hi_n: Int,
        mut hi_d: Int,
        out: &mut Vec<Int>,
        max_terms: Option<usize>,
        need_mat: bool,
    ) -> Res<Option<Matrix>> {
        let mut acc: Option<Matrix> = None;
        while lo_d.is_positive() && hi_d.is_positive() && has_room(out, max_terms) {
            let n0 = out.len();
            let top = lo_n
                .bit_length()
                .max(lo_d.bit_length())
                .max(hi_n.bit_length())
                .max(hi_d.bit_length());
            let s = top.saturating_sub(WORD_BITS);
            let (a_lo, b_lo, a_hi, b_hi) = if s > 0 {
                (
                    word(&lo_n.shr_floor(s)),
                    word(&lo_d.shr_floor(s)) + 1,
                    word(&hi_n.shr_ceil(s)),
                    word(&hi_d.shr_floor(s)),
                )
            } else {
                (word(&lo_n), word(&lo_d), word(&hi_n), word(&hi_d))
            };
            let det = i128::from(a_lo) * i128::from(b_hi) - i128::from(a_hi) * i128::from(b_lo);
            if b_hi > 0 && det < 0 {
                let limit = max_terms.map_or(usize::MAX, |m| m - n0);
                let u = cf_word_batch(a_lo, b_lo, a_hi, b_hi, limit, out);
                let k = out.len() - n0;
                if k > 0 {
                    let u = u.map(Int::from);
                    let (new_lo_n, new_lo_d) = apply_mat(&u, &lo_n, &lo_d)?;
                    let (new_hi_n, new_hi_d) = apply_mat(&u, &hi_n, &hi_d)?;
                    if k % 2 == 1 {
                        (lo_n, lo_d, hi_n, hi_d) = (new_hi_n, new_hi_d, new_lo_n, new_lo_d);
                    } else {
                        (lo_n, lo_d, hi_n, hi_d) = (new_lo_n, new_lo_d, new_hi_n, new_hi_d);
                    }
                    if need_mat {
                        acc = Some(merge_cf_mat(acc, u)?);
                    }
                    continue;
                }
            }
            let (q_lo, r_lo) = lo_n.divmod_floor(&lo_d).ok_or(DIV_ZERO)?;
            let (q_hi, r_hi) = hi_n.divmod_floor(&hi_d).ok_or(DIV_ZERO)?;
            if q_lo != q_hi {
                break;
            }
            if need_mat {
                let step = [Int::ZERO, Int::ONE, Int::ONE, -&q_lo];
                acc = Some(merge_cf_mat(acc, step)?);
            }
            out.push(q_lo);
            if r_lo.is_zero() || r_hi.is_zero() {
                break;
            }
            (lo_n, lo_d, hi_n, hi_d) = (hi_d, r_hi, lo_d, r_lo);
        }
        Ok(acc)
    }

    /// `lo_n / lo_d <= hi_n / hi_d`, by exchanging the endpoints if needed.
    fn ordered(lo: (Int, Int), hi: (Int, Int)) -> (Int, Int, Int, Int) {
        if Int::cmp_products(&lo.0, &hi.1, &hi.0, &lo.1).is_gt() {
            (hi.0, hi.1, lo.0, lo.1)
        } else {
            (lo.0, lo.1, hi.0, hi.1)
        }
    }

    #[test]
    fn leaves_on_limbs_match_the_int_version() {
        let mut rng = Rng(0x0dd5_eed5_1234_5678);
        let mut cases = Vec::new();
        for &bits in &[
            1u64, 5, 30, 61, 62, 63, 64, 65, 126, 127, 128, 129, 200, 700, 3_000,
        ] {
            for _ in 0..10 {
                // Endpoints with their own denominators.
                let b1 = 1 + rng.below(bits + 8);
                let (n1, d1) = (rng.bits(b1), rng.bits(bits));
                let b2 = 1 + rng.below(bits + 8);
                let (n2, d2) = (rng.bits(b2), rng.bits(bits));
                cases.push(ordered((n1, d1), (n2, d2)));
                // Close endpoints, with a long shared prefix: n / d and (n k + 1) / (d k).
                let (n, d) = (rng.bits(bits + 2), rng.bits(bits));
                let bk = 1 + rng.below(bits);
                let k = rng.bits(bk);
                let hi = (&mul(&n, &k).unwrap() + &Int::ONE, mul(&d, &k).unwrap());
                cases.push(ordered((n.clone(), d.clone()), hi));
                // Equal endpoints: the whole expansion of a rational.
                cases.push((n.clone(), d.clone(), n.clone(), d.clone()));
                // A zero numerator, and a first quotient of more than one limb.
                cases.push(ordered((Int::ZERO, d.clone()), (Int::ONE, d.clone())));
                let big = rng.bits(64 + bits);
                let lo = &mul(&big, &d).unwrap()
                    + &{
                        let br = 1 + rng.below(bits);
                        rng.bits(br).min(&d - &Int::ONE)
                    };
                cases.push(ordered(
                    (lo.clone(), d.clone()),
                    (&lo + &Int::ONE, d.clone()),
                ));
            }
        }
        for (lo_n, lo_d, hi_n, hi_d) in cases {
            for cap in [None, Some(1), Some(2), Some(3), Some(57)] {
                for need_mat in [false, true] {
                    let mut got = Vec::new();
                    let got_mat = cf_iterate(
                        lo_n.clone(),
                        lo_d.clone(),
                        hi_n.clone(),
                        hi_d.clone(),
                        &mut got,
                        cap,
                        need_mat,
                    )
                    .unwrap();
                    let mut want = Vec::new();
                    let want_mat = cf_iterate_ints(
                        lo_n.clone(),
                        lo_d.clone(),
                        hi_n.clone(),
                        hi_d.clone(),
                        &mut want,
                        cap,
                        need_mat,
                    )
                    .unwrap();
                    assert_eq!(got, want, "{lo_n} / {lo_d}, {hi_n} / {hi_d}, {cap:?}");
                    assert_eq!(
                        got_mat, want_mat,
                        "{lo_n} / {lo_d}, {hi_n} / {hi_d}, {cap:?}"
                    );
                }
            }
        }
    }

    const CAPS: [Option<usize>; 4] = [None, Some(1), Some(3), Some(57)];

    #[test]
    fn luroth_and_cf_match_their_oracles() {
        let mut rng = Rng(0x1234_5678_9abc_def1);
        for &bits in &[8u64, 40, 61, 62, 63, 64, 120, 300, 1_000, 5_000, 9_000] {
            for _ in 0..12 {
                let (lo, hi, d) = rng.interval(bits);
                for cap in CAPS {
                    for base in [DEFAULT_BASE_BITS, 256, MIN_BASE_BITS] {
                        let got = certify_rec(Expansion::Luroth, &lo, &hi, &d, cap, base).unwrap();
                        assert_eq!(
                            got,
                            luroth_oracle(&lo, &hi, &d, cap),
                            "luroth {bits} {cap:?}"
                        );
                        let got = certify_rec_cf(&lo, &d, &hi, &d, cap, Some(base)).unwrap();
                        assert_eq!(
                            got,
                            cf_oracle((&lo, &d), (&hi, &d), cap),
                            "cf {bits} {cap:?}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn luroth_runs_of_two_and_cylinder_edges() {
        let d = big("1000000000000000000000000000000000000000000000000000000000000000000000000");
        let one = Int::ONE;
        // Near 1: a long run of digit 2; hi = 1 exactly; lo = 1/2.
        let cases = [
            (&d - &int(1_000_000), &d - &int(999_999)),
            (&d - &one, d.clone()),
            (d.shr_floor(1), d.shr_floor(1) + Int::ONE),
            (
                d.div_floor(&int(3)).unwrap(),
                d.div_floor(&int(3)).unwrap() + Int::ONE,
            ),
        ];
        for (lo, hi) in cases {
            for cap in CAPS {
                let got = certify_rec(Expansion::Luroth, &lo, &hi, &d, cap, 64).unwrap();
                assert_eq!(got, luroth_oracle(&lo, &hi, &d, cap));
            }
        }
        // An endpoint exactly on the cylinder edge 1/k.
        for k in 2u64..10 {
            let e = d.div_floor(&int(k)).unwrap();
            let dd = mul(&e, &int(k)).unwrap();
            for (lo, hi) in [(&e - &one, e.clone()), (e.clone(), &e + &one)] {
                let got = certify_rec(Expansion::Luroth, &lo, &hi, &dd, None, 64).unwrap();
                assert_eq!(got, luroth_oracle(&lo, &hi, &dd, None), "edge 1/{k}");
            }
        }
    }

    #[test]
    fn luroth_word_batches_match_the_composed_map() {
        let mut rng = Rng(0x0bad_cafe_0bad_cafe);
        for _ in 0..2_000 {
            let dw = (rng.word() >> 2) | (1 << 61);
            let lw = 1 + rng.below(dw - 2);
            let span = 1u64 << rng.below(40);
            let hw = lw + 1 + rng.below((dw - lw - 1).min(span).max(1));
            if hw >= dw {
                continue;
            }
            let mut out = Vec::new();
            let (lw_end, hw_end) = luroth_word_batch(lw, hw, dw, usize::MAX, &mut out);
            let (alpha, beta) = luroth_compose(&out).unwrap();
            let image = |x: u64| &mul(&alpha, &int(x)).unwrap() + &mul(&beta, &int(dw)).unwrap();
            assert_eq!(image(lw), int(lw_end));
            assert_eq!(image(hw), int(hw_end));
            let oracle = luroth_oracle(&int(lw), &int(hw), &int(dw), None);
            assert!(oracle.starts_with(&out), "batch digits must be shared");
        }
    }

    #[test]
    fn engel_and_pierce_agree_with_the_oracle_without_rounding() {
        let mut rng = Rng(0x5151_5151_7777_0001);
        for &bits in &[8u64, 64, 200, 256] {
            for _ in 0..40 {
                let (lo, hi, d) = rng.interval(bits);
                let hi = if hi == d { &d - &Int::ONE } else { hi };
                for mode in [Expansion::Engel, Expansion::Pierce] {
                    let got = certify_rec(mode, &lo, &hi, &d, None, DEFAULT_BASE_BITS).unwrap();
                    assert_eq!(got, affine_oracle(mode, &lo, &hi, &d), "{mode:?} {bits}");
                }
            }
        }
    }

    #[test]
    fn engel_and_pierce_terms_are_always_shared() {
        // With rounding (d above 256 bits) the kernel may stop early, never late.
        let mut rng = Rng(0x2468_ace0_1357_9bdf);
        for &bits in &[400u64, 3_000, 9_000] {
            for _ in 0..10 {
                let (lo, hi, d) = rng.interval(bits);
                let hi = if hi == d { &d - &Int::ONE } else { hi };
                for mode in [Expansion::Engel, Expansion::Pierce] {
                    let oracle = affine_oracle(mode, &lo, &hi, &d);
                    for base in [DEFAULT_BASE_BITS, 256] {
                        let got = certify_rec(mode, &lo, &hi, &d, None, base).unwrap();
                        assert!(oracle.starts_with(&got), "{mode:?} {bits} {base}");
                        assert!(
                            got.len() * 10 >= oracle.len() * 9,
                            "{mode:?} stopped far too early"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn greedy_matches_its_oracle() {
        let mut rng = Rng(0x7777_1111_2222_3333);
        for &bits in &[8u64, 64, 300, 2_000] {
            for _ in 0..20 {
                let (lo, hi, d) = rng.interval(bits);
                for cap in CAPS {
                    let got = certify_greedy_interval(&lo, &hi, &d, cap).unwrap();
                    assert_eq!(got, greedy_oracle(&lo, &hi, &d, cap));
                }
            }
        }
        // A point: 4/13 = 1/4 + 1/18 + 1/468.
        let got = certify_greedy_interval(&int(4), &int(4), &int(13), None).unwrap();
        assert_eq!(got, vec![int(4), int(18), int(468)]);
        assert!(
            certify_greedy_interval(&int(4), &int(3), &int(13), None)
                .unwrap()
                .is_empty()
        );
    }

    #[test]
    fn arguments_outside_the_shared_domain_are_refused() {
        let (lo, hi, d) = (int(3), int(11), int(10));
        assert_eq!(
            certify_rec(Expansion::Luroth, &lo, &hi, &d, None, 4096),
            Err(LUROTH_DOMAIN)
        );
        assert_eq!(
            certify_rec(Expansion::Pierce, &lo, &d, &d, None, 4096),
            Err(PIERCE_DOMAIN)
        );
        assert_eq!(
            certify_rec(Expansion::Engel, &lo, &hi, &d, None, 8),
            Err(SMALL_CUTOFF)
        );
        assert_eq!(
            certify_rec_cf(&-&lo, &d, &hi, &d, None, None),
            Err(CF_NEGATIVE)
        );
        assert_eq!(
            certify_rec_cf(&hi, &d, &lo, &d, None, None),
            Err(CF_REVERSED)
        );
        // Engel accepts x > 1 (a first term 1), as Python does.
        let got = certify_rec(Expansion::Engel, &int(25), &int(26), &int(10), None, 4096).unwrap();
        assert_eq!(
            got,
            affine_oracle(Expansion::Engel, &int(25), &int(26), &int(10))
        );
    }
}
