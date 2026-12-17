//! Square roots and roots of higher order of natural numbers in limbs, for the integer
//! engine (ADR-0011, #301).
//!
//! The operands are little-endian `u64` limbs, `B = 2^64`.
//!
//! **Square root.** Zimmermann's Karatsuba square root (*Karatsuba square root*, INRIA
//! research report 3805, 1999). For `n` of `2k` limbs whose top limb is at least `B / 4`,
//! split as `n = A B^(2l) + a1 B^l + a0` with `l = floor(k / 2)`, `h = k - l`, `A` of `2h`
//! limbs and `a1` and `a0` of `l` each, the root `s'` and the remainder `r'` of `A`, found
//! the same way, give `(q, u) = divmod(r' B^l + a1, 2 s')`; then `s = s' B^l + q` and `r =
//! u B^l + a0 - q^2`, and when `r` is negative, `s - 1` and `r + 2s - 1` are the root and
//! the remainder. The division runs by `s'` itself, which is normalized, and its quotient
//! halves. Two limbs take the square root of `u128`. Any other number is first shifted up
//! by an even number of bits, into an even number of limbs, so that its top limb is at
//! least `B / 4`; the root shifts back, and the remainder follows from the root's low bits.

use super::raw::Integer;
use super::{div, mul};
use crate::KernelError;

/// Subtracts `b` from the limbs of `a`, with the borrow carried up; returns the borrow out
/// of the top.
fn sub_1(a: &mut [u64], b: u64) -> u64 {
    let mut borrow = b;
    for limb in a {
        if borrow == 0 {
            return 0;
        }
        let (difference, under) = limb.overflowing_sub(borrow);
        *limb = difference;
        borrow = u64::from(under);
    }
    borrow
}

/// `floor(sqrt(x))`. The `f64` root of `x`, after two roundings of relative size `2^-53`,
/// lies within `2^-20` of `sqrt(x) < 2^32`, so its integer part is the root or one off;
/// two comparisons of integers settle it, and every platform gets the same result.
pub(super) fn sqrt_u64(x: u64) -> u64 {
    let s = ((x as f64).sqrt() as u64).min(u64::from(u32::MAX));
    let s = if s * s > x { s - 1 } else { s };
    if (s + 1).checked_mul(s + 1).is_some_and(|t| t <= x) {
        s + 1
    } else {
        s
    }
}

/// `floor(sqrt(x))`, from a guess in `f64` that one step of Newton's iteration and two
/// comparisons of integers make exact.
pub(super) fn sqrt_u128(x: u128) -> u128 {
    if x >> 64 == 0 {
        return u128::from(sqrt_u64(x as u64));
    }
    // `x` in `f64` and its root each round to nearest: a relative error of at most `3 2^-53`,
    // so `s0` lies within `2^13` of the root. Newton's step `s0 + (x - s0^2) / (2 s0)`, with
    // the remainder exact up to the 16 bits it drops and the reciprocal taken in parallel,
    // lands within `2^-16` of the root, and its floor within one; integer comparisons settle
    // that, so the root is exact on every platform, without a division.
    let guess = ((x >> 64) as u64 as f64 * 18_446_744_073_709_551_616.0 + x as u64 as f64).sqrt();
    let half_inverse = 0.5 / guess;
    let s0 = guess as u64;
    // Below `2^78` in size: its top bits, past the 16 that `f64` would lose anyway.
    let rest = x.wrapping_sub(u128::from(s0) * u128::from(s0)) as i128;
    let step = (rest >> 16) as i64 as f64 * 65_536.0 * half_inverse;
    // Rounded down, so that `s` lies within one of the root: truncation would round a
    // negative step up, two above a root just below an integer.
    let delta = step as i64 - i64::from(step as i64 as f64 > step);
    let s = s0.saturating_add_signed(delta);
    let square = u128::from(s) * u128::from(s);
    let (next, over) = square.overflowing_add(2 * u128::from(s) + 1);
    u128::from(if square > x {
        s - 1
    } else if !over && next <= x {
        s + 1
    } else {
        s
    })
}

/// The scratch of [`sqrt_rem`] for a root of `k` limbs.
pub(super) fn sqrt_scratch_len(k: usize) -> usize {
    if k <= 4 {
        return 0;
    }
    let (l, h) = (k / 2, k - k / 2);
    // Below `r'`, either the recursion's scratch or this level's: the numerator, the
    // quotient, the remainder by `s'`, the division's work, and `q^2` with its scratch.
    let level =
        (k + 1) + (l + 2) + h + div::div_qr_work_bound(k + 1, h) + 2 * l + mul::sqr_scratch_len(l);
    (h + 1) + sqrt_scratch_len(h).max(level)
}

/// `x += y`, the carry carried through `x`; returns the carry out of `x`.
fn add_in(x: &mut [u64], y: &[u64]) -> bool {
    let mut carry = false;
    for (i, limb) in x.iter_mut().enumerate() {
        if i >= y.len() && !carry {
            break;
        }
        let (t, c1) = limb.overflowing_add(y.get(i).copied().unwrap_or(0));
        let (t, c2) = t.overflowing_add(u64::from(carry));
        *limb = t;
        carry = c1 | c2;
    }
    carry
}

/// `x -= y`, the borrow carried through `x`; returns the borrow out of `x`.
fn sub_in(x: &mut [u64], y: &[u64]) -> bool {
    let mut borrow = false;
    for (i, limb) in x.iter_mut().enumerate() {
        if i >= y.len() && !borrow {
            break;
        }
        let (t, b1) = limb.overflowing_sub(y.get(i).copied().unwrap_or(0));
        let (t, b2) = t.overflowing_sub(u64::from(borrow));
        *limb = t;
        borrow = b1 | b2;
    }
    borrow
}

/// [`sqrt_rem`] for `k` of 3 or 4: its step over [`sqrt_rem_2`], with `h = 2` and `l = k /
/// 2`, in words and on the stack, without the kernels' calls that cost more than these
/// few limbs. `s'` has its top bit set, so it divides by Möller and Granlund's reciprocal
/// without a shift.
fn sqrt_rem_small(s: &mut [u64], r: &mut [u64], n: &[u64]) {
    let k = s.len();
    debug_assert!((3..=4).contains(&k) && n.len() == 2 * k && r.len() == k + 1);
    let l = k / 2;
    let (mut top, mut rest) = ([0u64; 2], [0u64; 3]);
    sqrt_rem_2(&mut top, &mut rest, &n[2 * l..]);
    // `r' B^l + a1` by `s'`: its top two limbs lie below `s'`, as `r' <= 2 s'`.
    let mut num = [0u64; 5];
    num[..l].copy_from_slice(&n[l..2 * l]);
    num[l..l + 3].copy_from_slice(&rest);
    let mut q2 = [0u64; 3];
    let rec = div::Reciprocal::new(top[1], top[0]);
    let over = div::div_2(&mut q2[..l + 1], &mut num[..l + 3], &rec);
    debug_assert!(!over && q2[l] <= 2);
    let (odd, q_hi) = (q2[0] & 1 == 1, q2[l] >> 1);
    for i in 0..l {
        s[i] = q2[i] >> 1 | q2[i + 1] << 63;
    }
    s[l..].copy_from_slice(&top);
    // `u B^l + a0`, with `s'` when the quotient is odd, less `q^2`.
    r[..l].copy_from_slice(&n[..l]);
    r[l..k].copy_from_slice(&num[..2]);
    r[k] = 0;
    if odd {
        add_in(&mut r[l..], &top);
    }
    let negative = if q_hi == 1 {
        debug_assert!(s[..l].iter().all(|&x| x == 0));
        sub_in(&mut r[2 * l..], &[1])
    } else {
        let mut square = [0u64; 4];
        for i in 0..l {
            let mut carry = 0u64;
            for j in 0..l {
                let t = u128::from(s[i]) * u128::from(s[j])
                    + u128::from(square[i + j])
                    + u128::from(carry);
                square[i + j] = t as u64;
                carry = (t >> 64) as u64;
            }
            square[i + l] = carry;
        }
        sub_in(r, &square[..2 * l])
    };
    if negative {
        // `s - 1`, then `r + 2s + 1` with the new `s`, modulo `B^(k + 1)`.
        if q_hi == 1 {
            s[..l].fill(u64::MAX);
        } else {
            let borrow = sub_in(s, &[1]);
            debug_assert!(!borrow);
        }
        let mut twice = [0u64; 5];
        let mut below = 0u64;
        for i in 0..k {
            twice[i] = s[i] << 1 | below >> 63;
            below = s[i];
        }
        twice[k] = below >> 63;
        twice[0] |= 1;
        add_in(r, &twice[..k + 1]);
    }
}

/// `s = floor(sqrt(n))` and `r = n - s^2`, for `n` of `2k` limbs whose top limb is at
/// least `B / 4`, `k = s.len()`, and `r` of `k + 1` limbs, the top one 0 or 1 as `r <= 2s`;
/// with [`sqrt_scratch_len`] limbs of `scratch`.
///
/// The quotient of `r' B^l + a1` by `s'` is `2q` or `2q + 1`, at most `2 B^l + 1`, as `r'
/// <= 2 s'`. When `q = B^l`, `r' = 2 s'`, so `u = a1` and `r = a1 B^l + a0 - B^(2l)` is
/// negative: the correction then makes `s = s' B^l + B^l - 1`, which keeps `s'` in the top
/// limbs.
fn sqrt_rem(s: &mut [u64], r: &mut [u64], n: &[u64], scratch: &mut [u64]) {
    let k = s.len();
    debug_assert!(n.len() == 2 * k && r.len() == k + 1 && n[2 * k - 1] >> 62 != 0);
    if k == 1 {
        let x = u128::from(n[1]) << 64 | u128::from(n[0]);
        let root = sqrt_u128(x);
        let rest = x - root * root;
        s[0] = root as u64;
        r[0] = rest as u64;
        r[1] = (rest >> 64) as u64;
        return;
    }
    if k == 2 {
        sqrt_rem_2(s, r, n);
        return;
    }
    if k <= 4 {
        sqrt_rem_small(s, r, n);
        return;
    }
    let (l, h) = (k / 2, k - k / 2);
    let (r1, scratch) = scratch.split_at_mut(h + 1);
    let (s_lo, s_hi) = s.split_at_mut(l);
    sqrt_rem(s_hi, r1, &n[2 * l..], scratch);
    let (num, rest) = scratch.split_at_mut(k + 1);
    let (q2, rest) = rest.split_at_mut(l + 2);
    let (u2, rest) = rest.split_at_mut(h);
    let (work, rest) = rest.split_at_mut(div::div_qr_work_len(k + 1, s_hi));
    // `r' B^l + a1` by `s'`.
    num[..l].copy_from_slice(&n[l..2 * l]);
    num[l..].copy_from_slice(r1);
    div::div_qr(q2, u2, num, s_hi, work);
    debug_assert!(q2[l] <= 2 && q2[l + 1] == 0);
    // `q = q2 >> 1`: its low `l` limbs into the low limbs of `s`, and its limb `l` apart;
    // `u = u2 + (q2 mod 2) s'`.
    let odd = q2[0] & 1 == 1;
    let q_hi = q2[l] >> 1;
    ceexp_asm::shr_bits(s_lo, &q2[..l], 1);
    s_lo[l - 1] |= q2[l] << 63;
    // `u B^l + a0`, of `k` limbs and a top limb, 0 or 1.
    r[..l].copy_from_slice(&n[..l]);
    r[l..k].copy_from_slice(u2);
    r[k] = if odd {
        ceexp_asm::add_n_in(&mut r[l..k], s_hi)
    } else {
        0
    };
    // Less `q^2`; a borrow out of the top limb makes the remainder negative.
    let negative = if q_hi == 1 {
        debug_assert!(s_lo.iter().all(|&x| x == 0));
        sub_1(&mut r[2 * l..], 1) != 0
    } else {
        let (square, rest) = rest.split_at_mut(2 * l);
        mul::sqr(square, s_lo, rest);
        let borrow = ceexp_asm::sub_n_in(&mut r[..2 * l], square);
        sub_1(&mut r[2 * l..], borrow) != 0
    };
    debug_assert!(
        q_hi == 0 || negative,
        "sqrt_rem: q = B^l with a remainder of zero or more"
    );
    if negative {
        // `s - 1` and `r + 2s - 1`, with `s` before the correction: `r + 2 s_after + 1`.
        if q_hi == 1 {
            s_lo.fill(u64::MAX);
        } else if super::raw::decrement(s_lo) != 0 {
            let borrow = super::raw::decrement(s_hi);
            debug_assert_eq!(borrow, 0);
        }
        let carry = ceexp_asm::addmul_1(&mut r[..k], s, 2);
        r[k] = r[k].wrapping_add(carry);
        super::raw::increment(r);
    }
    debug_assert!(r[k] <= 1, "sqrt_rem: a remainder out of [0, 2s]");
}

/// [`sqrt_rem`] for `k = 2`, in words: the same step with `l = h = 1`, the root `s1` of the
/// top two limbs from [`sqrt_u128`] and the division of `floor((r1 B + n1) / 2)` by `s1`.
fn sqrt_rem_2(s: &mut [u64], r: &mut [u64], n: &[u64]) {
    let top = u128::from(n[3]) << 64 | u128::from(n[2]);
    // `top >= 2^126`, so `2^63 <= s1 < 2^64`, and `r1 <= 2 s1 < 2^65`.
    let s1 = sqrt_u128(top);
    let r1 = top - s1 * s1;
    let num = r1 << 63 | u128::from(n[1] >> 1);
    let (mut q, half) = (num / s1, num % s1);
    // The remainder by `2 s1`, below `2^65`; at `q = B`, one more `2 s1`.
    let mut u = 2 * half + u128::from(n[1] & 1);
    if q >> 64 != 0 {
        q -= 1;
        u += 2 * s1;
    }
    let mut root = s1 << 64 | q;
    // `u B + n0 - q^2`, in three limbs: `u < 2^66`.
    let square = q * q;
    let (r0, b0) = n[0].overflowing_sub(square as u64);
    let (t1, b1) = (u as u64).overflowing_sub((square >> 64) as u64);
    let (r1, b2) = t1.overflowing_sub(u64::from(b0));
    let (r2, negative) = ((u >> 64) as u64).overflowing_sub(u64::from(b1 | b2));
    let mut rest = [r0, r1, r2];
    if negative {
        // `s - 1`, and `r + 2 (s - 1) + 1`, which is at least zero: the sum wraps.
        root -= 1;
        let twice = [
            (root as u64) << 1 | 1,
            (root >> 63) as u64,
            (root >> 127) as u64,
        ];
        let mut carry = false;
        for (limb, add) in rest.iter_mut().zip(twice) {
            let (x, c1) = limb.overflowing_add(add);
            let (x, c2) = x.overflowing_add(u64::from(carry));
            *limb = x;
            carry = c1 | c2;
        }
    }
    s[0] = root as u64;
    s[1] = (root >> 64) as u64;
    r[..3].copy_from_slice(&rest);
}

/// `floor(sqrt(a))` for `a` of three or four limbs, the top one not zero, on the stack:
/// `a 4^c` of four limbs, its top limb at least `B / 4`, by [`sqrt_rem_2`].
pub(super) fn sqrt_4(a: &[u64]) -> u128 {
    debug_assert!((3..=4).contains(&a.len()) && a[a.len() - 1] != 0);
    let bits = 64 * a.len() - a[a.len() - 1].leading_zeros() as usize;
    let c = (256 - bits) / 2;
    let mut n = [0u64; 4];
    let (whole, part) = ((2 * c) / 64, ((2 * c) % 64) as u32);
    let end = whole + a.len();
    if part == 0 {
        n[whole..end].copy_from_slice(a);
    } else {
        let out = ceexp_asm::shl_bits(&mut n[whole..end], a, part);
        if out != 0 {
            n[end] = out;
        }
    }
    let (mut s, mut r) = ([0u64; 2], [0u64; 3]);
    sqrt_rem_2(&mut s, &mut r, &n);
    (u128::from(s[1]) << 64 | u128::from(s[0])) >> c
}

/// `floor(sqrt(a))`, and `a - floor(sqrt(a))^2` when `remainder`, for a magnitude `a`
/// without trailing zero limbs, not empty.
pub(super) fn sqrt(a: &[u64], remainder: bool) -> (Vec<u64>, Option<Vec<u64>>) {
    let top = a[a.len() - 1];
    debug_assert!(top != 0);
    let bits = 64 * a.len() - top.leading_zeros() as usize;
    let k = bits.div_ceil(128);
    // `n = a 4^c` has `2k` limbs and its top limb at least `B / 4`.
    let c = (128 * k - bits) / 2;
    // One buffer: `n`, the root, the remainder, and the scratch of the recursion; on the
    // stack for roots of up to about 16 limbs.
    let len = 2 * k + k + (k + 1) + sqrt_scratch_len(k);
    if len <= 64 {
        sqrt_in(a, remainder, k, c, &mut [0u64; 64][..len])
    } else if len <= 256 {
        sqrt_in(a, remainder, k, c, &mut [0u64; 256][..len])
    } else {
        sqrt_in(a, remainder, k, c, &mut vec![0u64; len])
    }
}

/// [`sqrt`] for a root of `k` limbs and `n = a 4^c`, in a zeroed `buffer`.
fn sqrt_in(
    a: &[u64],
    remainder: bool,
    k: usize,
    c: usize,
    buffer: &mut [u64],
) -> (Vec<u64>, Option<Vec<u64>>) {
    let (n, rest) = buffer.split_at_mut(2 * k);
    let (s, rest) = rest.split_at_mut(k);
    let (r, scratch) = rest.split_at_mut(k + 1);
    let (whole, part) = ((2 * c) / 64, ((2 * c) % 64) as u32);
    let end = whole + a.len();
    if part == 0 {
        n[whole..end].copy_from_slice(a);
    } else {
        let out = ceexp_asm::shl_bits(&mut n[whole..end], a, part);
        if out != 0 {
            n[end] = out;
        }
    }
    sqrt_rem(s, r, n, scratch);
    if c == 0 {
        return (s.to_vec(), remainder.then(|| trimmed(r.to_vec())));
    }
    // `S = s 2^c + s0`, so `a - s^2 = (R + s0 (2S - s0)) / 4^c`.
    let s0 = s[0] & ((1 << c) - 1);
    let rest = remainder.then(|| {
        // `2S - s0`, of `k + 1` limbs.
        let mut t = vec![0u64; k + 2];
        t[k] = ceexp_asm::shl_bits(&mut t[..k], s, 1);
        let borrow = sub_1(&mut t[..k + 1], s0);
        debug_assert_eq!(borrow, 0);
        // `R + s0 (2S - s0)`, of `k + 2` limbs.
        let mut sum = vec![0u64; k + 2];
        sum[k + 1] = ceexp_asm::mul_1(&mut sum[..k + 1], &t[..k + 1], s0);
        if ceexp_asm::add_n_in(&mut sum[..k + 1], r) != 0 {
            sum[k + 1] += 1;
        }
        shifted_down(&sum, 2 * c)
    });
    let s = shifted_down(s, c);
    (s, rest)
}

/// `x` without its zero limbs at the top.
fn trimmed(mut x: Vec<u64>) -> Vec<u64> {
    while x.last() == Some(&0) {
        x.pop();
    }
    x
}

/// `x >> shift`, for `shift < 128`, without its zero limbs at the top.
fn shifted_down(x: &[u64], shift: usize) -> Vec<u64> {
    let (whole, part) = (shift / 64, (shift % 64) as u32);
    let mut out = vec![0u64; x.len() - whole];
    if part == 0 {
        out.copy_from_slice(&x[whole..]);
    } else {
        ceexp_asm::shr_bits(&mut out, &x[whole..], part);
    }
    while out.last() == Some(&0) {
        out.pop();
    }
    out
}

/// `floor(a^(1 / k))` for `a < 2^128` and `k >= 2`: Newton's iteration from a power of 2
/// above the root, which decreases to the root and stops there.
pub(super) fn root_u128(a: u128, k: u32) -> u128 {
    if a < 2 {
        return a;
    }
    let bits = 128 - a.leading_zeros();
    if k >= bits {
        return 1;
    }
    let mut x: u128 = 1 << bits.div_ceil(k);
    loop {
        let quotient = x.checked_pow(k - 1).map_or(0, |p| a / p);
        let y = (u128::from(k - 1) * x + quotient) / u128::from(k);
        if y >= x {
            return x;
        }
        x = y;
    }
}

/// `x^e` for the powers of [`nth_root`], which stay below `bits(a) + k` bits, so within
/// `MAX_BITS` unless `a` lies within `k` bits of it. An allocation failure aborts, as the
/// operators' allocations do.
fn power(x: &Integer, e: u64) -> Integer {
    x.checked_pow(e).unwrap_or_else(|error| match error {
        KernelError::Alloc => std::alloc::handle_alloc_error(std::alloc::Layout::new::<[u64; 2]>()),
        _ => panic!("iroot_floor: a power of the root refused with {error:?}"),
    })
}

/// `x y`, of at most `bits(x) + 64` bits; an allocation failure aborts.
fn times_small(x: &Integer, y: u64) -> Integer {
    x.checked_mul(&Integer::from_limbs_le(&[y]))
        .unwrap_or_else(|_| std::alloc::handle_alloc_error(std::alloc::Layout::new::<[u64; 2]>()))
}

/// `floor(a^(1/k))` for `a >= 2^128` and `3 <= k < bits(a)`.
///
/// An order with a factor 2, 3, 5 or 7 takes that root first, as `floor(floor(a^(1/m))^(1/n))
/// = floor(a^(1/(mn)))`, which keeps the powers of Newton's iteration small. A root of at
/// most `bits(k) + 2` bits is found bit by bit from the top: a candidate `c 2^j`, `c`
/// odd, is at most the root when `c^k <= floor(a / 2^(jk))`, which the lengths of the two
/// sides often settle without the power. Any other root starts from [`seed`], above the
/// root with about half its bits right, and Newton's iteration `x' = floor(((k - 1) x +
/// floor(a / x^(k - 1))) / k)` decreases from there to the root, about doubling the right
/// bits each time: from above, every `x'` stays at the root or above, by the inequality of
/// the arithmetic and geometric means. It stops once `floor(a / x^(k - 1)) >= x`, that is
/// once `x^k <= a`, where `x' >= x`: that `x` is the root.
pub(super) fn nth_root(a: &Integer, k: u64) -> Integer {
    let bits = a.bit_length();
    debug_assert!(k >= 3 && k < bits && bits > 128);
    for p in [2, 3, 5, 7] {
        if k % p == 0 && k > p {
            let inner = a.iroot_floor(p).expect("a root of a natural number");
            return inner
                .iroot_floor(k / p)
                .expect("a root of a natural number");
        }
    }
    // 2^(root_bits - 1) <= root < 2^root_bits.
    let root_bits = (bits - 1) / k + 1;
    let few = u64::from(64 - k.leading_zeros()) + 2;
    if root_bits <= few {
        // At most 66 bits.
        let mut root: u128 = 1 << (root_bits - 1);
        for bit in (0..root_bits - 1).rev() {
            let candidate = root | 1 << bit;
            let odd = candidate >> bit;
            // `odd^k` has from `(b - 1) k + 1` to `b k` bits, `b` the bits of `odd`; the
            // number without its low `bit k` bits has `rest` bits.
            let b = u64::from(128 - odd.leading_zeros());
            let rest = bits - bit * k;
            if b * k < rest {
                root = candidate;
            } else if (b - 1) * k < rest {
                let p = power(
                    &Integer::from_limbs_le(&[odd as u64, (odd >> 64) as u64]),
                    k,
                );
                if p <= a.shr_floor(bit * k) {
                    root = candidate;
                }
            }
        }
        return Integer::from_limbs_le(&[root as u64, (root >> 64) as u64]);
    }
    let mut x = seed(a, k, root_bits, few);
    loop {
        let quotient = quotient(a, k, bits, &x);
        if quotient >= x {
            return x;
        }
        x = step(&x, quotient, k);
    }
}

/// `(h + 1) 2^l`, above the root of `a`, for `l` about half the root's `root_bits` and `h`
/// at least the root of `floor(a / 2^(lk))`, from [`above`]: so with about half its bits
/// right.
fn seed(a: &Integer, k: u64, root_bits: u64, few: u64) -> Integer {
    let low = root_bits - few.max(root_bits - root_bits / 2);
    let high = above(&a.shr_floor(low * k), k);
    (&high + &Integer::ONE)
        .checked_shl(low)
        .unwrap_or_else(|_| std::alloc::handle_alloc_error(std::alloc::Layout::new::<[u64; 2]>()))
}

/// Some `x >= floor(a^(1/k))` with about all its bits right, for a seed: the root itself
/// when it is small, else one step of Newton's iteration from [`seed`], which stays at the
/// root or above and about doubles the right bits. Below the top, nothing needs the root
/// exactly, so no step confirms it.
fn above(a: &Integer, k: u64) -> Integer {
    let bits = a.bit_length();
    let root_bits = (bits - 1) / k + 1;
    let few = u64::from(64 - k.leading_zeros()) + 2;
    if bits <= 128 || root_bits <= few {
        return a.iroot_floor(k).expect("a root of a natural number");
    }
    let x = seed(a, k, root_bits, few);
    let quotient = quotient(a, k, bits, &x);
    step(&x, quotient, k)
}

/// `floor(a / x^(k - 1))` for `a` of `bits` bits: zero when `x^(k - 1)`, of at least
/// `(bits(x) - 1)(k - 1) + 1` bits, exceeds `a`.
fn quotient(a: &Integer, k: u64, bits: u64, x: &Integer) -> Integer {
    if (x.bit_length() - 1) * (k - 1) + 1 > bits {
        return Integer::ZERO;
    }
    a.div_floor(&power(x, k - 1))
        .expect("a power of a positive root")
}

/// Newton's step `floor(((k - 1) x + q) / k)`.
fn step(x: &Integer, q: Integer, k: u64) -> Integer {
    (times_small(x, k - 1) + q)
        .div_floor(&Integer::from_limbs_le(&[k]))
        .expect("an order above zero")
}

#[cfg(test)]
mod tests {
    use super::*;

    /// SplitMix64, for reproducible limbs.
    struct SplitMix64(u64);

    impl SplitMix64 {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        }

        fn limbs(&mut self, n: usize) -> Vec<u64> {
            let mut limbs: Vec<u64> = (0..n).map(|_| self.next()).collect();
            if limbs[n - 1] == 0 {
                limbs[n - 1] = 1;
            }
            limbs
        }
    }

    /// `a b`, without zero limbs at the top.
    fn times(a: &[u64], b: &[u64]) -> Vec<u64> {
        let mut rp = vec![0u64; a.len() + b.len()];
        ceexp_asm::scalar::mul_basecase(&mut rp, a, b);
        while rp.last() == Some(&0) {
            rp.pop();
        }
        rp
    }

    /// `a + b`, without zero limbs at the top.
    fn sum(a: &[u64], b: &[u64]) -> Vec<u64> {
        let (long, short) = if a.len() >= b.len() { (a, b) } else { (b, a) };
        let mut out = long.to_vec();
        out.push(0);
        let carry = ceexp_asm::scalar::add_n_in(&mut out[..short.len()], short);
        if carry != 0 {
            super::super::raw::increment(&mut out[short.len()..]);
        }
        while out.last() == Some(&0) {
            out.pop();
        }
        out
    }

    /// Proves `(s, r)` the root and remainder of `a`: `a = s^2 + r` with `r <= 2s`.
    fn check(a: &[u64]) {
        let (s, r) = sqrt(a, true);
        let r = r.unwrap();
        assert!(s.last() != Some(&0) && r.last() != Some(&0));
        assert_eq!(
            sum(&times(&s, &s), &r),
            a,
            "{} limbs: s^2 + r is not a",
            a.len()
        );
        let twice = sum(&s, &s);
        let order = (r.len(), r.iter().rev().collect::<Vec<_>>())
            .cmp(&(twice.len(), twice.iter().rev().collect::<Vec<_>>()));
        assert!(
            order != core::cmp::Ordering::Greater,
            "{} limbs: r > 2s",
            a.len()
        );
    }

    #[test]
    fn square_roots_prove_themselves() {
        let mut rng = SplitMix64(0x401);
        let lengths: Vec<usize> = if cfg!(miri) {
            vec![1, 2, 3, 4, 7, 8]
        } else {
            (1..=40)
                .chain([63, 64, 65, 100, 127, 128, 129, 300, 1000])
                .collect()
        };
        for &n in &lengths {
            for _ in 0..4 {
                let mut a = rng.limbs(n);
                check(&a);
                // Every shift of the top limb, and squares and their neighbours.
                a[n - 1] >>= rng.next() % 64;
                if a[n - 1] == 0 {
                    a[n - 1] = 1;
                }
                check(&a);
                let s = rng.limbs(n.div_ceil(2));
                let square = times(&s, &s);
                check(&square);
                let mut below = square.clone();
                super::super::raw::decrement(&mut below);
                while below.last() == Some(&0) {
                    below.pop();
                }
                if !below.is_empty() {
                    check(&below);
                }
                // `(s + 1)^2 - 1 = s^2 + 2s`: the largest remainder.
                let largest = sum(&square, &sum(&s, &s));
                check(&largest);
            }
        }
    }

    /// Proves `x = floor(a^(1/k))`: `x^k <= a < (x + 1)^k`.
    fn check_root(a: &Integer, k: u64) {
        let x = a.iroot_floor(k).unwrap();
        assert!(x.checked_pow(k).unwrap() <= *a, "{k}: x^k > a");
        let next = &x + &Integer::ONE;
        assert!(next.checked_pow(k).unwrap() > *a, "{k}: (x + 1)^k <= a");
    }

    #[test]
    fn roots_of_higher_order_prove_themselves() {
        let mut rng = SplitMix64(0x403);
        let (lengths, orders): (Vec<usize>, Vec<u64>) = if cfg!(miri) {
            (vec![3, 5], vec![3, 4, 5, 6, 11, 200])
        } else {
            (
                vec![3, 4, 5, 8, 13, 32, 100, 300],
                vec![
                    3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 30, 31, 64, 97, 128, 191, 1000,
                    5000, 19199,
                ],
            )
        };
        for &n in &lengths {
            for &k in &orders {
                let a = Integer::from_limbs_le(&rng.limbs(n));
                if k >= a.bit_length() {
                    continue;
                }
                check_root(&a, k);
                // Exact powers and their neighbours.
                let x = a.iroot_floor(k).unwrap();
                let p = x.checked_pow(k).unwrap();
                check_root(&p, k);
                check_root(&(&p - &Integer::ONE), k);
                let q = (&x + &Integer::ONE).checked_pow(k).unwrap();
                check_root(&(&q - &Integer::ONE), k);
                check_root(&q, k);
            }
        }
    }

    #[test]
    fn square_roots_of_integers_match_the_limbs() {
        let mut rng = SplitMix64(0x404);
        for n in [1, 2, 3, 4, 9, 40] {
            let limbs = rng.limbs(n);
            let a = Integer::from_limbs_le(&limbs);
            let (s, _) = sqrt(&limbs, false);
            assert_eq!(a.isqrt().unwrap(), Integer::from_limbs_le(&s));
            assert_eq!(a.iroot_floor(2).unwrap(), Integer::from_limbs_le(&s));
        }
        assert_eq!(Integer::ZERO.isqrt(), Some(Integer::ZERO));
        assert_eq!((-&Integer::ONE).isqrt(), None);
        assert_eq!(Integer::ONE.iroot_floor(0), None);
        assert_eq!(
            Integer::from_limbs_le(&[27]).iroot_floor(3),
            Some(Integer::from_limbs_le(&[3]))
        );
        assert_eq!(
            Integer::from_limbs_le(&[26]).iroot_floor(3),
            Some(Integer::from_limbs_le(&[2]))
        );
        assert_eq!(
            Integer::from_limbs_le(&[26]).iroot_floor(1),
            Some(Integer::from_limbs_le(&[26]))
        );
        assert_eq!(
            Integer::from_limbs_le(&[26]).iroot_floor(5),
            Some(Integer::ONE)
        );
    }

    #[test]
    fn roots_of_words_match_the_standard_ones() {
        let mut rng = SplitMix64(0x405);
        let rounds = if cfg!(miri) { 200 } else { 200_000 };
        for _ in 0..rounds {
            let x = rng.next() >> (rng.next() % 64);
            assert_eq!(sqrt_u64(x), x.isqrt(), "{x}");
            let w = (u128::from(rng.next()) << 64 | u128::from(rng.next())) >> (rng.next() % 128);
            assert_eq!(sqrt_u128(w), w.isqrt(), "{w}");
            // Squares and their neighbours, where a guess one off shows.
            let r = u128::from(rng.next()) >> (rng.next() % 64);
            for y in [r * r, (r * r).saturating_sub(1), r * r + 1, r * r + 2 * r] {
                assert_eq!(sqrt_u128(y), y.isqrt(), "{y}");
            }
        }
        for x in [
            0,
            1,
            2,
            3,
            4,
            u64::MAX,
            u64::MAX - 1,
            (1 << 52) - 1,
            1 << 52,
        ] {
            assert_eq!(sqrt_u64(x), x.isqrt(), "{x}");
        }
        for w in [u128::MAX, u128::MAX - 1, 1 << 64, (1 << 64) - 1, 1 << 127] {
            assert_eq!(sqrt_u128(w), w.isqrt(), "{w}");
        }
    }

    #[test]
    fn roots_of_two_limbs_prove_themselves() {
        // Every input of three or four limbs reaches `sqrt_rem_2` directly, and its
        // corrections, `q = B` and a negative remainder, on squares and their neighbours.
        let mut rng = SplitMix64(0x406);
        let rounds = if cfg!(miri) { 20 } else { 20_000 };
        for _ in 0..rounds {
            let n = 3 + (rng.next() % 2) as usize;
            let mut a = rng.limbs(n);
            a[n - 1] >>= rng.next() % 64;
            if a[n - 1] == 0 {
                a[n - 1] = 1;
            }
            check(&a);
            let root = rng.limbs(2);
            let square = times(&root, &root);
            check(&square);
            let mut below = square.clone();
            super::super::raw::decrement(&mut below);
            check(&trimmed(below));
            check(&sum(&square, &sum(&root, &root)));
            let (s, _) = sqrt(&a, false);
            let w = sqrt_4(&a);
            assert_eq!(trimmed(vec![w as u64, (w >> 64) as u64]), s);
        }
    }

    #[test]
    fn roots_of_u128_are_their_definition() {
        let mut rng = SplitMix64(0x402);
        for k in 2..=130u32 {
            for _ in 0..200 {
                let a = u128::from(rng.next()) << 64 | u128::from(rng.next());
                let a = a >> (rng.next() % 128);
                let x = root_u128(a, k);
                assert!(x.checked_pow(k).is_some_and(|p| p <= a), "{a} {k}");
                assert!((x + 1).checked_pow(k).is_none_or(|p| p > a), "{a} {k}");
            }
        }
    }
}
