//! Modular powers of natural numbers in limbs, for the integer engine (ADR-0011, #301).
//!
//! The operands are little-endian `u64` limbs, `B = 2^64`.
//!
//! **Odd moduli.** Montgomery's representation (*Modular multiplication without trial
//! division*, Mathematics of Computation 44(170), 1985). For a modulus `m` of `n` limbs and
//! `R = B^n`, a value `x` is held as `x R mod m`, and the product of two held values is
//! their product times `R^-1`, by Montgomery's reduction a limb at a time: step `i` adds
//! the multiple `u m B^i`, `u = t_i (-m^-1) mod B`, that empties limb `i`, and the carry of
//! the step waits in that emptied limb until one addition at the end. The power runs a
//! sliding window over the exponent from its top bit: a square for each bit, and for each
//! window, whose lowest bit is 1, one product by an odd power of the base from a table of
//! `2^(w - 1)` of them.
//!
//! **Even moduli.** For `m = 2^v m'` with `m'` odd, the power modulo `m'`, as above, and
//! the power modulo `2^v`, by products cut to `v` bits, give the power modulo `m` by the
//! Chinese remainder theorem: `x = x1 + m' ((x2 - x1) m'^-1 mod 2^v)`, where `m'^-1 mod
//! 2^v` comes from that of the low limb by Newton's iteration, which doubles its bits.

use core::cmp::Ordering;

use super::{div, mul, ntt};

/// `a` against `b`, of the same length, from the top limb down.
fn compare_same_len(a: &[u64], b: &[u64]) -> Ordering {
    for (x, y) in a.iter().rev().zip(b.iter().rev()) {
        if x != y {
            return x.cmp(y);
        }
    }
    Ordering::Equal
}

/// Montgomery's reduction: `out = t R^-1 mod m`, for `t` of `2n` limbs below `m R`, `n =
/// m.len()`, and `minv = -m^-1 mod B`. `t` is spent.
///
/// After the `n` steps, `t + U m` is `high B^n` plus the carries, carry `i` at limb `n +
/// i`, which wait in the emptied limbs `0..n`; their sum, `(t + U m) / R`, is below `2m`,
/// as `t < m R` and `U < R`, so one subtraction of `m` at most reduces it.
fn redc(out: &mut [u64], t: &mut [u64], m: &[u64], minv: u64) {
    let n = m.len();
    debug_assert!(t.len() == 2 * n && out.len() == n);
    for i in 0..n {
        let u = t[i].wrapping_mul(minv);
        let carry = crate::asm::addmul_1(&mut t[i..i + n], m, u);
        debug_assert_eq!(t[i], 0);
        t[i] = carry;
    }
    let (low, high) = t.split_at(n);
    let carry = crate::asm::add_n(out, high, low);
    if carry != 0 || compare_same_len(out, m) != Ordering::Less {
        crate::asm::sub_n_in(out, m);
    }
}

/// The modulus of a power, with its constants and buffers.
struct Montgomery<'a> {
    m: &'a [u64],
    minv: u64,
    /// The product before its reduction, `2n` limbs, and the scratch of products.
    t: Vec<u64>,
    scratch: Vec<u64>,
}

impl<'a> Montgomery<'a> {
    fn new(m: &'a [u64]) -> Montgomery<'a> {
        let n = m.len();
        debug_assert!(m[0] & 1 == 1 && m[n - 1] != 0);
        let scratch = mul::mul_scratch_len(n, n).max(mul::sqr_scratch_len(n));
        Montgomery {
            m,
            minv: ntt::inverse_mod_2_64(m[0]).wrapping_neg(),
            t: vec![0; 2 * n],
            scratch: vec![0; scratch],
        }
    }

    /// `out = a b R^-1 mod m`, for `a, b < m` of `n` limbs.
    fn mul(&mut self, out: &mut [u64], a: &[u64], b: &[u64]) {
        mul::mul(&mut self.t, a, b, &mut self.scratch);
        redc(out, &mut self.t, self.m, self.minv);
    }

    /// `out = a^2 R^-1 mod m`, for `a < m` of `n` limbs.
    fn sqr(&mut self, out: &mut [u64], a: &[u64]) {
        mul::sqr(&mut self.t, a, &mut self.scratch);
        redc(out, &mut self.t, self.m, self.minv);
    }

    /// `x R mod m`, for `x` of at most `n` limbs below `m`: `x R` divided by `m`.
    fn enter(&self, x: &[u64]) -> Vec<u64> {
        let n = self.m.len();
        let mut wide = vec![0u64; n + x.len()];
        wide[n..].copy_from_slice(x);
        let (mut q, mut r) = (vec![0u64; x.len() + 1], vec![0u64; n]);
        let mut work = vec![0u64; div::div_qr_work_len(wide.len(), self.m)];
        div::div_qr(&mut q, &mut r, &wide, self.m, &mut work);
        r
    }

    /// `x R^-1 mod m`: the value that `x` holds.
    fn leave(&mut self, x: &[u64]) -> Vec<u64> {
        let n = self.m.len();
        self.t[..n].copy_from_slice(x);
        self.t[n..].fill(0);
        let mut out = vec![0u64; n];
        redc(&mut out, &mut self.t, self.m, self.minv);
        out
    }
}

/// Bit `i` of `x`.
fn bit(x: &[u64], i: usize) -> u64 {
    (x[i / 64] >> (i % 64)) & 1
}

/// The width of the window for an exponent of `bits` bits: the `w` that makes the fewest
/// products, `2^(w - 1)` for the table and about `bits / (w + 1)` for the windows.
fn window(bits: usize) -> usize {
    let cost = |w: usize| (1usize << (w - 1)) + bits / (w + 1);
    (1..=8).min_by_key(|&w| (cost(w), w)).unwrap_or(1)
}

/// `base^exp mod m` for an odd `m >= 3` of `n` limbs, `base < m` of at most `n` limbs, and
/// an exponent `exp` without zero limbs at the top, not zero.
pub(super) fn pow_odd(base: &[u64], exp: &[u64], m: &[u64]) -> Vec<u64> {
    let n = m.len();
    if n == 1 {
        return vec![pow_odd_u64(base.first().copied().unwrap_or(0), exp, m[0])];
    }
    if n == 2 {
        return pow_odd_2(base, exp, [m[0], m[1]]);
    }
    let mut mont = Montgomery::new(m);
    let g = mont.enter(base);
    let bits = 64 * exp.len() - exp[exp.len() - 1].leading_zeros() as usize;
    let w = window(bits);
    // The odd powers `g^1, g^3, ..., g^(2^w - 1)`.
    let mut table = vec![g];
    if w > 1 {
        let mut square = vec![0u64; n];
        mont.sqr(&mut square, &table[0]);
        for i in 1..1 << (w - 1) {
            let mut next = vec![0u64; n];
            mont.mul(&mut next, &table[i - 1], &square);
            table.push(next);
        }
    }
    let (mut acc, mut spare) = (vec![0u64; n], vec![0u64; n]);
    let mut started = false;
    let mut i = bits;
    while i > 0 {
        if bit(exp, i - 1) == 0 {
            mont.sqr(&mut spare, &acc);
            core::mem::swap(&mut acc, &mut spare);
            i -= 1;
            continue;
        }
        // The window from bit `i - 1` down to the lowest set bit within `w` bits.
        let mut j = i.saturating_sub(w);
        while bit(exp, j) == 0 {
            j += 1;
        }
        let mut value = 0usize;
        for b in (j..i).rev() {
            value = value << 1 | bit(exp, b) as usize;
        }
        if started {
            for _ in j..i {
                mont.sqr(&mut spare, &acc);
                core::mem::swap(&mut acc, &mut spare);
            }
            mont.mul(&mut spare, &acc, &table[value >> 1]);
            core::mem::swap(&mut acc, &mut spare);
        } else {
            acc.copy_from_slice(&table[value >> 1]);
            started = true;
        }
        i = j;
    }
    mont.leave(&acc)
}

/// `base^exp mod m` for `2 <= m < 2^64` and `base < m`. For an even `m = 2^v m'`, the power
/// modulo `2^v` comes from products modulo `2^64`, that modulo `m'` from Montgomery's, and
/// `x = x1 + m' ((x2 - x1) m'^-1 mod 2^v)` joins them below `m`, all in words.
fn pow_mod_u64(base: u64, exp: &[u64], m: u64) -> u64 {
    let v = m.trailing_zeros();
    if v == 0 {
        return pow_odd_u64(base, exp, m);
    }
    let odd = m >> v;
    let bits = 64 * exp.len() - exp[exp.len() - 1].leading_zeros() as usize;
    let mut low = base;
    for i in (0..bits - 1).rev() {
        low = low.wrapping_mul(low);
        if bit(exp, i) == 1 {
            low = low.wrapping_mul(base);
        }
    }
    // `v <= 63`, as `m < 2^64` has an odd part of at least 1.
    let mask = (1u64 << v) - 1;
    let low = low & mask;
    if odd == 1 {
        return low;
    }
    let high = pow_odd_u64(base % odd, exp, odd);
    let h = low
        .wrapping_sub(high)
        .wrapping_mul(ntt::inverse_mod_2_64(odd))
        & mask;
    high + odd * h
}

/// `base^exp mod m` for an odd `m >= 3` below `2^64` and `base < m`: Montgomery's products
/// in words, `R = 2^64`. The reduction of `t < m R` adds `u m`, `u = t (-m^-1) mod R`, whose
/// sum below `2 m R` may carry out of 128 bits; its top limb, less `m` once when at least
/// `m`, is `t R^-1 mod m`.
fn pow_odd_u64(base: u64, exp: &[u64], m: u64) -> u64 {
    let minv = ntt::inverse_mod_2_64(m).wrapping_neg();
    let redc = |t: u128| -> u64 {
        let u = (t as u64).wrapping_mul(minv);
        let (sum, carry) = t.overflowing_add(u128::from(u) * u128::from(m));
        let x = (sum >> 64) as u64;
        if carry || x >= m {
            x.wrapping_sub(m)
        } else {
            x
        }
    };
    let g = ((u128::from(base) << 64) % u128::from(m)) as u64;
    let bits = 64 * exp.len() - exp[exp.len() - 1].leading_zeros() as usize;
    let mut acc = g;
    for i in (0..bits - 1).rev() {
        acc = redc(u128::from(acc) * u128::from(acc));
        if bit(exp, i) == 1 {
            acc = redc(u128::from(acc) * u128::from(g));
        }
    }
    redc(u128::from(acc))
}

/// Montgomery's product of `a, b < m` for a modulus of two limbs, `R = 2^128`: two rounds
/// that each add `a b_i`, then the multiple of `m` that empties the low limb, and drop it.
/// The result, below `2m`, loses `m` once when at least `m`.
fn mont_mul_2(a: [u64; 2], b: [u64; 2], m: [u64; 2], minv: u64) -> [u64; 2] {
    let mut t = [0u64; 3];
    for &bi in &b {
        let mut carry = 0u128;
        for j in 0..2 {
            let s = u128::from(t[j]) + u128::from(a[j]) * u128::from(bi) + carry;
            t[j] = s as u64;
            carry = s >> 64;
        }
        let s = u128::from(t[2]) + carry;
        let (t2, t3) = (s as u64, (s >> 64) as u64);
        let u = t[0].wrapping_mul(minv);
        let s = u128::from(t[0]) + u128::from(u) * u128::from(m[0]);
        let s = u128::from(t[1]) + u128::from(u) * u128::from(m[1]) + (s >> 64);
        t[0] = s as u64;
        let s = u128::from(t2) + (s >> 64);
        t[1] = s as u64;
        t[2] = t3 + (s >> 64) as u64;
    }
    let x = u128::from(t[1]) << 64 | u128::from(t[0]);
    let m = u128::from(m[1]) << 64 | u128::from(m[0]);
    let x = if t[2] != 0 || x >= m {
        x.wrapping_sub(m)
    } else {
        x
    };
    [x as u64, (x >> 64) as u64]
}

/// `base^exp mod m` for an odd `m` of two limbs and `base < m`, by [`mont_mul_2`]: square
/// and multiply from the top bit of the exponent, without allocations in the loop.
fn pow_odd_2(base: &[u64], exp: &[u64], m: [u64; 2]) -> Vec<u64> {
    let minv = ntt::inverse_mod_2_64(m[0]).wrapping_neg();
    let shifted = [
        0,
        0,
        base.first().copied().unwrap_or(0),
        base.get(1).copied().unwrap_or(0),
    ];
    let g = reduced(&shifted, &m);
    let g = [
        g.first().copied().unwrap_or(0),
        g.get(1).copied().unwrap_or(0),
    ];
    let bits = 64 * exp.len() - exp[exp.len() - 1].leading_zeros() as usize;
    let mut acc = g;
    for i in (0..bits - 1).rev() {
        acc = mont_mul_2(acc, acc, m, minv);
        if bit(exp, i) == 1 {
            acc = mont_mul_2(acc, g, m, minv);
        }
    }
    trimmed(mont_mul_2(acc, [1, 0], m, minv).to_vec())
}

/// `base^exp mod 2^v` for `v <= 128`: square and multiply modulo `2^128`, which `2^v`
/// divides, then the low `v` bits.
fn pow_2v_u128(base: &[u64], exp: &[u64], v: usize) -> Vec<u64> {
    let b = u128::from(base.first().copied().unwrap_or(0))
        | u128::from(base.get(1).copied().unwrap_or(0)) << 64;
    let bits = 64 * exp.len() - exp[exp.len() - 1].leading_zeros() as usize;
    let mut acc = b;
    for i in (0..bits - 1).rev() {
        acc = acc.wrapping_mul(acc);
        if bit(exp, i) == 1 {
            acc = acc.wrapping_mul(b);
        }
    }
    if v < 128 {
        acc &= (1u128 << v) - 1;
    }
    trimmed(vec![acc as u64, (acc >> 64) as u64])
}

/// `x mod 2^bits`, in at most `ceil(bits / 64)` limbs: the limbs from there on dropped, and
/// the bits from `bits` up cleared in the last one kept.
fn cut(mut x: Vec<u64>, bits: usize) -> Vec<u64> {
    let len = bits.div_ceil(64);
    if x.len() >= len {
        x.truncate(len);
        if bits % 64 != 0 {
            x[len - 1] &= (1 << (bits % 64)) - 1;
        }
    }
    x
}

/// `a b mod 2^bits`, in at most `ceil(bits / 64)` limbs. An empty operand is 0.
fn mul_low(a: &[u64], b: &[u64], bits: usize) -> Vec<u64> {
    let len = bits.div_ceil(64);
    let (a, b) = (&a[..a.len().min(len)], &b[..b.len().min(len)]);
    if a.is_empty() || b.is_empty() {
        // `mul` takes operands of one limb or more.
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len()];
    let (long, short) = if a.len() >= b.len() { (a, b) } else { (b, a) };
    let mut scratch = vec![0u64; mul::mul_scratch_len(long.len(), short.len())];
    mul::mul(&mut out, long, short, &mut scratch);
    cut(out, bits)
}

/// `a^2 mod 2^bits`, as [`mul_low`] computes `a a`, with the methods of the square.
fn sqr_low(a: &[u64], bits: usize) -> Vec<u64> {
    let a = &a[..a.len().min(bits.div_ceil(64))];
    if a.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; 2 * a.len()];
    let mut scratch = vec![0u64; mul::sqr_scratch_len(a.len())];
    mul::sqr(&mut out, a, &mut scratch);
    cut(out, bits)
}

/// `base^exp mod 2^v`, in at most `ceil(v / 64)` limbs, for `v >= 1`, `base` and `exp`
/// without zero limbs at the top and not empty: square and multiply from the top bit, with
/// products cut to `v` bits.
pub(super) fn pow_2v(base: &[u64], exp: &[u64], v: usize) -> Vec<u64> {
    // `base = 2^z b'` with `b'` odd: `2^(z exp)` divides the power, which is then 0 modulo
    // `2^v` once `z exp >= v`. An exponent of two limbs or more is above any `v`.
    let z = base
        .iter()
        .position(|&limb| limb != 0)
        .map_or(0, |i| 64 * i + base[i].trailing_zeros() as usize);
    if z > 0 && (exp.len() > 1 || z as u128 * u128::from(exp[0]) >= v as u128) {
        return Vec::new();
    }
    if v <= 128 {
        return pow_2v_u128(base, exp, v);
    }
    // The base modulo `2^(64 ceil(v / 64))`, without zero limbs at the top, which neither
    // the products by it nor the first squares then take. It is not empty: `z < v`.
    let low = &base[..base.len().min(v.div_ceil(64))];
    let low = &low[..low.iter().rposition(|&limb| limb != 0).map_or(0, |i| i + 1)];
    let bits = 64 * exp.len() - exp[exp.len() - 1].leading_zeros() as usize;
    let mut acc = low.to_vec();
    for i in (0..bits - 1).rev() {
        acc = sqr_low(&acc, v);
        if bit(exp, i) == 1 {
            acc = mul_low(&acc, low, v);
        }
    }
    cut(acc, v)
}

/// `m^-1 mod 2^v`, for odd `m`: from the inverse modulo `B`, each step of Newton's
/// iteration `x (2 - m x)` doubles the bits it holds.
pub(super) fn inverse_2v(m: &[u64], v: usize) -> Vec<u64> {
    let mut x = vec![ntt::inverse_mod_2_64(m[0])];
    let mut bits = 64;
    while bits < v {
        bits = (2 * bits).min(v);
        // `2 - m x`, modulo `2^bits`.
        let mx = mul_low(m, &x, bits);
        let len = bits.div_ceil(64);
        let mut two = vec![0u64; len];
        two[0] = 2;
        let mut diff = vec![0u64; len];
        let mut wide = mx.clone();
        wide.resize(len, 0);
        crate::asm::sub_n(&mut diff, &two, &wide);
        if bits % 64 != 0 {
            diff[len - 1] &= (1 << (bits % 64)) - 1;
        }
        x = mul_low(&x, &diff, bits);
    }
    let len = v.div_ceil(64);
    x.resize(len, 0);
    if v % 64 != 0 {
        x[len - 1] &= (1 << (v % 64)) - 1;
    }
    x
}

/// `x` without its zero limbs at the top.
fn trimmed(mut x: Vec<u64>) -> Vec<u64> {
    while x.last() == Some(&0) {
        x.pop();
    }
    x
}

/// `a mod d`, without zero limbs at the top, for `d` without them.
fn reduced(a: &[u64], d: &[u64]) -> Vec<u64> {
    let a = &a[..a.iter().rposition(|&limb| limb != 0).map_or(0, |i| i + 1)];
    if a.len() < d.len() || (a.len() == d.len() && compare_same_len(a, d) == Ordering::Less) {
        return a.to_vec();
    }
    let (mut q, mut r) = (vec![0u64; a.len() - d.len() + 1], vec![0u64; d.len()]);
    let mut work = vec![0u64; div::div_qr_work_len(a.len(), d)];
    div::div_qr(&mut q, &mut r, a, d, &mut work);
    trimmed(r)
}

/// `base^exp mod m`, without zero limbs at the top, for `m >= 2`, `0 < base < m` and `exp >=
/// 1`, all without zero limbs at the top.
pub(super) fn pow_mod(base: &[u64], exp: &[u64], m: &[u64]) -> Vec<u64> {
    if m.len() == 1 {
        return trimmed(vec![pow_mod_u64(base[0], exp, m[0])]);
    }
    let zeros = m
        .iter()
        .position(|&limb| limb != 0)
        .expect("a modulus above zero");
    let v = 64 * zeros + m[zeros].trailing_zeros() as usize;
    if v == 0 {
        return trimmed(pow_odd(base, exp, m));
    }
    // `m = 2^v m'`, `m'` odd.
    let (whole, part) = (v / 64, (v % 64) as u32);
    let mut odd = m[whole..].to_vec();
    if part != 0 {
        crate::asm::shr_bits(&mut odd, &m[whole..], part);
    }
    let odd = trimmed(odd);
    let low = trimmed(pow_2v(base, exp, v));
    if odd == [1] {
        return low;
    }
    let high = reduced(base, &odd);
    if high.is_empty() {
        // `m'` divides the base, so the power is 0 modulo `m'`: `x = m' ((x2 m'^-1) mod 2^v)`,
        // which is 0 when the power is 0 modulo `2^v` too.
        if low.is_empty() {
            return low;
        }
        let h = mul_low(&low, &inverse_2v(&odd, v), v);
        return product(&odd, &h);
    }
    let x1 = trimmed(pow_odd(&high, exp, &odd));
    // `x = x1 + m' ((x2 - x1) m'^-1 mod 2^v)`, below `m' 2^v = m`.
    let len = v.div_ceil(64);
    let (mut a, mut b) = (low.clone(), x1.clone());
    a.resize(len.max(a.len()), 0);
    b.resize(len.max(b.len()), 0);
    let mut diff = vec![0u64; len];
    crate::asm::sub_n(&mut diff, &a[..len], &b[..len]);
    if v % 64 != 0 {
        diff[len - 1] &= (1 << (v % 64)) - 1;
    }
    let h = mul_low(&diff, &inverse_2v(&odd, v), v);
    let mut x = product(&odd, &h);
    x.resize(x.len().max(x1.len()) + 1, 0);
    if crate::asm::add_n_in(&mut x[..x1.len()], &x1) != 0 {
        super::raw::increment(&mut x[x1.len()..]);
    }
    trimmed(x)
}

/// `a b` without zero limbs at the top; empty when either is zero.
fn product(a: &[u64], b: &[u64]) -> Vec<u64> {
    let (a, b) = (trimmed(a.to_vec()), trimmed(b.to_vec()));
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let (long, short) = if a.len() >= b.len() {
        (&a, &b)
    } else {
        (&b, &a)
    };
    let mut out = vec![0u64; a.len() + b.len()];
    let mut scratch = vec![0u64; mul::mul_scratch_len(long.len(), short.len())];
    mul::mul(&mut out, long, short, &mut scratch);
    trimmed(out)
}

#[cfg(test)]
mod tests {
    use super::super::raw::Integer;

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

        fn integer(&mut self, limbs: usize) -> Integer {
            let mut x: Vec<u64> = (0..limbs).map(|_| self.next()).collect();
            let top = x.len() - 1;
            x[top] >>= self.next() % 64;
            Integer::from_limbs_le(&x)
        }
    }

    /// `base^exp mod m` by square and multiply on whole values, each step reduced.
    fn oracle(base: &Integer, exp: &Integer, m: &Integer) -> Integer {
        let (_, mut b) = base.divmod_floor(m).unwrap();
        let mut acc = Integer::from_limbs_le(&[1]).divmod_floor(m).unwrap().1;
        let bits = exp.bit_length();
        for i in 0..bits {
            if exp.test_bit(i) {
                acc = acc.checked_mul(&b).unwrap().divmod_floor(m).unwrap().1;
            }
            b = b.checked_mul(&b).unwrap().divmod_floor(m).unwrap().1;
        }
        acc
    }

    #[test]
    fn powers_match_square_and_multiply() {
        let mut rng = SplitMix64(0x501);
        let (sizes, rounds): (&[usize], usize) = if cfg!(miri) {
            (&[1, 2, 3], 3)
        } else {
            (&[1, 2, 3, 4, 5, 8, 17, 33, 64], 12)
        };
        for &n in sizes {
            for round in 0..rounds {
                let mut m = rng.integer(n);
                // Odd, even with a few or many factors 2, and powers of 2.
                m = match round % 4 {
                    0 => {
                        let (_, odd) = m.divmod_floor(&Integer::from_limbs_le(&[2])).unwrap();
                        if odd.is_zero() {
                            m.try_add(&Integer::ONE).unwrap()
                        } else {
                            m
                        }
                    }
                    1 => m.checked_shl(1 + rng.next() % 3).unwrap(),
                    2 => m.checked_shl(64 + rng.next() % 100).unwrap(),
                    _ => Integer::ONE
                        .checked_shl(1 + rng.next() % (64 * n as u64))
                        .unwrap(),
                };
                if m.bit_length() < 2 {
                    continue;
                }
                let base = rng.integer(n + 1);
                let base = if round % 3 == 0 { -&base } else { base };
                let exp = rng.integer(1 + round % 2);
                let got = base.pow_mod(&exp, &m).unwrap();
                assert_eq!(got, oracle(&base, &exp, &m), "{n} limbs, round {round}");
            }
        }
    }

    #[test]
    fn edge_cases_follow_python() {
        let int = |x: u64| Integer::from_limbs_le(&[x]);
        let m = int(1_000_000_007);
        assert_eq!(int(5).pow_mod(&int(0), &m), Some(int(1)));
        assert_eq!(int(5).pow_mod(&int(3), &int(1)), Some(Integer::ZERO));
        assert_eq!(int(5).pow_mod(&-&int(1), &m), None);
        assert_eq!(int(5).pow_mod(&int(3), &Integer::ZERO), None);
        assert_eq!(int(5).pow_mod(&int(3), &-&m), None);
        assert_eq!(Integer::ZERO.pow_mod(&int(3), &m), Some(Integer::ZERO));
        assert_eq!(Integer::ZERO.pow_mod(&int(0), &m), Some(int(1)));
        // -2 mod 12 = 10, 10^3 = 1000 = 4 mod 12.
        assert_eq!((-&int(2)).pow_mod(&int(3), &int(12)), Some(int(4)));
        // A base that the odd part of the modulus divides: 3^5 mod 24 = 243 mod 24 = 3.
        assert_eq!(int(3).pow_mod(&int(5), &int(24)), Some(int(3)));
        assert_eq!(int(6).pow_mod(&int(2), &int(24)), Some(int(12)));
        // Moduli of one limb with every count of factors 2.
        let mut rng = SplitMix64(0x502);
        for v in 1..64 {
            for _ in 0..20 {
                let m = Integer::from_limbs_le(&[(rng.next() | 1) >> (rng.next() % 64) << v
                    >> v.min(1)
                    << v.min(1)]);
                let m = if m.bit_length() < 2 { int(1 << v) } else { m };
                let (base, exp) = (rng.integer(1), rng.integer(1 + v as usize % 2));
                assert_eq!(
                    base.pow_mod(&exp, &m).unwrap(),
                    oracle(&base, &exp, &m),
                    "v = {v}"
                );
            }
        }
    }

    /// Moduli `m = 2^v m'` of several limbs and bases that `m'` divides, `b = 2^z m'`. The
    /// power is 0 modulo `m'`, and modulo `2^v` too once `z exp >= v`: then `m` divides it,
    /// and no product of the recombination may take the empty residue modulo `2^v`. The
    /// exponents put `z exp` on both sides of `v`, for `v` on both sides of 128.
    #[test]
    fn bases_that_the_odd_part_of_the_modulus_divides() {
        let mut rng = SplitMix64(0x504);
        let mut odds = vec![Integer::from_limbs_le(&[1, 1])];
        for n in [2, 5] {
            let mut limbs: Vec<u64> = (0..n).map(|_| rng.next()).collect();
            limbs[0] |= 1;
            limbs[n - 1] |= 1;
            odds.push(Integer::from_limbs_le(&limbs));
        }
        let (odds, vs): (&[Integer], &[u64]) = if cfg!(miri) {
            (&odds[..1], &[2, 130])
        } else {
            (&odds, &[1, 2, 63, 64, 65, 127, 128, 129, 200, 256, 1000])
        };
        for odd in odds {
            for &v in vs {
                let m = odd.checked_shl(v).unwrap();
                for z in 0..4 {
                    let base = odd.checked_shl(z).unwrap();
                    // The power modulo `2^v` becomes 0 between `edge` and `edge + 1`.
                    let edge = v.checked_div(z).unwrap_or(v);
                    for e in [1, 2, edge.max(2) - 1, edge, edge + 1, 3 * edge + 7] {
                        let exp = Integer::from_limbs_le(&[e]);
                        assert_eq!(
                            base.pow_mod(&exp, &m).unwrap(),
                            oracle(&base, &exp, &m),
                            "v = {v}, z = {z}, exp = {e}"
                        );
                    }
                }
            }
        }
        // `b = 2 (2^64 + 1)` modulo `4 (2^64 + 1)` and `2^200 (2^64 + 1)`: `m` divides
        // `b^exp` once `exp >= v`, and `b^2 = 4 (2^64 + 1)^2` stays below `2^200 (2^64 + 1)`.
        let odd = Integer::from_limbs_le(&[1, 1]);
        let base = odd.checked_shl(1).unwrap();
        let square = base.checked_mul(&base).unwrap();
        for (v, e, power) in [
            (2, 2, Integer::ZERO),
            (2, 200, Integer::ZERO),
            (200, 2, square),
            (200, 200, Integer::ZERO),
        ] {
            let (m, exp) = (odd.checked_shl(v).unwrap(), Integer::from_limbs_le(&[e]));
            assert_eq!(base.pow_mod(&exp, &m), Some(power), "v = {v}, exp = {e}");
        }
    }

    /// Odd moduli of one and two limbs with the top bit set. There, Montgomery's product
    /// can pass the top of its limbs before its last subtraction: in `pow_odd_u64` the sum
    /// carries out of 128 bits, and in `mont_mul_2` a third limb appears.
    #[test]
    fn moduli_with_the_top_bit_set() {
        let mut rng = SplitMix64(0x503);
        let rounds = if cfg!(miri) { 4 } else { 300 };
        for n in 1..=2 {
            for round in 0..rounds {
                let mut limbs: Vec<u64> = (0..n).map(|_| rng.next()).collect();
                if round == 0 {
                    // The largest modulus of `n` limbs.
                    limbs.fill(u64::MAX);
                }
                limbs[0] |= 1;
                limbs[n - 1] |= 1 << 63;
                let m = Integer::from_limbs_le(&limbs);
                let base = rng.integer(n + 1);
                let exp = rng.integer(1 + round % 2);
                assert_eq!(
                    base.pow_mod(&exp, &m).unwrap(),
                    oracle(&base, &exp, &m),
                    "{n} limbs, round {round}"
                );
            }
        }
    }
}
