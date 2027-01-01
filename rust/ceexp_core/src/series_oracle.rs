//! Independent oracles for the tests of `constants` and `transcendentals`, and their random numbers.
//!
//! Each oracle sums a classical series that the kernels do not use: Machin's formula
//! for π, `sum 1/(k 2^k)` for ln 2, Mercator's series for `ln`, and Taylor series
//! summed term by term (not by Horner's scheme) for `e`, `exp`, `atan`, `sin` and
//! `cos`. Everything is exact integer arithmetic: each term is rounded outward to `w`
//! fractional bits, and the remainder is bounded explicitly, so every result is a
//! rigorous enclosure.

use crate::bigint::Int;
use crate::bin_interval::BinInterval;

/// SplitMix64.
pub(crate) struct Random(pub(crate) u64);

impl Random {
    pub(crate) fn limb(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub(crate) fn below(&mut self, n: u64) -> u64 {
        self.limb() % n
    }

    /// `n` limbs, sometimes with some of zeros or of ones.
    pub(crate) fn fraction(&mut self, n: usize) -> Vec<u64> {
        let fill = self.below(4);
        let limb = |_| match (fill, self.limb()) {
            (0, v) if v % 3 == 0 => 0,
            (1, v) if v % 3 == 0 => u64::MAX,
            (_, v) => v,
        };
        (0..n).map(limb).collect()
    }
}

/// The enclosure `[lo * 2^-w, hi * 2^-w]`.
#[derive(Clone, Debug)]
pub(crate) struct Fixed {
    lo: Int,
    hi: Int,
    w: u64,
}

fn int(v: u64) -> Int {
    Int::from(v)
}

fn pow2(k: u64) -> Int {
    Int::ONE.checked_shl(k).unwrap()
}

fn mul(a: &Int, b: &Int) -> Int {
    a.checked_mul(b).unwrap()
}

impl Fixed {
    fn zero(w: u64) -> Self {
        Fixed {
            lo: Int::ZERO,
            hi: Int::ZERO,
            w,
        }
    }

    /// Adds `num / den` (`den > 0`), rounded outward.
    fn add_term(&mut self, num: &Int, den: &Int) {
        let (f, c) = num
            .checked_shl(self.w)
            .unwrap()
            .div_floor_ceil(den)
            .unwrap();
        self.lo = &self.lo + &f;
        self.hi = &self.hi + &c;
    }

    /// Widens by `num / den` (`num >= 0`, `den > 0`) on both sides.
    fn widen(&mut self, num: &Int, den: &Int) {
        let c = num.checked_shl(self.w).unwrap().div_ceil(den).unwrap();
        self.lo = &self.lo - &c;
        self.hi = &self.hi + &c;
    }

    pub(crate) fn add(&self, other: &Fixed) -> Fixed {
        assert_eq!(self.w, other.w);
        Fixed {
            lo: &self.lo + &other.lo,
            hi: &self.hi + &other.hi,
            w: self.w,
        }
    }

    pub(crate) fn neg(&self) -> Fixed {
        Fixed {
            lo: -&self.hi,
            hi: -&self.lo,
            w: self.w,
        }
    }

    /// The enclosure intersected with `[-1, 1]`.
    fn clamp_unit(self) -> Fixed {
        let one = pow2(self.w);
        Fixed {
            lo: core::cmp::max(self.lo, -&one),
            hi: core::cmp::min(self.hi, one),
            w: self.w,
        }
    }

    /// The sign of what it encloses, or 0 when it holds 0.
    pub(crate) fn sign(&self) -> i32 {
        i32::from(self.lo.is_positive()) - i32::from(self.hi.is_negative())
    }

    /// `k` times the enclosure.
    pub(crate) fn times(&self, k: i64) -> Fixed {
        let k_int = Int::from(k);
        let (a, b) = (mul(&self.lo, &k_int), mul(&self.hi, &k_int));
        let (lo, hi) = if k < 0 { (b, a) } else { (a, b) };
        Fixed { lo, hi, w: self.w }
    }
}

/// Whether `iv` encloses all of `f`, hence every value that `f` encloses.
pub(crate) fn contains(iv: &BinInterval, f: &Fixed) -> bool {
    let b = iv.bits();
    let (il, ih, fl, fh) = if f.w >= b {
        let s = f.w - b;
        (
            iv.lo().checked_shl(s).unwrap(),
            iv.hi().checked_shl(s).unwrap(),
            f.lo.clone(),
            f.hi.clone(),
        )
    } else {
        let s = b - f.w;
        (
            iv.lo().clone(),
            iv.hi().clone(),
            f.lo.checked_shl(s).unwrap(),
            f.hi.checked_shl(s).unwrap(),
        )
    };
    il <= fl && fh <= ih
}

/// Whether `iv` encloses all of `f` and is one unit wide at most. Of the intervals of its scale,
/// only the optimal enclosure is, for a value that is not a multiple of the unit.
pub(crate) fn optimal(iv: &BinInterval, f: &Fixed) -> bool {
    contains(iv, f) && iv.width_ulps() <= Int::ONE
}

/// `coeff * atan(1/m)` for an integer `m >= 2`, by Gregory's series.
fn arctan_inverse(coeff: i64, m: u64, w: u64) -> Fixed {
    let c = Int::from(coeff);
    let c_abs = int(coeff.unsigned_abs());
    let m2 = int(m * m);
    let limit = mul(&pow2(w + 8), &c_abs);
    let mut acc = Fixed::zero(w);
    let mut power = int(m); // m^(2k + 1)
    let mut k: u64 = 0;
    while power <= limit {
        let num = if k % 2 == 0 { c.clone() } else { -c.clone() };
        acc.add_term(&num, &mul(&int(2 * k + 1), &power));
        power = mul(&power, &m2);
        k += 1;
    }
    // Alternating, decreasing terms: |R| < |coeff| / ((2k + 1) m^(2k + 1)).
    acc.widen(&c_abs, &mul(&int(2 * k + 1), &power));
    acc
}

/// π by Machin's formula `pi = 16 atan(1/5) - 4 atan(1/239)`.
pub(crate) fn pi(w: u64) -> Fixed {
    arctan_inverse(16, 5, w).add(&arctan_inverse(-4, 239, w))
}

/// `e = sum 1/k!`; after the terms below `k`, the remainder is below `2 / k!`.
pub(crate) fn e(w: u64) -> Fixed {
    let limit = pow2(w + 8);
    let mut acc = Fixed::zero(w);
    let mut fact = Int::ONE;
    let mut k: u64 = 0;
    while fact <= limit {
        acc.add_term(&Int::ONE, &fact);
        k += 1;
        fact = mul(&fact, &int(k));
    }
    acc.widen(&int(2), &fact);
    acc
}

/// `ln 2 = sum_{k>=1} 1/(k 2^k)`; after `n` terms the remainder is below
/// `1 / ((n + 1) 2^n)`.
pub(crate) fn ln2(w: u64) -> Fixed {
    let n = w + 8;
    let mut acc = Fixed::zero(w);
    for k in 1..=n {
        acc.add_term(&Int::ONE, &mul(&int(k), &pow2(k)));
    }
    acc.widen(&Int::ONE, &mul(&int(n + 1), &pow2(n)));
    acc
}

/// `exp(num / 2^d)` by its Taylor series.
pub(crate) fn exp(num: i64, d: u64, w: u64) -> Fixed {
    let p = Int::from(num);
    let above_x = (num.unsigned_abs() >> d) + 1; // > |x|
    let mut acc = Fixed::zero(w);
    let mut power = Int::ONE; // num^k
    let mut den = Int::ONE; // 2^(d k) k!
    let mut k: u64 = 0;
    loop {
        acc.add_term(&power, &den);
        k += 1;
        power = mul(&power, &p);
        den = mul(&den, &int(k)).checked_shl(d).unwrap();
        // From term k on each term is at most half the previous one.
        if k + 1 >= 2 * above_x && power.abs().checked_shl(w + 8).unwrap() < den {
            break;
        }
    }
    // |R| <= 2 |x^k / k!|.
    acc.widen(&mul(&int(2), &power.abs()), &den);
    acc
}

/// `ln(num / 2^d)` for `num > 0`: `ln x = ln y + j ln 2` with `y = x 2^-j` in
/// `[3/4, 3/2]`, and Mercator's series `ln y = -sum_{k>=1} (1 - y)^k / k`.
pub(crate) fn ln(num: i64, d: u64, w: u64) -> Fixed {
    assert!(num > 0);
    // y = num / 2^e: e = bit_length - 1 puts y in [1, 2); one more if y > 3/2.
    let mut e = u64::from(64 - num.leading_zeros()) - 1;
    if e >= 1 && num > 3i64 << (e - 1) {
        e += 1;
    }
    // 1 - y = b / 2^e with |b| <= 2^(e - 1).
    let b = &pow2(e) - &Int::from(num);
    let n = w + 8;
    let mut acc = Fixed::zero(w);
    let mut power = Int::ONE; // b^k
    let mut den = Int::ONE; // 2^(e k)
    for k in 1..=n {
        power = mul(&power, &b);
        den = den.checked_shl(e).unwrap();
        acc.add_term(&(-&power), &mul(&int(k), &den));
    }
    // |R| <= |1 - y|^(n+1) / ((n + 1)(1 - |1 - y|)) <= 2 |b|^(n+1) / ((n + 1) 2^(e (n+1))).
    let next = mul(&power, &b).abs();
    acc.widen(
        &mul(&int(2), &next),
        &mul(&int(n + 1), &den.checked_shl(e).unwrap()),
    );
    let j = i64::try_from(e).unwrap() - i64::try_from(d).unwrap();
    acc.add(&ln2(w).times(j))
}

/// `atan(p / q)` for `p >= 0`, `q > 0`, at `w` bits or one more.
fn atan_rational(p: &Int, q: &Int, w: u64) -> Fixed {
    let two = int(2);
    if mul(&two, p) <= *q {
        // x <= 1/2: Gregory's series, with remainder below x^(2n+1) / (2n + 1).
        let n = w / 2 + 8;
        let (p2, q2) = (mul(p, p), mul(q, q));
        let (mut pn, mut qn) = (p.clone(), q.clone()); // p^(2k+1), q^(2k+1)
        let mut acc = Fixed::zero(w);
        for k in 0..n {
            let num = if k % 2 == 0 { pn.clone() } else { -pn.clone() };
            acc.add_term(&num, &mul(&int(2 * k + 1), &qn));
            pn = mul(&pn, &p2);
            qn = mul(&qn, &q2);
        }
        acc.widen(&pn, &mul(&int(2 * n + 1), &qn));
        return acc;
    }
    if mul(&int(3), p) <= mul(&int(4), q) {
        // 1/2 < x <= 4/3: atan x = atan(1/2) + atan((2p - q) / (2q + p)), with the
        // second argument in (0, 1/2].
        let first = atan_rational(&Int::ONE, &two, w);
        let second = atan_rational(&(mul(&two, p) - q), &(mul(&two, q) + p), w);
        return first.add(&second);
    }
    // x > 4/3: atan x = pi/2 - atan(q/p), at w + 1 bits (pi / 2 is pi read at w + 1).
    let pi_w = pi(w);
    let half_pi = Fixed {
        lo: pi_w.lo,
        hi: pi_w.hi,
        w: w + 1,
    };
    half_pi.add(&atan_rational(q, p, w + 1).neg())
}

/// `atan(num / 2^d)`.
pub(crate) fn atan(num: i64, d: u64, w: u64) -> Fixed {
    let r = atan_rational(&int(num.unsigned_abs()), &pow2(d), w);
    if num < 0 { r.neg() } else { r }
}

/// `(sin x, cos x)` for `x = num / 2^d`, by their Taylor series.
pub(crate) fn sin_cos(num: i64, d: u64, w: u64) -> (Fixed, Fixed) {
    let p = Int::from(num);
    let above_x = (num.unsigned_abs() >> d) + 1; // > |x|
    let (mut sin, mut cos) = (Fixed::zero(w), Fixed::zero(w));
    let mut power = Int::ONE; // num^k
    let mut den = Int::ONE; // 2^(d k) k!
    let mut k: u64 = 0;
    loop {
        // Term k is x^k / k!, with sign (-1)^(k div 2), in sin (k odd) or cos (k even).
        let signed = if (k / 2) % 2 == 0 {
            power.clone()
        } else {
            -power.clone()
        };
        if k % 2 == 0 {
            cos.add_term(&signed, &den);
        } else {
            sin.add_term(&signed, &den);
        }
        k += 1;
        power = mul(&power, &p);
        den = mul(&den, &int(k)).checked_shl(d).unwrap();
        if k >= 2 * above_x + 2 && power.abs().checked_shl(w + 8).unwrap() < den {
            break;
        }
    }
    // Both series alternate with decreasing terms from here on, so each remainder is
    // below its first omitted term, at most |x^k / k!|.
    let bound = power.abs();
    sin.widen(&bound, &den);
    cos.widen(&bound, &den);
    // |sin x|, |cos x| <= 1, which the kernels use too: near +-1 the rounded sum may
    // reach past it.
    (sin.clamp_unit(), cos.clamp_unit())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn oracles_agree_on_known_values() {
        // pi, e and ln 2 to 30 decimals, as integers scaled by 10^30.
        let ten30 = Int::from(10u64).checked_pow(30).unwrap();
        let known = [
            ("pi", pi(140), "3141592653589793238462643383279"),
            ("e", e(140), "2718281828459045235360287471352"),
            ("ln2", ln2(140), "693147180559945309417232121458"),
        ];
        for (name, f, digits) in known {
            // floor(value 10^30) must equal the known digits: lo 10^30 / 2^w and
            // hi 10^30 / 2^w both floor to them.
            let d = Int::from_decimal_digits(digits).unwrap();
            let lo = mul(&f.lo, &ten30).shr_floor(f.w);
            let hi = mul(&f.hi, &ten30).shr_floor(f.w);
            assert_eq!((lo, hi), (d.clone(), d), "{name}");
        }
        // 4 atan(1) = pi (through atan(1/2) + atan(1/3)), ln 1 = 0 and ln 4 = 2 ln 2.
        let four_atan1 = atan(1, 0, 200).times(4);
        let p = pi(200);
        assert!(four_atan1.lo <= p.hi && p.lo <= four_atan1.hi);
        let zero = ln(1, 0, 100);
        assert!(zero.lo <= Int::ZERO && Int::ZERO <= zero.hi);
        let ln4 = ln(4, 0, 100);
        let two_ln2 = ln2(100).times(2);
        assert!(ln4.lo <= two_ln2.hi && two_ln2.lo <= ln4.hi);
    }
}
