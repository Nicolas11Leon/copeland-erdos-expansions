//! Zero-dependency arbitrary-precision unsigned integer primitives (`ceexp-bigint`, ADR-0015).
//!
//! This crate provides the standalone, `#![forbid(unsafe_code)]`, `wasm32`-clean foundation
//! for the extracted `ceexp` big-integer engine (ADR-0015, B5.3 / #365). Full migration of
//! the NTT/Burnikel–Ziegler/Half-GCD internals from `ceexp_core::bigint` activates once the
//! `v4.1.0` feature PR stack merges into `qa`.
#![forbid(unsafe_code)]

use core::cmp::Ordering;

/// Little-endian base-`2^64` unsigned arbitrary-precision integer (canonical: no trailing zero limbs).
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct BigUint {
    limbs: Vec<u64>,
}

impl BigUint {
    /// Additive identity `0`.
    pub const fn zero() -> Self {
        Self { limbs: Vec::new() }
    }

    /// Construct from a `u64`.
    pub fn from_u64(v: u64) -> Self {
        if v == 0 {
            Self::zero()
        } else {
            Self { limbs: vec![v] }
        }
    }

    /// Construct from little-endian base-`2^64` limbs.
    pub fn from_limbs_le(mut limbs: Vec<u64>) -> Self {
        while limbs.last() == Some(&0) {
            limbs.pop();
        }
        Self { limbs }
    }

    /// Raw little-endian `u64` limbs.
    pub fn limbs_le(&self) -> &[u64] {
        &self.limbs
    }

    /// Returns `true` if `self == 0`.
    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    /// Exact bit length (`0` for `0`).
    pub fn bit_length(&self) -> u64 {
        match self.limbs.last() {
            None => 0,
            Some(&top) => {
                ((self.limbs.len() - 1) as u64) * 64 + u64::from(64 - top.leading_zeros())
            }
        }
    }

    /// Exact addition `self + other`.
    pub fn add(&self, other: &Self) -> Self {
        let n = self.limbs.len().max(other.limbs.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u128;
        for i in 0..n {
            let a = u128::from(*self.limbs.get(i).unwrap_or(&0));
            let b = u128::from(*other.limbs.get(i).unwrap_or(&0));
            let sum = a + b + carry;
            out.push(sum as u64);
            carry = sum >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        Self::from_limbs_le(out)
    }

    /// Exact schoolbook multiplication `self * other`.
    pub fn mul(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.limbs.len() + other.limbs.len()];
        for (i, &a) in self.limbs.iter().enumerate() {
            let mut carry = 0u128;
            for (j, &b) in other.limbs.iter().enumerate() {
                let prod = u128::from(a) * u128::from(b) + u128::from(out[i + j]) + carry;
                out[i + j] = prod as u64;
                carry = prod >> 64;
            }
            out[i + other.limbs.len()] = carry as u64;
        }
        Self::from_limbs_le(out)
    }
}

impl Ord for BigUint {
    fn cmp(&self, other: &Self) -> Ordering {
        self.limbs.len().cmp(&other.limbs.len()).then_with(|| {
            for (a, b) in self.limbs.iter().rev().zip(other.limbs.iter().rev()) {
                match a.cmp(b) {
                    Ordering::Equal => continue,
                    ord => return ord,
                }
            }
            Ordering::Equal
        })
    }
}

impl PartialOrd for BigUint {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn add_mul_and_ordering_multi_limb() {
        let a = BigUint::from_limbs_le(vec![u64::MAX, u64::MAX]);
        let one = BigUint::from_u64(1);
        let sum = a.add(&one);
        assert_eq!(sum.limbs_le(), &[0, 0, 1]);
        assert_eq!(sum.bit_length(), 129);
        assert!(sum > a);

        let sq = sum.mul(&sum);
        assert_eq!(sq.limbs_le(), &[0, 0, 0, 0, 1]);
        assert_eq!(sq.bit_length(), 257);
    }
}
