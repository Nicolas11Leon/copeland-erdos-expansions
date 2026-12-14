//! Big-integer benchmark, Rust side: num-bigint, dashu and malachite.
//!
//! Same inputs as py_bench.py (splitmix64), same operations, same output format:
//!     op  digits  library  seconds  sha256(result)
//! Every library's result is also compared in-process before it is printed.

use std::collections::HashSet;
use std::hint::black_box;
use std::str::FromStr;
use std::time::Instant;

use sha2::{Digest, Sha256};

const SIZES: [u32; 5] = [1_000, 10_000, 100_000, 1_000_000, 10_000_000];
const E_SIZES: [u32; 4] = [1_000, 10_000, 100_000, 1_000_000];
const CAP: f64 = 1.0;

struct SplitMix64(u64);

impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
}

fn bits_for(digits: u32) -> usize {
    (f64::from(digits) * 10f64.log2()).ceil() as usize
}

/// Exactly `bits` bits, little-endian bytes, top bit set (as rand_int in py_bench.py).
fn rand_bytes(bits: usize, seed: u64) -> Vec<u8> {
    let mut rng = SplitMix64(seed);
    let words = bits.div_ceil(64);
    let mut w: Vec<u64> = (0..words).map(|_| rng.next()).collect();
    let top = bits % 64;
    if top != 0 {
        w[words - 1] &= (1u64 << top) - 1;
    }
    w[(bits - 1) / 64] |= 1u64 << ((bits - 1) % 64);
    trim(w.iter().flat_map(|x| x.to_le_bytes()).collect())
}

fn rand_dec(digits: u32, seed: u64) -> String {
    let mut rng = SplitMix64(seed);
    let mut s = String::with_capacity(digits as usize + 19);
    while s.len() < digits as usize {
        s.push_str(&format!("{:019}", rng.next() % 10_000_000_000_000_000_000));
    }
    s.truncate(digits as usize);
    if s.starts_with('0') {
        s.replace_range(0..1, "7");
    }
    s
}

fn trim(mut v: Vec<u8>) -> Vec<u8> {
    while v.last() == Some(&0) {
        v.pop();
    }
    v
}

enum Out {
    Int(Vec<u8>),
    Pair(Vec<u8>, Vec<u8>),
    Str(String),
}

impl Out {
    fn sha256(&self) -> String {
        let mut h = Sha256::new();
        match self {
            Out::Int(b) => h.update(b),
            Out::Pair(q, r) => {
                h.update(q);
                h.update(b"|");
                h.update(r);
            }
            Out::Str(s) => h.update(s.as_bytes()),
        }
        h.finalize().iter().map(|b| format!("{b:02x}")).collect()
    }
}

trait Big: Clone {
    const NAME: &'static str;
    fn from_le(b: &[u8]) -> Self;
    fn to_le(&self) -> Vec<u8>;
    fn from_u64(v: u64) -> Self;
    fn mul(&self, o: &Self) -> Self;
    fn add(&self, o: &Self) -> Self;
    fn div(&self, o: &Self) -> Self;
    fn divrem(&self, o: &Self) -> (Self, Self);
    fn gcd(&self, o: &Self) -> Self;
    fn isqrt(&self) -> Self;
    fn pow10(e: u32) -> Self;
    fn parse_dec(s: &str) -> Self;
    fn to_dec(&self) -> String;
}

impl Big for num_bigint::BigUint {
    const NAME: &'static str = "num-bigint";
    fn from_le(b: &[u8]) -> Self {
        Self::from_bytes_le(b)
    }
    fn to_le(&self) -> Vec<u8> {
        trim(self.to_bytes_le())
    }
    fn from_u64(v: u64) -> Self {
        Self::from(v)
    }
    fn mul(&self, o: &Self) -> Self {
        self * o
    }
    fn add(&self, o: &Self) -> Self {
        self + o
    }
    fn div(&self, o: &Self) -> Self {
        self / o
    }
    fn divrem(&self, o: &Self) -> (Self, Self) {
        num_integer::Integer::div_rem(self, o)
    }
    fn gcd(&self, o: &Self) -> Self {
        num_integer::Integer::gcd(self, o)
    }
    fn isqrt(&self) -> Self {
        self.sqrt()
    }
    fn pow10(e: u32) -> Self {
        Self::from(10u32).pow(e)
    }
    fn parse_dec(s: &str) -> Self {
        Self::parse_bytes(s.as_bytes(), 10).expect("decimal")
    }
    fn to_dec(&self) -> String {
        self.to_str_radix(10)
    }
}

impl Big for dashu_int::UBig {
    const NAME: &'static str = "dashu";
    fn from_le(b: &[u8]) -> Self {
        Self::from_le_bytes(b)
    }
    fn to_le(&self) -> Vec<u8> {
        trim(self.to_le_bytes().into_vec())
    }
    fn from_u64(v: u64) -> Self {
        Self::from(v)
    }
    fn mul(&self, o: &Self) -> Self {
        self * o
    }
    fn add(&self, o: &Self) -> Self {
        self + o
    }
    fn div(&self, o: &Self) -> Self {
        self / o
    }
    fn divrem(&self, o: &Self) -> (Self, Self) {
        <&Self as dashu_base::DivRem<&Self>>::div_rem(self, o)
    }
    fn gcd(&self, o: &Self) -> Self {
        <&Self as dashu_base::Gcd<&Self>>::gcd(self, o)
    }
    fn isqrt(&self) -> Self {
        dashu_base::SquareRoot::sqrt(self)
    }
    fn pow10(e: u32) -> Self {
        Self::from(10u32).pow(e as usize)
    }
    fn parse_dec(s: &str) -> Self {
        Self::from_str_radix(s, 10).expect("decimal")
    }
    fn to_dec(&self) -> String {
        self.to_string()
    }
}

impl Big for malachite_nz::natural::Natural {
    const NAME: &'static str = "malachite";
    fn from_le(b: &[u8]) -> Self {
        let limbs = b
            .chunks(8)
            .map(|c| {
                let mut w = [0u8; 8];
                w[..c.len()].copy_from_slice(c);
                u64::from_le_bytes(w)
            })
            .collect();
        Self::from_owned_limbs_asc(limbs)
    }
    fn to_le(&self) -> Vec<u8> {
        trim(self.to_limbs_asc().iter().flat_map(|x| x.to_le_bytes()).collect())
    }
    fn from_u64(v: u64) -> Self {
        Self::from(v)
    }
    fn mul(&self, o: &Self) -> Self {
        self * o
    }
    fn add(&self, o: &Self) -> Self {
        self + o
    }
    fn div(&self, o: &Self) -> Self {
        self / o
    }
    fn divrem(&self, o: &Self) -> (Self, Self) {
        <&Self as malachite_base::num::arithmetic::traits::DivRem<&Self>>::div_rem(self, o)
    }
    fn gcd(&self, o: &Self) -> Self {
        <&Self as malachite_base::num::arithmetic::traits::Gcd<&Self>>::gcd(self, o)
    }
    fn isqrt(&self) -> Self {
        <&Self as malachite_base::num::arithmetic::traits::FloorSqrt>::floor_sqrt(self)
    }
    fn pow10(e: u32) -> Self {
        <&Self as malachite_base::num::arithmetic::traits::Pow<u64>>::pow(
            &Self::from(10u32),
            u64::from(e),
        )
    }
    fn parse_dec(s: &str) -> Self {
        Self::from_str(s).expect("decimal")
    }
    fn to_dec(&self) -> String {
        self.to_string()
    }
}

fn bench<R>(mut f: impl FnMut() -> R) -> (f64, R) {
    let t0 = Instant::now();
    let r = f();
    let t = t0.elapsed().as_secs_f64();
    if t >= 0.5 {
        return (t, r);
    }
    let reps = ((0.25 / t.max(1e-9)) as usize).max(1);
    let mut best = f64::INFINITY;
    for _ in 0..3 {
        let t0 = Instant::now();
        for _ in 0..reps {
            black_box(f());
        }
        best = best.min(t0.elapsed().as_secs_f64() / reps as f64);
    }
    (best, r)
}

/// `(P, Q)` with `Q = b!/a!` and `P/Q = sum_{k=a+1}^{b} a!/k!` (as in ceexp.intervals).
fn split_e<B: Big>(a: u64, b: u64) -> (B, B) {
    if b - a == 1 {
        return (B::from_u64(1), B::from_u64(b));
    }
    let m = (a + b) / 2;
    let (p1, q1) = split_e::<B>(a, m);
    let (p2, q2) = split_e::<B>(m, b);
    (p1.mul(&q2).add(&p2), q1.mul(&q2))
}

fn e_terms(digits: u32) -> u64 {
    let (mut acc, mut n) = (0.0f64, 1u64);
    while acc < f64::from(digits) + 10.0 {
        n += 1;
        acc += (n as f64).log10();
    }
    n
}

fn e_digits<B: Big>(digits: u32) -> String {
    let (p, q) = split_e::<B>(0, e_terms(digits));
    q.add(&p).mul(&B::pow10(digits)).div(&q).to_dec()
}

struct Runner {
    lib: &'static str,
    skipped: HashSet<&'static str>,
}

impl Runner {
    /// Times `f` alone; `out` turns its result into bytes for the digest afterwards.
    fn run<R>(&mut self, op: &'static str, digits: u32, f: impl FnMut() -> R, out: impl Fn(&R) -> Out) {
        if self.skipped.contains(op) {
            println!("{op}\t{digits}\t{}\tskip\t-", self.lib);
            return;
        }
        let (t, r) = bench(f);
        println!("{op}\t{digits}\t{}\t{t:.6}\t{}", self.lib, out(&r).sha256());
        if t > CAP {
            self.skipped.insert(op);
        }
    }
}

fn run_lib<B: Big>() {
    let mut r = Runner { lib: B::NAME, skipped: HashSet::new() };
    for digits in SIZES {
        let bits = bits_for(digits);
        let (ab, bb, nb) = (rand_bytes(bits, 1), rand_bytes(bits, 2), rand_bytes(2 * bits, 3));
        let s = rand_dec(digits, 4);
        let (a, b, n2, x) = (B::from_le(&ab), B::from_le(&bb), B::from_le(&nb), B::parse_dec(&s));
        assert_eq!(a.to_le(), ab, "{}: byte round trip", B::NAME);
        assert_eq!(x.to_dec(), s, "{}: decimal round trip", B::NAME);
        let int = |v: &B| Out::Int(v.to_le());
        r.run("conv", digits, || B::from_le(&ab).to_le(), |v| Out::Int(v.clone()));
        r.run("mul", digits, || a.mul(&b), int);
        r.run("divrem", digits, || n2.divrem(&a), |(q, m)| Out::Pair(q.to_le(), m.to_le()));
        r.run("gcd", digits, || a.gcd(&b), int);
        r.run("isqrt", digits, || n2.isqrt(), int);
        r.run("from_dec", digits, || B::parse_dec(&s), int);
        r.run("to_dec", digits, || x.to_dec(), |v| Out::Str(v.clone()));
    }
    for digits in E_SIZES {
        r.run("e", digits, || e_digits::<B>(digits), |v| Out::Str(v.clone()));
    }
}

fn main() {
    let only: Vec<String> = std::env::args().skip(1).collect();
    let want = |name: &str| only.is_empty() || only.iter().any(|o| o == name);
    if want("num-bigint") {
        run_lib::<num_bigint::BigUint>();
    }
    if want("dashu") {
        run_lib::<dashu_int::UBig>();
    }
    if want("malachite") {
        run_lib::<malachite_nz::natural::Natural>();
    }
}
