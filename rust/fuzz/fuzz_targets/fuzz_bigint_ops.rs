//! The arithmetic of `Int` on operands of up to 512 limbs, which reach the schoolbook,
//! Karatsuba and Toom-3 products and the basecase and divide-and-conquer divisions,
//! checked by identities and by residues modulo four primes computed without the engine;
//! and every limb kernel of `ceexp-bigint`, the butterflies of the transforms included, at
//! each level that this CPU has, against the scalar mirror, with the level's buffers
//! against guard pages.
#![no_main]

use ceexp_core::bigint::Int;
use ceexp_fuzz::{
    Guarded, Input, add_mod, combine, int_of_bytes, magnitude_limbs, mul_mod, residues, sub_mod,
    tables,
};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    ceexp_core::threads::lend_to_engine();
    let mut input = Input::new(data);
    let flags = input.byte();
    let small = input.u64();
    let split = usize::from(input.u16()) % 4097;
    let a = int_of_bytes(flags & 1 == 1, input.bytes(split));
    let b = int_of_bytes(flags & 2 == 2, input.rest());
    ring(&a, &b);
    division(&a, &b);
    shifts(&a, small);
    radix(&a);
    roots(&a);
    gcd(&a, &b);
    limb_kernels(&a, &b, small, flags & 4 == 4);
    ntt_levels(&a, &b, small, flags & 8 == 8, flags & 4 == 4);
});

fn ring(a: &Int, b: &Int) {
    let (ra, rb) = (residues(a), residues(b));
    let sum = a + b;
    assert_eq!(&sum - b, *a, "(a + b) - b");
    assert_eq!(&sum, &(b + a), "a + b = b + a");
    assert_eq!(
        residues(&sum),
        combine(ra, rb, add_mod),
        "a + b modulo the primes"
    );
    let difference = a - b;
    assert_eq!(&difference + b, *a, "(a - b) + b");
    assert_eq!(difference, -(b - a), "a - b = -(b - a)");
    assert_eq!(
        residues(&difference),
        combine(ra, rb, sub_mod),
        "a - b modulo the primes"
    );
    let product = a.checked_mul(b).unwrap();
    assert_eq!(product, b.checked_mul(a).unwrap(), "a b = b a");
    assert_eq!(
        residues(&product),
        combine(ra, rb, mul_mod),
        "a b modulo the primes"
    );
    let square = a.checked_mul(a).unwrap();
    assert!(!square.is_negative(), "a^2 >= 0");
    assert_eq!(
        residues(&square),
        combine(ra, ra, mul_mod),
        "a^2 modulo the primes"
    );
    assert_eq!(a.checked_pow(2).unwrap(), square, "a^2 by checked_pow");
    if !a.is_zero() {
        assert_eq!(product.div_exact(a).as_ref(), Some(b), "a b / a");
    }
}

fn division(a: &Int, b: &Int) {
    let Some((q, r)) = a.divmod_floor(b) else {
        assert!(b.is_zero(), "divmod_floor refuses only a zero divisor");
        return;
    };
    assert_eq!(&q.checked_mul(b).unwrap() + &r, *a, "q b + r = a");
    // Floor division: the remainder has the sign of the divisor and is smaller.
    if b.is_positive() {
        assert!(!r.is_negative() && r < *b, "0 <= r < b");
    } else {
        assert!(!r.is_positive() && r > *b, "b < r <= 0");
    }
    assert_eq!(a.div_floor(b).as_ref(), Some(&q), "div_floor");
    let ceil = if r.is_zero() {
        q.clone()
    } else {
        &q + &Int::ONE
    };
    assert_eq!(a.div_ceil(b).as_ref(), Some(&ceil), "div_ceil");
    assert_eq!(a.div_floor_ceil(b), Some((q, ceil)), "div_floor_ceil");
}

fn shifts(a: &Int, small: u64) {
    let k = small % 1500;
    let up = a.checked_shl(k).unwrap();
    assert_eq!(up.shr_floor(k), *a, "(a << k) >> k");
    let power = Int::ONE.checked_shl(k).unwrap();
    assert_eq!(up, a.checked_mul(&power).unwrap(), "a << k = a 2^k");
    assert_eq!(
        a.shr_floor(k),
        a.div_floor(&power).unwrap(),
        "a >> k, floor"
    );
    assert_eq!(
        a.shr_ceil(k),
        a.div_ceil(&power).unwrap(),
        "a >> k, ceiling"
    );
    if !a.is_negative() {
        let i = (small >> 16) % (a.bit_length() + 2);
        assert_eq!(a.test_bit(i), a.shr_floor(i).is_odd(), "bit {i}");
    }
    match a.trailing_zeros() {
        None => assert!(a.is_zero(), "only zero has no lowest bit"),
        Some(t) => {
            assert!(a.shr_floor(t).is_odd(), "a >> trailing_zeros is odd");
            assert_eq!(a.shr_floor(t).checked_shl(t).unwrap(), *a, "no bit below");
        }
    }
}

fn radix(a: &Int) {
    let text = a.to_decimal();
    let magnitude = text.strip_prefix('-').unwrap_or(&text);
    assert_eq!(
        text.starts_with('-'),
        a.is_negative(),
        "the sign of the decimal"
    );
    let back = Int::from_decimal_digits(magnitude).expect("decimal digits");
    assert_eq!(back, a.abs(), "decimal round trip");
    assert_eq!(a.to_string(), text, "Display");
    // Hexadecimal from the bytes, without the engine.
    let (_, bytes) = a.to_sign_magnitude_le();
    let mut hex: String = bytes.iter().rev().map(|b| format!("{b:02X}")).collect();
    let trimmed = hex.trim_start_matches('0').len();
    hex.drain(..hex.len() - trimmed);
    if hex.is_empty() {
        hex.push('0');
    }
    let got = a.abs().to_radix_upper(16).expect("radix 16");
    assert_eq!(got, hex, "hexadecimal digits");
}

fn roots(a: &Int) {
    let n = a.abs();
    let s = n.isqrt().expect("isqrt of a non-negative integer");
    assert!(s.checked_mul(&s).unwrap() <= n, "s^2 <= n");
    let s1 = &s + &Int::ONE;
    assert!(s1.checked_mul(&s1).unwrap() > n, "(s + 1)^2 > n");
    for k in [3, 5] {
        let r = n.iroot_floor(k).expect("root of a non-negative integer");
        assert!(r.checked_pow(k).unwrap() <= n, "r^{k} <= n");
        assert!(
            (&r + &Int::ONE).checked_pow(k).unwrap() > n,
            "(r + 1)^{k} > n"
        );
    }
    assert!(
        a.is_negative() == a.isqrt().is_none(),
        "isqrt refuses only negatives"
    );
}

fn gcd(a: &Int, b: &Int) {
    let g = a.gcd(b);
    assert!(!g.is_negative(), "gcd >= 0");
    if g.is_zero() {
        assert!(a.is_zero() && b.is_zero(), "gcd is 0 only for 0 and 0");
        return;
    }
    let (x, rx) = a.divmod_floor(&g).unwrap();
    let (y, ry) = b.divmod_floor(&g).unwrap();
    assert!(rx.is_zero() && ry.is_zero(), "the gcd divides both");
    assert_eq!(x.gcd(&y), Int::ONE, "the cofactors are coprime");
}

/// Every limb kernel at each level against the scalar mirror, on the limbs of `|a|` and
/// `|b|`, cut to a common length where a kernel wants one.
fn limb_kernels(a: &Int, b: &Int, small: u64, at_end: bool) {
    let x = magnitude_limbs(a);
    let y = magnitude_limbs(b);
    let n = x.len().min(y.len());
    let (xs, ys) = (&x[..n], &y[..n]);
    let word = y[0] | 1;
    let shift = (small % 63 + 1) as u32;
    let d = small.max(1);
    // 19 ASCII bytes per value, digits or not: the bytes of b.
    let (_, bytes) = b.to_sign_magnitude_le();
    let digits: Vec<u8> = bytes
        .iter()
        .map(|&c| if c % 5 == 0 { c } else { b'0' + c % 10 })
        .collect();
    let digits = &digits[..19 * (digits.len() / 19)];
    // Every buffer of a level's kernel sits against a guard page; the mirror's do not.
    let g = |v: &[u64]| Guarded::new(v, at_end);
    let zeros = |len: usize| Guarded::new(&vec![0u64; len], at_end);
    let tables = tables();
    let scalar = tables[0];
    for table in &tables[1..] {
        let level = table.level().name();
        let (gxs, gys, gx, gy) = (g(xs), g(ys), g(&x), g(&y));
        let mut want = vec![0; n];
        let mut got = zeros(n);
        assert_eq!(
            table.add_n(&mut got, &gxs, &gys),
            scalar.add_n(&mut want, xs, ys),
            "add_n {level}"
        );
        assert_eq!(got[..], want[..], "add_n {level}");
        assert_eq!(
            table.sub_n(&mut got, &gxs, &gys),
            scalar.sub_n(&mut want, xs, ys),
            "sub_n {level}"
        );
        assert_eq!(got[..], want[..], "sub_n {level}");
        let (mut gg, mut w) = (g(xs), xs.to_vec());
        assert_eq!(
            table.add_n_in(&mut gg, &gys),
            scalar.add_n_in(&mut w, ys),
            "add_n_in {level}"
        );
        assert_eq!(gg[..], w[..], "add_n_in {level}");
        let (mut gg, mut w) = (g(xs), xs.to_vec());
        assert_eq!(
            table.sub_n_in(&mut gg, &gys),
            scalar.sub_n_in(&mut w, ys),
            "sub_n_in {level}"
        );
        assert_eq!(gg[..], w[..], "sub_n_in {level}");
        assert_eq!(
            table.mul_1(&mut got, &gxs, word),
            scalar.mul_1(&mut want, xs, word),
            "mul_1 {level}"
        );
        assert_eq!(got[..], want[..], "mul_1 {level}");
        let (mut gg, mut w) = (g(xs), xs.to_vec());
        assert_eq!(
            table.mul_1_in(&mut gg, word),
            scalar.mul_1_in(&mut w, word),
            "mul_1_in {level}"
        );
        assert_eq!(gg[..], w[..], "mul_1_in {level}");
        let (mut gg, mut w) = (g(ys), ys.to_vec());
        assert_eq!(
            table.addmul_1(&mut gg, &gxs, word),
            scalar.addmul_1(&mut w, xs, word),
            "addmul_1 {level}"
        );
        assert_eq!(gg[..], w[..], "addmul_1 {level}");
        let (mut gg, mut w) = (g(ys), ys.to_vec());
        assert_eq!(
            table.submul_1(&mut gg, &gxs, word),
            scalar.submul_1(&mut w, xs, word),
            "submul_1 {level}"
        );
        assert_eq!(gg[..], w[..], "submul_1 {level}");
        let (mut gg, mut w) = (zeros(x.len() + y.len()), vec![0; x.len() + y.len()]);
        table.mul_basecase(&mut gg, &gx, &gy);
        scalar.mul_basecase(&mut w, &x, &y);
        assert_eq!(gg[..], w[..], "mul_basecase {level}");
        let (mut gg, mut w) = (zeros(2 * x.len()), vec![0; 2 * x.len()]);
        table.sqr_basecase(&mut gg, &gx);
        scalar.sqr_basecase(&mut w, &x);
        assert_eq!(gg[..], w[..], "sqr_basecase {level}");
        let mut w = [y.clone(), y.clone()].concat();
        w.resize(2 * x.len(), 0);
        let mut gg = g(&w);
        assert_eq!(
            table.sqr_diag_addlsh1(&mut gg, &gx),
            scalar.sqr_diag_addlsh1(&mut w, &x),
            "sqr_diag_addlsh1 {level}"
        );
        assert_eq!(gg[..], w[..], "sqr_diag_addlsh1 {level}");
        let (mut gg, mut w) = (zeros(x.len()), vec![0; x.len()]);
        assert_eq!(
            table.shl_bits(&mut gg, &gx, shift),
            scalar.shl_bits(&mut w, &x, shift),
            "shl_bits {level}"
        );
        assert_eq!(gg[..], w[..], "shl_bits {level}");
        assert_eq!(
            table.shr_bits(&mut gg, &gx, shift),
            scalar.shr_bits(&mut w, &x, shift),
            "shr_bits {level}"
        );
        assert_eq!(gg[..], w[..], "shr_bits {level}");
        assert_eq!(
            table.divrem_1(&mut gg, &gx, d),
            scalar.divrem_1(&mut w, &x, d),
            "divrem_1 {level}"
        );
        assert_eq!(gg[..], w[..], "divrem_1 {level}");
        assert_eq!(
            table.divexact_by3(&mut gg, &gx),
            scalar.divexact_by3(&mut w, &x),
            "divexact_by3 {level}"
        );
        assert_eq!(gg[..], w[..], "divexact_by3 {level}");
        let values = digits.len() / 19;
        let (mut gg, mut w) = (zeros(values), vec![0; values]);
        let gd = Guarded::new(digits, at_end);
        assert_eq!(
            table.decimal_chunks(&mut gg, &gd),
            scalar.decimal_chunks(&mut w, digits),
            "decimal_chunks {level}"
        );
        assert_eq!(gg[..], w[..], "decimal_chunks {level}");
    }
    // The mirror against the integers of the engine, on a few kernels.
    let mut q = vec![0; x.len()];
    let r = scalar.divrem_1(&mut q, &x, d);
    let (eq, er) = a.abs().divmod_floor(&Int::from(d)).unwrap();
    assert_eq!(Int::from_limbs_le(&q), eq, "divrem_1 quotient against Int");
    assert_eq!(Int::from(r), er, "divrem_1 remainder against Int");
}

/// The moduli of the butterflies: the three primes of the transforms of `bigint::ntt`,
/// other moduli `c 2^k + 1` with `k >= 32`, which the vector versions take, and moduli that
/// they leave to the mirror (`k < 32`, 1 and 0).
const NTT_MODULI: [u64; 10] = [
    (27 << 56) + 1,
    (69 << 55) + 1,
    (177 << 54) + 1,
    (1 << 32) + 1,
    (1 << 63) + 1,
    0xffff_ffff_0000_0001,
    (3 << 31) + 1,
    998_244_353,
    1,
    0,
];

/// The butterflies of the transforms at each level against the scalar mirror, with the
/// level's buffers against guard pages: points from the limbs of `|a|`, and roots from
/// those of `|b|`, cycled to whole blocks. Unless `raw`, the points lie below `4p` and the
/// roots below `p`, with their factors of Shoup's, as in the transforms; with `raw`, the
/// limbs come as they are, since the kernels are defined for any input. The modulus is one
/// of [`NTT_MODULI`], or any limb.
fn ntt_levels(a: &Int, b: &Int, small: u64, raw: bool, at_end: bool) {
    let x = magnitude_limbs(a);
    let y = magnitude_limbs(b);
    let p = match (small >> 40) % 11 {
        10 => small,
        i => NTT_MODULI[i as usize],
    };
    // The vector versions take the halves that are multiples of 4; 1, 2 and 6 go to the
    // mirror's code.
    let half = [1, 2, 4, 6, 8, 12, 16, 32, 64, 256][((small >> 48) % 10) as usize];
    let blocks = 1 + ((small >> 56) % 6) as usize;
    let four_p = p.saturating_mul(4);
    let points: Vec<u64> = (0..2 * half * blocks)
        .map(|i| {
            let v = x[i % x.len()];
            if raw || four_p == 0 { v } else { v % four_p }
        })
        .collect();
    let roots: Vec<u64> = (0..blocks)
        .flat_map(|j| {
            let (w, ws) = (y[2 * j % y.len()], y[(2 * j + 1) % y.len()]);
            if raw || p == 0 {
                [w, ws]
            } else {
                let w = w % p;
                [w, ((u128::from(w) << 64) / u128::from(p)) as u64]
            }
        })
        .collect();
    let tables = tables();
    let scalar = tables[0];
    let mut forward = points.clone();
    scalar.ntt_forward_level(&mut forward, &roots, half, p);
    let mut backward = points.clone();
    scalar.ntt_backward_level(&mut backward, &roots, half, p);
    let groots = Guarded::new(&roots, at_end);
    for table in &tables[1..] {
        let level = table.level().name();
        let mut got = Guarded::new(&points, at_end);
        table.ntt_forward_level(&mut got, &groots, half, p);
        assert_eq!(
            got[..],
            forward[..],
            "ntt_forward_level {level}, p = {p:#x}, half {half}"
        );
        let mut got = Guarded::new(&points, at_end);
        table.ntt_backward_level(&mut got, &groots, half, p);
        assert_eq!(
            got[..],
            backward[..],
            "ntt_backward_level {level}, p = {p:#x}, half {half}"
        );
    }
}
