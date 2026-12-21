//! The gcd of `Int` with operands of up to 3,000 limbs, which reach the binary gcd, the
//! Lehmer steps from three limbs and the half-gcd from 400: for `a = g x` and `b = g y`,
//! the gcd divides both, is a multiple of `g`, and leaves coprime cofactors. Up to 400
//! limbs it must also equal the gcd of Euclid's algorithm on divisions, which shares no
//! code with the Lehmer steps.
#![no_main]

use ceexp_core::bigint::Int;
use ceexp_fuzz::{Input, int_of_limbs, shaped_limbs};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    ceexp_core::threads::lend_to_engine();
    let mut input = Input::new(data);
    let lg = 1 + usize::from(input.u16()) % 1_000;
    let lx = 1 + usize::from(input.u16()) % 2_000;
    let ly = 1 + usize::from(input.u16()) % 2_000;
    let shapes = input.byte();
    let g = int_of_limbs(&shaped_limbs(lg, shapes, input.u64()));
    let x = int_of_limbs(&shaped_limbs(lx, shapes >> 3, input.u64()));
    let y = int_of_limbs(&shaped_limbs(ly, shapes >> 5, input.u64()));
    let a = g.checked_mul(&x).unwrap();
    let b = g.checked_mul(&y).unwrap();
    // Signs do not change the gcd.
    let (a, b) = match input.byte() % 4 {
        0 => (a, b),
        1 => (-a, b),
        2 => (a, -b),
        _ => (-a, -b),
    };
    let d = a.gcd(&b);
    assert!(d.is_positive(), "gcd > 0");
    assert_eq!(d, b.gcd(&a), "gcd(a, b) = gcd(b, a)");
    let (u, ru) = a.divmod_floor(&d).unwrap();
    let (v, rv) = b.divmod_floor(&d).unwrap();
    assert!(ru.is_zero() && rv.is_zero(), "the gcd divides both");
    assert!(d.divmod_floor(&g).unwrap().1.is_zero(), "g divides the gcd");
    assert_eq!(u.gcd(&v), Int::ONE, "coprime cofactors");
    if a.bit_length().min(b.bit_length()) <= 64 * 400 {
        assert_eq!(d, euclid(a.abs(), b.abs()), "Euclid's gcd");
    }
});

fn euclid(mut a: Int, mut b: Int) -> Int {
    while !b.is_zero() {
        let r = a.divmod_floor(&b).unwrap().1;
        a = b;
        b = r;
    }
    a
}
