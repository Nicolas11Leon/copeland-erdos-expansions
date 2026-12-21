//! Divisions of `Int` with divisors of 1 to 4,000 limbs and quotients of up to 4,000,
//! which reach Burnikel and Ziegler's division from 48 limbs and the divide-and-conquer
//! exact division from 320: `a = q b + r` with `0 <= r < b`, checked exactly and by
//! residues modulo four primes computed without the engine; and `div_exact` of a product.
#![no_main]

use ceexp_core::bigint::Int;
use ceexp_fuzz::{Input, add_mod, combine, int_of_limbs, mul_mod, residues, shaped_limbs};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    ceexp_core::threads::lend_to_engine();
    let mut input = Input::new(data);
    let lb = 1 + usize::from(input.u16()) % 4_000;
    let lq = 1 + usize::from(input.u16()) % 4_000;
    let shapes = input.byte();
    let b = int_of_limbs(&shaped_limbs(lb, shapes, input.u64()));
    let q0 = int_of_limbs(&shaped_limbs(lq, shapes >> 3, input.u64()));
    // A remainder below b: 0, 1 (0 when b = 1), b - 1, or one of the given shape.
    let r0 = match input.byte() % 4 {
        0 => Int::ZERO,
        1 => Int::ONE.divmod_floor(&b).unwrap().1,
        2 => &b - &Int::ONE,
        _ => {
            int_of_limbs(&shaped_limbs(lb, shapes >> 5, input.u64()))
                .divmod_floor(&b)
                .unwrap()
                .1
        }
    };
    let a = &q0.checked_mul(&b).unwrap() + &r0;
    let (q, r) = a.divmod_floor(&b).unwrap();
    assert_eq!(q, q0, "quotient");
    assert_eq!(r, r0, "remainder");
    let qb = combine(residues(&q), residues(&b), mul_mod);
    assert_eq!(
        residues(&a),
        combine(qb, residues(&r), add_mod),
        "q b + r modulo the primes"
    );
    let exact = q0.checked_mul(&b).unwrap();
    assert_eq!(exact.div_exact(&b).as_ref(), Some(&q0), "div_exact");
    // Signs: floor division of -a by b.
    let (qn, rn) = (-&a).divmod_floor(&b).unwrap();
    let (qe, re) = if r0.is_zero() {
        (-&q0, Int::ZERO)
    } else {
        (-&q0 - Int::ONE, &b - &r0)
    };
    assert_eq!((qn, rn), (qe, re), "floor division of -a");
});
