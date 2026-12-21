//! Products and squares of `Int` from 2,000 to 40,000 limbs, which go by the
//! number-theoretic transform from about 3,900 limbs on (on three threads from 8,192
//! points), checked by residues modulo four primes computed without the engine, and by
//! the length of the result. The operands take shapes that stress carries.
#![no_main]

use ceexp_fuzz::{Input, combine, int_of_limbs, mul_mod, residues, shaped_limbs};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    ceexp_core::threads::lend_to_engine();
    let mut input = Input::new(data);
    let la = 2_000 + usize::from(input.u16()) % 38_001;
    let lb = 1 + usize::from(input.u16()) % la;
    let shapes = input.byte();
    let a = int_of_limbs(&shaped_limbs(la, shapes, input.u64()));
    let b = int_of_limbs(&shaped_limbs(lb, shapes >> 4, input.u64()));
    let (ra, rb) = (residues(&a), residues(&b));
    let product = a.checked_mul(&b).unwrap();
    assert_eq!(
        residues(&product),
        combine(ra, rb, mul_mod),
        "a b modulo the primes"
    );
    // a < 2^(64 la) and b < 2^(64 lb), with nonzero top limbs.
    let bits = product.bit_length();
    assert!(
        bits <= 64 * (la + lb) as u64 && bits > 64 * (la + lb - 2) as u64,
        "length of a b"
    );
    let square = a.checked_mul(&a).unwrap();
    assert_eq!(
        residues(&square),
        combine(ra, ra, mul_mod),
        "a^2 modulo the primes"
    );
});
