//! Modular powers: `powmod_batch` of `ceexp-bigint` at each level that this CPU has (AVX2 and
//! FMA on x86_64, NEON on aarch64) against the scalar mirror and against powers on `u128`,
//! on moduli below `2^50`, the bound of those versions, and below `2^52`, near `2^62`,
//! `2^63` and `2^64`; `power_residue_batch` of `ceexp_core` on any moduli, even ones
//! included, against `pow(base, n, n)` on `u128`; and `Int::pow_mod` against squarings.
#![no_main]

use ceexp_core::bigint::Int;
use ceexp_core::operators::power_residue_batch;
use ceexp_fuzz::{Guarded, Input, pow_mod_u64, tables};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    ceexp_core::threads::lend_to_engine();
    let mut input = Input::new(data);
    let base = match input.byte() % 4 {
        0 => 2,
        1 => 3,
        2 => 10,
        _ => input.u64(),
    };
    let lanes = 1 + usize::from(input.byte()) % 100;
    let mut moduli = Vec::with_capacity(lanes);
    let mut exps = Vec::with_capacity(lanes);
    for _ in 0..lanes {
        let raw = input.u64();
        let top = match input.byte() % 6 {
            0 => 50,
            1 => 52,
            2 => 62,
            3 => 63,
            4 => 64,
            _ => 1 + (raw >> 58) as u32,
        };
        let m = if top >= 64 {
            raw
        } else {
            raw & ((1u64 << top) - 1)
        };
        moduli.push((m | 1).max(3));
        let e = input.u64();
        exps.push(e >> (input.byte() % 64));
    }
    let tables = tables();
    let mut want = vec![0; lanes];
    tables[0].powmod_batch(&mut want, base, &exps, &moduli);
    for ((&w, &e), &m) in want.iter().zip(&exps).zip(&moduli) {
        assert_eq!(
            w,
            pow_mod_u64(base, e, m),
            "scalar mirror: {base}^{e} mod {m}"
        );
    }
    // Each level's buffers sit against guard pages (see Guarded).
    let at_end = input.byte() & 1 == 1;
    let (gexps, gmoduli) = (Guarded::new(&exps, at_end), Guarded::new(&moduli, at_end));
    for table in &tables[1..] {
        let mut got = Guarded::new(&vec![0u64; lanes], at_end);
        table.powmod_batch(&mut got, base, &gexps, &gmoduli);
        assert_eq!(
            got[..],
            want[..],
            "powmod_batch at the level {}",
            table.level().name()
        );
    }
    // power_residue_batch: base^n mod n, any n >= 1.
    let ns: Vec<u64> = exps
        .iter()
        .zip(&moduli)
        .map(|(&e, &m)| (m ^ (e & 1)).max(1))
        .collect();
    let residues = power_residue_batch(&ns, base).unwrap();
    for (&r, &n) in residues.iter().zip(&ns) {
        assert_eq!(
            r,
            pow_mod_u64(base, n, n),
            "power_residue_batch: {base}^{n} mod {n}"
        );
    }
    // Int::pow_mod on a few limbs, against squarings with products and divisions.
    let m = Int::from_limbs_le(&moduli[..lanes.min(6)]);
    if m > Int::ONE {
        let b = Int::from_limbs_le(&exps[..lanes.min(3)]);
        let e = Int::from(exps[lanes - 1] >> 48);
        assert_eq!(
            b.pow_mod(&e, &m),
            Some(squarings(&b, exps[lanes - 1] >> 48, &m)),
            "Int::pow_mod"
        );
    }
});

fn squarings(b: &Int, mut e: u64, m: &Int) -> Int {
    let reduce = |x: Int| x.divmod_floor(m).unwrap().1;
    let mut base = reduce(b.clone());
    let mut acc = reduce(Int::ONE);
    while e > 0 {
        if e & 1 == 1 {
            acc = reduce(acc.checked_mul(&base).unwrap());
        }
        base = reduce(base.checked_mul(&base).unwrap());
        e >>= 1;
    }
    acc
}
