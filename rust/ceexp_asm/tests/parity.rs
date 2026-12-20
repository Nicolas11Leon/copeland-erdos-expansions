//! Every version of every kernel against the scalar mirror (#292, ADR-0012).
//!
//! For each level that the CPU and the build have ([`dispatch::kernels_for`]), each
//! kernel of the level's table must return the bits of the function of the same name in
//! `ceexp_asm::scalar`, on random limbs biased towards the values that make carries and
//! borrows ripple, and on lengths around the unrolling of the assembly loops. The CI runs
//! these tests at each level of `CEEXP_ASM_MODE`, on CPUs emulated by QEMU and by Intel
//! SDE, and under Miri without the feature `asm`.
//!
//! The environment variable `PROPTEST_CASES` replaces the number of cases of every
//! property; a deep run is
//!
//! ```text
//! PROPTEST_CASES=100000 cargo test -p ceexp_asm --release --test parity
//! ```

use ceexp_asm::dispatch::{self, Kernels, Level};
use ceexp_asm::scalar;
use proptest::prelude::*;

/// `cases` cases per property (a few under Miri), or `PROPTEST_CASES` when it is set.
/// Failing cases are reported, not written to disk.
fn config(cases: u32) -> ProptestConfig {
    let cases = std::env::var("PROPTEST_CASES")
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(if cfg!(miri) { 4 } else { cases });
    ProptestConfig {
        cases,
        failure_persistence: None,
        ..ProptestConfig::default()
    }
}

/// The tables of the levels that this CPU and this build have, from the lowest.
fn tables() -> Vec<&'static Kernels> {
    let tables: Vec<_> = Level::ALL
        .into_iter()
        .filter_map(dispatch::kernels_for)
        .collect();
    assert_eq!(tables[0].level(), Level::Scalar);
    tables
}

/// A limb, often one of the values that make carries and borrows ripple.
fn limb() -> impl Strategy<Value = u64> {
    prop_oneof![
        3 => any::<u64>(),
        1 => Just(0u64),
        1 => Just(u64::MAX),
        1 => Just(1u64),
        1 => Just(u64::MAX - 1),
        1 => (0u32..64).prop_map(|k| 1u64 << k),
        1 => (0u32..64).prop_map(|k| u64::MAX >> k),
    ]
}

/// A length: short ones, which the assembly loops handle in their tails, and some around
/// multiples of their unrolling. Under Miri, which interprets the scalar mirror only (it
/// cannot run inline assembly), short ones suffice and keep the job short.
fn length() -> BoxedStrategy<usize> {
    if cfg!(miri) {
        return (0usize..=9).boxed();
    }
    prop_oneof![
        3 => 0usize..=17,
        1 => 0usize..=70,
        1 => prop::sample::select(vec![31usize, 32, 33, 63, 64, 65, 127, 128, 129, 512]),
    ]
    .boxed()
}

/// The length of an operand of a product: short ones, which the rows take in their tails,
/// and longer ones up to the 128 limbs of the basecase and a little beyond.
fn product_length() -> BoxedStrategy<usize> {
    if cfg!(miri) {
        return (0usize..=5).boxed();
    }
    prop_oneof![3 => 0usize..=17, 1 => 0usize..=136].boxed()
}

/// Two numbers of independent lengths.
fn operands() -> impl Strategy<Value = (Vec<u64>, Vec<u64>)> {
    (product_length(), product_length()).prop_flat_map(|(n, m)| {
        (
            prop::collection::vec(limb(), n),
            prop::collection::vec(limb(), m),
        )
    })
}

/// Two numbers of the same length.
fn pair() -> impl Strategy<Value = (Vec<u64>, Vec<u64>)> {
    length().prop_flat_map(|n| {
        (
            prop::collection::vec(limb(), n),
            prop::collection::vec(limb(), n),
        )
    })
}

/// The moduli of the butterflies of the number-theoretic transforms: the three primes of
/// `ceexp_core`; other moduli `c 2^k + 1` with `k >= 32`, which the vector versions take,
/// up to `2^64 - 2^32 + 1`, where `2p` wraps around; and moduli that they leave to the
/// mirror, from `3 2^31 + 1`, just below their form, down to 0.
const NTT_MODULI: [u64; 11] = [
    (27 << 56) + 1,
    (69 << 55) + 1,
    (177 << 54) + 1,
    (1 << 32) + 1,
    (3 << 40) + 1,
    (1 << 63) + 1,
    0xffff_ffff_0000_0001,
    (3 << 31) + 1,
    998_244_353,
    1,
    0,
];

/// `floor(w 2^64 / p)`, the factor of Shoup's of a root `w < p`; 0 for `p = 0`.
fn shoup(w: u64, p: u64) -> u64 {
    if p == 0 {
        return 0;
    }
    ((u128::from(w) << 64) / u128::from(p)) as u64
}

/// A point of a butterfly modulo `p`: mostly below `4p`, the bound of the forward
/// butterflies, and sometimes any limb, or one at the edges of the bounds.
fn ntt_point(p: u64) -> impl Strategy<Value = u64> {
    let four_p = p.saturating_mul(4);
    let two_p = p.wrapping_mul(2);
    prop_oneof![
        4 => 0..=four_p.saturating_sub(1),
        1 => any::<u64>(),
        1 => prop::sample::select(vec![
            0,
            1,
            two_p.wrapping_sub(1),
            two_p,
            four_p.wrapping_sub(1),
            u64::MAX,
        ]),
    ]
}

/// A root modulo `p` and its factor: mostly a root below `p` with its factor of Shoup's,
/// and sometimes any two limbs.
fn ntt_root(p: u64) -> impl Strategy<Value = [u64; 2]> {
    prop_oneof![
        3 => (0..p.max(1)).prop_map(move |w| [w, shoup(w, p)]),
        1 => any::<[u64; 2]>(),
    ]
}

/// A level of butterflies: the modulus, the half of the blocks, the points and the roots.
/// Halves from 4 points on take the vector versions, and blocks from 1 to 6 their outer
/// loop; under Miri, which interprets the mirror only, short ones suffice.
fn ntt_level() -> impl Strategy<Value = (u64, usize, Vec<u64>, Vec<u64>)> {
    let (halves, blocks) = if cfg!(miri) {
        (vec![1usize, 2, 4], 1usize..=2)
    } else {
        (vec![1, 2, 4, 8, 12, 16, 32, 64, 256], 1..=6)
    };
    (
        prop::sample::select(NTT_MODULI.to_vec()),
        prop::sample::select(halves),
        blocks,
    )
        .prop_flat_map(|(p, half, blocks)| {
            (
                Just(p),
                Just(half),
                prop::collection::vec(ntt_point(p), 2 * half * blocks),
                prop::collection::vec(ntt_root(p), blocks).prop_map(|roots| roots.concat()),
            )
        })
}

/// Runs `kernel` of every table on copies of the same inputs, and compares each result,
/// and the output slice, with those of the scalar mirror.
fn agree<T: PartialEq + std::fmt::Debug>(
    name: &str,
    out: &[u64],
    scalar: impl Fn(&mut [u64]) -> T,
    kernel: impl Fn(&Kernels, &mut [u64]) -> T,
) -> Result<(), TestCaseError> {
    let mut want_out = out.to_vec();
    let want = scalar(&mut want_out);
    for table in tables() {
        let mut got_out = out.to_vec();
        let got = kernel(table, &mut got_out);
        prop_assert_eq!(
            (&got, &got_out),
            (&want, &want_out),
            "{} at level {:?}",
            name,
            table.level()
        );
    }
    Ok(())
}

proptest! {
    #![proptest_config(config(256))]

    #[test]
    fn ntt_levels_agree_with_the_scalar_mirror((p, half, points, roots) in ntt_level()) {
        agree(
            "ntt_forward_level",
            &points,
            |o| scalar::ntt_forward_level(o, &roots, half, p),
            |k, o| k.ntt_forward_level(o, &roots, half, p),
        )?;
        agree(
            "ntt_backward_level",
            &points,
            |o| scalar::ntt_backward_level(o, &roots, half, p),
            |k, o| k.ntt_backward_level(o, &roots, half, p),
        )?;
    }

    #[test]
    fn add_and_sub_agree_with_the_scalar_mirror((a, b) in pair()) {
        let zero = vec![0u64; a.len()];
        agree("add_n", &zero, |r| scalar::add_n(r, &a, &b), |k, r| k.add_n(r, &a, &b))?;
        agree("sub_n", &zero, |r| scalar::sub_n(r, &a, &b), |k, r| k.sub_n(r, &a, &b))?;
        agree("add_n_in", &a, |r| scalar::add_n_in(r, &b), |k, r| k.add_n_in(r, &b))?;
        agree("sub_n_in", &a, |r| scalar::sub_n_in(r, &b), |k, r| k.sub_n_in(r, &b))?;
    }

    #[test]
    fn products_by_a_limb_agree_with_the_scalar_mirror((a, r) in pair(), b in limb()) {
        let zero = vec![0u64; a.len()];
        agree("mul_1", &zero, |o| scalar::mul_1(o, &a, b), |k, o| k.mul_1(o, &a, b))?;
        agree("mul_1_in", &a, |o| scalar::mul_1_in(o, b), |k, o| k.mul_1_in(o, b))?;
        agree("addmul_1", &r, |o| scalar::addmul_1(o, &a, b), |k, o| k.addmul_1(o, &a, b))?;
        agree("submul_1", &r, |o| scalar::submul_1(o, &a, b), |k, o| k.submul_1(o, &a, b))?;
    }
}

proptest! {
    #![proptest_config(config(128))]

    #[test]
    fn basecase_products_agree_with_the_scalar_mirror((a, b) in operands(), fill in limb()) {
        // The result starts as garbage, which every version must overwrite.
        let out = vec![fill; a.len() + b.len()];
        agree(
            "mul_basecase",
            &out,
            |r| scalar::mul_basecase(r, &a, &b),
            |k, r| k.mul_basecase(r, &a, &b),
        )?;
        let out = vec![fill; 2 * a.len()];
        agree(
            "sqr_basecase",
            &out,
            |r| scalar::sqr_basecase(r, &a),
            |k, r| k.sqr_basecase(r, &a),
        )?;
        // b, cut or padded to 2n limbs, as the number to double.
        let mut r = b.clone();
        r.resize(2 * a.len(), fill);
        agree(
            "sqr_diag_addlsh1",
            &r,
            |r| scalar::sqr_diag_addlsh1(r, &a),
            |k, r| k.sqr_diag_addlsh1(r, &a),
        )?;
    }
}

/// A divisor of `divrem_1`: often one at an edge of the normalization, or one whose top
/// bit is at a random place (#295).
fn divisor() -> impl Strategy<Value = u64> {
    prop_oneof![
        2 => any::<u64>().prop_map(|d| d.max(1)),
        1 => prop::sample::select(vec![
            1u64,
            2,
            3,
            1 << 63,
            u64::MAX,
            10_000_000_000_000_000_000,
            1_000_000_000_000_000_000,
        ]),
        1 => (0u32..64).prop_map(|k| 1u64 << k),
        1 => (0u32..64).prop_map(|k| u64::MAX >> k),
        1 => (1u32..=64, any::<u64>()).prop_map(|(bits, x)| (x >> (64 - bits)) | 1 << (bits - 1)),
    ]
}

proptest! {
    #![proptest_config(config(256))]

    #[test]
    fn shifts_and_divisions_agree_with_the_scalar_mirror(
        (a, r) in pair(),
        shift in 1u32..64,
        d in divisor(),
    ) {
        // The outputs start as garbage, which every version must overwrite.
        agree("shl_bits", &r, |o| scalar::shl_bits(o, &a, shift), |k, o| k.shl_bits(o, &a, shift))?;
        agree("shr_bits", &r, |o| scalar::shr_bits(o, &a, shift), |k, o| k.shr_bits(o, &a, shift))?;
        agree("divrem_1", &r, |o| scalar::divrem_1(o, &a, d), |k, o| k.divrem_1(o, &a, d))?;
        agree("divexact_by3", &r, |o| scalar::divexact_by3(o, &a), |k, o| k.divexact_by3(o, &a))?;
        // A multiple of 3, three times a number below 2^(64 n - 2): every version returns
        // 0 and the number.
        let mut third = a.clone();
        if let Some(top) = third.last_mut() {
            *top >>= 2;
        }
        let mut multiple = vec![0; a.len()];
        prop_assert_eq!(scalar::mul_1(&mut multiple, &third, 3), 0);
        for table in tables() {
            let mut q = r.clone();
            prop_assert_eq!(table.divexact_by3(&mut q, &multiple), 0, "level {:?}", table.level());
            prop_assert_eq!(&q, &third, "level {:?}", table.level());
        }
    }
}

/// Every shift and the divisors at the edges, on every length up to 70 limbs, with the
/// operand and the result at each of the eight offsets of a limb from a 64-byte boundary
/// (#295). Miri takes a few lengths and shifts.
#[test]
fn shifts_and_divisions_agree_at_every_length_and_offset() {
    let (max, shifts): (usize, Vec<u32>) = if cfg!(miri) {
        (4, vec![1, 63])
    } else {
        (70, (1..64).collect())
    };
    let mut seed = 0x2545_f491_4f6c_dd1d_u64;
    let mut limb = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        match seed % 8 {
            0 => 0,
            1 | 2 => u64::MAX,
            _ => seed,
        }
    };
    let tables = tables();
    for n in 0..=max {
        let a: Vec<u64> = (0..n).map(|_| limb()).collect();
        let garbage: Vec<u64> = (0..n).map(|_| limb()).collect();
        let (abuf, astart) = at_offset(&a, n % 8);
        let a = &abuf[astart..astart + n];
        let check = |name: &str,
                     offset: usize,
                     scalar: &dyn Fn(&mut [u64]) -> u64,
                     kernel: &dyn Fn(&Kernels, &mut [u64]) -> u64| {
            let mut want = garbage.clone();
            let want_out = scalar(&mut want);
            for table in &tables {
                let (mut got, start) = at_offset(&garbage, offset);
                let got_out = kernel(table, &mut got[start..start + n]);
                assert_eq!(
                    (got_out, &got[start..start + n]),
                    (want_out, &want[..]),
                    "{name}, {n} limbs, at level {:?}",
                    table.level()
                );
            }
        };
        for &shift in &shifts {
            let offset = (n + shift as usize) % 8;
            check(
                "shl_bits",
                offset,
                &|r| scalar::shl_bits(r, a, shift),
                &|t, r| t.shl_bits(r, a, shift),
            );
            check(
                "shr_bits",
                offset,
                &|r| scalar::shr_bits(r, a, shift),
                &|t, r| t.shr_bits(r, a, shift),
            );
        }
        for d in [
            1,
            2,
            3,
            7,
            1 << 32,
            1 << 63,
            (1 << 63) + 1,
            u64::MAX,
            u64::MAX >> 1,
        ] {
            check(
                "divrem_1",
                (n + 3) % 8,
                &|r| scalar::divrem_1(r, a, d),
                &|t, r| t.divrem_1(r, a, d),
            );
        }
        check(
            "divexact_by3",
            (n + 5) % 8,
            &|r| scalar::divexact_by3(r, a),
            &|t, r| t.divexact_by3(r, a),
        );
    }
}

/// The largest operands, all ones, by the largest divisors, and the quotients of exact
/// divisions by 3 whose every limb borrows.
#[test]
fn extreme_divisions() {
    let lengths: &[usize] = if cfg!(miri) {
        &[1, 2, 3]
    } else {
        &[1, 2, 3, 4, 5, 7, 8, 9, 16, 17, 64, 65, 512]
    };
    for &n in lengths {
        let ones = vec![u64::MAX; n];
        let mut top = vec![0u64; n];
        top[n - 1] = 1 << 63;
        for a in [&ones, &top] {
            for d in [1, 3, 1 << 63, u64::MAX, u64::MAX - 1, u64::MAX >> 1] {
                let mut want = vec![0; n];
                let rem = scalar::divrem_1(&mut want, a, d);
                for table in tables() {
                    let mut got = vec![7; n];
                    assert_eq!(table.divrem_1(&mut got, a, d), rem);
                    assert_eq!(
                        got,
                        want,
                        "divrem_1 by {d:#x}, {n} limbs, at level {:?}",
                        table.level()
                    );
                }
            }
        }
        // 2^(64 n) - 1 is a multiple of 3, whose quotient has every limb (2^64 - 1) / 3.
        for table in tables() {
            let mut q = vec![7; n];
            assert_eq!(table.divexact_by3(&mut q, &ones), 0);
            assert!(
                q.iter().all(|&l| l == u64::MAX / 3),
                "level {:?}",
                table.level()
            );
        }
    }
}

#[test]
fn extreme_operands_at_the_lengths_of_the_unrolled_loops() {
    let lengths: &[usize] = if cfg!(miri) {
        &[0, 1, 2, 3, 4, 5, 8]
    } else {
        // Every remainder after the loops of eight limbs, with none, one and more
        // iterations before it, and the loops of four.
        &[
            0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 23, 24, 25, 31, 64, 65,
            512,
        ]
    };
    for &n in lengths {
        let ones = vec![u64::MAX; n];
        let zero = vec![0u64; n];
        let mut one = zero.clone();
        if let Some(first) = one.first_mut() {
            *first = 1;
        }
        for (a, b) in [(&ones, &one), (&zero, &one), (&ones, &ones), (&zero, &ones)] {
            for k in [0, 1, u64::MAX] {
                let run = || -> Result<(), TestCaseError> {
                    agree(
                        "add_n",
                        &zero,
                        |r| scalar::add_n(r, a, b),
                        |t, r| t.add_n(r, a, b),
                    )?;
                    agree(
                        "add_n_in",
                        a,
                        |r| scalar::add_n_in(r, b),
                        |t, r| t.add_n_in(r, b),
                    )?;
                    agree(
                        "sub_n",
                        &zero,
                        |r| scalar::sub_n(r, a, b),
                        |t, r| t.sub_n(r, a, b),
                    )?;
                    agree(
                        "sub_n_in",
                        a,
                        |r| scalar::sub_n_in(r, b),
                        |t, r| t.sub_n_in(r, b),
                    )?;
                    agree(
                        "mul_1",
                        &zero,
                        |r| scalar::mul_1(r, a, k),
                        |t, r| t.mul_1(r, a, k),
                    )?;
                    agree(
                        "mul_1_in",
                        a,
                        |r| scalar::mul_1_in(r, k),
                        |t, r| t.mul_1_in(r, k),
                    )?;
                    agree(
                        "addmul_1",
                        b,
                        |r| scalar::addmul_1(r, a, k),
                        |t, r| t.addmul_1(r, a, k),
                    )?;
                    agree(
                        "submul_1",
                        b,
                        |r| scalar::submul_1(r, a, k),
                        |t, r| t.submul_1(r, a, k),
                    )
                };
                if let Err(error) = run() {
                    panic!("n = {n}, k = {k:#x}: {error}");
                }
            }
        }
    }
}

/// A buffer whose limbs from `start` on begin `offset` limbs past a 64-byte boundary.
fn at_offset(limbs: &[u64], offset: usize) -> (Vec<u64>, usize) {
    let mut buffer = vec![0u64; limbs.len() + 16];
    let misalign = (buffer.as_ptr() as usize / 8) % 8;
    let start = (8 - misalign + offset) % 8;
    buffer[start..start + limbs.len()].copy_from_slice(limbs);
    (buffer, start)
}

/// Every product of 1 to 128 limbs by 1 to 128 limbs, and every square and diagonal step
/// of 1 to 128 limbs, at every level, on operands and results at each of the eight
/// offsets of a limb from a 64-byte boundary (#294). A debug build stops at 40 limbs, and
/// Miri at 4.
#[test]
fn basecase_products_agree_at_every_size() {
    let max = if cfg!(miri) {
        4
    } else if cfg!(debug_assertions) {
        40
    } else {
        128
    };
    let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
    let mut limb = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        match seed % 8 {
            0 => 0,
            1 | 2 => u64::MAX,
            _ => seed,
        }
    };
    let tables = tables();
    let mut fresh = |len: usize| -> Vec<u64> { (0..len).map(|_| limb()).collect() };
    for n in 1..=max {
        let a = fresh(n);
        let (abuf, astart) = at_offset(&a, n % 8);
        let a = &abuf[astart..astart + n];
        for m in 1..=max {
            let b = fresh(m);
            let (bbuf, bstart) = at_offset(&b, (3 * m + n) % 8);
            let b = &bbuf[bstart..bstart + m];
            let garbage = fresh(n + m);
            let mut want = garbage.clone();
            scalar::mul_basecase(&mut want, a, b);
            for table in &tables {
                let (mut got, start) = at_offset(&garbage, (n + 5 * m) % 8);
                table.mul_basecase(&mut got[start..start + n + m], a, b);
                assert_eq!(
                    &got[start..start + n + m],
                    &want[..],
                    "mul_basecase, {n} by {m} limbs, at level {:?}",
                    table.level()
                );
            }
        }
        let garbage = fresh(2 * n);
        let mut want = garbage.clone();
        scalar::sqr_basecase(&mut want, a);
        let mut want_diag = garbage.clone();
        let want_carry = scalar::sqr_diag_addlsh1(&mut want_diag, a);
        for table in &tables {
            let (mut got, start) = at_offset(&garbage, (7 * n + 1) % 8);
            table.sqr_basecase(&mut got[start..start + 2 * n], a);
            assert_eq!(
                &got[start..start + 2 * n],
                &want[..],
                "sqr_basecase, {n} limbs, at level {:?}",
                table.level()
            );
            let (mut got, start) = at_offset(&garbage, (5 * n + 3) % 8);
            let carry = table.sqr_diag_addlsh1(&mut got[start..start + 2 * n], a);
            assert_eq!(
                (carry, &got[start..start + 2 * n]),
                (want_carry, &want_diag[..]),
                "sqr_diag_addlsh1, {n} limbs, at level {:?}",
                table.level()
            );
        }
    }
}

/// The products whose every row and every doubling carries: all ones by all ones, and
/// by zero and one, at the lengths around the unrolling of the rows.
#[test]
fn extreme_products() {
    let lengths: &[usize] = if cfg!(miri) {
        &[1, 2, 3, 5]
    } else {
        &[
            1, 2, 3, 4, 5, 7, 8, 9, 12, 15, 16, 17, 31, 32, 33, 64, 127, 128,
        ]
    };
    for &n in lengths {
        let ones = vec![u64::MAX; n];
        for &m in lengths {
            let mut one = vec![0u64; m];
            one[0] = 1;
            for b in [vec![u64::MAX; m], vec![0u64; m], one] {
                let mut want = vec![0; n + m];
                scalar::mul_basecase(&mut want, &ones, &b);
                for table in tables() {
                    let mut got = vec![7; n + m];
                    table.mul_basecase(&mut got, &ones, &b);
                    assert_eq!(
                        got,
                        want,
                        "mul_basecase, {n} by {m}, at level {:?}",
                        table.level()
                    );
                    table.mul_basecase(&mut got, &b, &ones);
                    assert_eq!(
                        got,
                        want,
                        "mul_basecase, {m} by {n}, at level {:?}",
                        table.level()
                    );
                }
            }
        }
        let mut want = vec![0; 2 * n];
        scalar::sqr_basecase(&mut want, &ones);
        let mut diag = vec![u64::MAX; 2 * n];
        let carry = scalar::sqr_diag_addlsh1(&mut diag, &ones);
        assert_eq!(carry, 2);
        for table in tables() {
            let mut got = vec![7; 2 * n];
            table.sqr_basecase(&mut got, &ones);
            assert_eq!(got, want, "sqr_basecase, {n}, at level {:?}", table.level());
            let mut got = vec![u64::MAX; 2 * n];
            assert_eq!(table.sqr_diag_addlsh1(&mut got, &ones), carry);
            assert_eq!(
                got,
                diag,
                "sqr_diag_addlsh1, {n}, at level {:?}",
                table.level()
            );
        }
    }
}

/// The butterflies of every table at every half to 1,024 points, on one block and on
/// three, at the edges of their bounds: all points equal to 0, `p` (whose sums are `2p`),
/// `2p - 1`, `4p - 1` or `2^64 - 1`, with the root `p - 1` and its factor, and with roots
/// and factors of all ones.
#[test]
fn ntt_levels_agree_at_the_edges_of_their_bounds() {
    let halves: &[usize] = if cfg!(miri) {
        &[1, 2, 4]
    } else {
        &[1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1_024]
    };
    type Level = fn(&Kernels, &mut [u64], &[u64], usize, u64);
    type Mirror = fn(&mut [u64], &[u64], usize, u64);
    let kernels: [(&str, Mirror, Level); 2] = [
        (
            "ntt_forward_level",
            scalar::ntt_forward_level,
            Kernels::ntt_forward_level,
        ),
        (
            "ntt_backward_level",
            scalar::ntt_backward_level,
            Kernels::ntt_backward_level,
        ),
    ];
    for p in NTT_MODULI {
        let w = p.saturating_sub(1);
        for &half in halves {
            for blocks in [1, 3] {
                for root in [[w, shoup(w, p)], [u64::MAX; 2]] {
                    let roots = root.repeat(blocks);
                    for fill in [
                        0,
                        p,
                        p.wrapping_mul(2).wrapping_sub(1),
                        p.wrapping_mul(4).wrapping_sub(1),
                        u64::MAX,
                    ] {
                        let points = vec![fill; 2 * half * blocks];
                        for (name, mirror, kernel) in kernels {
                            let mut want = points.clone();
                            mirror(&mut want, &roots, half, p);
                            for table in tables() {
                                let mut got = points.clone();
                                kernel(table, &mut got, &roots, half, p);
                                assert_eq!(
                                    got,
                                    want,
                                    "{name} at level {:?}, p = {p:#x}, half {half}, {blocks} \
                                     blocks, points {fill:#x}, root {root:x?}",
                                    table.level()
                                );
                            }
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn ntt_levels_agree_on_empty_slices_with_large_half() {
    for p in NTT_MODULI {
        for half in [1, 4, 1usize << (usize::BITS - 1), usize::MAX] {
            for table in tables() {
                table.ntt_forward_level(&mut [], &[], half, p);
                table.ntt_backward_level(&mut [], &[], half, p);
            }
        }
    }
}

#[test]
fn the_level_in_use_is_the_one_the_variable_allows() {
    let max = dispatch::max_level();
    let level = dispatch::level();
    assert!(level <= max);
    match std::env::var(dispatch::MODE_VARIABLE) {
        Ok(value) if !value.trim().eq_ignore_ascii_case("auto") => {
            let cap = Level::from_name(&value)
                .unwrap_or_else(|| panic!("{}={value:?} names no level", dispatch::MODE_VARIABLE));
            assert_eq!(level, cap.min(max));
        }
        _ => assert_eq!(level, max),
    }
    assert_eq!(ceexp_asm::kernels().level(), level);
}

/// Chunks of 19 ASCII digits, and sometimes one byte at a random place that may not be a
/// digit: the digits are random, or all nines, or all zeros.
fn digit_chunks() -> impl Strategy<Value = Vec<u8>> {
    let chunks = if cfg!(miri) { 0usize..=4 } else { 0usize..=40 };
    let digit = prop_oneof![6 => b'0'..=b'9', 1 => Just(b'9'), 1 => Just(b'0')];
    (
        chunks.prop_flat_map(move |n| prop::collection::vec(digit.clone(), 19 * n)),
        any::<prop::sample::Index>(),
        prop::option::of(any::<u8>()),
    )
        .prop_map(|(mut digits, at, byte)| {
            if let (Some(byte), false) = (byte, digits.is_empty()) {
                let at = at.index(digits.len());
                digits[at] = byte;
            }
            digits
        })
}

proptest! {
    #![proptest_config(config(1024))]

    #[test]
    fn decimal_chunks_agree_with_the_scalar_mirror(digits in digit_chunks(), fill in limb()) {
        let values = vec![fill; digits.len() / 19];
        agree(
            "decimal_chunks",
            &values,
            |v| scalar::decimal_chunks(v, &digits),
            |k, v| k.decimal_chunks(v, &digits),
        )?;
    }
}

/// Every byte at every place of one to five chunks, at every level, with the digits at every
/// third offset from a 32-byte boundary (#302). Miri tries a few bytes at a few places.
#[test]
fn decimal_chunks_agree_on_every_byte_at_every_place() {
    let tables = tables();
    let bytes: Vec<u8> = if cfg!(miri) {
        vec![0, b'/', b'0', b'9', b':', 0x80, 0xb9, 0xff]
    } else {
        (0..=255).collect()
    };
    for chunks in 1..=if cfg!(miri) { 2 } else { 5 } {
        let len = 19 * chunks;
        let digits: Vec<u8> = (0..len).map(|i| b'0' + (i * 7 % 10) as u8).collect();
        for offset in (0..if cfg!(miri) { 2 } else { 32 }).step_by(3) {
            let mut buffer = vec![0u8; len + 64];
            let misalign = buffer.as_ptr() as usize % 32;
            let start = (32 - misalign + offset) % 32;
            buffer[start..start + len].copy_from_slice(&digits);
            let places: Vec<usize> = if cfg!(miri) {
                vec![0, 3, len - 1]
            } else {
                (0..len).collect()
            };
            for at in places {
                for &byte in &bytes {
                    buffer[start + at] = byte;
                    let text = &buffer[start..start + len];
                    let mut want = vec![1; chunks];
                    let valid = scalar::decimal_chunks(&mut want, text);
                    assert_eq!(valid, byte.is_ascii_digit(), "byte {byte:#x} at {at}");
                    for table in &tables {
                        let mut got = vec![2; chunks];
                        assert_eq!(
                            (table.decimal_chunks(&mut got, text), &got),
                            (valid, &want),
                            "byte {byte:#x} at {at} of {chunks} chunks, offset {offset}, {:?}",
                            table.level()
                        );
                    }
                }
                buffer[start + at] = digits[at];
            }
        }
    }
}

/// An odd modulus of at least 3: often below `2^52`, the lanes of the IFMA version, and
/// often at its edge or past it, where a group of eight goes to the scalar version.
fn odd_modulus() -> impl Strategy<Value = u64> {
    prop_oneof![
        3 => 3u64..1 << 52,
        1 => 3u64..1 << 20,
        1 => (1u64 << 52) - 64..(1 << 52) + 64,
        1 => any::<u64>(),
        1 => Just(3u64),
    ]
    .prop_map(|n| (n | 1).max(3))
}

/// An exponent: zero and one, short ones, and any.
fn exponent() -> impl Strategy<Value = u64> {
    prop_oneof![
        1 => 0u64..3,
        1 => 0u64..1 << 12,
        2 => any::<u64>(),
        1 => Just(u64::MAX),
    ]
}

/// Lanes of `powmod_batch`: groups of eight, mixed groups, and tails.
fn powmod_lanes() -> impl Strategy<Value = Vec<(u64, u64)>> {
    let longest = if cfg!(miri) { 9 } else { 41 };
    prop::collection::vec((odd_modulus(), exponent()), 0..=longest)
}

proptest! {
    #![proptest_config(config(1024))]

    #[test]
    fn powmod_batch_agrees_with_the_scalar_mirror(
        lanes in powmod_lanes(),
        base in prop_oneof![limb(), Just(2u64)],
        fill in limb(),
    ) {
        let (moduli, exps): (Vec<u64>, Vec<u64>) = lanes.into_iter().unzip();
        let out = vec![fill; moduli.len()];
        agree(
            "powmod_batch",
            &out,
            |o| scalar::powmod_batch(o, base, &exps, &moduli),
            |k, o| k.powmod_batch(o, base, &exps, &moduli),
        )?;
    }
}

/// An odd modulus of at least 3 and below `2^52`, so that every group of eight takes the
/// IFMA version where the CPU has it: often at either end of that range.
fn ifma_modulus() -> impl Strategy<Value = u64> {
    prop_oneof![
        4 => 3u64..1 << 52,
        1 => 3u64..1 << 16,
        1 => (1u64 << 52) - 256..1 << 52,
    ]
    .prop_map(|n| (n | 1).max(3))
}

proptest! {
    #![proptest_config(config(1024))]

    #[test]
    fn powmod_batch_agrees_below_2_52(
        lanes in prop::collection::vec(
            (ifma_modulus(), exponent()),
            0..=if cfg!(miri) { 9 } else { 41 },
        ),
        base in prop_oneof![limb(), Just(2u64), Just(0u64), Just(1u64)],
    ) {
        let (moduli, exps): (Vec<u64>, Vec<u64>) = lanes.into_iter().unzip();
        let out = vec![0; moduli.len()];
        agree(
            "powmod_batch",
            &out,
            |o| scalar::powmod_batch(o, base, &exps, &moduli),
            |k, o| k.powmod_batch(o, base, &exps, &moduli),
        )?;
    }
}

/// A small base and lanes for it whose moduli `n` are below `2^50`, with `b n < 2^51` for
/// the residue `b` of the base: the lanes of the FMA version, often at those edges, where
/// a group of 32 with a modulus just past them goes to the scalar version.
fn fma_batch() -> impl Strategy<Value = (u64, Vec<(u64, u64)>)> {
    prop_oneof![
        2 => Just(2u64),
        2 => 0u64..16,
        1 => 0u64..1 << 20,
    ]
    .prop_flat_map(|base| {
        let top = (((1u64 << 51) - 1) / base.max(2)).min((1 << 50) - 1);
        let modulus = prop_oneof![
            4 => 3..=top,
            1 => 3u64..1 << 16,
            1 => top - 512..=top,
        ]
        .prop_map(|n| (n | 1).max(3));
        let longest = if cfg!(miri) { 9 } else { 100 };
        (
            Just(base),
            prop::collection::vec((modulus, exponent()), 0..=longest),
        )
    })
}

proptest! {
    #![proptest_config(config(1024))]

    #[test]
    fn powmod_batch_agrees_below_2_50((base, lanes) in fma_batch()) {
        let (moduli, exps): (Vec<u64>, Vec<u64>) = lanes.into_iter().unzip();
        let out = vec![0; moduli.len()];
        agree(
            "powmod_batch",
            &out,
            |o| scalar::powmod_batch(o, base, &exps, &moduli),
            |k, o| k.powmod_batch(o, base, &exps, &moduli),
        )?;
    }
}

/// Groups of 32 at the edges of the FMA version of x86_64 and the NEON version of aarch64:
/// moduli just below `2^50` and just below `2^51 / b` or `2^50 / b`, the residue `b` of
/// the base taken as 1 when it is 0, with one lane just past the edge in some groups,
/// which sends them to the scalar version; exponents of 0, 1 and 64 bits, and mixed; at
/// the lengths around a group. Miri tries one length.
#[test]
fn powmod_batch_agrees_at_the_fma_edges() {
    let tables = tables();
    for (base, limit) in [0u64, 1, 2, 3, 10]
        .into_iter()
        .flat_map(|base| [(base, 1u64 << 51), (base, 1 << 50)])
    {
        let top = ((limit - 1) / base.max(1)).min((1 << 50) - 1);
        let top = top - (1 - top % 2);
        for past in [false, true] {
            let moduli: Vec<u64> = (0..65u64)
                .map(|i| {
                    if past && i == 17 {
                        top + 2
                    } else {
                        top - 2 * (i % 32)
                    }
                })
                .collect();
            for pattern in [[0u64; 4], [1; 4], [u64::MAX; 4], [u64::MAX, 1 << 63, 1, 0]] {
                let lengths: &[usize] = if cfg!(miri) {
                    &[9]
                } else {
                    &[1, 31, 32, 33, 64, 65]
                };
                for &len in lengths {
                    let moduli = &moduli[..len];
                    let exps: Vec<u64> = (0..len).map(|i| pattern[i % 4]).collect();
                    let mut want = vec![u64::MAX; len];
                    scalar::powmod_batch(&mut want, base, &exps, moduli);
                    for table in &tables {
                        let mut got = vec![u64::MAX; len];
                        table.powmod_batch(&mut got, base, &exps, moduli);
                        assert_eq!(
                            got,
                            want,
                            "{base} by {pattern:?} mod {top}, past {past}, {len} lanes, {:?}",
                            table.level()
                        );
                    }
                }
            }
        }
    }
}

/// Groups of eight at the edges: the largest and smallest moduli below `2^52`, exponents
/// of 0 bits (the whole group, which returns ones without powering), 1 bit and 64 bits,
/// bases below, at and above the moduli, and a modulus of `2^52` or more in one lane,
/// which sends its group to the scalar version, at the lengths around a group. Miri tries
/// two bases at one length.
#[test]
fn powmod_batch_agrees_at_the_edges() {
    const TOP: u64 = 1 << 52;
    let moduli_sets: [[u64; 8]; 4] = [
        [
            TOP - 1,
            TOP - 3,
            TOP - 5,
            TOP - 7,
            TOP - 9,
            TOP - 11,
            TOP - 13,
            TOP - 15,
        ],
        [3, 5, 7, 9, 11, 13, 15, 17],
        [
            3,
            TOP - 1,
            65_537,
            (1 << 32) + 15,
            TOP - 3,
            5,
            (1 << 40) + 1,
            999_999_999_989,
        ],
        [
            3,
            TOP - 1,
            65_537,
            TOP + 1,
            TOP - 3,
            5,
            u64::MAX,
            999_999_999_989,
        ],
    ];
    let exp_sets: [[u64; 8]; 4] = [
        [0; 8],
        [1; 8],
        [u64::MAX; 8],
        [0, 1, 2, u64::MAX, 1 << 63, (1 << 40) + 1, 3, 1 << 20],
    ];
    let tables = tables();
    for moduli in &moduli_sets {
        for exps in &exp_sets {
            let bases: &[u64] = if cfg!(miri) {
                &[2, u64::MAX]
            } else {
                &[0, 1, 2, 3, TOP - 1, TOP, TOP + 1, u64::MAX]
            };
            let lengths: &[usize] = if cfg!(miri) {
                &[9]
            } else {
                &[1, 7, 8, 9, 15, 16, 17]
            };
            for &base in bases {
                for &len in lengths {
                    let moduli: Vec<u64> = (0..len).map(|i| moduli[i % 8]).collect();
                    let exps: Vec<u64> = (0..len).map(|i| exps[(i + i / 8) % 8]).collect();
                    let mut want = vec![u64::MAX; len];
                    scalar::powmod_batch(&mut want, base, &exps, &moduli);
                    for table in &tables {
                        let mut got = vec![u64::MAX; len];
                        table.powmod_batch(&mut got, base, &exps, &moduli);
                        assert_eq!(
                            got,
                            want,
                            "{base} by {exps:?} mod {moduli:?}, {:?}",
                            table.level()
                        );
                    }
                }
            }
        }
    }
}
