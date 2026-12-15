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

/// Two numbers of the same length.
fn pair() -> impl Strategy<Value = (Vec<u64>, Vec<u64>)> {
    length().prop_flat_map(|n| {
        (
            prop::collection::vec(limb(), n),
            prop::collection::vec(limb(), n),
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
