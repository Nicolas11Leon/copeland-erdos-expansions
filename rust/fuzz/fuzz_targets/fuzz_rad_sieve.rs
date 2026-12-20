//! The radicals of `rad_batch` against one factorization per value, on the batches that
//! its sieve by windows takes: sequences from 1 to 40 numbers apart (the sieve takes them
//! up to 32), of up to 4,096 values below `2^43`, in increasing or decreasing order,
//! scrambled with repetitions, or cut in two clusters with empty windows between them.
#![no_main]

use ceexp_core::operators::{rad, rad_batch};
use ceexp_fuzz::Input;
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let mut input = Input::new(data);
    let bits = input.byte() % 43;
    let lo = 1 + input.u64() % (1u64 << bits);
    let len = 1 + u64::from(input.u16()) % 4_096;
    let step = 1 + u64::from(input.byte() % 40);
    let layout = input.byte() % 4;
    let mut x = input.u64() | 1;
    let gap = input.u64() % (32 * len);
    let mut ns: Vec<u64> = (0..len).map(|i| lo + i * step).collect();
    match layout {
        0 => {}
        1 => ns.reverse(),
        2 => {
            for n in &mut ns {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                *n = lo + x % len * step;
            }
        }
        _ => {
            let half = ns.len() / 2;
            for n in &mut ns[half..] {
                *n += gap;
            }
        }
    }
    let expected: Vec<u64> = ns.iter().map(|&n| rad(n).unwrap()).collect();
    assert_eq!(
        rad_batch(&ns).unwrap(),
        expected,
        "{len} values from {lo}, {step} apart, layout {layout}, gap {gap}"
    );
});
