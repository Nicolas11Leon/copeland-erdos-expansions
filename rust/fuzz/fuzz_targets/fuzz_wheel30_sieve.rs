//! The sieve on the wheel of 30: `primes_up_to` and the segmented generator `Primes`,
//! with any segment size and any first segment (#430), against a plain sieve of
//! Eratosthenes on booleans.
#![no_main]

use ceexp_core::sieve::{Primes, primes_up_to};
use ceexp_fuzz::Input;
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let mut input = Input::new(data);
    let bits = input.byte() % 22;
    let limit = input.u64() % (1u64 << bits).max(2);
    let segment = 1 + usize::from(input.u16());
    let first = 1 + usize::from(input.u16());
    let want = plain_sieve(limit);
    assert_eq!(primes_up_to(limit).unwrap(), want, "primes_up_to({limit})");
    let got: Vec<u64> = Primes::with_segment(segment)
        .take_while(|&p| p <= limit)
        .collect();
    assert_eq!(
        got, want,
        "Primes with segments of {segment}, up to {limit}"
    );
    let grown: Vec<u64> = Primes::with_segments(first, segment)
        .take_while(|&p| p <= limit)
        .collect();
    assert_eq!(
        grown, want,
        "Primes with segments from {first} to {segment}, up to {limit}"
    );
});

fn plain_sieve(limit: u64) -> Vec<u64> {
    let n = limit as usize;
    if n < 2 {
        return Vec::new();
    }
    let mut composite = vec![false; n + 1];
    let mut i = 2;
    while i * i <= n {
        if !composite[i] {
            let mut j = i * i;
            while j <= n {
                composite[j] = true;
                j += i;
            }
        }
        i += 1;
    }
    (2..=n)
        .filter(|&k| !composite[k])
        .map(|k| k as u64)
        .collect()
}
