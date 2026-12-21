//! Compile-time overrides of the engine's thresholds, for their calibration (#309).
//!
//! The sizes at which the integer engine changes method (Karatsuba's and Toom-Cook's
//! products, number-theoretic transforms, Burnikel and Ziegler's division, exact division
//! by halves, the half-gcd), and in `ceexp-core` the sizes at which a batch of radicals
//! takes the sieve, are measured constants. Each one is [`tuned`] from a variable
//! `CEEXP_TUNE_<NAME>` read when the crate that names it is compiled, so that
//! `benchmarks/calibrate_thresholds.py` can rebuild a timing example with other values and
//! compare them. Without the variable, which no build of the distributed packages sets, the
//! threshold takes its default. Cargo rebuilds a crate when one of its variables changes.
//!
//! Not part of the API of the crate (ADR-0015): `ceexp-core` reads its own thresholds with
//! [`tuned`].
//!
//! The results never depend on the thresholds, only the time. The bounds of each one keep
//! its method within the sizes that its tests cover; a value outside them, or one that is
//! not a decimal number, stops the build. Under Miri the thresholds keep their own values.

/// The threshold whose override is `value`, `option_env!("CEEXP_TUNE_<NAME>")`: a decimal
/// number from `min` to `max`, or `default` when the variable is not set.
pub const fn tuned(value: Option<&str>, default: usize, min: usize, max: usize) -> usize {
    assert!(
        min <= default && default <= max,
        "a default outside its bounds"
    );
    let Some(text) = value else {
        return default;
    };
    let digits = text.as_bytes();
    assert!(!digits.is_empty(), "an empty CEEXP_TUNE_* variable");
    let mut n: usize = 0;
    let mut i = 0;
    while i < digits.len() {
        assert!(
            digits[i].is_ascii_digit(),
            "a CEEXP_TUNE_* variable that is not a decimal number"
        );
        n = match n.checked_mul(10) {
            Some(tens) => match tens.checked_add((digits[i] - b'0') as usize) {
                Some(sum) => sum,
                None => panic!("a CEEXP_TUNE_* variable outside the bounds of its threshold"),
            },
            None => panic!("a CEEXP_TUNE_* variable outside the bounds of its threshold"),
        };
        i += 1;
    }
    assert!(
        min <= n && n <= max,
        "a CEEXP_TUNE_* variable outside the bounds of its threshold"
    );
    n
}

#[cfg(test)]
mod tests {
    use super::tuned;

    #[test]
    fn without_a_variable_the_default_stays() {
        assert_eq!(tuned(None, 32, 8, 512), 32);
        assert_eq!(tuned(None, 8, 8, 512), 8);
    }

    #[test]
    fn a_variable_is_read_in_decimal_within_its_bounds() {
        assert_eq!(tuned(Some("8"), 32, 8, 512), 8);
        assert_eq!(tuned(Some("0040"), 32, 8, 512), 40);
        assert_eq!(tuned(Some("512"), 32, 8, 512), 512);
    }

    #[test]
    #[should_panic(expected = "outside the bounds")]
    fn a_value_below_the_bounds_stops() {
        tuned(Some("7"), 32, 8, 512);
    }

    #[test]
    #[should_panic(expected = "outside the bounds")]
    fn a_value_above_the_bounds_stops() {
        tuned(Some("513"), 32, 8, 512);
    }

    #[test]
    #[should_panic(expected = "outside the bounds")]
    fn a_value_beyond_usize_stops() {
        tuned(Some("99999999999999999999999"), 32, 8, 512);
    }

    #[test]
    #[should_panic(expected = "not a decimal number")]
    fn a_value_that_is_not_decimal_stops() {
        tuned(Some("0x20"), 32, 8, 512);
    }

    #[test]
    #[should_panic(expected = "empty")]
    fn an_empty_value_stops() {
        tuned(Some(""), 32, 8, 512);
    }
}
