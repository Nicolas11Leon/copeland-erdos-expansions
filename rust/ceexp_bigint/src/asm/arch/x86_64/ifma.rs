//! x86_64 `mul_basecase` with AVX-512 IFMA (#294, ADR-0012).
//!
//! `vpmadd52luq` and `vpmadd52huq` multiply the low 52 bits of the lanes of two vectors
//! and add the low or the high 52 bits of each product to a lane of a third. The version
//! writes both operands as digits of 52 bits, adds up the products of the digits by
//! columns, and turns the columns back into limbs:
//!
//! - the digits of the shorter operand, `A_i`, are broadcast one at a time; the digits of
//!   the longer, `B_j`, lie between 16 zero digits on each side;
//! - a pass computes 16 columns `k0 .. k0 + 16` in four `ymm` accumulators of four lanes
//!   for the low halves, `A_i B_(k - i)`, and four for the high halves, `A_i B_(k - 1 -
//!   i)`, whose windows into `B` start one digit lower; each step `i` reads its windows
//!   from memory, the zero digits taking the places outside `B`;
//! - a column sums at most `2 * 158` values below `2^52`, far below `2^64`; after each
//!   pass its columns go into the limbs of the result, with the carry of each column into
//!   the next.
//!
//! The kernel is one `asm!` block per pass on `ymm0` to `ymm7` and `ymm15`, with the EVEX
//! encodings of AVX-512 VL and IFMA (`{evex}`), and ends with `vzeroupper` when the crate
//! is built without the target feature `avx` (the macro `vzeroupper!`). The digits
//! live in buffers on the stack, sized for operands of up to [`MAX_LIMBS`] limbs and
//! left uninitialized but for the digits and the zeros that the passes read; the
//! dispatch puts this version in the table of level `avx512` only, which the CPU has
//! only with AVX-512 F, VL and IFMA, and it hands smaller and larger products to the
//! rows of `mulx`, `adcx` and `adox`.
//!
//! No machine at hand has IFMA, and Intel SDE, which runs the tests, emulates the
//! instructions without their timing. A count of its instructions first set the lengths
//! it takes from 32 limbs on; timed on five GitHub runners with IFMA for #350
//! (`benchmarks/results/powmod_ifma_x86_64.md`), it takes them from [`MIN_LIMBS`] limbs on
//! in both operands. The job `platforms` of the CI prints its time on any runner with
//! IFMA.

use super::products::mul_basecase_adx;
use core::arch::asm;
use core::iter::repeat_n;
use core::mem::MaybeUninit;

/// The bits of a digit.
const DIGIT_BITS: u32 = 52;
/// The low `DIGIT_BITS` bits.
const DIGIT_MASK: u64 = (1 << DIGIT_BITS) - 1;
/// The shortest operand that this version takes, in limbs. Below it the rows of `adx` are
/// faster: on the five GitHub runners with IFMA timed for #350, this version took 1.17 to
/// 1.42 times as long at 32 limbs and up to 1.06 times at 48, and was faster on all five
/// from 64 limbs on.
pub(crate) const MIN_LIMBS: usize = 64;
/// The longest operand that this version takes, in limbs: its buffers are on the stack.
pub(crate) const MAX_LIMBS: usize = 128;
/// The digits of an operand of [`MAX_LIMBS`] limbs.
const MAX_DIGITS: usize = (MAX_LIMBS * 64).div_ceil(DIGIT_BITS as usize);
/// The columns a pass computes.
const PASS: usize = 16;
/// The zero digits on each side of the longer operand: a pass reads up to 16 digits
/// below and above it.
const PAD: usize = PASS;

/// The digits of a number of `limbs` limbs.
const fn digits_of(limbs: usize) -> usize {
    (limbs * 64).div_ceil(DIGIT_BITS as usize)
}

/// The `digits_of(limbs.len())` digits of the number `limbs`, from the lowest.
fn digits(limbs: &[u64]) -> impl Iterator<Item = u64> {
    // `acc` holds the next `bits` bits of the number, `bits < 52` before a limb comes in.
    let mut acc = 0u128;
    let mut bits = 0;
    let mut next = limbs.iter();
    (0..digits_of(limbs.len())).map(move |_| {
        if bits < DIGIT_BITS {
            if let Some(&limb) = next.next() {
                acc |= u128::from(limb) << bits;
                bits += 64;
            }
        }
        let digit = acc as u64 & DIGIT_MASK;
        acc >>= DIGIT_BITS;
        bits = bits.saturating_sub(DIGIT_BITS);
        digit
    })
}

/// Writes to limbs the number whose columns of 52 bits come in from the lowest, each below
/// `2^62`, when it fits in them: the carry of each column goes to the next, and its low
/// 52 bits to the limbs.
struct Limbs<'a> {
    out: core::slice::IterMut<'a, u64>,
    /// The carry into the next column, below `2^11`.
    carry: u64,
    /// The next `bits < 64` bits of the number.
    acc: u128,
    bits: u32,
}

impl<'a> Limbs<'a> {
    fn new(rp: &'a mut [u64]) -> Self {
        Self {
            out: rp.iter_mut(),
            carry: 0,
            acc: 0,
            bits: 0,
        }
    }

    /// Takes the next column.
    #[inline]
    fn push(&mut self, column: u64) {
        let sum = column + self.carry;
        self.carry = sum >> DIGIT_BITS;
        self.acc |= u128::from(sum & DIGIT_MASK) << self.bits;
        self.bits += DIGIT_BITS;
        if self.bits >= 64 {
            match self.out.next() {
                Some(limb) => *limb = self.acc as u64,
                None => debug_assert_eq!(self.acc as u64, 0),
            }
            self.acc >>= 64;
            self.bits -= 64;
        }
    }

    /// Writes the last carry and the bits still held to the limbs left.
    fn finish(mut self) {
        self.acc |= u128::from(self.carry) << self.bits;
        for limb in self.out {
            *limb = self.acc as u64;
            self.acc >>= 64;
        }
        debug_assert_eq!(self.acc, 0);
    }
}

/// One `vpmadd52luq` or `vpmadd52huq` of the broadcast digit in `ymm15` and a window of
/// `B` at `{b} + $off` bytes into the accumulator `$acc`.
macro_rules! madd {
    ($op:literal, $acc:literal, $off:literal) => {
        concat!(
            "{{evex}} ",
            $op,
            " ",
            $acc,
            ", ymm15, ymmword ptr [{b} + ",
            $off,
            "]\n"
        )
    };
}

/// The 16 columns of one pass into `c`: for `count >= 1` digits `A_i` from `a` on, the
/// sums of `A_i` times the window of `B` at `b - 8 i` bytes, low halves, and at `b - 8 -
/// 8 i` bytes, high halves.
///
/// # Safety
///
/// `count >= 1`; `a` is valid for reads of `count` digits; `b - 8 count` to `b + 128` is
/// valid for reads; `c` is valid for writes of 16 limbs; the CPU has AVX-512 VL and IFMA.
#[inline]
unsafe fn pass(c: *mut u64, a: *const u64, b: *const u64, count: usize) {
    // SAFETY: the loop runs `count >= 1` steps; step `s` reads the digit at `a + 8 s` and
    // the windows of 32 bytes at `b - 8 s + 32 q` and `b - 8 s - 8 + 32 q`, `q < 4`, all
    // in the ranges that the caller guarantees, which also guarantees VL and IFMA. The
    // block writes the 128 bytes at `c`, and declares every vector register it uses.
    // Without the target feature `avx`, it ends with `vzeroupper`, which also clears the
    // upper halves of the registers that it does not declare: the compiler's code reads
    // none of them then, and their lower halves stay. With `avx`, it leaves them alone.
    unsafe {
        asm!(
            "vpxor xmm0, xmm0, xmm0",
            "vpxor xmm1, xmm1, xmm1",
            "vpxor xmm2, xmm2, xmm2",
            "vpxor xmm3, xmm3, xmm3",
            "vpxor xmm4, xmm4, xmm4",
            "vpxor xmm5, xmm5, xmm5",
            "vpxor xmm6, xmm6, xmm6",
            "vpxor xmm7, xmm7, xmm7",
            ".p2align 4",
            "2:",
            "vpbroadcastq ymm15, qword ptr [{a}]",
            madd!("vpmadd52luq", "ymm0", "0"),
            madd!("vpmadd52luq", "ymm1", "32"),
            madd!("vpmadd52luq", "ymm2", "64"),
            madd!("vpmadd52luq", "ymm3", "96"),
            madd!("vpmadd52huq", "ymm4", "-8"),
            madd!("vpmadd52huq", "ymm5", "24"),
            madd!("vpmadd52huq", "ymm6", "56"),
            madd!("vpmadd52huq", "ymm7", "88"),
            "add {a}, 8",
            "sub {b}, 8",
            "dec {count}",
            "jnz 2b",
            "vpaddq ymm0, ymm0, ymm4",
            "vpaddq ymm1, ymm1, ymm5",
            "vpaddq ymm2, ymm2, ymm6",
            "vpaddq ymm3, ymm3, ymm7",
            "vmovdqu ymmword ptr [{c}], ymm0",
            "vmovdqu ymmword ptr [{c} + 32], ymm1",
            "vmovdqu ymmword ptr [{c} + 64], ymm2",
            "vmovdqu ymmword ptr [{c} + 96], ymm3",
            vzeroupper!(),
            a = inout(reg) a => _,
            b = inout(reg) b => _,
            count = inout(reg) count => _,
            c = in(reg) c,
            out("ymm0") _,
            out("ymm1") _,
            out("ymm2") _,
            out("ymm3") _,
            out("ymm4") _,
            out("ymm5") _,
            out("ymm6") _,
            out("ymm7") _,
            out("ymm15") _,
            options(nostack),
        );
    }
}

/// `rp = ap * bp` for operands of [`MIN_LIMBS`] to [`MAX_LIMBS`] limbs each.
///
/// # Safety
///
/// `rp` has `ap.len() + bp.len()` limbs, both operands have `MIN_LIMBS` to `MAX_LIMBS`
/// limbs, and the CPU has AVX-512 VL and IFMA.
unsafe fn product(rp: &mut [u64], ap: &[u64], bp: &[u64]) {
    let (ap, bp) = if ap.len() <= bp.len() {
        (ap, bp)
    } else {
        (bp, ap)
    };
    let (da, db) = (digits_of(ap.len()), digits_of(bp.len()));
    // The digits of A, and those of B between `PAD` zeros on each side; the rest of the
    // buffers stays uninitialized.
    let mut a = [MaybeUninit::<u64>::uninit(); MAX_DIGITS];
    let mut b = [MaybeUninit::<u64>::uninit(); MAX_DIGITS + 2 * PAD];
    for (slot, digit) in a.iter_mut().zip(digits(ap)) {
        slot.write(digit);
    }
    let padded = repeat_n(0, PAD).chain(digits(bp)).chain(repeat_n(0, PAD));
    for (slot, digit) in b.iter_mut().zip(padded) {
        slot.write(digit);
    }
    let (a, b) = (a.as_ptr().cast::<u64>(), b.as_ptr().cast::<u64>());
    let columns = da + db;
    let mut c = [0u64; PASS];
    let mut limbs = Limbs::new(rp);
    for k0 in (0..columns).step_by(PASS) {
        // The digits A_i that reach a column of the pass: i + j = k or k - 1, j < db.
        let first = k0.saturating_sub(db);
        let last = (da - 1).min(k0 + PASS - 1);
        let count = last - first + 1;
        // SAFETY: `first <= last < da`, so the `count >= 1` digits from `first` on are
        // digits of A, written above. The windows of step `s`, for the digit `i = first +
        // s`, start at `PAD + k0 - i` and `PAD + k0 - i - 1` digits into `b` and span 16
        // digits: `k0 - i >= -15` since `i <= k0 + 15`, and `k0 - i <= db` since `i >=
        // k0 - db`, so they stay in the `db + 2 PAD` digits written at the start of `b`,
        // which are zero outside B. The pass writes the 16 columns of `c`, and the caller
        // guarantees VL and IFMA.
        unsafe { pass(c.as_mut_ptr(), a.add(first), b.add(PAD + k0 - first), count) };
        for &column in &c[..PASS.min(columns - k0)] {
            limbs.push(column);
        }
    }
    limbs.finish();
}

/// [`scalar::mul_basecase`](crate::asm::scalar::mul_basecase) with AVX-512 IFMA when both
/// operands have [`MIN_LIMBS`] to [`MAX_LIMBS`] limbs, and by rows of `mulx`, `adcx` and
/// `adox` otherwise.
///
/// # Safety
///
/// `rp` has `ap.len() + bp.len()` limbs, and the CPU has BMI2, ADX, and AVX-512 VL and
/// IFMA.
pub(crate) unsafe fn mul_basecase_ifma(rp: &mut [u64], ap: &[u64], bp: &[u64]) {
    let range = MIN_LIMBS..=MAX_LIMBS;
    if range.contains(&ap.len()) && range.contains(&bp.len()) {
        // SAFETY: as this function's own contract, with the lengths just checked.
        unsafe { product(rp, ap, bp) }
    } else {
        // SAFETY: as this function's own contract.
        unsafe { mul_basecase_adx(rp, ap, bp) }
    }
}

#[cfg(test)]
mod tests {
    //! The conversions against shifts and additions of limbs, on any CPU.

    use super::*;

    /// The digits of `limbs`.
    fn to_digits(limbs: &[u64]) -> Vec<u64> {
        let digits: Vec<u64> = digits(limbs).collect();
        assert_eq!(digits.len(), digits_of(limbs.len()));
        digits
    }

    /// The number of the columns `columns` on `len` limbs, by [`Limbs`].
    fn from_columns(columns: &[u64], len: usize) -> Vec<u64> {
        let mut out = vec![u64::MAX; len];
        let mut limbs = Limbs::new(&mut out);
        for &column in columns {
            limbs.push(column);
        }
        limbs.finish();
        out
    }

    fn random(seed: &mut u64, n: usize, bits: u32) -> Vec<u64> {
        (0..n)
            .map(|_| {
                *seed = seed
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                (*seed ^ (*seed >> 29)) >> (64 - bits)
            })
            .collect()
    }

    /// The sum of `columns[k] 2^(52 k)` on `len` limbs, by shifts and additions.
    fn oracle(columns: &[u64], len: usize) -> Vec<u64> {
        let mut out = vec![0u64; len + 3];
        for (k, &column) in columns.iter().enumerate() {
            let bit = 52 * k;
            let shifted = u128::from(column) << (bit % 64);
            let mut carry = 0u128;
            let mut q = bit / 64;
            for part in [shifted as u64, (shifted >> 64) as u64] {
                let sum = u128::from(out[q]) + u128::from(part) + carry;
                out[q] = sum as u64;
                carry = sum >> 64;
                q += 1;
            }
            while carry != 0 {
                let sum = u128::from(out[q]) + carry;
                out[q] = sum as u64;
                carry = sum >> 64;
                q += 1;
            }
        }
        assert!(out[len..].iter().all(|&l| l == 0));
        out.truncate(len);
        out
    }

    #[test]
    fn digits_round_trip() {
        let mut seed = 1;
        for n in [1usize, 2, 3, 12, 13, 14, 26, 64, 127, 128] {
            let limbs = random(&mut seed, n, 64);
            let digits = to_digits(&limbs);
            assert!(digits.iter().all(|&d| d <= DIGIT_MASK));
            assert_eq!(oracle(&digits, n), limbs, "n = {n}");
            assert_eq!(from_columns(&digits, n), limbs, "n = {n}");
        }
    }

    #[test]
    fn columns_carry_into_limbs() {
        let mut seed = 2;
        for count in [1usize, 2, 5, 16, 17, 40, 316] {
            // Columns below 2^62, and enough limbs for their sum.
            let columns = random(&mut seed, count, 62);
            let len = (52 * count + 62).div_ceil(64);
            let want = oracle(&columns, len);
            assert_eq!(from_columns(&columns, len), want, "{count} columns");
            let top = vec![(1u64 << 62) - 1; count];
            let want = oracle(&top, len);
            assert_eq!(from_columns(&top, len), want, "{count} full columns");
        }
    }
}
