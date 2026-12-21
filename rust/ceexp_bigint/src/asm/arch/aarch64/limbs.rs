//! aarch64 versions of the linear limb kernels: `add_n`, `sub_n`, `mul_1`, `addmul_1` and
//! `submul_1`, and the in-place forms (#293, ADR-0012).
//!
//! Each version is one `asm!` block on registers that the compiler allocates. A loop
//! handles four limbs per iteration, with paired loads and stores (`ldp`, `stp`); the
//! `n mod 4` limbs after the last full block run one by one in a second loop of the same
//! block. `mul` and `umulh` give the two halves of each product, and `adds`, `adcs`,
//! `subs` and `sbcs` chain the carries through the flag C, which loads, stores, `mul`,
//! `umulh`, `mov`, `sub` and `cbnz` leave alone. After a subtraction C is the complement
//! of the borrow. Every aarch64 CPU has these instructions, so the versions are in the
//! table of level `baseline`.
//!
//! `addmul_1` and `submul_1` need two carry chains per limb and aarch64 has one flag, so
//! each block of four runs them one after the other: first the limbs of `r` with the low
//! halves of the products, then the carry in and the high halves. Each chain ends in the
//! high half of the last product, which the next block takes as its carry in; neither
//! can wrap, since the four limbs of a block plus their carry out fit in five limbs.
//!
//! The functions with a `_raw` suffix take `n >= 1` limbs at raw pointers. The versions
//! at the end have the signatures of the dispatch tables. Below four limbs they run the
//! mirror's own code, inlined: on the aarch64 runners of the CI, a block started more
//! slowly than the mirror's loop at one to three limbs.

use core::arch::asm;

/// `r = a + b` on `n` limbs, with `adcs`; returns the carry out.
///
/// # Safety
///
/// `n >= 1`; `a` and `b` are valid for reads, and `r` for writes, of `n` limbs; `r`
/// equals `a` or overlaps neither `a` nor `b`.
#[inline]
unsafe fn add_raw(r: *mut u64, a: *const u64, b: *const u64, n: usize) -> u64 {
    let carry: u64;
    // SAFETY: the block reads `n` limbs at `a` and `b` and writes `n` limbs at `r`, valid
    // by the caller's contract; it reads the limbs of `a` at an index before it writes
    // the limb of `r` there, so `r == a` is safe. `cmn xzr, xzr` clears C before the
    // first `adcs`.
    unsafe {
        asm!(
            "and {m}, {n}, #3",
            "lsr {n}, {n}, #2",
            "cmn xzr, xzr",
            "cbz {n}, 3f",
            "2:",
            "ldp {t0}, {t1}, [{a}], #16",
            "ldp {t2}, {t3}, [{a}], #16",
            "ldp {u0}, {u1}, [{b}], #16",
            "ldp {u2}, {u3}, [{b}], #16",
            "adcs {t0}, {t0}, {u0}",
            "adcs {t1}, {t1}, {u1}",
            "adcs {t2}, {t2}, {u2}",
            "adcs {t3}, {t3}, {u3}",
            "stp {t0}, {t1}, [{r}], #16",
            "stp {t2}, {t3}, [{r}], #16",
            "sub {n}, {n}, #1",
            "cbnz {n}, 2b",
            "3:",
            "cbz {m}, 5f",
            "4:",
            "ldr {t0}, [{a}], #8",
            "ldr {u0}, [{b}], #8",
            "adcs {t0}, {t0}, {u0}",
            "str {t0}, [{r}], #8",
            "sub {m}, {m}, #1",
            "cbnz {m}, 4b",
            "5:",
            "cset {n}, cs",
            a = inout(reg) a => _,
            b = inout(reg) b => _,
            r = inout(reg) r => _,
            n = inout(reg) n => carry,
            m = out(reg) _,
            t0 = out(reg) _,
            t1 = out(reg) _,
            t2 = out(reg) _,
            t3 = out(reg) _,
            u0 = out(reg) _,
            u1 = out(reg) _,
            u2 = out(reg) _,
            u3 = out(reg) _,
            options(nostack),
        );
    }
    carry
}

/// `r = a - b` modulo `2^(64 n)` on `n` limbs, with `sbcs`; returns the borrow out.
///
/// # Safety
///
/// As [`add_raw`].
#[inline]
unsafe fn sub_raw(r: *mut u64, a: *const u64, b: *const u64, n: usize) -> u64 {
    let borrow: u64;
    // SAFETY: as in `add_raw`; `cmp xzr, xzr` sets C, no borrow, before the first `sbcs`,
    // and the borrow out is the complement of the last C.
    unsafe {
        asm!(
            "and {m}, {n}, #3",
            "lsr {n}, {n}, #2",
            "cmp xzr, xzr",
            "cbz {n}, 3f",
            "2:",
            "ldp {t0}, {t1}, [{a}], #16",
            "ldp {t2}, {t3}, [{a}], #16",
            "ldp {u0}, {u1}, [{b}], #16",
            "ldp {u2}, {u3}, [{b}], #16",
            "sbcs {t0}, {t0}, {u0}",
            "sbcs {t1}, {t1}, {u1}",
            "sbcs {t2}, {t2}, {u2}",
            "sbcs {t3}, {t3}, {u3}",
            "stp {t0}, {t1}, [{r}], #16",
            "stp {t2}, {t3}, [{r}], #16",
            "sub {n}, {n}, #1",
            "cbnz {n}, 2b",
            "3:",
            "cbz {m}, 5f",
            "4:",
            "ldr {t0}, [{a}], #8",
            "ldr {u0}, [{b}], #8",
            "sbcs {t0}, {t0}, {u0}",
            "str {t0}, [{r}], #8",
            "sub {m}, {m}, #1",
            "cbnz {m}, 4b",
            "5:",
            "cset {n}, cc",
            a = inout(reg) a => _,
            b = inout(reg) b => _,
            r = inout(reg) r => _,
            n = inout(reg) n => borrow,
            m = out(reg) _,
            t0 = out(reg) _,
            t1 = out(reg) _,
            t2 = out(reg) _,
            t3 = out(reg) _,
            u0 = out(reg) _,
            u1 = out(reg) _,
            u2 = out(reg) _,
            u3 = out(reg) _,
            options(nostack),
        );
    }
    borrow
}

/// `r = a * b` on `n` limbs, with `mul`, `umulh` and one carry chain in C; returns the
/// high limb.
///
/// # Safety
///
/// `n >= 1`; `a` is valid for reads and `r` for writes of `n` limbs; `r` equals `a` or
/// does not overlap it.
#[inline]
pub(super) unsafe fn mul_1_raw(r: *mut u64, a: *const u64, n: usize, b: u64) -> u64 {
    let high: u64;
    // SAFETY: the block reads `n` limbs at `a` and writes `n` limbs at `r`, valid by the
    // caller's contract; it reads each limb of `a` before it writes the limb of `r` at the
    // same index, so `r == a` is safe. Limb `i` is the low half of product `i`, plus the
    // high half of product `i - 1` and C: `cmn xzr, xzr` clears C first, and the last
    // `adc` adds it to the last high half, which cannot wrap since the product fits in
    // `n + 1` limbs.
    unsafe {
        asm!(
            "and {m}, {n}, #3",
            "lsr {n}, {n}, #2",
            "mov {c}, xzr",
            "cmn xzr, xzr",
            "cbz {n}, 3f",
            "2:",
            "ldp {v0}, {v1}, [{a}], #16",
            "ldp {v2}, {v3}, [{a}], #16",
            "umulh {h0}, {v0}, {b}",
            "mul {v0}, {v0}, {b}",
            "umulh {h1}, {v1}, {b}",
            "mul {v1}, {v1}, {b}",
            "umulh {h2}, {v2}, {b}",
            "mul {v2}, {v2}, {b}",
            "umulh {h3}, {v3}, {b}",
            "mul {v3}, {v3}, {b}",
            "adcs {v0}, {v0}, {c}",
            "adcs {v1}, {v1}, {h0}",
            "adcs {v2}, {v2}, {h1}",
            "adcs {v3}, {v3}, {h2}",
            "stp {v0}, {v1}, [{r}], #16",
            "stp {v2}, {v3}, [{r}], #16",
            "mov {c}, {h3}",
            "sub {n}, {n}, #1",
            "cbnz {n}, 2b",
            "3:",
            "cbz {m}, 5f",
            "4:",
            "ldr {v0}, [{a}], #8",
            "umulh {h0}, {v0}, {b}",
            "mul {v0}, {v0}, {b}",
            "adcs {v0}, {v0}, {c}",
            "str {v0}, [{r}], #8",
            "mov {c}, {h0}",
            "sub {m}, {m}, #1",
            "cbnz {m}, 4b",
            "5:",
            "adc {c}, {c}, xzr",
            a = inout(reg) a => _,
            r = inout(reg) r => _,
            n = inout(reg) n => _,
            b = in(reg) b,
            c = out(reg) high,
            m = out(reg) _,
            v0 = out(reg) _,
            v1 = out(reg) _,
            v2 = out(reg) _,
            v3 = out(reg) _,
            h0 = out(reg) _,
            h1 = out(reg) _,
            h2 = out(reg) _,
            h3 = out(reg) _,
            options(nostack),
        );
    }
    high
}

/// `r = r + a * b` on `n` limbs, with `mul`, `umulh` and two chains through C per block;
/// returns the high limb.
///
/// # Safety
///
/// `n >= 1`; `a` is valid for reads, and `r` for reads and writes, of `n` limbs; they do
/// not overlap.
#[inline]
pub(super) unsafe fn addmul_1_raw(r: *mut u64, a: *const u64, n: usize, b: u64) -> u64 {
    let high: u64;
    // SAFETY: the block reads `n` limbs at `a` and reads and writes `n` limbs at `r`,
    // valid and disjoint by the caller's contract. The carry between blocks stays in
    // `{c}`; within a block, the first chain adds the low halves to the limbs of `r` and
    // ends in the last high half (`adc {h3}`), the second adds `{c}` and the other high
    // halves and ends in the new `{c}`.
    unsafe {
        asm!(
            "and {m}, {n}, #3",
            "lsr {n}, {n}, #2",
            "mov {c}, xzr",
            "cbz {n}, 3f",
            "2:",
            "ldp {v0}, {v1}, [{a}], #16",
            "ldp {v2}, {v3}, [{a}], #16",
            "umulh {h0}, {v0}, {b}",
            "mul {l0}, {v0}, {b}",
            "umulh {h1}, {v1}, {b}",
            "mul {l1}, {v1}, {b}",
            "umulh {h2}, {v2}, {b}",
            "mul {l2}, {v2}, {b}",
            "umulh {h3}, {v3}, {b}",
            "mul {l3}, {v3}, {b}",
            "ldp {v0}, {v1}, [{r}]",
            "ldp {v2}, {v3}, [{r}, #16]",
            "adds {v0}, {v0}, {l0}",
            "adcs {v1}, {v1}, {l1}",
            "adcs {v2}, {v2}, {l2}",
            "adcs {v3}, {v3}, {l3}",
            "adc {h3}, {h3}, xzr",
            "adds {v0}, {v0}, {c}",
            "adcs {v1}, {v1}, {h0}",
            "adcs {v2}, {v2}, {h1}",
            "adcs {v3}, {v3}, {h2}",
            "adc {c}, {h3}, xzr",
            "stp {v0}, {v1}, [{r}], #16",
            "stp {v2}, {v3}, [{r}], #16",
            "sub {n}, {n}, #1",
            "cbnz {n}, 2b",
            "3:",
            "cbz {m}, 5f",
            "4:",
            "ldr {v0}, [{a}], #8",
            "ldr {v1}, [{r}]",
            "umulh {h0}, {v0}, {b}",
            "mul {l0}, {v0}, {b}",
            "adds {v1}, {v1}, {l0}",
            "adc {h0}, {h0}, xzr",
            "adds {v1}, {v1}, {c}",
            "adc {c}, {h0}, xzr",
            "str {v1}, [{r}], #8",
            "sub {m}, {m}, #1",
            "cbnz {m}, 4b",
            "5:",
            a = inout(reg) a => _,
            r = inout(reg) r => _,
            n = inout(reg) n => _,
            b = in(reg) b,
            c = out(reg) high,
            m = out(reg) _,
            v0 = out(reg) _,
            v1 = out(reg) _,
            v2 = out(reg) _,
            v3 = out(reg) _,
            l0 = out(reg) _,
            l1 = out(reg) _,
            l2 = out(reg) _,
            l3 = out(reg) _,
            h0 = out(reg) _,
            h1 = out(reg) _,
            h2 = out(reg) _,
            h3 = out(reg) _,
            options(nostack),
        );
    }
    high
}

/// `r = r - a * b` modulo `2^(64 n)` on `n` limbs, with `mul`, `umulh` and two chains
/// through C per block; returns the limb still to subtract.
///
/// # Safety
///
/// As [`addmul_1_raw`].
#[inline]
unsafe fn submul_1_raw(r: *mut u64, a: *const u64, n: usize, b: u64) -> u64 {
    let borrow: u64;
    // SAFETY: as in `addmul_1_raw`, with subtractions: each chain adds its borrow, the
    // complement of C, to the high half that ends it (`cinc ..., cc`).
    unsafe {
        asm!(
            "and {m}, {n}, #3",
            "lsr {n}, {n}, #2",
            "mov {c}, xzr",
            "cbz {n}, 3f",
            "2:",
            "ldp {v0}, {v1}, [{a}], #16",
            "ldp {v2}, {v3}, [{a}], #16",
            "umulh {h0}, {v0}, {b}",
            "mul {l0}, {v0}, {b}",
            "umulh {h1}, {v1}, {b}",
            "mul {l1}, {v1}, {b}",
            "umulh {h2}, {v2}, {b}",
            "mul {l2}, {v2}, {b}",
            "umulh {h3}, {v3}, {b}",
            "mul {l3}, {v3}, {b}",
            "ldp {v0}, {v1}, [{r}]",
            "ldp {v2}, {v3}, [{r}, #16]",
            "subs {v0}, {v0}, {l0}",
            "sbcs {v1}, {v1}, {l1}",
            "sbcs {v2}, {v2}, {l2}",
            "sbcs {v3}, {v3}, {l3}",
            "cinc {h3}, {h3}, cc",
            "subs {v0}, {v0}, {c}",
            "sbcs {v1}, {v1}, {h0}",
            "sbcs {v2}, {v2}, {h1}",
            "sbcs {v3}, {v3}, {h2}",
            "cinc {c}, {h3}, cc",
            "stp {v0}, {v1}, [{r}], #16",
            "stp {v2}, {v3}, [{r}], #16",
            "sub {n}, {n}, #1",
            "cbnz {n}, 2b",
            "3:",
            "cbz {m}, 5f",
            "4:",
            "ldr {v0}, [{a}], #8",
            "ldr {v1}, [{r}]",
            "umulh {h0}, {v0}, {b}",
            "mul {l0}, {v0}, {b}",
            "subs {v1}, {v1}, {l0}",
            "cinc {h0}, {h0}, cc",
            "subs {v1}, {v1}, {c}",
            "cinc {c}, {h0}, cc",
            "str {v1}, [{r}], #8",
            "sub {m}, {m}, #1",
            "cbnz {m}, 4b",
            "5:",
            a = inout(reg) a => _,
            r = inout(reg) r => _,
            n = inout(reg) n => _,
            b = in(reg) b,
            c = out(reg) borrow,
            m = out(reg) _,
            v0 = out(reg) _,
            v1 = out(reg) _,
            v2 = out(reg) _,
            v3 = out(reg) _,
            l0 = out(reg) _,
            l1 = out(reg) _,
            l2 = out(reg) _,
            l3 = out(reg) _,
            h0 = out(reg) _,
            h1 = out(reg) _,
            h2 = out(reg) _,
            h3 = out(reg) _,
            options(nostack),
        );
    }
    borrow
}

// ---------------------------------------------------------------------------------------
// The versions, with the signatures of the dispatch tables, which check the lengths of
// the slices before they call them (`dispatch::Kernels`). Every aarch64 CPU runs them;
// they are `unsafe` for the type of the slots.
// ---------------------------------------------------------------------------------------

/// [`scalar::add_n`](crate::asm::scalar::add_n) with `adcs`, from four limbs on.
///
/// # Safety
///
/// The three slices have the same length.
pub(crate) unsafe fn add_n(rp: &mut [u64], ap: &[u64], bp: &[u64]) -> u64 {
    debug_assert!(rp.len() == ap.len() && ap.len() == bp.len());
    match rp.len() {
        0..=3 => crate::asm::scalar::add_n(rp, ap, bp),
        // SAFETY: the slices hold `n >= 4` limbs each, and `rp`, a unique borrow,
        // overlaps neither `ap` nor `bp`.
        n => unsafe { add_raw(rp.as_mut_ptr(), ap.as_ptr(), bp.as_ptr(), n) },
    }
}

/// [`scalar::add_n_in`](crate::asm::scalar::add_n_in) with `adcs`, from four limbs on.
///
/// # Safety
///
/// The two slices have the same length.
pub(crate) unsafe fn add_n_in(ap: &mut [u64], bp: &[u64]) -> u64 {
    debug_assert_eq!(ap.len(), bp.len());
    match ap.len() {
        0..=3 => crate::asm::scalar::add_n_in(ap, bp),
        n => {
            let p = ap.as_mut_ptr();
            // SAFETY: the slices hold `n >= 4` limbs each, and `ap`, a unique borrow,
            // does not overlap `bp`; the sum goes over `ap` itself, which `add_raw`
            // allows.
            unsafe { add_raw(p, p, bp.as_ptr(), n) }
        }
    }
}

/// [`scalar::sub_n`](crate::asm::scalar::sub_n) with `sbcs`, from four limbs on.
///
/// # Safety
///
/// The three slices have the same length.
pub(crate) unsafe fn sub_n(rp: &mut [u64], ap: &[u64], bp: &[u64]) -> u64 {
    debug_assert!(rp.len() == ap.len() && ap.len() == bp.len());
    match rp.len() {
        0..=3 => crate::asm::scalar::sub_n(rp, ap, bp),
        // SAFETY: as in `add_n`.
        n => unsafe { sub_raw(rp.as_mut_ptr(), ap.as_ptr(), bp.as_ptr(), n) },
    }
}

/// [`scalar::sub_n_in`](crate::asm::scalar::sub_n_in) with `sbcs`, from four limbs on.
///
/// # Safety
///
/// The two slices have the same length.
pub(crate) unsafe fn sub_n_in(ap: &mut [u64], bp: &[u64]) -> u64 {
    debug_assert_eq!(ap.len(), bp.len());
    match ap.len() {
        0..=3 => crate::asm::scalar::sub_n_in(ap, bp),
        n => {
            let p = ap.as_mut_ptr();
            // SAFETY: as in `add_n_in`.
            unsafe { sub_raw(p, p, bp.as_ptr(), n) }
        }
    }
}

/// [`scalar::mul_1`](crate::asm::scalar::mul_1) with `mul` and `umulh`, from four limbs on.
///
/// # Safety
///
/// The two slices have the same length.
pub(crate) unsafe fn mul_1(rp: &mut [u64], ap: &[u64], b: u64) -> u64 {
    debug_assert_eq!(rp.len(), ap.len());
    match rp.len() {
        0..=3 => crate::asm::scalar::mul_1(rp, ap, b),
        // SAFETY: the slices hold `n >= 4` limbs each, and are disjoint.
        n => unsafe { mul_1_raw(rp.as_mut_ptr(), ap.as_ptr(), n, b) },
    }
}

/// [`scalar::mul_1_in`](crate::asm::scalar::mul_1_in) with `mul` and `umulh`, from four limbs
/// on.
///
/// # Safety
///
/// None beyond Rust's.
pub(crate) unsafe fn mul_1_in(ap: &mut [u64], b: u64) -> u64 {
    match ap.len() {
        0..=3 => crate::asm::scalar::mul_1_in(ap, b),
        n => {
            let p = ap.as_mut_ptr();
            // SAFETY: `ap` holds `n >= 4` limbs; the product goes over `ap` itself, which
            // `mul_1_raw` allows.
            unsafe { mul_1_raw(p, p, n, b) }
        }
    }
}

/// [`scalar::addmul_1`](crate::asm::scalar::addmul_1) with `mul` and `umulh`, from four limbs
/// on.
///
/// # Safety
///
/// The two slices have the same length.
pub(crate) unsafe fn addmul_1(rp: &mut [u64], ap: &[u64], b: u64) -> u64 {
    debug_assert_eq!(rp.len(), ap.len());
    match rp.len() {
        0..=3 => crate::asm::scalar::addmul_1(rp, ap, b),
        // SAFETY: the slices hold `n >= 4` limbs each, and are disjoint.
        n => unsafe { addmul_1_raw(rp.as_mut_ptr(), ap.as_ptr(), n, b) },
    }
}

/// [`scalar::submul_1`](crate::asm::scalar::submul_1) with `mul` and `umulh`, from four limbs
/// on.
///
/// # Safety
///
/// The two slices have the same length.
pub(crate) unsafe fn submul_1(rp: &mut [u64], ap: &[u64], b: u64) -> u64 {
    debug_assert_eq!(rp.len(), ap.len());
    match rp.len() {
        0..=3 => crate::asm::scalar::submul_1(rp, ap, b),
        // SAFETY: the slices hold `n >= 4` limbs each, and are disjoint.
        n => unsafe { submul_1_raw(rp.as_mut_ptr(), ap.as_ptr(), n, b) },
    }
}
