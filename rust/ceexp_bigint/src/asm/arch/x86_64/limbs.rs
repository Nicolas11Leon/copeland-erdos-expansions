//! x86_64 versions of the linear limb kernels: `add_n`, `sub_n`, `mul_1`, `addmul_1` and
//! `submul_1`, and the in-place forms (#293, ADR-0012).
//!
//! Each version is one `asm!` block, in Intel syntax, on registers that the compiler
//! allocates; none takes more than the nine registers that a call may clobber, so that no
//! version saves one. The carry stays in the flags or in a register from the first limb
//! to the last. Two kinds of versions:
//!
//! - **baseline** (`adc`, `sbb`, `mul`): instructions of every x86_64 CPU. A loop takes
//!   four limbs per iteration, and the `n mod 4` limbs after the last full block follow
//!   in the same block, without a loop. `mul` writes `rdx:rax` and the flags, so the
//!   carry between the limbs of a product stays in a register: `addmul_1` and `submul_1`
//!   add it last, so that two additions per limb wait for it, not four, and `mul_1`
//!   multiplies two limbs before it adds, so that three additions per two limbs wait for
//!   it.
//! - **BMI2 and ADX** (`mulx`, `adcx`, `adox`): `mulx` multiplies into any registers
//!   without touching the flags, so a carry can stay in CF across the products; `adcx`
//!   and `adox` add through two separate carry flags, CF and OF, so that `addmul_1` and
//!   `submul_1` run the carries of the products and those of the sums as two chains. A
//!   loop takes eight limbs per iteration, then a block of four and the last `n mod 4`
//!   limbs follow. Only the tables of levels `adx` and above hold them, and the dispatch
//!   hands those tables out only when the CPU has BMI2 and ADX.
//!
//! `mov`, `lea`, `jrcxz` and `mulx` leave every flag alone, and `dec` leaves CF alone. A
//! loop that also keeps a carry in OF folds it into a register before its `dec`, which
//! then clears OF: the counters stay below `2^62`, and a decrement overflows only from
//! `2^63`. Each loop starts on a 32-byte boundary.
//!
//! The functions with a `_raw` suffix take `n >= 1` limbs at raw pointers. The versions
//! at the end have the signatures of the dispatch tables: they return early on empty
//! slices and take a single limb of a product in Rust. The BMI2 versions leave fewer
//! than four limbs of a product to the baseline ones, whose setup is shorter, and both
//! forms of `mul_1_in` leave them to the mirror's own code, inlined, which pairs the limbs
//! as `mul_1_raw` does.

use crate::asm::arch::{limb_mul_add, limb_mul_sub};
use core::arch::asm;

// ---------------------------------------------------------------------------------------
// Baseline: adc, sbb, mul.
// ---------------------------------------------------------------------------------------

/// `r = a + b` on `n` limbs, with `adc`; returns the carry out.
///
/// # Safety
///
/// `n >= 1`; `a` and `b` are valid for reads, and `r` for writes, of `n` limbs; `r`
/// equals `a` or overlaps neither `a` nor `b`.
#[inline]
unsafe fn add_raw(r: *mut u64, a: *const u64, b: *const u64, n: usize) -> u64 {
    let carry: u64;
    // SAFETY: the block reads `n` limbs at `a` and `b` and writes `n` limbs at `r`, valid
    // by the caller's contract; it reads the limbs of `a` at an index before it writes the
    // limb of `r` there, so `r == a` is safe. `test` clears CF before the first `adc`.
    unsafe {
        asm!(
            "mov ecx, {n:e}",
            "shr {n}, 2",
            "and ecx, 3",
            "test {n}, {n}",
            "jz 3f",
            "2:",
            "mov {t0}, qword ptr [{a}]",
            "mov {t1}, qword ptr [{a} + 8]",
            "mov {t2}, qword ptr [{a} + 16]",
            "mov {t3}, qword ptr [{a} + 24]",
            "adc {t0}, qword ptr [{b}]",
            "adc {t1}, qword ptr [{b} + 8]",
            "adc {t2}, qword ptr [{b} + 16]",
            "adc {t3}, qword ptr [{b} + 24]",
            "mov qword ptr [{r}], {t0}",
            "mov qword ptr [{r} + 8], {t1}",
            "mov qword ptr [{r} + 16], {t2}",
            "mov qword ptr [{r} + 24], {t3}",
            "lea {a}, [{a} + 32]",
            "lea {b}, [{b} + 32]",
            "lea {r}, [{r} + 32]",
            "dec {n}",
            "jnz 2b",
            "3:",
            "jrcxz 4f",
            "mov {t0}, qword ptr [{a}]",
            "adc {t0}, qword ptr [{b}]",
            "mov qword ptr [{r}], {t0}",
            "dec ecx",
            "jz 4f",
            "mov {t0}, qword ptr [{a} + 8]",
            "adc {t0}, qword ptr [{b} + 8]",
            "mov qword ptr [{r} + 8], {t0}",
            "dec ecx",
            "jz 4f",
            "mov {t0}, qword ptr [{a} + 16]",
            "adc {t0}, qword ptr [{b} + 16]",
            "mov qword ptr [{r} + 16], {t0}",
            "4:",
            "mov {n:e}, 0",
            "adc {n:e}, 0",
            a = inout(reg) a => _,
            b = inout(reg) b => _,
            r = inout(reg) r => _,
            n = inout(reg) n => carry,
            t0 = out(reg) _,
            t1 = out(reg) _,
            t2 = out(reg) _,
            t3 = out(reg) _,
            out("rcx") _,
            options(nostack),
        );
    }
    carry
}

/// `r = a - b` modulo `2^(64 n)` on `n` limbs, with `sbb`; returns the borrow out.
///
/// # Safety
///
/// As [`add_raw`].
#[inline]
unsafe fn sub_raw(r: *mut u64, a: *const u64, b: *const u64, n: usize) -> u64 {
    let borrow: u64;
    // SAFETY: as in `add_raw`; `sbb` subtracts the borrow in CF, which `test` clears
    // before the first one.
    unsafe {
        asm!(
            "mov ecx, {n:e}",
            "shr {n}, 2",
            "and ecx, 3",
            "test {n}, {n}",
            "jz 3f",
            "2:",
            "mov {t0}, qword ptr [{a}]",
            "mov {t1}, qword ptr [{a} + 8]",
            "mov {t2}, qword ptr [{a} + 16]",
            "mov {t3}, qword ptr [{a} + 24]",
            "sbb {t0}, qword ptr [{b}]",
            "sbb {t1}, qword ptr [{b} + 8]",
            "sbb {t2}, qword ptr [{b} + 16]",
            "sbb {t3}, qword ptr [{b} + 24]",
            "mov qword ptr [{r}], {t0}",
            "mov qword ptr [{r} + 8], {t1}",
            "mov qword ptr [{r} + 16], {t2}",
            "mov qword ptr [{r} + 24], {t3}",
            "lea {a}, [{a} + 32]",
            "lea {b}, [{b} + 32]",
            "lea {r}, [{r} + 32]",
            "dec {n}",
            "jnz 2b",
            "3:",
            "jrcxz 4f",
            "mov {t0}, qword ptr [{a}]",
            "sbb {t0}, qword ptr [{b}]",
            "mov qword ptr [{r}], {t0}",
            "dec ecx",
            "jz 4f",
            "mov {t0}, qword ptr [{a} + 8]",
            "sbb {t0}, qword ptr [{b} + 8]",
            "mov qword ptr [{r} + 8], {t0}",
            "dec ecx",
            "jz 4f",
            "mov {t0}, qword ptr [{a} + 16]",
            "sbb {t0}, qword ptr [{b} + 16]",
            "mov qword ptr [{r} + 16], {t0}",
            "4:",
            "mov {n:e}, 0",
            "adc {n:e}, 0",
            a = inout(reg) a => _,
            b = inout(reg) b => _,
            r = inout(reg) r => _,
            n = inout(reg) n => borrow,
            t0 = out(reg) _,
            t1 = out(reg) _,
            t2 = out(reg) _,
            t3 = out(reg) _,
            out("rcx") _,
            options(nostack),
        );
    }
    borrow
}

/// Two limbs of the baseline `mul_1`, at the offsets `$o0` and `$o0 + 8` of `{a}` and
/// `{r}`: both products first, the first into `{h}:{l}`, the second into `rdx:rax`, then
/// the carry chain from `{c}` through the two limbs into the high limb, which goes back to
/// `{c}`.
macro_rules! mul_pair {
    ($o0:literal, $o1:literal) => {
        concat!(
            "mov rax, qword ptr [{a} ",
            $o0,
            "]\n",
            "mul {b}\n",
            "mov {l}, rax\n",
            "mov {h}, rdx\n",
            "mov rax, qword ptr [{a} ",
            $o1,
            "]\n",
            "mul {b}\n",
            "add {l}, {c}\n",
            "adc rax, {h}\n",
            "adc rdx, 0\n",
            "mov qword ptr [{r} ",
            $o0,
            "], {l}\n",
            "mov qword ptr [{r} ",
            $o1,
            "], rax\n",
            "mov {c}, rdx\n",
        )
    };
}

/// `r = a * b` on `n` limbs, with `mul`; returns the high limb.
///
/// # Safety
///
/// `n >= 1`; `a` is valid for reads and `r` for writes of `n` limbs; `r` equals `a` or
/// does not overlap it.
#[inline]
pub(super) unsafe fn mul_1_raw(r: *mut u64, a: *const u64, n: usize, b: u64) -> u64 {
    let high: u64;
    // SAFETY: the block reads `n` limbs at `a` and writes `n` limbs at `r`, valid by the
    // caller's contract: one limb if `n` is odd, two if `n & 2`, then `n / 4` blocks of
    // four. It reads the limbs of `a` at an index before it writes those of `r` there,
    // so `r == a` is safe. The carry stays in `{c}`; a high limb plus the carries below
    // it fits in a limb, since `a * b` fits in `n + 1` limbs.
    unsafe {
        asm!(
            "xor {c:e}, {c:e}",
            "test {n:l}, 1",
            "jz 2f",
            "mov rax, qword ptr [{a}]",
            "mul {b}",
            "mov qword ptr [{r}], rax",
            "mov {c}, rdx",
            "lea {a}, [{a} + 8]",
            "lea {r}, [{r} + 8]",
            "2:",
            "test {n:l}, 2",
            "jz 3f",
            mul_pair!("+ 0", "+ 8"),
            "lea {a}, [{a} + 16]",
            "lea {r}, [{r} + 16]",
            "3:",
            "shr {n}, 2",
            "jz 5f",
            ".p2align 5",
            "4:",
            mul_pair!("+ 0", "+ 8"),
            mul_pair!("+ 16", "+ 24"),
            "lea {a}, [{a} + 32]",
            "lea {r}, [{r} + 32]",
            "dec {n}",
            "jnz 4b",
            "5:",
            a = inout(reg) a => _,
            r = inout(reg) r => _,
            n = inout(reg) n => _,
            b = in(reg) b,
            c = out(reg) high,
            l = out(reg) _,
            h = out(reg) _,
            out("rax") _,
            out("rdx") _,
            options(nostack),
        );
    }
    high
}

/// `r = r + a * b` on `n` limbs, with `mul`; returns the high limb.
///
/// # Safety
///
/// `n >= 1`; `a` is valid for reads, and `r` for reads and writes, of `n` limbs; they do
/// not overlap.
#[inline]
pub(super) unsafe fn addmul_1_raw(r: *mut u64, a: *const u64, n: usize, b: u64) -> u64 {
    let high: u64;
    // SAFETY: the block reads `n` limbs at `a` and reads and writes `n` limbs at `r`,
    // valid and disjoint by the caller's contract. Each limb adds the limb of `r` to the
    // low half of the product first, then the carry `{c}`: at most
    // `(2^64 - 1)^2 + 2 (2^64 - 1) = 2^128 - 1`, so `rdx` never wraps.
    unsafe {
        asm!(
            "mov ecx, {n:e}",
            "and ecx, 3",
            "xor {c:e}, {c:e}",
            "shr {n}, 2",
            "jz 3f",
            "2:",
            "mov rax, qword ptr [{a}]",
            "mul {b}",
            "add rax, qword ptr [{r}]",
            "adc rdx, 0",
            "add rax, {c}",
            "adc rdx, 0",
            "mov qword ptr [{r}], rax",
            "mov {c}, rdx",
            "mov rax, qword ptr [{a} + 8]",
            "mul {b}",
            "add rax, qword ptr [{r} + 8]",
            "adc rdx, 0",
            "add rax, {c}",
            "adc rdx, 0",
            "mov qword ptr [{r} + 8], rax",
            "mov {c}, rdx",
            "mov rax, qword ptr [{a} + 16]",
            "mul {b}",
            "add rax, qword ptr [{r} + 16]",
            "adc rdx, 0",
            "add rax, {c}",
            "adc rdx, 0",
            "mov qword ptr [{r} + 16], rax",
            "mov {c}, rdx",
            "mov rax, qword ptr [{a} + 24]",
            "mul {b}",
            "add rax, qword ptr [{r} + 24]",
            "adc rdx, 0",
            "add rax, {c}",
            "adc rdx, 0",
            "mov qword ptr [{r} + 24], rax",
            "mov {c}, rdx",
            "lea {a}, [{a} + 32]",
            "lea {r}, [{r} + 32]",
            "dec {n}",
            "jnz 2b",
            "3:",
            "test ecx, ecx",
            "jz 4f",
            "mov rax, qword ptr [{a}]",
            "mul {b}",
            "add rax, qword ptr [{r}]",
            "adc rdx, 0",
            "add rax, {c}",
            "adc rdx, 0",
            "mov qword ptr [{r}], rax",
            "mov {c}, rdx",
            "dec ecx",
            "jz 4f",
            "mov rax, qword ptr [{a} + 8]",
            "mul {b}",
            "add rax, qword ptr [{r} + 8]",
            "adc rdx, 0",
            "add rax, {c}",
            "adc rdx, 0",
            "mov qword ptr [{r} + 8], rax",
            "mov {c}, rdx",
            "dec ecx",
            "jz 4f",
            "mov rax, qword ptr [{a} + 16]",
            "mul {b}",
            "add rax, qword ptr [{r} + 16]",
            "adc rdx, 0",
            "add rax, {c}",
            "adc rdx, 0",
            "mov qword ptr [{r} + 16], rax",
            "mov {c}, rdx",
            "4:",
            a = inout(reg) a => _,
            r = inout(reg) r => _,
            n = inout(reg) n => _,
            b = in(reg) b,
            c = out(reg) high,
            out("rax") _,
            out("rdx") _,
            out("rcx") _,
            options(nostack),
        );
    }
    high
}

/// `r = r - a * b` modulo `2^(64 n)` on `n` limbs, with `mul`; returns the limb still to
/// subtract.
///
/// # Safety
///
/// As [`addmul_1_raw`].
#[inline]
unsafe fn submul_1_raw(r: *mut u64, a: *const u64, n: usize, b: u64) -> u64 {
    let borrow: u64;
    // SAFETY: as in `addmul_1_raw`. Each limb subtracts the low half of the product from
    // the limb of `r` first, then the borrow `{c}`, and adds both borrows to the high
    // half: the limb still to subtract is at most `2^64 - 1` (see `scalar::submul_1`).
    unsafe {
        asm!(
            "mov ecx, {n:e}",
            "and ecx, 3",
            "xor {c:e}, {c:e}",
            "shr {n}, 2",
            "jz 3f",
            "2:",
            "mov rax, qword ptr [{a}]",
            "mul {b}",
            "mov {t}, qword ptr [{r}]",
            "sub {t}, rax",
            "adc rdx, 0",
            "sub {t}, {c}",
            "adc rdx, 0",
            "mov qword ptr [{r}], {t}",
            "mov {c}, rdx",
            "mov rax, qword ptr [{a} + 8]",
            "mul {b}",
            "mov {t}, qword ptr [{r} + 8]",
            "sub {t}, rax",
            "adc rdx, 0",
            "sub {t}, {c}",
            "adc rdx, 0",
            "mov qword ptr [{r} + 8], {t}",
            "mov {c}, rdx",
            "mov rax, qword ptr [{a} + 16]",
            "mul {b}",
            "mov {t}, qword ptr [{r} + 16]",
            "sub {t}, rax",
            "adc rdx, 0",
            "sub {t}, {c}",
            "adc rdx, 0",
            "mov qword ptr [{r} + 16], {t}",
            "mov {c}, rdx",
            "mov rax, qword ptr [{a} + 24]",
            "mul {b}",
            "mov {t}, qword ptr [{r} + 24]",
            "sub {t}, rax",
            "adc rdx, 0",
            "sub {t}, {c}",
            "adc rdx, 0",
            "mov qword ptr [{r} + 24], {t}",
            "mov {c}, rdx",
            "lea {a}, [{a} + 32]",
            "lea {r}, [{r} + 32]",
            "dec {n}",
            "jnz 2b",
            "3:",
            "test ecx, ecx",
            "jz 4f",
            "mov rax, qword ptr [{a}]",
            "mul {b}",
            "mov {t}, qword ptr [{r}]",
            "sub {t}, rax",
            "adc rdx, 0",
            "sub {t}, {c}",
            "adc rdx, 0",
            "mov qword ptr [{r}], {t}",
            "mov {c}, rdx",
            "dec ecx",
            "jz 4f",
            "mov rax, qword ptr [{a} + 8]",
            "mul {b}",
            "mov {t}, qword ptr [{r} + 8]",
            "sub {t}, rax",
            "adc rdx, 0",
            "sub {t}, {c}",
            "adc rdx, 0",
            "mov qword ptr [{r} + 8], {t}",
            "mov {c}, rdx",
            "dec ecx",
            "jz 4f",
            "mov rax, qword ptr [{a} + 16]",
            "mul {b}",
            "mov {t}, qword ptr [{r} + 16]",
            "sub {t}, rax",
            "adc rdx, 0",
            "sub {t}, {c}",
            "adc rdx, 0",
            "mov qword ptr [{r} + 16], {t}",
            "mov {c}, rdx",
            "4:",
            a = inout(reg) a => _,
            r = inout(reg) r => _,
            n = inout(reg) n => _,
            b = in(reg) b,
            c = out(reg) borrow,
            t = out(reg) _,
            out("rax") _,
            out("rdx") _,
            out("rcx") _,
            options(nostack),
        );
    }
    borrow
}

// ---------------------------------------------------------------------------------------
// BMI2 and ADX: mulx, adcx, adox.
//
// The three versions share one layout. A loop takes eight limbs per iteration
// (`block8!`); then a block of four (`block4!`) if `n & 4`, and the last `n mod 4` limbs
// one by one, with `add` and `adc`, the carry in `{h}`. The high halves of the products
// alternate between `{h}` and `{g}`, so that each block ends with the high limb in `{h}`.
// Nine registers in all.
// ---------------------------------------------------------------------------------------

/// The eight limbs of an iteration, at the offsets 0 to 56 of `{a}` and `{r}`, each
/// `$limb!(high half, high limb before, offset)`, from the high limb in `{h}` back to
/// `{h}`.
macro_rules! block8 {
    ($limb:ident) => {
        concat!(
            $limb!("g", "h", "+ 0"),
            $limb!("h", "g", "+ 8"),
            $limb!("g", "h", "+ 16"),
            $limb!("h", "g", "+ 24"),
            $limb!("g", "h", "+ 32"),
            $limb!("h", "g", "+ 40"),
            $limb!("g", "h", "+ 48"),
            $limb!("h", "g", "+ 56"),
        )
    };
}

/// Four limbs at the offsets 0 to 24, as in `block8!`.
macro_rules! block4 {
    ($limb:ident) => {
        concat!(
            $limb!("g", "h", "+ 0"),
            $limb!("h", "g", "+ 8"),
            $limb!("g", "h", "+ 16"),
            $limb!("h", "g", "+ 24"),
        )
    };
}

/// The last `ecx = n mod 4` limbs, one by one, at the offsets 0 to 16, each `$limb!`.
/// Label 6 ends it.
macro_rules! tail3 {
    ($limb:ident) => {
        concat!(
            "and ecx, 3\n",
            "jz 6f\n",
            $limb!("+ 0"),
            "dec ecx\n",
            "jz 6f\n",
            $limb!("+ 8"),
            "dec ecx\n",
            "jz 6f\n",
            $limb!("+ 16"),
            "6:\n",
        )
    };
}

/// A last limb of `mul_1`: the product into `{g}:{l}`, plus the carry `{h}`, to `{r}`;
/// the high limb becomes the next carry. A product limb plus a carry fits in two limbs.
macro_rules! mul_1_last {
    ($off:literal) => {
        concat!(
            "mulx {g}, {l}, qword ptr [{a} ",
            $off,
            "]\n",
            "add {l}, {h}\n",
            "adc {g}, 0\n",
            "mov qword ptr [{r} ",
            $off,
            "], {l}\n",
            "mov {h}, {g}\n",
        )
    };
}

/// A last limb of `addmul_1`: as `mul_1_last!`, but added into the limb of `{r}`, whose
/// carry also goes to the high limb; that fits too.
macro_rules! addmul_1_last {
    ($off:literal) => {
        concat!(
            "mulx {g}, {l}, qword ptr [{a} ",
            $off,
            "]\n",
            "add {l}, {h}\n",
            "adc {g}, 0\n",
            "add qword ptr [{r} ",
            $off,
            "], {l}\n",
            "adc {g}, 0\n",
            "mov {h}, {g}\n",
        )
    };
}

/// A last limb of `submul_1`: as `addmul_1_last!`, but subtracted from the limb of
/// `{r}`, whose borrow goes to the high limb.
macro_rules! submul_1_last {
    ($off:literal) => {
        concat!(
            "mulx {g}, {l}, qword ptr [{a} ",
            $off,
            "]\n",
            "add {l}, {h}\n",
            "adc {g}, 0\n",
            "sub qword ptr [{r} ",
            $off,
            "], {l}\n",
            "adc {g}, 0\n",
            "mov {h}, {g}\n",
        )
    };
}

/// One limb of `mul_1`: the limb of `{a}` at `$off` times `rdx` into `{$hi}:{l}`; `{l}`
/// plus the high limb before, `{$prev}`, and CF goes to `{r}`.
macro_rules! mul_1_limb {
    ($hi:literal, $prev:literal, $off:literal) => {
        concat!(
            "mulx {",
            $hi,
            "}, {l}, qword ptr [{a} ",
            $off,
            "]\n",
            "adc {l}, {",
            $prev,
            "}\n",
            "mov qword ptr [{r} ",
            $off,
            "], {l}\n",
        )
    };
}

/// One limb of `addmul_1`: as `mul_1_limb!`, with the sum of `{l}` and `{$prev}` through
/// OF (`adox`), and that with the limb of `{r}` through CF (`adcx`).
macro_rules! addmul_1_limb {
    ($hi:literal, $prev:literal, $off:literal) => {
        concat!(
            "mulx {",
            $hi,
            "}, {l}, qword ptr [{a} ",
            $off,
            "]\n",
            "adox {l}, {",
            $prev,
            "}\n",
            "adcx {l}, qword ptr [{r} ",
            $off,
            "]\n",
            "mov qword ptr [{r} ",
            $off,
            "], {l}\n",
        )
    };
}

/// One limb of `submul_1`: as `addmul_1_limb!`, but the limb of `{r}` takes the
/// complement of the limb of the product (`not`). With CF at 1 when a block starts, the
/// complements and that 1 make `r - p` modulo `2^(64 k)` for the `k` limbs `p` of the
/// block's product, and CF ends at 1 exactly when `r >= p`.
macro_rules! submul_1_limb {
    ($hi:literal, $prev:literal, $off:literal) => {
        concat!(
            "mulx {",
            $hi,
            "}, {l}, qword ptr [{a} ",
            $off,
            "]\n",
            "adox {l}, {",
            $prev,
            "}\n",
            "not {l}\n",
            "adcx {l}, qword ptr [{r} ",
            $off,
            "]\n",
            "mov qword ptr [{r} ",
            $off,
            "], {l}\n",
        )
    };
}

/// `r = a * b` on `n` limbs, with `mulx` and one carry chain in CF; returns the high
/// limb.
///
/// # Safety
///
/// As [`mul_1_raw`], and the CPU has BMI2.
#[inline]
pub(super) unsafe fn mul_1_mulx_raw(r: *mut u64, a: *const u64, n: usize, b: u64) -> u64 {
    let high: u64;
    // SAFETY: the block reads `n` limbs at `a` and writes `n` limbs at `r`, valid by the
    // caller's contract: `n / 8` iterations of eight, a block of four if `n & 4`, then
    // `n mod 4` limbs. Each limb of `a` is read before the limb of `r` at the same index
    // is written, so `r == a` is safe. `mulx` (BMI2, which the caller guarantees) takes
    // `b` in `rdx`. In a block, limb `i` is the low half of product `i` plus the high
    // half of product `i - 1` and CF; `test` clears CF first, `dec` leaves it, and
    // `adc {h}, 0` ends each block, which cannot wrap since the product fits in one limb
    // more than its operand.
    unsafe {
        asm!(
            "mov ecx, {n:e}",
            "xor {h:e}, {h:e}",
            "shr {n}, 3",
            "test {n}, {n}",
            "jz 3f",
            ".p2align 5",
            "2:",
            block8!(mul_1_limb),
            "lea {a}, [{a} + 64]",
            "lea {r}, [{r} + 64]",
            "dec {n}",
            "jnz 2b",
            "3:",
            "adc {h}, 0",
            "test ecx, 4",
            "jz 4f",
            block4!(mul_1_limb),
            "adc {h}, 0",
            "lea {a}, [{a} + 32]",
            "lea {r}, [{r} + 32]",
            "4:",
            tail3!(mul_1_last),
            a = inout(reg) a => _,
            r = inout(reg) r => _,
            n = inout(reg) n => _,
            h = out(reg) high,
            g = out(reg) _,
            l = out(reg) _,
            out("rcx") _,
            in("rdx") b,
            options(nostack),
        );
    }
    high
}

/// `r = r + a * b` on `n` limbs, with `mulx`, `adcx` and `adox`; returns the high limb.
///
/// # Safety
///
/// As [`addmul_1_raw`], and the CPU has BMI2 and ADX.
#[inline]
pub(super) unsafe fn addmul_1_adx_raw(r: *mut u64, a: *const u64, n: usize, b: u64) -> u64 {
    let high: u64;
    // SAFETY: the block reads `n` limbs at `a` and reads and writes `n` limbs at `r`,
    // valid and disjoint by the caller's contract, as in `mul_1_mulx_raw`; the caller
    // guarantees BMI2 and ADX. In a block, the sums with the high halves carry through
    // OF and those with the limbs of `r` through CF; the zero `{z}` folds OF into the
    // high limb before each `dec` (which then clears OF) and at the end of each block,
    // and CF at the end of each block. Neither addition wraps, since `r + a * b` over the
    // limbs so far fits in one limb more.
    unsafe {
        asm!(
            "mov ecx, {n:e}",
            "xor {h:e}, {h:e}",
            "xor {z:e}, {z:e}",
            "shr {n}, 3",
            "test {n}, {n}",
            "jz 3f",
            ".p2align 5",
            "2:",
            block8!(addmul_1_limb),
            "adox {h}, {z}",
            "lea {a}, [{a} + 64]",
            "lea {r}, [{r} + 64]",
            "dec {n}",
            "jnz 2b",
            "3:",
            "adcx {h}, {z}",
            "test ecx, 4",
            "jz 4f",
            block4!(addmul_1_limb),
            "adox {h}, {z}",
            "adcx {h}, {z}",
            "lea {a}, [{a} + 32]",
            "lea {r}, [{r} + 32]",
            "4:",
            tail3!(addmul_1_last),
            a = inout(reg) a => _,
            r = inout(reg) r => _,
            n = inout(reg) n => _,
            h = out(reg) high,
            g = out(reg) _,
            l = out(reg) _,
            z = out(reg) _,
            out("rcx") _,
            in("rdx") b,
            options(nostack),
        );
    }
    high
}

/// `r = r - a * b` modulo `2^(64 n)` on `n` limbs, with `mulx`, `adcx` and `adox`;
/// returns the limb still to subtract.
///
/// # Safety
///
/// As [`addmul_1_raw`], and the CPU has BMI2 and ADX.
#[inline]
unsafe fn submul_1_adx_raw(r: *mut u64, a: *const u64, n: usize, b: u64) -> u64 {
    let borrow: u64;
    // SAFETY: as in `addmul_1_adx_raw`. Each block starts with CF at 1 (`stc`, which
    // leaves ZF to the `jz` after it) and ends with `cmc`, which turns CF into the
    // borrow of the block, folded with OF into the high limb. The result, the high limb
    // of `a * b` plus at most one, fits in a limb; so does every partial one. The last
    // limbs subtract with `sub`, whose CF is the borrow.
    unsafe {
        asm!(
            "mov ecx, {n:e}",
            "xor {h:e}, {h:e}",
            "xor {z:e}, {z:e}",
            "shr {n}, 3",
            "test {n}, {n}",
            "stc",
            "jz 3f",
            ".p2align 5",
            "2:",
            block8!(submul_1_limb),
            "adox {h}, {z}",
            "lea {a}, [{a} + 64]",
            "lea {r}, [{r} + 64]",
            "dec {n}",
            "jnz 2b",
            "3:",
            "cmc",
            "adcx {h}, {z}",
            "test ecx, 4",
            "stc",
            "jz 4f",
            block4!(submul_1_limb),
            "adox {h}, {z}",
            "cmc",
            "adcx {h}, {z}",
            "lea {a}, [{a} + 32]",
            "lea {r}, [{r} + 32]",
            "4:",
            tail3!(submul_1_last),
            a = inout(reg) a => _,
            r = inout(reg) r => _,
            n = inout(reg) n => _,
            h = out(reg) borrow,
            g = out(reg) _,
            l = out(reg) _,
            z = out(reg) _,
            out("rcx") _,
            in("rdx") b,
            options(nostack),
        );
    }
    borrow
}

// ---------------------------------------------------------------------------------------
// The versions, with the signatures of the dispatch tables, which check the lengths of
// the slices before they call them (`dispatch::Kernels`).
// ---------------------------------------------------------------------------------------

/// [`scalar::add_n`](crate::asm::scalar::add_n) with `adc`.
///
/// # Safety
///
/// The three slices have the same length.
pub(crate) unsafe fn add_n(rp: &mut [u64], ap: &[u64], bp: &[u64]) -> u64 {
    debug_assert!(rp.len() == ap.len() && ap.len() == bp.len());
    if rp.is_empty() {
        return 0;
    }
    // SAFETY: the slices hold `rp.len() >= 1` limbs each, and `rp`, a unique borrow,
    // overlaps neither `ap` nor `bp`.
    unsafe { add_raw(rp.as_mut_ptr(), ap.as_ptr(), bp.as_ptr(), rp.len()) }
}

/// [`scalar::add_n_in`](crate::asm::scalar::add_n_in) with `adc`.
///
/// # Safety
///
/// The two slices have the same length.
pub(crate) unsafe fn add_n_in(ap: &mut [u64], bp: &[u64]) -> u64 {
    debug_assert_eq!(ap.len(), bp.len());
    if ap.is_empty() {
        return 0;
    }
    let p = ap.as_mut_ptr();
    // SAFETY: the slices hold `ap.len() >= 1` limbs each, and `ap`, a unique borrow, does
    // not overlap `bp`; the sum goes over `ap` itself, which `add_raw` allows.
    unsafe { add_raw(p, p, bp.as_ptr(), ap.len()) }
}

/// [`scalar::sub_n`](crate::asm::scalar::sub_n) with `sbb`.
///
/// # Safety
///
/// The three slices have the same length.
pub(crate) unsafe fn sub_n(rp: &mut [u64], ap: &[u64], bp: &[u64]) -> u64 {
    debug_assert!(rp.len() == ap.len() && ap.len() == bp.len());
    if rp.is_empty() {
        return 0;
    }
    // SAFETY: as in `add_n`.
    unsafe { sub_raw(rp.as_mut_ptr(), ap.as_ptr(), bp.as_ptr(), rp.len()) }
}

/// [`scalar::sub_n_in`](crate::asm::scalar::sub_n_in) with `sbb`.
///
/// # Safety
///
/// The two slices have the same length.
pub(crate) unsafe fn sub_n_in(ap: &mut [u64], bp: &[u64]) -> u64 {
    debug_assert_eq!(ap.len(), bp.len());
    if ap.is_empty() {
        return 0;
    }
    let p = ap.as_mut_ptr();
    // SAFETY: as in `add_n_in`.
    unsafe { sub_raw(p, p, bp.as_ptr(), ap.len()) }
}

/// [`scalar::mul_1`](crate::asm::scalar::mul_1) with `mul`.
///
/// # Safety
///
/// The two slices have the same length.
#[inline]
pub(crate) unsafe fn mul_1(rp: &mut [u64], ap: &[u64], b: u64) -> u64 {
    debug_assert_eq!(rp.len(), ap.len());
    match rp.len() {
        0 => 0,
        1 => {
            let (low, high) = limb_mul_add(0, ap[0], b);
            rp[0] = low;
            high
        }
        // SAFETY: the slices hold `n >= 2` limbs each, and are disjoint.
        n => unsafe { mul_1_raw(rp.as_mut_ptr(), ap.as_ptr(), n, b) },
    }
}

/// [`scalar::mul_1_in`](crate::asm::scalar::mul_1_in) with `mul`, from four limbs on.
///
/// # Safety
///
/// None beyond Rust's: every x86_64 CPU runs it. It is `unsafe` for the type of the slot
/// of the dispatch tables.
#[inline]
pub(crate) unsafe fn mul_1_in(ap: &mut [u64], b: u64) -> u64 {
    match ap.len() {
        // Below four limbs the code that LLVM makes from the mirror pairs the limbs as
        // `mul_1_raw` does, without its setup.
        0..=3 => crate::asm::scalar::mul_1_in(ap, b),
        n => {
            let p = ap.as_mut_ptr();
            // SAFETY: `ap` holds `n >= 4` limbs; the product goes over `ap` itself, which
            // `mul_1_raw` allows.
            unsafe { mul_1_raw(p, p, n, b) }
        }
    }
}

/// [`scalar::addmul_1`](crate::asm::scalar::addmul_1) with `mul`.
///
/// # Safety
///
/// The two slices have the same length.
#[inline]
pub(crate) unsafe fn addmul_1(rp: &mut [u64], ap: &[u64], b: u64) -> u64 {
    debug_assert_eq!(rp.len(), ap.len());
    match rp.len() {
        0 => 0,
        1 => {
            let (low, high) = limb_mul_add(rp[0], ap[0], b);
            rp[0] = low;
            high
        }
        // SAFETY: the slices hold `n >= 2` limbs each, and are disjoint.
        n => unsafe { addmul_1_raw(rp.as_mut_ptr(), ap.as_ptr(), n, b) },
    }
}

/// [`scalar::submul_1`](crate::asm::scalar::submul_1) with `mul`.
///
/// # Safety
///
/// The two slices have the same length.
#[inline]
pub(crate) unsafe fn submul_1(rp: &mut [u64], ap: &[u64], b: u64) -> u64 {
    debug_assert_eq!(rp.len(), ap.len());
    match rp.len() {
        0 => 0,
        1 => {
            let (low, borrow) = limb_mul_sub(rp[0], ap[0], b);
            rp[0] = low;
            borrow
        }
        // SAFETY: the slices hold `n >= 2` limbs each, and are disjoint.
        n => unsafe { submul_1_raw(rp.as_mut_ptr(), ap.as_ptr(), n, b) },
    }
}

/// [`scalar::mul_1`](crate::asm::scalar::mul_1) with `mulx`, from four limbs on.
///
/// # Safety
///
/// The two slices have the same length, and the CPU has BMI2.
pub(crate) unsafe fn mul_1_mulx(rp: &mut [u64], ap: &[u64], b: u64) -> u64 {
    debug_assert_eq!(rp.len(), ap.len());
    match rp.len() {
        // SAFETY: the slices have the same length.
        0..=3 => unsafe { mul_1(rp, ap, b) },
        // SAFETY: the slices hold `n >= 4` limbs each and are disjoint; the caller
        // guarantees BMI2.
        n => unsafe { mul_1_mulx_raw(rp.as_mut_ptr(), ap.as_ptr(), n, b) },
    }
}

/// [`scalar::mul_1_in`](crate::asm::scalar::mul_1_in) with `mulx`, from four limbs on.
///
/// # Safety
///
/// The CPU has BMI2.
pub(crate) unsafe fn mul_1_in_mulx(ap: &mut [u64], b: u64) -> u64 {
    match ap.len() {
        0..=3 => crate::asm::scalar::mul_1_in(ap, b),
        n => {
            let p = ap.as_mut_ptr();
            // SAFETY: `ap` holds `n >= 4` limbs; the product goes over `ap` itself, which
            // `mul_1_mulx_raw` allows; the caller guarantees BMI2.
            unsafe { mul_1_mulx_raw(p, p, n, b) }
        }
    }
}

/// [`scalar::addmul_1`](crate::asm::scalar::addmul_1) with `mulx`, `adcx` and `adox`, from
/// four limbs on.
///
/// # Safety
///
/// The two slices have the same length, and the CPU has BMI2 and ADX.
pub(crate) unsafe fn addmul_1_adx(rp: &mut [u64], ap: &[u64], b: u64) -> u64 {
    debug_assert_eq!(rp.len(), ap.len());
    match rp.len() {
        // SAFETY: the slices have the same length.
        0..=3 => unsafe { addmul_1(rp, ap, b) },
        // SAFETY: the slices hold `n >= 4` limbs each and are disjoint; the caller
        // guarantees BMI2 and ADX.
        n => unsafe { addmul_1_adx_raw(rp.as_mut_ptr(), ap.as_ptr(), n, b) },
    }
}

/// [`scalar::submul_1`](crate::asm::scalar::submul_1) with `mulx`, `adcx` and `adox`, from
/// four limbs on.
///
/// # Safety
///
/// The two slices have the same length, and the CPU has BMI2 and ADX.
pub(crate) unsafe fn submul_1_adx(rp: &mut [u64], ap: &[u64], b: u64) -> u64 {
    debug_assert_eq!(rp.len(), ap.len());
    match rp.len() {
        // SAFETY: the slices have the same length.
        0..=3 => unsafe { submul_1(rp, ap, b) },
        // SAFETY: the slices hold `n >= 4` limbs each and are disjoint; the caller
        // guarantees BMI2 and ADX.
        n => unsafe { submul_1_adx_raw(rp.as_mut_ptr(), ap.as_ptr(), n, b) },
    }
}
