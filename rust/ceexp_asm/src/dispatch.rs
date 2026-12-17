//! Reading the CPU once, and choosing a version of each kernel.
//!
//! [`Features::detect`] reads the CPU with the detection macros of the standard library
//! (`is_x86_feature_detected!` and `is_aarch64_feature_detected!`), which work alike on
//! Linux, macOS and Windows. The first kernel call reads the CPU and the environment
//! variable [`MODE_VARIABLE`] once, and keeps the result in a `OnceLock`.
//!
//! The kernels come in tables, one per [`Level`]. The table of a level holds, for each
//! kernel, the fastest version that needs no instruction above that level. Tables are
//! handed out only for levels that the CPU has ([`kernels_for`]), and that is what makes
//! it sound to call the versions they hold.

use crate::scalar;
use std::sync::OnceLock;

/// The environment variable that can lower the level of the kernels in use: `auto` (the
/// default) or the name of a [`Level`], case and surrounding spaces ignored. A level
/// above what the CPU has gives the highest level it has. Any other value is ignored, as
/// `auto`, and [`Report::ignored_mode`] records it.
pub const MODE_VARIABLE: &str = "CEEXP_ASM_MODE";

/// A level of kernels. Each level allows the instructions of the levels below it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Level {
    /// The safe scalar mirror only.
    Scalar,
    /// The instructions that every CPU of the architecture has: `mul`, `adc` and `sbb` on
    /// x86_64; `mul`, `umulh`, `adds`, `adcs` and NEON on aarch64.
    Baseline,
    /// x86_64 with BMI2 and ADX (`mulx`, `adcx`, `adox`).
    Adx,
    /// x86_64 with BMI2, ADX, AVX2 and FMA.
    Avx2,
    /// x86_64 with BMI2, ADX, AVX2, FMA, and AVX-512 F, VL and IFMA.
    Avx512,
}

impl Level {
    /// Every level, from the lowest.
    pub const ALL: [Level; 5] = [
        Level::Scalar,
        Level::Baseline,
        Level::Adx,
        Level::Avx2,
        Level::Avx512,
    ];

    /// The name of the level, as [`MODE_VARIABLE`] spells it.
    pub const fn name(self) -> &'static str {
        match self {
            Level::Scalar => "scalar",
            Level::Baseline => "baseline",
            Level::Adx => "adx",
            Level::Avx2 => "avx2",
            Level::Avx512 => "avx512",
        }
    }

    /// The level called `name`, case and surrounding spaces ignored.
    pub fn from_name(name: &str) -> Option<Level> {
        let name = name.trim();
        Level::ALL
            .into_iter()
            .find(|level| level.name().eq_ignore_ascii_case(name))
    }
}

/// A CPU feature that some version of a kernel uses.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Feature {
    /// x86_64 BMI2 (`mulx`).
    Bmi2,
    /// x86_64 ADX (`adcx`, `adox`).
    Adx,
    /// x86_64 AVX2.
    Avx2,
    /// x86_64 FMA (`vfmadd`, `vfmsub`, `vfnmadd`).
    Fma,
    /// x86_64 AVX-512 Foundation.
    Avx512f,
    /// x86_64 AVX-512 vector length extensions.
    Avx512vl,
    /// x86_64 AVX-512 52-bit integer multiply-add (IFMA).
    Avx512ifma,
    /// x86_64 SHA extensions (SHA-NI).
    Sha,
    /// aarch64 SHA-2 instructions of the cryptographic extension.
    Sha2,
}

impl Feature {
    /// Every feature.
    pub const ALL: [Feature; 9] = [
        Feature::Bmi2,
        Feature::Adx,
        Feature::Avx2,
        Feature::Fma,
        Feature::Avx512f,
        Feature::Avx512vl,
        Feature::Avx512ifma,
        Feature::Sha,
        Feature::Sha2,
    ];

    /// The name of the feature in the detection macros of the standard library.
    pub const fn name(self) -> &'static str {
        match self {
            Feature::Bmi2 => "bmi2",
            Feature::Adx => "adx",
            Feature::Avx2 => "avx2",
            Feature::Fma => "fma",
            Feature::Avx512f => "avx512f",
            Feature::Avx512vl => "avx512vl",
            Feature::Avx512ifma => "avx512ifma",
            Feature::Sha => "sha",
            Feature::Sha2 => "sha2",
        }
    }

    const fn bit(self) -> u16 {
        1 << self as u16
    }
}

/// A set of CPU features.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct Features(u16);

impl Features {
    /// The empty set.
    pub const NONE: Features = Features(0);

    /// The set with `feature` added.
    #[must_use]
    pub const fn with(self, feature: Feature) -> Features {
        Features(self.0 | feature.bit())
    }

    /// Whether the set has `feature`.
    pub const fn has(self, feature: Feature) -> bool {
        self.0 & feature.bit() != 0
    }

    /// The names of the features of the set, in the order of [`Feature::ALL`].
    pub fn names(self) -> Vec<&'static str> {
        Feature::ALL
            .into_iter()
            .filter(|&f| self.has(f))
            .map(Feature::name)
            .collect()
    }

    /// The features of the CPU that runs this code, read now. [`detected`] keeps the
    /// result of the first read.
    pub fn detect() -> Features {
        detect()
    }

    /// The highest level whose instructions this set and the architecture of the build
    /// provide, whatever the build compiled in (see [`BUILD_LEVEL`]).
    pub const fn max_level(self) -> Level {
        if cfg!(target_arch = "x86_64") {
            if !(self.has(Feature::Bmi2) && self.has(Feature::Adx)) {
                Level::Baseline
            } else if !(self.has(Feature::Avx2) && self.has(Feature::Fma)) {
                Level::Adx
            } else if self.has(Feature::Avx512f)
                && self.has(Feature::Avx512vl)
                && self.has(Feature::Avx512ifma)
            {
                Level::Avx512
            } else {
                Level::Avx2
            }
        } else if cfg!(target_arch = "aarch64") {
            Level::Baseline
        } else {
            Level::Scalar
        }
    }
}

#[cfg(target_arch = "x86_64")]
fn detect() -> Features {
    let mut found = Features::NONE;
    macro_rules! probe {
        ($($feature:ident = $name:tt),* $(,)?) => {$(
            if std::arch::is_x86_feature_detected!($name) {
                found = found.with(Feature::$feature);
            }
        )*};
    }
    probe!(
        Bmi2 = "bmi2",
        Adx = "adx",
        Avx2 = "avx2",
        Fma = "fma",
        Avx512f = "avx512f",
        Avx512vl = "avx512vl",
        Avx512ifma = "avx512ifma",
        Sha = "sha",
    );
    found
}

#[cfg(target_arch = "aarch64")]
fn detect() -> Features {
    if std::arch::is_aarch64_feature_detected!("sha2") {
        Features::NONE.with(Feature::Sha2)
    } else {
        Features::NONE
    }
}

#[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
fn detect() -> Features {
    Features::NONE
}

/// The highest level that this build has kernels for: [`Level::Scalar`] without the
/// feature `asm` or on an architecture other than x86_64 and aarch64.
pub const BUILD_LEVEL: Level = if cfg!(all(feature = "asm", target_arch = "x86_64")) {
    Level::Avx512
} else if cfg!(all(feature = "asm", target_arch = "aarch64")) {
    Level::Baseline
} else {
    Level::Scalar
};

/// The level that a CPU with the features `detected` uses when [`MODE_VARIABLE`] asks
/// for `cap` (`None` for `auto`): the highest level that the CPU and the build have, and
/// never above `cap`.
pub fn select(detected: Features, cap: Option<Level>) -> Level {
    let level = detected.max_level().min(BUILD_LEVEL);
    cap.map_or(level, |cap| cap.min(level))
}

/// What [`MODE_VARIABLE`] asks for.
#[derive(Clone, Debug, PartialEq, Eq)]
enum Mode {
    /// Unset, `auto`, or a value that names no level.
    Auto { ignored: Option<String> },
    /// The name of a level.
    Cap(Level),
}

impl Mode {
    fn parse(value: Option<&str>) -> Mode {
        match value {
            None => Mode::Auto { ignored: None },
            Some(text) if text.trim().eq_ignore_ascii_case("auto") => Mode::Auto { ignored: None },
            Some(text) => Level::from_name(text).map_or_else(
                || Mode::Auto {
                    ignored: Some(text.to_owned()),
                },
                Mode::Cap,
            ),
        }
    }

    fn cap(&self) -> Option<Level> {
        match self {
            Mode::Auto { .. } => None,
            Mode::Cap(level) => Some(*level),
        }
    }
}

struct State {
    detected: Features,
    mode: Mode,
    level: Level,
}

static STATE: OnceLock<State> = OnceLock::new();

fn state() -> &'static State {
    STATE.get_or_init(|| {
        let detected = detect();
        let value = std::env::var_os(MODE_VARIABLE);
        let mode = Mode::parse(value.as_deref().map(|v| v.to_str().unwrap_or("\u{fffd}")));
        let level = select(detected, mode.cap());
        State {
            detected,
            mode,
            level,
        }
    })
}

/// The features of the CPU, as read by the first kernel call.
pub fn detected() -> Features {
    state().detected
}

/// The highest level that the CPU and the build have, whatever [`MODE_VARIABLE`] says.
pub fn max_level() -> Level {
    select(state().detected, None)
}

/// The level in use: [`max_level`], lowered by [`MODE_VARIABLE`].
pub fn level() -> Level {
    state().level
}

/// The kernels in use: the table of [`level`].
#[inline]
pub fn kernels() -> &'static Kernels {
    &TABLES[state().level as usize]
}

/// The table of `level`, or `None` when the CPU or the build lacks that level. Tests and
/// benchmarks use it to run each level in one process; [`MODE_VARIABLE`] does not limit
/// it.
pub fn kernels_for(level: Level) -> Option<&'static Kernels> {
    (level <= max_level()).then(|| &TABLES[level as usize])
}

/// What the dispatch found and chose, for telemetry and bug reports.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Report {
    /// The architecture of the build (`std::env::consts::ARCH`).
    pub arch: &'static str,
    /// The features of the CPU that some version of a kernel uses.
    pub detected: Vec<&'static str>,
    /// What [`MODE_VARIABLE`] asks for: `auto` or the name of a level.
    pub mode: &'static str,
    /// The value of [`MODE_VARIABLE`] when it names no level, and was taken as `auto`.
    pub ignored_mode: Option<String>,
    /// The highest level that the CPU and the build have.
    pub max_level: &'static str,
    /// The level in use.
    pub level: &'static str,
    /// The version in use of each kernel, as `(kernel, version)` pairs.
    pub kernels: Vec<(&'static str, &'static str)>,
}

/// What the dispatch found and chose.
pub fn report() -> Report {
    let state = state();
    let (mode, ignored_mode) = match &state.mode {
        Mode::Auto { ignored } => ("auto", ignored.clone()),
        Mode::Cap(level) => (level.name(), None),
    };
    Report {
        arch: std::env::consts::ARCH,
        detected: state.detected.names(),
        mode,
        ignored_mode,
        max_level: max_level().name(),
        level: state.level.name(),
        kernels: kernels().versions(),
    }
}

// The type of a slot of a table. Where a table can hold assembly, the slots are `unsafe
// fn` pointers, to versions that need the CPU features of their level; elsewhere they
// are plain `fn` pointers, to the scalar mirror.
#[cfg(all(feature = "asm", any(target_arch = "x86_64", target_arch = "aarch64")))]
macro_rules! kernel_type {
    ($name:ident = $($signature:tt)*) => {
        type $name = unsafe $($signature)*;
    };
}

#[cfg(not(all(feature = "asm", any(target_arch = "x86_64", target_arch = "aarch64"))))]
macro_rules! kernel_type {
    ($name:ident = $($signature:tt)*) => {
        type $name = $($signature)*;
    };
}

// Calls the version of a slot.
#[cfg(all(feature = "asm", any(target_arch = "x86_64", target_arch = "aarch64")))]
macro_rules! call {
    ($slot:expr, $($arg:expr),* $(,)?) => {
        // SAFETY: a table is handed out only for a level that the CPU has (`kernels`,
        // `kernels_for`), and holds only versions that need no instruction above its
        // level; the caller has checked the lengths that the version requires.
        unsafe { ($slot.run)($($arg),*) }
    };
}

#[cfg(not(all(feature = "asm", any(target_arch = "x86_64", target_arch = "aarch64"))))]
macro_rules! call {
    ($slot:expr, $($arg:expr),* $(,)?) => {
        ($slot.run)($($arg),*)
    };
}

kernel_type!(BinaryFn = fn(&mut [u64], &[u64], &[u64]) -> u64);
kernel_type!(InPlaceFn = fn(&mut [u64], &[u64]) -> u64);
kernel_type!(ByLimbFn = fn(&mut [u64], &[u64], u64) -> u64);
kernel_type!(ByLimbInPlaceFn = fn(&mut [u64], u64) -> u64);
kernel_type!(ProductFn = fn(&mut [u64], &[u64], &[u64]));
kernel_type!(SquareFn = fn(&mut [u64], &[u64]));
kernel_type!(ShiftFn = fn(&mut [u64], &[u64], u32) -> u64);
kernel_type!(NttLevelFn = fn(&mut [u64], &[u64], usize, u64));
kernel_type!(ChunksFn = fn(&mut [u64], &[u8]) -> bool);
kernel_type!(PowmodFn = fn(&mut [u64], u64, &[u64], &[u64]));

/// One kernel of a table: the version to run, and its name for [`Report::kernels`].
#[derive(Clone, Copy)]
struct Slot<F> {
    run: F,
    version: &'static str,
}

const fn scalar_slot<F>(run: F) -> Slot<F> {
    slot(run, "scalar")
}

const fn slot<F>(run: F, version: &'static str) -> Slot<F> {
    Slot { run, version }
}

/// A table of kernels: for each kernel, the fastest version allowed by one level.
///
/// The methods check the lengths of their slices, then run the version of the table;
/// every version returns what the function of the same name in [`crate::scalar`]
/// returns.
pub struct Kernels {
    level: Level,
    add_n: Slot<BinaryFn>,
    add_n_in: Slot<InPlaceFn>,
    sub_n: Slot<BinaryFn>,
    sub_n_in: Slot<InPlaceFn>,
    mul_1: Slot<ByLimbFn>,
    mul_1_in: Slot<ByLimbInPlaceFn>,
    addmul_1: Slot<ByLimbFn>,
    submul_1: Slot<ByLimbFn>,
    mul_basecase: Slot<ProductFn>,
    sqr_basecase: Slot<SquareFn>,
    sqr_diag_addlsh1: Slot<InPlaceFn>,
    shl_bits: Slot<ShiftFn>,
    shr_bits: Slot<ShiftFn>,
    divrem_1: Slot<ByLimbFn>,
    divexact_by3: Slot<InPlaceFn>,
    ntt_forward_level: Slot<NttLevelFn>,
    ntt_backward_level: Slot<NttLevelFn>,
    decimal_chunks: Slot<ChunksFn>,
    powmod_batch: Slot<PowmodFn>,
}

/// The table of `level`: the scalar mirror, with each kernel replaced by the fastest
/// version of the architecture whose instructions the level allows. A version that is not
/// faster than the mirror at some length on the CPUs we measure stays out of the table.
#[cfg_attr(
    not(all(feature = "asm", any(target_arch = "x86_64", target_arch = "aarch64"))),
    allow(unused_mut)
)]
const fn table(level: Level) -> Kernels {
    let mut k = Kernels {
        level,
        add_n: scalar_slot(scalar::add_n),
        add_n_in: scalar_slot(scalar::add_n_in),
        sub_n: scalar_slot(scalar::sub_n),
        sub_n_in: scalar_slot(scalar::sub_n_in),
        mul_1: scalar_slot(scalar::mul_1),
        mul_1_in: scalar_slot(scalar::mul_1_in),
        addmul_1: scalar_slot(scalar::addmul_1),
        submul_1: scalar_slot(scalar::submul_1),
        mul_basecase: scalar_slot(scalar::mul_basecase),
        sqr_basecase: scalar_slot(scalar::sqr_basecase),
        sqr_diag_addlsh1: scalar_slot(scalar::sqr_diag_addlsh1),
        shl_bits: scalar_slot(scalar::shl_bits),
        shr_bits: scalar_slot(scalar::shr_bits),
        divrem_1: scalar_slot(scalar::divrem_1),
        divexact_by3: scalar_slot(scalar::divexact_by3),
        ntt_forward_level: scalar_slot(scalar::ntt_forward_level),
        ntt_backward_level: scalar_slot(scalar::ntt_backward_level),
        decimal_chunks: scalar_slot(scalar::decimal_chunks),
        powmod_batch: scalar_slot(scalar::powmod_batch),
    };
    #[cfg(all(feature = "asm", target_arch = "x86_64"))]
    {
        use crate::arch::x86_64::limbs as x;
        if level as u8 >= Level::Baseline as u8 {
            k.add_n = slot(x::add_n, "x86_64-adc");
            k.add_n_in = slot(x::add_n_in, "x86_64-adc");
            k.sub_n = slot(x::sub_n, "x86_64-sbb");
            k.sub_n_in = slot(x::sub_n_in, "x86_64-sbb");
            k.mul_1 = slot(x::mul_1, "x86_64-mul");
            k.mul_1_in = slot(x::mul_1_in, "x86_64-mul");
            k.addmul_1 = slot(x::addmul_1, "x86_64-mul");
            k.submul_1 = slot(x::submul_1, "x86_64-mul");
        }
        if level as u8 >= Level::Adx as u8 {
            k.mul_1 = slot(x::mul_1_mulx, "x86_64-mulx");
            k.mul_1_in = slot(x::mul_1_in_mulx, "x86_64-mulx");
            k.addmul_1 = slot(x::addmul_1_adx, "x86_64-adx");
            k.submul_1 = slot(x::submul_1_adx, "x86_64-adx");
        }
        use crate::arch::x86_64::products as p;
        if level as u8 >= Level::Baseline as u8 {
            k.mul_basecase = slot(p::mul_basecase, "x86_64-mul");
            k.sqr_basecase = slot(p::sqr_basecase, "x86_64-mul");
        }
        if level as u8 >= Level::Adx as u8 {
            k.mul_basecase = slot(p::mul_basecase_adx, "x86_64-adx");
            k.sqr_basecase = slot(p::sqr_basecase_adx, "x86_64-adx");
            k.sqr_diag_addlsh1 = slot(p::sqr_diag_addlsh1_adx, "x86_64-adx");
        }
        if level as u8 >= Level::Avx2 as u8 {
            use crate::arch::x86_64::powmod_fma;
            k.powmod_batch = slot(powmod_fma::powmod_batch_fma, "x86_64-fma");
        }
        if level as u8 >= Level::Avx512 as u8 {
            use crate::arch::x86_64::{ifma, powmod};
            k.mul_basecase = slot(ifma::mul_basecase_ifma, "x86_64-ifma");
            k.powmod_batch = slot(powmod::powmod_batch_ifma, "x86_64-ifma");
        }
        use crate::arch::x86_64::{division as d, shifts as s};
        if level as u8 >= Level::Baseline as u8 {
            k.shl_bits = slot(s::shl_bits, "x86_64-sse2");
            k.shr_bits = slot(s::shr_bits, "x86_64-sse2");
            k.divrem_1 = slot(d::divrem_1, "x86_64-mul");
            k.divexact_by3 = slot(d::divexact_by3, "x86_64-mul");
        }
        if level as u8 >= Level::Avx2 as u8 {
            k.shl_bits = slot(s::shl_bits_avx2, "x86_64-avx2");
            k.shr_bits = slot(s::shr_bits_avx2, "x86_64-avx2");
            use crate::arch::x86_64::ntt as n;
            k.ntt_forward_level = slot(n::ntt_forward_level_avx2, "x86_64-avx2");
            k.ntt_backward_level = slot(n::ntt_backward_level_avx2, "x86_64-avx2");
            use crate::arch::x86_64::digits;
            k.decimal_chunks = slot(digits::decimal_chunks_avx2, "x86_64-avx2");
        }
    }
    #[cfg(all(feature = "asm", target_arch = "aarch64"))]
    {
        use crate::arch::aarch64::limbs as x;
        if level as u8 >= Level::Baseline as u8 {
            k.add_n = slot(x::add_n, "aarch64-adcs");
            k.add_n_in = slot(x::add_n_in, "aarch64-adcs");
            k.sub_n = slot(x::sub_n, "aarch64-sbcs");
            k.sub_n_in = slot(x::sub_n_in, "aarch64-sbcs");
            k.mul_1 = slot(x::mul_1, "aarch64-umulh");
            k.mul_1_in = slot(x::mul_1_in, "aarch64-umulh");
            k.addmul_1 = slot(x::addmul_1, "aarch64-umulh");
            k.submul_1 = slot(x::submul_1, "aarch64-umulh");
            use crate::arch::aarch64::products as p;
            k.mul_basecase = slot(p::mul_basecase, "aarch64-umulh");
            k.sqr_basecase = slot(p::sqr_basecase, "aarch64-umulh");
            k.sqr_diag_addlsh1 = slot(p::sqr_diag_addlsh1, "aarch64-extr");
            use crate::arch::aarch64::{division as d, shifts as s};
            k.shl_bits = slot(s::shl_bits, "aarch64-neon");
            k.shr_bits = slot(s::shr_bits, "aarch64-neon");
            k.divrem_1 = slot(d::divrem_1, "aarch64-umulh");
            k.divexact_by3 = slot(d::divexact_by3, "aarch64-umulh");
            use crate::arch::aarch64::digits;
            k.decimal_chunks = slot(digits::decimal_chunks_neon, "aarch64-neon");
        }
    }
    k
}

/// The tables, indexed by level.
static TABLES: [Kernels; 5] = [
    table(Level::Scalar),
    table(Level::Baseline),
    table(Level::Adx),
    table(Level::Avx2),
    table(Level::Avx512),
];

impl Kernels {
    /// The level of the table.
    pub fn level(&self) -> Level {
        self.level
    }

    /// The version of each kernel, as `(kernel, version)` pairs.
    pub fn versions(&self) -> Vec<(&'static str, &'static str)> {
        vec![
            ("add_n", self.add_n.version),
            ("add_n_in", self.add_n_in.version),
            ("sub_n", self.sub_n.version),
            ("sub_n_in", self.sub_n_in.version),
            ("mul_1", self.mul_1.version),
            ("mul_1_in", self.mul_1_in.version),
            ("addmul_1", self.addmul_1.version),
            ("submul_1", self.submul_1.version),
            ("mul_basecase", self.mul_basecase.version),
            ("sqr_basecase", self.sqr_basecase.version),
            ("sqr_diag_addlsh1", self.sqr_diag_addlsh1.version),
            ("shl_bits", self.shl_bits.version),
            ("shr_bits", self.shr_bits.version),
            ("divrem_1", self.divrem_1.version),
            ("divexact_by3", self.divexact_by3.version),
            ("ntt_forward_level", self.ntt_forward_level.version),
            ("ntt_backward_level", self.ntt_backward_level.version),
            ("decimal_chunks", self.decimal_chunks.version),
            ("powmod_batch", self.powmod_batch.version),
        ]
    }

    /// [`scalar::add_n`] with the version of this table.
    #[inline]
    pub fn add_n(&self, rp: &mut [u64], ap: &[u64], bp: &[u64]) -> u64 {
        scalar::check_same_len("add_n", rp.len(), ap.len(), bp.len());
        call!(self.add_n, rp, ap, bp)
    }

    /// [`scalar::add_n_in`] with the version of this table.
    #[inline]
    pub fn add_n_in(&self, ap: &mut [u64], bp: &[u64]) -> u64 {
        scalar::check_pair_len("add_n_in", ap.len(), bp.len());
        call!(self.add_n_in, ap, bp)
    }

    /// [`scalar::sub_n`] with the version of this table.
    #[inline]
    pub fn sub_n(&self, rp: &mut [u64], ap: &[u64], bp: &[u64]) -> u64 {
        scalar::check_same_len("sub_n", rp.len(), ap.len(), bp.len());
        call!(self.sub_n, rp, ap, bp)
    }

    /// [`scalar::sub_n_in`] with the version of this table.
    #[inline]
    pub fn sub_n_in(&self, ap: &mut [u64], bp: &[u64]) -> u64 {
        scalar::check_pair_len("sub_n_in", ap.len(), bp.len());
        call!(self.sub_n_in, ap, bp)
    }

    /// [`scalar::mul_1`] with the version of this table.
    #[inline]
    pub fn mul_1(&self, rp: &mut [u64], ap: &[u64], b: u64) -> u64 {
        scalar::check_pair_len("mul_1", rp.len(), ap.len());
        call!(self.mul_1, rp, ap, b)
    }

    /// [`scalar::mul_1_in`] with the version of this table.
    #[inline]
    pub fn mul_1_in(&self, ap: &mut [u64], b: u64) -> u64 {
        call!(self.mul_1_in, ap, b)
    }

    /// [`scalar::addmul_1`] with the version of this table.
    #[inline]
    pub fn addmul_1(&self, rp: &mut [u64], ap: &[u64], b: u64) -> u64 {
        scalar::check_pair_len("addmul_1", rp.len(), ap.len());
        call!(self.addmul_1, rp, ap, b)
    }

    /// [`scalar::submul_1`] with the version of this table.
    #[inline]
    pub fn submul_1(&self, rp: &mut [u64], ap: &[u64], b: u64) -> u64 {
        scalar::check_pair_len("submul_1", rp.len(), ap.len());
        call!(self.submul_1, rp, ap, b)
    }

    /// [`scalar::mul_basecase`] with the version of this table.
    #[inline]
    pub fn mul_basecase(&self, rp: &mut [u64], ap: &[u64], bp: &[u64]) {
        scalar::check_product_len("mul_basecase", rp.len(), ap.len(), bp.len());
        call!(self.mul_basecase, rp, ap, bp)
    }

    /// [`scalar::sqr_basecase`] with the version of this table.
    #[inline]
    pub fn sqr_basecase(&self, rp: &mut [u64], ap: &[u64]) {
        scalar::check_product_len("sqr_basecase", rp.len(), ap.len(), ap.len());
        call!(self.sqr_basecase, rp, ap)
    }

    /// [`scalar::sqr_diag_addlsh1`] with the version of this table.
    #[inline]
    pub fn sqr_diag_addlsh1(&self, rp: &mut [u64], ap: &[u64]) -> u64 {
        scalar::check_product_len("sqr_diag_addlsh1", rp.len(), ap.len(), ap.len());
        call!(self.sqr_diag_addlsh1, rp, ap)
    }

    /// [`scalar::shl_bits`] with the version of this table.
    #[inline]
    pub fn shl_bits(&self, rp: &mut [u64], ap: &[u64], shift: u32) -> u64 {
        scalar::check_pair_len("shl_bits", rp.len(), ap.len());
        scalar::check_shift("shl_bits", shift);
        call!(self.shl_bits, rp, ap, shift)
    }

    /// [`scalar::shr_bits`] with the version of this table.
    #[inline]
    pub fn shr_bits(&self, rp: &mut [u64], ap: &[u64], shift: u32) -> u64 {
        scalar::check_pair_len("shr_bits", rp.len(), ap.len());
        scalar::check_shift("shr_bits", shift);
        call!(self.shr_bits, rp, ap, shift)
    }

    /// [`scalar::divrem_1`] with the version of this table.
    #[inline]
    pub fn divrem_1(&self, qp: &mut [u64], ap: &[u64], d: u64) -> u64 {
        scalar::check_pair_len("divrem_1", qp.len(), ap.len());
        scalar::check_divisor("divrem_1", d);
        call!(self.divrem_1, qp, ap, d)
    }

    /// [`scalar::divexact_by3`] with the version of this table.
    #[inline]
    pub fn divexact_by3(&self, rp: &mut [u64], ap: &[u64]) -> u64 {
        scalar::check_pair_len("divexact_by3", rp.len(), ap.len());
        call!(self.divexact_by3, rp, ap)
    }

    /// [`scalar::ntt_forward_level`] with the version of this table.
    #[inline]
    pub fn ntt_forward_level(&self, a: &mut [u64], roots: &[u64], half: usize, p: u64) {
        scalar::check_ntt_level("ntt_forward_level", a.len(), roots.len(), half);
        call!(self.ntt_forward_level, a, roots, half, p)
    }

    /// [`scalar::ntt_backward_level`] with the version of this table.
    #[inline]
    pub fn ntt_backward_level(&self, a: &mut [u64], roots: &[u64], half: usize, p: u64) {
        scalar::check_ntt_level("ntt_backward_level", a.len(), roots.len(), half);
        call!(self.ntt_backward_level, a, roots, half, p)
    }

    /// [`scalar::decimal_chunks`] with the version of this table.
    #[inline]
    pub fn decimal_chunks(&self, values: &mut [u64], digits: &[u8]) -> bool {
        scalar::check_chunks_len("decimal_chunks", values.len(), digits.len());
        call!(self.decimal_chunks, values, digits)
    }

    /// [`scalar::powmod_batch`] with the version of this table.
    #[inline]
    pub fn powmod_batch(&self, out: &mut [u64], base: u64, exps: &[u64], moduli: &[u64]) {
        scalar::check_powmod("powmod_batch", out.len(), exps.len(), moduli);
        call!(self.powmod_batch, out, base, exps, moduli)
    }
}

impl core::fmt::Debug for Kernels {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("Kernels")
            .field("level", &self.level)
            .field("versions", &self.versions())
            .finish()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn levels_are_named_as_the_variable_spells_them() {
        for level in Level::ALL {
            assert_eq!(Level::from_name(level.name()), Some(level));
            assert_eq!(
                Level::from_name(&format!("  {}\n", level.name().to_uppercase())),
                Some(level)
            );
        }
        assert_eq!(Level::from_name("auto"), None);
        assert_eq!(Level::from_name("avx-512"), None);
        assert_eq!(Level::from_name(""), None);
        assert!(Level::ALL.windows(2).all(|w| w[0] < w[1]));
    }

    #[test]
    fn the_mode_is_auto_a_level_or_ignored() {
        assert_eq!(Mode::parse(None), Mode::Auto { ignored: None });
        assert_eq!(Mode::parse(Some(" AUTO ")), Mode::Auto { ignored: None });
        assert_eq!(Mode::parse(Some("Adx")), Mode::Cap(Level::Adx));
        assert_eq!(
            Mode::parse(Some("neon")),
            Mode::Auto {
                ignored: Some("neon".to_owned())
            }
        );
    }

    #[test]
    fn the_levels_of_feature_sets() {
        let adx = Features::NONE.with(Feature::Bmi2).with(Feature::Adx);
        let avx2 = adx.with(Feature::Avx2).with(Feature::Fma);
        let avx512 = avx2
            .with(Feature::Avx512f)
            .with(Feature::Avx512vl)
            .with(Feature::Avx512ifma);
        let cases = [
            (Features::NONE, Level::Baseline),
            // AVX2 without ADX (Haswell) stays at the baseline: the levels are cumulative.
            (
                Features::NONE.with(Feature::Avx2).with(Feature::Bmi2),
                Level::Baseline,
            ),
            (adx, Level::Adx),
            // AVX2 without FMA stays at adx: the level avx2 takes both.
            (adx.with(Feature::Avx2), Level::Adx),
            (avx2, Level::Avx2),
            (avx2.with(Feature::Avx512f), Level::Avx2),
            (avx512, Level::Avx512),
            (avx512.with(Feature::Sha), Level::Avx512),
        ];
        for (features, x86_level) in cases {
            let want = if cfg!(target_arch = "x86_64") {
                x86_level
            } else if cfg!(target_arch = "aarch64") {
                Level::Baseline
            } else {
                Level::Scalar
            };
            assert_eq!(features.max_level(), want, "{:?}", features.names());
        }
        assert_eq!(avx512.with(Feature::Sha).names().len(), 8);
    }

    #[test]
    fn the_mode_can_only_lower_the_level() {
        let all = Feature::ALL
            .into_iter()
            .fold(Features::NONE, Features::with);
        for features in [Features::NONE, all, detected()] {
            let top = select(features, None);
            assert!(top <= features.max_level() && top <= BUILD_LEVEL);
            for cap in Level::ALL {
                let level = select(features, Some(cap));
                assert!(level <= cap && level <= top);
                assert_eq!(level, cap.min(top));
            }
        }
    }

    #[test]
    fn tables_are_handed_out_only_for_levels_the_cpu_has() {
        let max = max_level();
        for level in Level::ALL {
            match kernels_for(level) {
                Some(table) => {
                    assert!(level <= max);
                    assert_eq!(table.level(), level);
                }
                None => assert!(level > max),
            }
        }
        assert_eq!(kernels().level(), level());
        assert!(level() <= max);
    }

    #[test]
    fn the_variable_names_a_level_when_set() {
        // Guards the CPU-level matrix of the CI: a misspelt level would silently test the
        // auto level instead.
        let state = state();
        if let Some(value) = std::env::var_os(MODE_VARIABLE) {
            let value = value.to_string_lossy();
            assert!(
                matches!(state.mode, Mode::Cap(_) | Mode::Auto { ignored: None }),
                "{MODE_VARIABLE}={value:?} names no level"
            );
            if let Some(cap) = Level::from_name(&value) {
                assert_eq!(level(), cap.min(max_level()));
            }
        } else {
            assert_eq!(level(), max_level());
        }
    }

    #[test]
    fn the_report_describes_the_tables_in_use() {
        let report = report();
        assert_eq!(report.arch, std::env::consts::ARCH);
        assert_eq!(report.level, level().name());
        assert_eq!(report.max_level, max_level().name());
        assert_eq!(report.detected, detected().names());
        assert_eq!(report.kernels, kernels().versions());
        assert_eq!(report.kernels.len(), 19);
    }

    #[test]
    fn every_table_agrees_with_the_scalar_mirror() {
        let mut seed = 0x2545_f491_4f6c_dd1d_u64;
        let mut limb = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            match seed % 6 {
                0 => 0,
                1 => u64::MAX,
                _ => seed,
            }
        };
        for level in Level::ALL {
            let Some(table) = kernels_for(level) else {
                continue;
            };
            for n in [0, 1, 2, 3, 4, 5, 7, 8, 9, 16, 33, 64] {
                for _ in 0..if cfg!(miri) { 2 } else { 20 } {
                    let a: Vec<u64> = (0..n).map(|_| limb()).collect();
                    let b: Vec<u64> = (0..n).map(|_| limb()).collect();
                    let k = limb();
                    let (mut want, mut got) = (vec![0; n], vec![0; n]);
                    assert_eq!(
                        table.add_n(&mut got, &a, &b),
                        scalar::add_n(&mut want, &a, &b)
                    );
                    assert_eq!(got, want);
                    assert_eq!(
                        table.sub_n(&mut got, &a, &b),
                        scalar::sub_n(&mut want, &a, &b)
                    );
                    assert_eq!(got, want);
                    assert_eq!(
                        table.mul_1(&mut got, &a, k),
                        scalar::mul_1(&mut want, &a, k)
                    );
                    assert_eq!(got, want);
                    let (mut want, mut got) = (b.clone(), b.clone());
                    assert_eq!(
                        table.addmul_1(&mut got, &a, k),
                        scalar::addmul_1(&mut want, &a, k)
                    );
                    assert_eq!(got, want);
                    assert_eq!(
                        table.submul_1(&mut got, &a, k),
                        scalar::submul_1(&mut want, &a, k)
                    );
                    assert_eq!(got, want);
                    assert_eq!(
                        table.add_n_in(&mut got, &a),
                        scalar::add_n_in(&mut want, &a)
                    );
                    assert_eq!(got, want);
                    assert_eq!(
                        table.sub_n_in(&mut got, &b),
                        scalar::sub_n_in(&mut want, &b)
                    );
                    assert_eq!(got, want);
                    assert_eq!(table.mul_1_in(&mut got, k), scalar::mul_1_in(&mut want, k));
                    assert_eq!(got, want);
                    for m in [0, 1, 2, 3, 5, 8, 17] {
                        let c: Vec<u64> = (0..m).map(|_| limb()).collect();
                        let (mut want, mut got) = (vec![0; n + m], vec![1; n + m]);
                        scalar::mul_basecase(&mut want, &a, &c);
                        table.mul_basecase(&mut got, &a, &c);
                        assert_eq!(got, want, "mul_basecase, {n} by {m}, {level:?}");
                    }
                    let (mut want, mut got) = (vec![0; 2 * n], vec![1; 2 * n]);
                    scalar::sqr_basecase(&mut want, &a);
                    table.sqr_basecase(&mut got, &a);
                    assert_eq!(got, want, "sqr_basecase, {n}, {level:?}");
                    let r: Vec<u64> = (0..2 * n).map(|_| limb()).collect();
                    let (mut want, mut got) = (r.clone(), r);
                    assert_eq!(
                        table.sqr_diag_addlsh1(&mut got, &a),
                        scalar::sqr_diag_addlsh1(&mut want, &a)
                    );
                    assert_eq!(got, want);
                    let (mut want, mut got) = (vec![0; n], vec![1; n]);
                    let shift = (k % 63) as u32 + 1;
                    assert_eq!(
                        table.shl_bits(&mut got, &a, shift),
                        scalar::shl_bits(&mut want, &a, shift)
                    );
                    assert_eq!(got, want);
                    assert_eq!(
                        table.shr_bits(&mut got, &a, shift),
                        scalar::shr_bits(&mut want, &a, shift)
                    );
                    assert_eq!(got, want);
                    for d in [1, 3, k >> (k % 64), k | 1 << 63, u64::MAX] {
                        let d = d.max(1);
                        assert_eq!(
                            table.divrem_1(&mut got, &a, d),
                            scalar::divrem_1(&mut want, &a, d),
                            "divrem_1 by {d:#x}, {n} limbs, {level:?}"
                        );
                        assert_eq!(got, want);
                    }
                    assert_eq!(
                        table.divexact_by3(&mut got, &a),
                        scalar::divexact_by3(&mut want, &a)
                    );
                    assert_eq!(got, want);
                    // `n` chunks of digits, and the same with one byte that is not a digit.
                    let mut digits: Vec<u8> = (0..19 * n)
                        .map(|i| b'0' + (a[i / 19] >> (i % 19 * 3) & 7) as u8 + (k as u8 & 2))
                        .collect();
                    for _ in 0..2 {
                        assert_eq!(
                            table.decimal_chunks(&mut got, &digits),
                            scalar::decimal_chunks(&mut want, &digits),
                            "decimal_chunks, {n} chunks, {level:?}"
                        );
                        assert_eq!(got, want);
                        if let Some(byte) = digits.get_mut((k as usize) % (19 * n).max(1)) {
                            *byte = (k >> 8) as u8 | 0x80;
                        }
                    }
                    // `n` powers of `k`, or of 2, by the exponents `b`, modulo odd numbers made
                    // from `a`: all below `2^52`, the lanes of IFMA, in one round of two, and
                    // below `2^50` with the base 2, the lanes of FMA, in one of four.
                    // Miri, which interprets each product, takes the short batches only.
                    if !cfg!(miri) || n <= 4 {
                        let shift = match k & 3 {
                            1 => 14,
                            3 => 0,
                            _ => 12,
                        };
                        let moduli: Vec<u64> =
                            a.iter().map(|&x| ((x >> shift) | 1).max(3)).collect();
                        let base = if k & 2 == 0 { 2 } else { k };
                        let (mut want, mut got) = (vec![0; n], vec![1; n]);
                        scalar::powmod_batch(&mut want, base, &b, &moduli);
                        table.powmod_batch(&mut got, base, &b, &moduli);
                        assert_eq!(got, want, "powmod_batch, {n} moduli, {level:?}");
                    }
                }
            }
        }
    }

    #[test]
    #[should_panic(expected = "sub_n: slices of lengths 1, 1 and 0 differ")]
    fn tables_check_the_lengths() {
        kernels().sub_n(&mut [0], &[0], &[]);
    }

    #[test]
    #[should_panic(expected = "sqr_basecase: the product of 2 and 2 limbs takes 4 limbs, not 5")]
    fn tables_check_the_length_of_a_product() {
        kernels().sqr_basecase(&mut [0; 5], &[1; 2]);
    }
}
