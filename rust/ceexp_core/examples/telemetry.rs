//! Kernel-only telemetry of `ceexp_core` for the v4.0 cycle (#290).
//!
//! Times in Rust alone, without the Python boundary, the big-integer operations behind
//! `ceexp_core::bigint::Int` and the hot kernels of the v4.0 backlog
//! (`docs/plans/BACKLOG_V4_0_MOTOR_PROPIO_ASM.md`). `benchmarks/bench_v4_telemetry.py`
//! runs it and subtracts these times from those of the public calls, which splits each
//! call into the work of the kernel and the cost of crossing between Python and Rust.
//!
//! The `Int` operations take the inputs of `benchmarks/rust_bigint` (splitmix64, same
//! seeds and sizes), so their times compare with the `dashu-int` column of ADR-0005. They
//! go through `Int` only: when the in-house engine replaces `dashu-int` behind it, this
//! example measures the new engine unchanged.
//!
//! ```text
//! cargo run --release -p ceexp_core --example telemetry
//! cargo run --release -p ceexp_core --example telemetry -- --json --max-digits 100000
//! cargo run --release -p ceexp_core --example telemetry -- --only kernels
//! ```
//!
//! Each point is the best of three batches; a batch repeats a fast operation until it
//! lasts about a quarter of a second. An operation slower than `--cap` seconds (default 1)
//! at one size is skipped at the larger sizes. Every result is reduced to a 64-bit FNV-1a
//! fingerprint, which is not cryptographic: it only shows that two engines computed the
//! same values. The test suites remain the parity gates.

use std::hint::black_box;
use std::time::Instant;

use ceexp_core::analyzers::{self, Thermometer};
use ceexp_core::bigint::Int;
use ceexp_core::bin_interval::BinInterval;
use ceexp_core::decimal::Decimals;
use ceexp_core::exact_interval::Rational;
use ceexp_core::zeta::{self, EmOutcome};
use ceexp_core::{constants, expansions, operators, sieve};

/// Sizes of the `Int` operations, in decimal digits (as `benchmarks/rust_bigint`).
const DIGITS: [u64; 5] = [1_000, 10_000, 100_000, 1_000_000, 10_000_000];

/// Target duration of one batch of a fast operation, in seconds.
const BATCH: f64 = 0.25;

/// Batches per point; the point is the fastest.
const ROUNDS: usize = 3;

struct SplitMix64(u64);

impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
}

/// `ceil(digits * log2(10))`, as `bits_for` in `benchmarks/rust_bigint`.
fn bits_for(digits: u64) -> u64 {
    (digits as f64 * 10f64.log2()).ceil() as u64
}

/// A non-negative integer of exactly `bits` bits (top bit set), from the little-endian
/// bytes that `benchmarks/rust_bigint` builds for the same seed.
fn rand_int(bits: u64, seed: u64) -> Int {
    let mut rng = SplitMix64(seed);
    let words = bits.div_ceil(64) as usize;
    let mut w: Vec<u64> = (0..words).map(|_| rng.next()).collect();
    let top = bits % 64;
    if top != 0 {
        w[words - 1] &= (1u64 << top) - 1;
    }
    w[((bits - 1) / 64) as usize] |= 1u64 << ((bits - 1) % 64);
    let bytes: Vec<u8> = w.iter().flat_map(|x| x.to_le_bytes()).collect();
    Int::from_sign_magnitude_le(false, &bytes)
}

/// A string of exactly `digits` decimal digits with no leading zero, as `rand_dec` in
/// `benchmarks/rust_bigint`.
fn rand_dec(digits: u64, seed: u64) -> String {
    let mut rng = SplitMix64(seed);
    let len = digits as usize;
    let mut s = String::with_capacity(len + 19);
    while s.len() < len {
        s.push_str(&format!("{:019}", rng.next() % 10_000_000_000_000_000_000));
    }
    s.truncate(len);
    if s.starts_with('0') {
        s.replace_range(0..1, "7");
    }
    s
}

/// The first `digits` digits after the point of the Copeland–Erdős constant
/// `0.2357111317...` (the primes written one after another in base 10).
fn copeland_erdos_digits(digits: usize) -> String {
    let mut s = String::with_capacity(digits + 20);
    let mut limit = 1u64 << 16;
    loop {
        s.clear();
        for p in sieve::primes_up_to(limit).expect("sieve") {
            s.push_str(&p.to_string());
            if s.len() >= digits {
                s.truncate(digits);
                return s;
            }
        }
        limit *= 2;
    }
}

/// 64-bit FNV-1a, folded over every piece of a result.
struct Fingerprint(u64);

impl Fingerprint {
    fn new() -> Fingerprint {
        Fingerprint(0xCBF2_9CE4_8422_2325)
    }

    fn bytes(&mut self, data: &[u8]) -> &mut Fingerprint {
        for &b in data {
            self.0 ^= u64::from(b);
            self.0 = self.0.wrapping_mul(0x0000_0100_0000_01B3);
        }
        // A separator, so that ("ab", "c") and ("a", "bc") differ.
        self.0 ^= 0xFF;
        self.0 = self.0.wrapping_mul(0x0000_0100_0000_01B3);
        self
    }

    fn int(&mut self, v: &Int) -> &mut Fingerprint {
        let (negative, magnitude) = v.to_sign_magnitude_le();
        self.bytes(&[u8::from(negative)]).bytes(&magnitude)
    }

    fn word(&mut self, v: u64) -> &mut Fingerprint {
        self.bytes(&v.to_le_bytes())
    }

    fn words(&mut self, v: &[u64]) -> &mut Fingerprint {
        for &x in v {
            self.word(x);
        }
        self
    }

    fn hex(&self) -> String {
        format!("{:016x}", self.0)
    }
}

/// One measured point.
struct Point {
    group: &'static str,
    name: &'static str,
    size: u64,
    seconds: f64,
    reps: usize,
    fingerprint: String,
}

/// The fastest of [`ROUNDS`] batches of `f`, and its result. A call that takes at least
/// half a second is not repeated.
fn time<R>(mut f: impl FnMut() -> R) -> (f64, usize, R) {
    let t0 = Instant::now();
    let r = f();
    let t = t0.elapsed().as_secs_f64();
    if t >= 0.5 {
        return (t, 1, r);
    }
    let reps = ((BATCH / t.max(1e-9)) as usize).max(1);
    let mut best = f64::INFINITY;
    for _ in 0..ROUNDS {
        let t0 = Instant::now();
        for _ in 0..reps {
            black_box(f());
        }
        best = best.min(t0.elapsed().as_secs_f64() / reps as f64);
    }
    (best, reps, r)
}

struct Options {
    json: bool,
    ints: bool,
    kernels: bool,
    max_digits: u64,
    cap: f64,
}

fn options() -> Options {
    let mut opts = Options {
        json: false,
        ints: true,
        kernels: true,
        max_digits: 1_000_000,
        cap: 1.0,
    };
    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--json" => opts.json = true,
            "--only" => match args.next().as_deref() {
                Some("int") => opts.kernels = false,
                Some("kernels") => opts.ints = false,
                other => panic!("--only takes int or kernels, not {other:?}"),
            },
            "--max-digits" => {
                opts.max_digits = args
                    .next()
                    .and_then(|v| v.parse().ok())
                    .expect("--max-digits takes a number of digits");
            }
            "--cap" => {
                opts.cap = args
                    .next()
                    .and_then(|v| v.parse().ok())
                    .expect("--cap takes a number of seconds");
            }
            other => panic!("unknown argument {other:?}"),
        }
    }
    opts
}

struct Recorder {
    points: Vec<Point>,
    json: bool,
}

impl Recorder {
    fn record<R>(
        &mut self,
        group: &'static str,
        name: &'static str,
        size: u64,
        f: impl FnMut() -> R,
        fingerprint: impl Fn(&R) -> String,
    ) -> f64 {
        let (seconds, reps, result) = time(f);
        let point = Point {
            group,
            name,
            size,
            seconds,
            reps,
            fingerprint: fingerprint(&result),
        };
        if !self.json {
            eprintln!(
                "{group:<7} {name:<22} {size:>11} {:>14.6} ms  x{reps:<6} {}",
                seconds * 1e3,
                point.fingerprint
            );
        }
        self.points.push(point);
        seconds
    }
}

fn of_int(v: &Int) -> String {
    Fingerprint::new().int(v).hex()
}

fn of_words(v: &[u64]) -> String {
    Fingerprint::new().words(v).hex()
}

/// Skips an operation at the larger sizes once one size took more than the cap.
struct IntRunner {
    skipped: Vec<&'static str>,
    cap: f64,
}

impl IntRunner {
    fn run<R>(
        &mut self,
        rec: &mut Recorder,
        name: &'static str,
        digits: u64,
        f: impl FnMut() -> R,
        fingerprint: impl Fn(&R) -> String,
    ) {
        if self.skipped.contains(&name) {
            return;
        }
        if rec.record("int", name, digits, f, fingerprint) > self.cap {
            self.skipped.push(name);
        }
    }
}

fn int_operations(rec: &mut Recorder, opts: &Options) {
    let mut runner = IntRunner {
        skipped: Vec::new(),
        cap: opts.cap,
    };
    for digits in DIGITS.into_iter().filter(|&d| d <= opts.max_digits) {
        let bits = bits_for(digits);
        let (a, b, n2) = (rand_int(bits, 1), rand_int(bits, 2), rand_int(2 * bits, 3));
        let s = rand_dec(digits, 4);
        let x = Int::from_decimal_digits(&s).expect("decimal digits");
        let (_, a_bytes) = a.to_sign_magnitude_le();
        // The byte round trip that every big integer makes between Python and Rust.
        runner.run(
            rec,
            "conv",
            digits,
            || Int::from_sign_magnitude_le(false, &a_bytes).to_sign_magnitude_le(),
            |(_, bytes)| Fingerprint::new().bytes(bytes).hex(),
        );
        runner.run(
            rec,
            "mul",
            digits,
            || a.checked_mul(&b).expect("product"),
            of_int,
        );
        runner.run(
            rec,
            "sqr",
            digits,
            || a.checked_mul(&a).expect("square"),
            of_int,
        );
        runner.run(
            rec,
            "divrem",
            digits,
            || n2.divmod_floor(&a).expect("non-zero divisor"),
            |(q, r)| Fingerprint::new().int(q).int(r).hex(),
        );
        runner.run(rec, "gcd", digits, || a.gcd(&b), of_int);
        runner.run(
            rec,
            "isqrt",
            digits,
            || n2.isqrt().expect("non-negative"),
            of_int,
        );
        runner.run(
            rec,
            "from_dec",
            digits,
            || Int::from_decimal_digits(&s).expect("decimal digits"),
            of_int,
        );
        runner.run(
            rec,
            "to_dec",
            digits,
            || x.to_decimal(),
            |text| Fingerprint::new().bytes(text.as_bytes()).hex(),
        );
    }
}

fn of_thermometer(t: &Thermometer) -> String {
    Fingerprint::new()
        .word(t.extinctions)
        .word(t.fermat_fixed)
        .int(&t.num)
        .int(&t.den)
        .hex()
}

fn of_bin_interval(iv: &BinInterval) -> String {
    Fingerprint::new()
        .int(iv.lo())
        .int(iv.hi())
        .word(iv.bits())
        .hex()
}

fn of_em(outcome: &EmOutcome) -> String {
    match outcome {
        EmOutcome::Enclosure(iv) => Fingerprint::new()
            .bytes(iv.lo.to_string().as_bytes())
            .bytes(iv.hi.to_string().as_bytes())
            .hex(),
        other => format!("{other:?}").chars().take(16).collect(),
    }
}

fn kernels(rec: &mut Recorder) {
    // Hotspot 1: the Euler–Maclaurin kernel with the parameters that
    // ceexp.zeta_interval(3, digits=3000) passes to it in ceexp 3.0.1. Cold empties the
    // shared Bernoulli table first; warm finds it filled by the cold run.
    let three = Rational::from_int(Int::from(3u32));
    let em = || {
        zeta::euler_maclaurin(&mut Decimals::new(), &three, 3000, 1460, 5126, 3024)
            .expect("Euler–Maclaurin kernel")
    };
    rec.record(
        "kernel",
        "zeta_em_cold",
        3000,
        || {
            zeta::clear_cache();
            em()
        },
        of_em,
    );
    rec.record("kernel", "zeta_em_warm", 3000, em, of_em);

    // Hotspot 2: radicals of 1..=2,000,000 in one batch.
    let ns: Vec<u64> = (1..=2_000_000).collect();
    rec.record(
        "kernel",
        "rad_batch",
        2_000_000,
        || operators::rad_batch(&ns).expect("radicals"),
        |v| of_words(v),
    );

    // Hotspot 3: the modular thermometer of 10^12 + 1 ..= 10^12 + 200,000 in base 2.
    let ns: Vec<u64> = (1_000_000_000_001..=1_000_000_200_000).collect();
    rec.record(
        "kernel",
        "modular_thermometer",
        200_000,
        || analyzers::modular_thermometer(&ns, 2).expect("thermometer"),
        of_thermometer,
    );

    // Hotspot 4: the primes up to 10^8.
    rec.record(
        "kernel",
        "primes_up_to",
        100_000_000,
        || sieve::primes_up_to(100_000_000).expect("sieve"),
        |v| of_words(v),
    );

    // Workload 5: pi to 10^6 bits.
    rec.record(
        "kernel",
        "pi_interval",
        1_000_000,
        || constants::pi_interval(1_000_000).expect("pi"),
        of_bin_interval,
    );

    // Workload 6: the continued-fraction prefix shared by every point of
    // [C, C + 10^-100000], C the Copeland–Erdős constant cut after 100,000 digits.
    let digits = copeland_erdos_digits(100_000);
    let lo = Int::from_decimal_digits(&digits).expect("decimal digits");
    let hi = &lo + &Int::ONE;
    let den = Int::from(10u32).checked_pow(100_000).expect("10^100000");
    rec.record(
        "kernel",
        "certify_rec_cf",
        100_000,
        || expansions::certify_rec_cf(&lo, &den, &hi, &den, None, None).expect("CF prefix"),
        |terms| {
            let mut fp = Fingerprint::new();
            for t in terms {
                fp.int(t);
            }
            fp.hex()
        },
    );

    // Workload 7: 2^n mod n for n in 10^12 + 1 ..= 10^12 + 500,000.
    let ns: Vec<u64> = (1_000_000_000_001..=1_000_000_500_000).collect();
    rec.record(
        "kernel",
        "power_residue_batch",
        500_000,
        || operators::power_residue_batch(&ns, 2).expect("power residues"),
        |v| of_words(v),
    );
}

/// The CPU features that the v4.0 dispatch will look at, as detected at run time.
fn cpu_features() -> Vec<&'static str> {
    #[allow(unused_mut)]
    let mut found = Vec::new();
    #[cfg(target_arch = "x86_64")]
    {
        macro_rules! probe {
            ($($f:tt),*) => {$(
                if std::is_x86_feature_detected!($f) {
                    found.push($f);
                }
            )*};
        }
        probe!(
            "bmi2",
            "adx",
            "avx2",
            "avx512f",
            "avx512vl",
            "avx512ifma",
            "sha"
        );
    }
    #[cfg(target_arch = "aarch64")]
    {
        macro_rules! probe {
            ($($f:tt),*) => {$(
                if std::arch::is_aarch64_feature_detected!($f) {
                    found.push($f);
                }
            )*};
        }
        probe!("neon", "sha2", "sve", "sve2");
    }
    found
}

fn main() {
    let opts = options();
    let mut rec = Recorder {
        points: Vec::new(),
        json: opts.json,
    };
    if opts.ints {
        int_operations(&mut rec, &opts);
    }
    if opts.kernels {
        kernels(&mut rec);
    }
    if opts.json {
        let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
        let features = cpu_features()
            .iter()
            .map(|f| format!("\"{f}\""))
            .collect::<Vec<_>>()
            .join(", ");
        println!("{{");
        println!("  \"schema\": 1,");
        println!("  \"ceexp_core\": \"{}\",", env!("CARGO_PKG_VERSION"));
        println!(
            "  \"target\": \"{}-{}\",",
            std::env::consts::ARCH,
            std::env::consts::OS
        );
        println!("  \"parallel\": {},", cfg!(feature = "parallel"));
        println!("  \"threads\": {threads},");
        println!("  \"cpu_features\": [{features}],");
        println!("  \"points\": [");
        let last = rec.points.len().saturating_sub(1);
        for (i, p) in rec.points.iter().enumerate() {
            let comma = if i == last { "" } else { "," };
            println!(
                "    {{\"group\": \"{}\", \"name\": \"{}\", \"size\": {}, \"seconds\": {:.9}, \"reps\": {}, \"fingerprint\": \"{}\"}}{comma}",
                p.group, p.name, p.size, p.seconds, p.reps, p.fingerprint
            );
        }
        println!("  ]");
        println!("}}");
    }
}
