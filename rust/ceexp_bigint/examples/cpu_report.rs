//! Prints what the dispatch of the limb kernels found and chose: the CPU features, the levels
//! and the version of each kernel. The CI prints it before each run of the tests, so the
//! logs say which versions a run checked. With `--expect LEVEL`, it also fails unless the
//! level in use is `LEVEL`: the CI checks so that each emulated CPU gets the level that its
//! features call for, and that a CPU with AVX2 but no FMA, say, falls back to `adx`.
//!
//! ```text
//! CEEXP_ASM_MODE=baseline cargo run -p ceexp-bigint --example cpu_report
//! cargo run -p ceexp-bigint --example cpu_report -- --expect avx2
//! ```

use ceexp_bigint::limb::dispatch::Level;
use std::process::ExitCode;

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let expected = match args.as_slice() {
        [] => None,
        [flag, name] if flag == "--expect" => match Level::from_name(name) {
            Some(level) => Some(level),
            None => {
                eprintln!("cpu_report: no level is called {name:?}");
                return ExitCode::from(2);
            }
        },
        _ => {
            eprintln!("usage: cpu_report [--expect LEVEL]");
            return ExitCode::from(2);
        }
    };
    let report = ceexp_bigint::limb::report();
    let detected = if report.detected.is_empty() {
        "none".to_owned()
    } else {
        report.detected.join(", ")
    };
    println!("arch: {}; CPU features: {detected}", report.arch);
    print!(
        "mode: {}; level in use: {} (highest available: {})",
        report.mode, report.level, report.max_level
    );
    match &report.ignored_mode {
        Some(value) => println!("; ignored CEEXP_ASM_MODE={value:?}"),
        None => println!(),
    }
    for (kernel, version) in &report.kernels {
        println!("  {kernel:<10} {version}");
    }
    match expected {
        Some(level) if level.name() != report.level => {
            eprintln!(
                "cpu_report: the level in use is {}, where {} was expected",
                report.level,
                level.name()
            );
            ExitCode::FAILURE
        }
        _ => ExitCode::SUCCESS,
    }
}
