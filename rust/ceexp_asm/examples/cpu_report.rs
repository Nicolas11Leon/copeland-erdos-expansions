//! Prints what the dispatch of `ceexp_asm` found and chose: the CPU features, the levels
//! and the version of each kernel. The CI prints it before each run of the tests, so the
//! logs say which versions a run checked.
//!
//! ```text
//! CEEXP_ASM_MODE=baseline cargo run -p ceexp_asm --example cpu_report
//! ```

fn main() {
    let report = ceexp_asm::report();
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
}
