//! Spike benchmark: 1D tanh-sinh quadrature over `ceexp_core::ball::Ball` (B4.3, #361).
//!
//! Evaluates four canonical integrals — including two endpoint singularities — using
//! outward-rounded ball arithmetic on `[0, 1]` transformed via
//! `x(t) = 1/2 + 1/2 * tanh((pi/2) * sinh(t))`, `w(t) = (pi/4) * cosh(t) / cosh^2((pi/2) * sinh(t))`.
//!
//! Includes:
//! - Cutoff scaling (`T = 3.0` vs `T = 4.0` at 256 bits) to isolate tail truncation from step size.
//! - Deterministic multi-threaded chunk evaluation (`std::thread::scope`) preserving exact
//!   left-to-right index reduction order so 1-thread and N-thread runs return bit-identical `Ball`s.
//! - Certified continuous tail integrals outside `[a, 1 - a]` where `a = 1 / (1 + exp(pi * sinh(T)))`.
//!
//! Run with:
//!   cargo run --release -p ceexp_core --example bench_quadrature_spike

use std::time::Instant;

use ceexp_core::KernelError;
use ceexp_core::ball::{Ball, Mag};
use ceexp_core::bigint::Int;
use ceexp_core::exact_interval::Rational;

/// Compute `(tanh(u), sech^2(u))` rigorously on `Ball` using `exp(-2|u|)`.
fn tanh_sech2(u: &Ball, prec: u64) -> Result<(Ball, Ball), KernelError> {
    let one = Ball::from_int(Int::ONE);
    let two = Ball::from_int(Int::from(2u64));
    let four = Ball::from_int(Int::from(4u64));
    let two_u = u.mul(&two, prec)?;
    if u.mid.is_negative() {
        let e2u = two_u.exp(prec)?;
        let num = e2u.sub(&one, prec)?;
        let den = e2u.add(&one, prec)?;
        let th = num.div(&den, prec)?;
        let sech2 = four.mul(&e2u, prec)?.div(&den.sqr(prec)?, prec)?;
        Ok((th, sech2))
    } else {
        let em2u = two_u.neg().exp(prec)?;
        let num = one.sub(&em2u, prec)?;
        let den = one.add(&em2u, prec)?;
        let th = num.div(&den, prec)?;
        let sech2 = four.mul(&em2u, prec)?.div(&den.sqr(prec)?, prec)?;
        Ok((th, sech2))
    }
}

/// Evaluate a single tanh-sinh node contribution `f(x(k*h)) * w(k*h)`.
fn eval_node<F>(
    f: &F,
    k: i64,
    h: &Ball,
    pi_half: &Ball,
    pi_quarter: &Ball,
    work_prec: u64,
) -> Result<Ball, KernelError>
where
    F: Fn(&Ball, u64) -> Result<Ball, KernelError> + Sync,
{
    let half = Ball::from_dyadic(Int::ONE, -1);
    let t = h.mul(&Ball::from_int(Int::from(k)), work_prec)?;
    let et = t.exp(work_prec)?;
    let emt = t.neg().exp(work_prec)?;
    let sinh_t = et.sub(&emt, work_prec)?.mul(&half, work_prec)?;
    let cosh_t = et.add(&emt, work_prec)?.mul(&half, work_prec)?;

    let u = pi_half.mul(&sinh_t, work_prec)?;
    let (th, sech2) = tanh_sech2(&u, work_prec)?;
    let x = Ball::from_int(Int::ONE)
        .add(&th, work_prec)?
        .mul(&half, work_prec)?;
    let w = pi_quarter.mul(&cosh_t, work_prec)?.mul(&sech2, work_prec)?;
    let fx = f(&x, work_prec)?;
    fx.mul(&w, work_prec)
}

/// Evaluate `h * sum_{k=-N}^{N} f(x(k*h)) * w(k*h)` deterministically using `threads` workers.
///
/// Each worker evaluates a contiguous range of node indices independently; final accumulation
/// runs strictly in ascending index order `-n_half..=n_half` so 1-thread and multi-thread runs
/// produce bit-for-bit identical `Ball` outputs.
fn tanh_sinh_ball_threads<F>(
    f: &F,
    n_half: i64,
    h_num: i64,
    h_den: i64,
    prec: u64,
    threads: usize,
) -> Result<Ball, KernelError>
where
    F: Fn(&Ball, u64) -> Result<Ball, KernelError> + Sync,
{
    let work_prec = prec + 64;
    let pi = Ball::pi(work_prec)?;
    let half = Ball::from_dyadic(Int::ONE, -1);
    let quarter = Ball::from_dyadic(Int::ONE, -2);
    let pi_half = pi.mul(&half, work_prec)?;
    let pi_quarter = pi.mul(&quarter, work_prec)?;
    let h = Ball::from_rational(
        &Rational::new(Int::from(h_num), Int::from(h_den))?,
        work_prec,
    )?;

    let nodes: Vec<i64> = (-n_half..=n_half).collect();
    let workers = threads.clamp(1, nodes.len().max(1));

    let terms: Vec<Ball> = if workers == 1 {
        let mut out = Vec::with_capacity(nodes.len());
        for &k in &nodes {
            out.push(eval_node(f, k, &h, &pi_half, &pi_quarter, work_prec)?);
        }
        out
    } else {
        let chunk_size = nodes.len().div_ceil(workers);
        let chunk_results: Vec<Result<Vec<Ball>, KernelError>> = std::thread::scope(|s| {
            let mut handles = Vec::with_capacity(workers);
            for chunk in nodes.chunks(chunk_size) {
                let h_ref = &h;
                let ph_ref = &pi_half;
                let pq_ref = &pi_quarter;
                handles.push(s.spawn(move || {
                    let mut local = Vec::with_capacity(chunk.len());
                    for &k in chunk {
                        local.push(eval_node(f, k, h_ref, ph_ref, pq_ref, work_prec)?);
                    }
                    Ok(local)
                }));
            }
            handles
                .into_iter()
                .map(|jh| jh.join().expect("worker panicked"))
                .collect()
        });
        let mut out = Vec::with_capacity(nodes.len());
        for part in chunk_results {
            out.extend(part?);
        }
        out
    };

    let mut total = Ball::from_int(Int::ZERO);
    for term in &terms {
        total = total.add(term, work_prec)?;
    }
    total.mul(&h, prec)
}

/// Approximate observed decimal digits for non-certified table display (`~xx.x digits`).
fn approx_observed_digits(b: &Ball, prec: u64) -> f64 {
    let err_mag = Mag::from_int_abs_ceil(&b.mid, b.exp)
        .unwrap()
        .add_ceil(b.rad)
        .unwrap();
    if err_mag.is_zero() {
        (prec as f64) * std::f64::consts::LOG10_2
    } else {
        -(err_mag.exp as f64) * std::f64::consts::LOG10_2
    }
}

/// Pure-integer outward-certified decimal exponent `k` (in tenths): returns `None` if `u == 0`,
/// otherwise the largest integer `k` such that `u <= 10^(-k/10)` verified strictly in `Int`
/// arithmetic (`A^10 * 10^k <= B^10` for `k >= 0`, `A^10 <= B^10 * 10^(-k)` for `k < 0`).
fn certified_neg_log10_tenths(u: &Rational) -> Option<i64> {
    if u.numer().is_zero() {
        return None;
    }
    assert!(u.numer().is_positive(), "upper bound must be non-negative");
    let ten = Int::from(10u64);
    let a10 = u.numer().checked_pow(10).unwrap();
    let b10 = u.denom().checked_pow(10).unwrap();
    let holds = |k: i64| -> bool {
        if k >= 0 {
            let p10 = ten.checked_pow(k as u64).unwrap();
            a10.checked_mul(&p10).unwrap() <= b10
        } else {
            let p10 = ten.checked_pow((-k) as u64).unwrap();
            a10 <= b10.checked_mul(&p10).unwrap()
        }
    };
    let diff_bits = (u.denom().bit_length() as i128) - (u.numer().bit_length() as i128);
    let mut k = ((diff_bits * 30_103) / 10_000) as i64;
    while !holds(k) {
        k -= 1;
    }
    while holds(k + 1) {
        k += 1;
    }
    debug_assert!(holds(k) && !holds(k + 1));
    Some(k)
}

/// Format an integer tenths exponent `k` as `10^-d.t` (or `10^+d.t` for `k < 0`) using integer ops.
fn format_certified_pow10(k_opt: Option<i64>) -> String {
    match k_opt {
        None => "0".to_string(),
        Some(k) => {
            let sign = if k < 0 { "+" } else { "-" };
            let abs_k = k.unsigned_abs();
            format!("10^{sign}{}.{}", abs_k / 10, abs_k % 10)
        }
    }
}

/// Format a rigorous upper bound on `|b|` as both exact dyadic `mant * 2^(exp - 30)` and
/// integer-certified `10^(-k/10)` decimal bound.
fn format_certified_upper(b: &Ball) -> String {
    let mag = Mag::from_int_abs_ceil(&b.mid, b.exp)
        .unwrap()
        .add_ceil(b.rad)
        .unwrap();
    if mag.is_zero() {
        return "0".to_string();
    }
    let u = mag.to_rational().unwrap();
    let k = certified_neg_log10_tenths(&u);
    format!(
        "{} (exact dyadic {} * 2^{})",
        format_certified_pow10(k),
        mag.mant,
        i128::from(mag.exp) - 30
    )
}

/// Regression check on tenth-decimal boundaries so `<= 10^(-k/10)` never rounds favorably.
fn verify_certified_decimal_bound_edges() {
    assert_eq!(
        certified_neg_log10_tenths(&Rational::from_int(Int::ZERO)),
        None
    );

    // 2^-60 ~ 10^-18.0618 -> certified outward bound MUST be 10^-18.0 (k=180), NEVER 18.1!
    let two_m60 = Rational::new(Int::ONE, Int::ONE.checked_shl(60).unwrap()).unwrap();
    assert_eq!(certified_neg_log10_tenths(&two_m60), Some(180));

    // 0.99 * 2^-60 ~ 10^-18.066 -> still > 10^-18.1, so MUST give k=180.
    let almost_two_m60 = Rational::new(
        Int::from(99u64),
        Int::from(100u64)
            .checked_mul(&Int::ONE.checked_shl(60).unwrap())
            .unwrap(),
    )
    .unwrap();
    assert_eq!(certified_neg_log10_tenths(&almost_two_m60), Some(180));

    // Exact 10^-18 and both sides of the tenth boundary:
    let ten18 = Int::from(10u64).checked_pow(18).unwrap();
    let ten25 = Int::from(10u64).checked_pow(25).unwrap();
    let ten7 = Int::from(10u64).checked_pow(7).unwrap();
    let exact_10m18 = Rational::new(Int::ONE, ten18).unwrap();
    let just_above = Rational::new(&ten7 + &Int::ONE, ten25.clone()).unwrap();
    let just_below = Rational::new(&ten7 - &Int::ONE, ten25).unwrap();
    assert_eq!(certified_neg_log10_tenths(&exact_10m18), Some(180));
    assert_eq!(certified_neg_log10_tenths(&just_above), Some(179));
    assert_eq!(certified_neg_log10_tenths(&just_below), Some(180));

    // Values >= 1 (negative k): 1 -> k=0, 2 -> k=-4 (10^0.3 < 2 <= 10^0.4).
    assert_eq!(
        certified_neg_log10_tenths(&Rational::from_int(Int::ONE)),
        Some(0)
    );
    assert_eq!(
        certified_neg_log10_tenths(&Rational::from_int(Int::from(2u64))),
        Some(-4)
    );
}

/// Certified continuous tail upper bounds for `[0, a] U [1 - a, 1]` at cutoff `T = n_half * h`.
fn print_continuous_tail_bounds(t_num: i64, t_den: i64, prec: u64) {
    let work_prec = prec + 64;
    let one = Ball::from_int(Int::ONE);
    let two = Ball::from_int(Int::from(2u64));
    let half = Ball::from_dyadic(Int::ONE, -1);
    let pi = Ball::pi(work_prec).unwrap();
    let t = Ball::from_rational(
        &Rational::new(Int::from(t_num), Int::from(t_den)).unwrap(),
        work_prec,
    )
    .unwrap();
    let et = t.exp(work_prec).unwrap();
    let emt = t.neg().exp(work_prec).unwrap();
    let sinh_t = et
        .sub(&emt, work_prec)
        .unwrap()
        .mul(&half, work_prec)
        .unwrap();
    // Left endpoint a = 1 / (1 + exp(pi * sinh(T))) = exp(-pi * sinh(T)) / (1 + exp(-pi * sinh(T))).
    let pi_sinh = pi.mul(&sinh_t, work_prec).unwrap();
    let e_neg = pi_sinh.neg().exp(work_prec).unwrap();
    let a = e_neg
        .div(&one.add(&e_neg, work_prec).unwrap(), work_prec)
        .unwrap();
    let one_minus_a = one.sub(&a, work_prec).unwrap();

    // Tail(1/sqrt(x)) = int_0^a x^(-1/2) dx + int_{1-a}^1 x^(-1/2) dx = 2*sqrt(a) + 2*(1 - sqrt(1-a)).
    let tail_inv_sqrt = two
        .mul(&a.sqrt(work_prec).unwrap(), work_prec)
        .unwrap()
        .add(
            &two.mul(
                &one.sub(&one_minus_a.sqrt(work_prec).unwrap(), work_prec)
                    .unwrap(),
                work_prec,
            )
            .unwrap(),
            work_prec,
        )
        .unwrap();

    // Tail(|ln(x)|) = int_0^a (-ln x) dx + int_{1-a}^1 (-ln x) dx = a*(1 - ln a) + a + (1-a)*ln(1-a).
    let ln_a = a.ln(work_prec).unwrap();
    let ln_1ma = one_minus_a.ln(work_prec).unwrap();
    let tail_abs_ln = a
        .mul(&one.sub(&ln_a, work_prec).unwrap(), work_prec)
        .unwrap()
        .add(&a, work_prec)
        .unwrap()
        .add(&one_minus_a.mul(&ln_1ma, work_prec).unwrap(), work_prec)
        .unwrap();

    println!("  T = {t_num}/{t_den}: a <= {}", format_certified_upper(&a));
    println!(
        "    continuous tail(1/sqrt(x)) <= {}",
        format_certified_upper(&tail_inv_sqrt)
    );
    println!(
        "    continuous tail(|ln(x)|)   <= {}",
        format_certified_upper(&tail_abs_ln)
    );
}

#[allow(clippy::too_many_arguments)]
fn bench_integral<F>(
    name: &str,
    f: F,
    exact: &Ball,
    n_half: i64,
    h_num: i64,
    h_den: i64,
    prec: u64,
    n_threads: usize,
) where
    F: Fn(&Ball, u64) -> Result<Ball, KernelError> + Sync,
{
    let mut best_1t = f64::INFINITY;
    let mut best_mt = f64::INFINITY;
    let mut res_1t = None;
    let mut res_mt = None;
    for round in 0..3 {
        if round % 2 == 0 {
            let t0 = Instant::now();
            let r1 = tanh_sinh_ball_threads(&f, n_half, h_num, h_den, prec, 1).unwrap();
            best_1t = best_1t.min(t0.elapsed().as_secs_f64() * 1e3);
            let t1 = Instant::now();
            let rm = tanh_sinh_ball_threads(&f, n_half, h_num, h_den, prec, n_threads).unwrap();
            best_mt = best_mt.min(t1.elapsed().as_secs_f64() * 1e3);
            assert_eq!(
                r1, rm,
                "parallel and serial Ball outputs must be bit-identical"
            );
            res_1t = Some(r1);
            res_mt = Some(rm);
        } else {
            let t1 = Instant::now();
            let rm = tanh_sinh_ball_threads(&f, n_half, h_num, h_den, prec, n_threads).unwrap();
            best_mt = best_mt.min(t1.elapsed().as_secs_f64() * 1e3);
            let t0 = Instant::now();
            let r1 = tanh_sinh_ball_threads(&f, n_half, h_num, h_den, prec, 1).unwrap();
            best_1t = best_1t.min(t0.elapsed().as_secs_f64() * 1e3);
            assert_eq!(
                r1, rm,
                "parallel and serial Ball outputs must be bit-identical"
            );
            res_1t = Some(r1);
            res_mt = Some(rm);
        }
    }
    let res = res_1t.unwrap();
    assert_eq!(res, res_mt.unwrap());
    let diff = res.sub(exact, prec).unwrap();
    let dec_digits = approx_observed_digits(&diff, prec);
    let cutoff = (n_half * h_num) as f64 / (h_den as f64);
    println!(
        "| {name:<28} | {prec:>4} | {cutoff:>4.1} | {:>4} | {best_1t:>7.2} ms | {best_mt:>7.2} ms ({:>4.2}x) | ~{dec_digits:>5.1} digits |",
        2 * n_half + 1,
        best_1t / best_mt,
    );
}

fn main() {
    verify_certified_decimal_bound_edges();
    let n_threads = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1);
    println!(
        "Deterministic tanh-sinh Ball spike (1 thread vs {n_threads} threads, bit-identical reduction):"
    );
    println!(
        "| Integral on [0, 1]           | Bits |    T | Nodes|   1-thread | {n_threads}-thread (speedup) | Observed diff |"
    );
    println!(
        "| :---                         | ---: | ---: | ---: | ---:       | ---:               | ---:          |"
    );

    for &(prec, n_half, h_num, h_den) in &[
        (128u64, 24i64, 1i64, 8i64),  // T = 3.0, 49 nodes
        (256u64, 48i64, 1i64, 16i64), // T = 3.0, 97 nodes (demonstrates tail saturation)
        (256u64, 64i64, 1i64, 16i64), // T = 4.0, 129 nodes (breaks tail saturation)
    ] {
        let pi = Ball::pi(prec + 32).unwrap();
        let e_minus_1 = Ball::e(prec + 32)
            .unwrap()
            .sub(&Ball::from_int(Int::ONE), prec + 32)
            .unwrap();
        let two = Ball::from_int(Int::from(2u64));
        let neg_one = Ball::from_int(Int::from(-1i64));

        bench_integral(
            "4 / (1 + x^2) = pi",
            |x, p| {
                let den = Ball::from_int(Int::ONE).add(&x.sqr(p)?, p)?;
                Ball::from_int(Int::from(4u64)).div(&den, p)
            },
            &pi,
            n_half,
            h_num,
            h_den,
            prec,
            n_threads,
        );
        bench_integral(
            "exp(x) = e - 1",
            |x, p| x.exp(p),
            &e_minus_1,
            n_half,
            h_num,
            h_den,
            prec,
            n_threads,
        );
        bench_integral(
            "1 / sqrt(x) = 2 (sing.)",
            |x, p| Ball::from_int(Int::ONE).div(&x.sqrt(p)?, p),
            &two,
            n_half,
            h_num,
            h_den,
            prec,
            n_threads,
        );
        bench_integral(
            "ln(x) = -1 (log sing.)",
            |x, p| x.ln(p),
            &neg_one,
            n_half,
            h_num,
            h_den,
            prec,
            n_threads,
        );
    }

    println!(
        "\nCertified continuous tail integrals outside [a, 1 - a], a = 1 / (1 + exp(pi * sinh(T))):"
    );
    print_continuous_tail_bounds(3, 1, 256);
    print_continuous_tail_bounds(4, 1, 256);
}
