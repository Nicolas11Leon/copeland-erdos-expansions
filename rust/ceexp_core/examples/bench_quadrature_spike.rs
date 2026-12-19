//! Spike benchmark: 1D tanh-sinh quadrature over `ceexp_core::ball::Ball` (B4.3, #361).
//!
//! Evaluates four canonical integrals — including two endpoint singularities — using
//! outward-rounded ball arithmetic on `[0, 1]` transformed via
//! `x(t) = 1/2 + 1/2 * tanh((pi/2) * sinh(t))`, `w(t) = (pi/4) * cosh(t) / cosh^2((pi/2) * sinh(t))`.
//!
//! Run with:
//!   cargo run --release -p ceexp_core --example bench_quadrature_spike

use std::time::Instant;

use ceexp_core::KernelError;
use ceexp_core::ball::Ball;
use ceexp_core::bigint::Int;
use ceexp_core::exact_interval::Rational;

/// Compute `(tanh(u), sech^2(u))` rigorously on `Ball` using `exp(2u)`.
fn tanh_sech2(u: &Ball, prec: u64) -> Result<(Ball, Ball), KernelError> {
    let one = Ball::from_int(Int::ONE);
    let two = Ball::from_int(Int::from(2u64));
    let four = Ball::from_int(Int::from(4u64));
    let two_u = u.mul(&two, prec)?;
    // Use e^(-2|u|) to avoid overflow when |u| is large.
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

/// Evaluate `h * sum_{k=-N}^{N} f(x(k*h)) * w(k*h)` on `[0, 1]` using `Ball`.
fn tanh_sinh_ball<F>(
    f: &F,
    n_half: i64,
    h_num: i64,
    h_den: i64,
    prec: u64,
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

    let mut total = Ball::from_int(Int::ZERO);
    for k in -n_half..=n_half {
        let t = h.mul(&Ball::from_int(Int::from(k)), work_prec)?;
        let et = t.exp(work_prec)?;
        let emt = t.neg().exp(work_prec)?;
        let sinh_t = et.sub(&emt, work_prec)?.mul(&half, work_prec)?;
        let cosh_t = et.add(&emt, work_prec)?.mul(&half, work_prec)?;

        let u = pi_half.mul(&sinh_t, work_prec)?;
        let (th, sech2) = tanh_sech2(&u, work_prec)?;
        // x(t) = (1 + th) / 2 in (0, 1)
        let x = Ball::from_int(Int::ONE)
            .add(&th, work_prec)?
            .mul(&half, work_prec)?;
        let w = pi_quarter.mul(&cosh_t, work_prec)?.mul(&sech2, work_prec)?;
        let fx = f(&x, work_prec)?;
        total = total.add(&fx.mul(&w, work_prec)?, work_prec)?;
    }
    total.mul(&h, prec)
}

fn bench_integral<F>(name: &str, f: F, exact: &Ball, n_half: i64, h_num: i64, h_den: i64, prec: u64)
where
    F: Fn(&Ball, u64) -> Result<Ball, KernelError> + Sync,
{
    let mut best_ms = f64::INFINITY;
    let mut last_res = None;
    for _ in 0..3 {
        let t0 = Instant::now();
        let res = tanh_sinh_ball(&f, n_half, h_num, h_den, prec).unwrap();
        let dt = t0.elapsed().as_secs_f64() * 1e3;
        if dt < best_ms {
            best_ms = dt;
        }
        last_res = Some(res);
    }
    let res = last_res.unwrap();
    let diff = res.sub(exact, prec).unwrap();
    // Estimate decimal accuracy from |mid(diff)| + rad(diff).
    let err_mag = ceexp_core::ball::Mag::from_int_abs_ceil(&diff.mid, diff.exp)
        .unwrap()
        .add_ceil(diff.rad)
        .unwrap();
    let dec_digits = if err_mag.is_zero() {
        (prec as f64) * std::f64::consts::LOG10_2
    } else {
        -(err_mag.exp as f64) * std::f64::consts::LOG10_2
    };
    println!(
        "| {name:<28} | {prec:>4} | {:>4} | {best_ms:>8.2} ms | ~{dec_digits:>5.1} digits |",
        2 * n_half + 1
    );
}

fn main() {
    println!("| Integral on [0, 1]           | Bits | Nodes| Best-of-3   | Error bound   |");
    println!("| :---                         | ---: | ---: | ---:        | ---:          |");

    for &(prec, n_half, h_num, h_den) in
        &[(128u64, 24i64, 1i64, 8i64), (256u64, 48i64, 1i64, 16i64)]
    {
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
        );
        bench_integral(
            "exp(x) = e - 1",
            |x, p| x.exp(p),
            &e_minus_1,
            n_half,
            h_num,
            h_den,
            prec,
        );
        bench_integral(
            "1 / sqrt(x) = 2 (sing.)",
            |x, p| Ball::from_int(Int::ONE).div(&x.sqrt(p)?, p),
            &two,
            n_half,
            h_num,
            h_den,
            prec,
        );
        bench_integral(
            "ln(x) = -1 (log sing.)",
            |x, p| x.ln(p),
            &neg_one,
            n_half,
            h_num,
            h_den,
            prec,
        );
    }
}
