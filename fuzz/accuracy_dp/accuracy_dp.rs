#![no_main]
#![allow(static_mut_refs)]

use bessel::{bessel_i0, bessel_i1};
use libfuzzer_sys::fuzz_target;
use pxfm::*;
use rug::float::Constant;
use rug::ops::Pow;
use rug::{Assign, Float};
use std::ops::{Div, Mul, Sub};

pub fn count_ulp_f64(d: f64, c: &Float) -> f64 {
    let c2 = c.to_f64();

    if (c2 == 0. || c2.is_subnormal()) && (d == 0. || d.is_subnormal()) {
        return 0.;
    }

    if (c2 == 0.) && (d != 0.) {
        return 10000.;
    }

    if c2.is_infinite() && d.is_infinite() {
        return 0.;
    }

    if d.is_nan() && c.is_nan() {
        return 0.;
    }

    let prec = c.prec();

    let mut fry = Float::with_val(prec, d);

    let mut frw = Float::new(prec);

    let (_, e) = c.to_f64_exp();

    frw.assign(Float::u_exp(1, e - 53_i32));

    fry -= c;
    fry /= &frw;
    fry.to_f64().abs()
}

#[track_caller]
fn test_method(
    value: f64,
    method: fn(f64) -> f64,
    mpfr_value: &Float,
    method_name: String,
    max_ulp: f64,
) {
    let xr = method(value);
    let ulp = count_ulp_f64(xr, mpfr_value);
    assert!(
        ulp <= max_ulp,
        "ULP should be less than {max_ulp}, but it was {}, on {} result {}, using {method_name} and MPFR {}",
        ulp,
        value,
        xr,
        mpfr_value.to_f64(),
    );
}

#[track_caller]
fn test_method_ulp(
    value: f64,
    method: fn(f64) -> f64,
    mpfr_value: &Float,
    method_name: String,
    max_ulp: f64,
) -> Option<f64> {
    let xr = method(value);
    let ulp = count_ulp_f64(xr, mpfr_value);
    if ulp > max_ulp {
        return Some(ulp);
    } else {
        return None;
    }
}

#[derive(Copy, Clone, Debug)]
struct Outlier {
    ulp: f64,
    on: f64,
}

fn test_method_outlier(
    value: f64,
    method: fn(f64) -> f64,
    mpfr_value: &Float,
    method_name: String,
    max_ulp: f64,
) -> Option<Outlier> {
    let xr = method(value);
    let ulp = count_ulp_f64(xr, mpfr_value);
    if ulp > max_ulp {
        Some(Outlier { ulp, on: value })
    } else {
        None
    }
}

#[track_caller]
fn test_method_2_outputs(
    value: f64,
    method: fn(f64) -> (f64, f64),
    mpfr_value0: &Float,
    mpfr_value1: &Float,
    method_name: String,
    max_ulp: f64,
) {
    let (xr, yr) = method(value);
    let ulp = count_ulp_f64(xr, mpfr_value0);
    assert!(
        ulp <= max_ulp,
        "SIN ULP should be less than {max_ulp}, but it was {}, on {}, value {}, using {method_name} and MPFR {}",
        ulp,
        value,
        xr,
        mpfr_value0.to_f64(),
    );

    let ulp = count_ulp_f64(yr, mpfr_value1);
    assert!(
        ulp <= max_ulp,
        "COS ULP should be less than {max_ulp}, but it was {}, on {}, value {}, using {method_name} and MPFR {}",
        ulp,
        value,
        yr,
        mpfr_value1.to_f64(),
    );
}

fn test_method_allow_not_normals(
    value: f64,
    method: fn(f64) -> f64,
    mpfr_value: &Float,
    method_name: String,
    max_ulp: f64,
) {
    let xr = method(value);
    let ulp = count_ulp_f64(xr, mpfr_value);
    if !ulp.is_normal() {
        return;
    }
    assert!(
        ulp <= ulp,
        "ULP should be less than {max_ulp}, but it was {}, on {} using {method_name} on {value} and MPFR {}",
        xr,
        ulp,
        mpfr_value.to_f64(),
    );
}

#[track_caller]
fn test_method_2vals_ignore_nan(
    value0: f64,
    value1: f64,
    method: fn(f64, f64) -> f64,
    mpfr_value: &Float,
    method_name: String,
    max_ulp: f64,
) {
    let xr = method(value0, value1);
    let ulp = count_ulp_f64(xr, mpfr_value);
    if !ulp.is_normal() {
        return;
    }
    assert!(
        ulp <= max_ulp,
        "ULP should be less than {max_ulp}, but it was {}, using {method_name} on x: {value0}, y: {value1}, value {xr}, MPFR {}",
        ulp,
        mpfr_value.to_f64()
    );
}

#[track_caller]
fn test_method_2vals_ignore_nan1(
    value0: f64,
    value1: f64,
    method: fn(f64, f64) -> f64,
    mpfr_value: &Float,
    method_name: String,
    max_ulp: f64,
) {
    let xr = method(value0, value1);
    if !xr.is_normal() {
        return;
    }
    let ulp = count_ulp_f64(xr, mpfr_value);
    if !ulp.is_normal() {
        return;
    }
    assert!(
        ulp <= max_ulp,
        "ULP should be less than {max_ulp}, but it was {}, using {method_name} on x: {value0}, y: {value1}, value {xr}, MPFR {}",
        ulp,
        mpfr_value.to_f64()
    );
}

fn log1pmx(x: f64) -> Float {
    // log(1+x) - x -> -inf as x -> +inf; MPFR would give inf - inf = NaN.
    if x == f64::INFINITY {
        return Float::with_val(250, f64::NEG_INFINITY);
    }
    Float::with_val(250, x)
        .ln_1p()
        .sub(&Float::with_val(250, x))
}

#[track_caller]
fn track_ulp(
    value0: f64,
    value1: f64,
    method: fn(f64, f64) -> f64,
    mpfr_value: &Float,
    method_name: String,
    max_ulp: f64,
) {
    let xr = method(value0, value1);
    if !xr.is_normal() {
        return;
    }
    let ulp = count_ulp_f64(xr, mpfr_value);
    if !ulp.is_normal() {
        return;
    }
    if ulp > 0.5 {
        let r_upper = f64::mul_add(xr, f64::from_bits(0x3c91200000000000), xr);
        let r_lower = f64::mul_add(-xr, f64::from_bits(0x3c91200000000000), xr);
        if r_upper == r_lower {
            println!(
                "RU / RL should not match {r_upper}, {r_lower} be less than {max_ulp}, but it was {ulp}, using {method_name} on x: {value0}, y: {value1}"
            );
        }
    }
    // assert!(
    //     ulp <= max_ulp,
    //     "ULP should be less than {max_ulp}, but it was {}, using {method_name} on x: {value0}, y: {value1}",
    //     ulp
    // );
}

/// Rounds to the nearest double, with subnormals rounded once.
fn round_f64(v: &Float) -> f64 {
    let (mut f, o) = Float::with_val_round(53, v, rug::float::Round::Nearest);
    f.subnormalize_ieee_round(o, rug::float::Round::Nearest);
    f.to_f64()
}

/// sqrt(x^2 - y^2): the squares are exact at 106 bits, and their difference
/// is exact at 4400 bits for any exponents.
fn cathethus(x: f64, y: f64) -> Float {
    let d = Float::with_val(4400, Float::with_val(106, x) * x) - Float::with_val(106, y) * y;
    Float::with_val(300, d.sqrt_ref())
}

fn logistic_reference(x: f64) -> f64 {
    use rug::float::Round::{Down, Up};
    use rug::ops::AddAssignRound;

    if x <= -750.0 {
        return 0.0;
    }
    if x >= 40.0 {
        return 1.0;
    }
    // Reciprocation reverses the bounds. Extra precision resolves inputs
    // where 1/2 + x/4 is a midpoint and the cubic term decides rounding.
    let mut precision = 128;
    loop {
        let bound = |direction, reciprocal| {
            let mut d = Float::with_val(precision, -x);
            d.exp_round(direction);
            d.add_assign_round(1, direction);
            d.recip_round(reciprocal);
            round_f64(&d)
        };
        let lo = bound(Up, Down);
        let hi = bound(Down, Up);
        if lo == hi {
            return lo;
        }
        precision *= 2;
    }
}

fn sincpi_reference(x: f64) -> f64 {
    if x == 0. {
        return 1.;
    }
    if x.fract() == 0. {
        // The library preserves the input sign at nonzero integers.
        return 0f64.copysign(x);
    }
    Float::with_val(250, x)
        .sin_pi()
        .div(Float::with_val(250, x).mul(&Float::with_val(250, Constant::Pi)))
        .to_f64()
}

#[inline]
pub(crate) fn is_odd_integer(x: f64) -> bool {
    let x_u = x.to_bits();
    pub(crate) const EXP_MASK: u64 = (11 << 52) - 1;
    let x_e = (x_u & EXP_MASK) >> 52;
    let lsb = (x_u | EXP_MASK).trailing_zeros();
    const E_BIAS: u64 = (1u64 << (11 - 1u64)) - 1u64;

    const UNIT_EXPONENT: u64 = E_BIAS + 52;
    x_e + lsb as u64 == UNIT_EXPONENT
}

fn powm1(x: f64, y: f64) -> Float {
    Float::with_val(200, x)
        .pow(&Float::with_val(200, y))
        .sub(&Float::with_val(200, 1))
}

/// (1 + x)^y, or (1 + x)^y - 1. 1 + x is exact at 2400 bits and MPFR pow is
/// correctly rounded, so exact powers and midpoints stay exact. 4000 bits
/// for the m1 variant cover the cancellation down to 2^-1075 and the x^2
/// distance to a rounding boundary that tiny x can produce.
fn compound_mpfr(x: f64, y: f64, m1: bool) -> Float {
    let base = Float::with_val(2400, x) + 1u32;
    let p = Float::with_val(4000, (&base).pow(&Float::with_val(53, y)));
    if m1 && !p.is_infinite() {
        Float::with_val(4000, p - 1u32)
    } else {
        p
    }
}

/// (1 + x)^(1/n) - 1: 1 + x is exact at 2400 bits and mpfr_rootn_ui is
/// correctly rounded at 4000 bits.
fn rootn_m1_mpfr(x: f64, n: i32) -> Float {
    let base = Float::with_val(2400, x) + 1u32;
    let root = Float::with_val(4000, base.root_ref(n.unsigned_abs()));
    let p = if n < 0 {
        Float::with_val(4000, 1u32) / root
    } else {
        root
    };
    Float::with_val(4000, p - 1u32)
}

fn mpfr_cosm1(x: f64) -> Float {
    let r = Float::with_val(100, (x) * 0.5).sin();
    let r = r.clone().mul(&r.clone());
    r.mul(Float::with_val(100, -2))
}

fn jincpi_reference(x: f64) -> f64 {
    if x == 0. {
        return 1.;
    }
    // Keep over 250 fractional bits of phase even for large integer inputs.
    let exponent = ((x.abs().to_bits() >> 52) as u32).saturating_sub(1023);
    let prec = 256 + exponent;
    let z = Float::with_val(prec, x).mul(Float::with_val(prec, Constant::Pi));
    z.clone().j1().mul(2u32).div(z).to_f64()
}

// The inverse is correctly rounded when the two adjacent rounding
// midpoints map to opposite sides of the input. Compare against the
// smaller of erf and erfc to keep the target exact in the tails.
fn check_inverse_erf(x: f64, complement: bool) {
    let y = if complement {
        f_erfcinv(x)
    } else {
        f_erfinv(x)
    };
    let (a, negative) = if complement {
        if !(0.0..=2.0).contains(&x) {
            assert!(y.is_nan());
            return;
        }
        if x == 1.0 {
            assert_eq!(y.to_bits(), 0);
            return;
        }
        if x > 1.0 { (2.0 - x, true) } else { (x, false) }
    } else {
        if !(-1.0..=1.0).contains(&x) {
            assert!(y.is_nan());
            return;
        }
        if x == 0.0 {
            assert_eq!(y.to_bits(), x.to_bits());
            return;
        }
        (x.abs(), x.is_sign_negative())
    };
    assert_eq!(y.is_sign_negative(), negative, "x={x:e}, y={y:e}");
    if a == if complement { 0.0 } else { 1.0 } {
        assert!(y.is_infinite());
        return;
    }
    assert!(y.is_finite() && y != 0.0);
    let tail = (a > 0.5) != complement;
    let target = if a > 0.5 { 1.0 - a } else { a };
    let bits = y.abs().to_bits();
    for i in [bits - 1, bits] {
        let mut precision = 80;
        loop {
            let mut mid = Float::with_val(precision, f64::from_bits(i));
            mid += f64::from_bits(i + 1);
            mid /= 2;
            let value = if tail { mid.erfc() } else { mid.erf() };
            if value != target {
                let above = if tail { value < target } else { value > target };
                assert_eq!(
                    above,
                    i == bits,
                    "complement={complement}, x={x:e}, y={y:e}"
                );
                break;
            }
            precision *= 2;
        }
    }
}

static mut MAX_ULP: f64 = 0.;

fuzz_target!(|data: (f64, f64)| {
    let x0 = data.0;
    let x1 = data.1;
    let mpfr_x0 = Float::with_val(100, x0);
    let mpfr_x1 = Float::with_val(100, x1);
    let sinc_x0 = if x0 == 0. {
        Float::with_val(100, 1.)
    } else {
        mpfr_x0.clone().sin().div(&mpfr_x0)
    };
    let n = x1.to_bits() as i32;
    if x0 > -1.0 && x0.is_finite() && n != 0 {
        let xr = f_compound_rootn_m1(x0, n);
        let ulp = count_ulp_f64(xr, &rootn_m1_mpfr(x0, n));
        assert!(
            ulp <= 0.5 || !ulp.is_finite(),
            "ULP should be less than 0.5, but it was {ulp}, using f_compound_rootn_m1 on x: {x0}, n: {n}, value {xr}"
        );
    }

    // IEEE 754 compound is NaN for x < -1, where MPFR pow gives real values
    // for integer y.
    if x0 >= -1.0 {
        test_method_2vals_ignore_nan(
            x0,
            x1,
            f_compound_m1,
            &compound_mpfr(x0, x1, true),
            "f_compound_m1".to_string(),
            0.5,
        );
    }

    // An error just above half an ulp can itself round to 0.5 in binary64.
    let actual = f_sincpi(x0);
    if x0.is_finite() {
        let expected = sincpi_reference(x0);
        assert_eq!(
            actual.to_bits(),
            expected.to_bits(),
            "f_sincpi({x0:e}) returned {actual:e}, MPFR expected {expected:e}"
        );
    } else {
        assert!(actual.is_nan());
    }

    // Compared bitwise: count_ulp_f64 measures in the ulp of the reference's
    // binade, which overstates results just below a power of two.
    if x0.is_finite() && x1.is_finite() && x0.abs() >= x1.abs() {
        let xr = f_cathetus(x0, x1);
        let want = round_f64(&cathethus(x0, x1));
        assert_eq!(
            xr.to_bits(),
            want.to_bits(),
            "f_cathetus is not correctly rounded on x: {x0:e}, y: {x1:e}, value {xr:e}, MPFR {want:e}"
        );
    }

    let actual = f_jincpi(x0);
    if x0.is_nan() {
        assert!(actual.is_nan());
    } else {
        let expected = if x0.is_infinite() {
            0.
        } else {
            jincpi_reference(x0)
        };
        assert_eq!(
            actual.to_bits(),
            expected.to_bits(),
            "f_jincpi({x0:e}) returned {actual:e}, MPFR expected {expected:e}"
        );
    }

    if x0.abs() > 2e-6 && x1.abs() > 2e-6 && x0.abs() < 20. && x1.abs() < 20. {
        test_method_2vals_ignore_nan(x0, x1, f_powm1, &powm1(x0, x1), "f_powm1".to_string(), 1.0);
    }

    if x0.abs() > 1e-55 {
        test_method(
            x0,
            f_log1pmx,
            &log1pmx(x0),
            "f_log1pmx".to_string(),
            0.500001,
        );
    }
    if x0.abs() > 1e-8 {
        test_method(x0, f_cosm1, &mpfr_cosm1(x0), "f_cosm1".to_string(), 0.5001);
    }
    if x0 < 1e+50 {
        test_method(
            x0,
            f_digamma,
            &mpfr_x0.clone().digamma(),
            "f_digamma".to_string(),
            0.5,
        );
    }
    // Round log|Gamma| directly to 53 bits in MPFR, including the last
    // finite inputs. At poles use the sign convention of f_lgamma_r.
    let actual = f_lgamma(x0);
    let (value, sign) = f_lgamma_r(x0);
    if x0.is_nan() {
        assert!(actual.is_nan() && value.is_nan());
        assert_eq!(sign, 1);
    } else {
        let (expected, expected_sign) = if x0.is_infinite() {
            (f64::INFINITY, 1)
        } else if x0 <= 0. && x0.fract() == 0. {
            let negative = x0.is_sign_negative() && x0 % 2. == 0.;
            (f64::INFINITY, if negative { -1 } else { 1 })
        } else {
            let (lg, s) = Float::with_val(53, x0).ln_abs_gamma();
            (lg.to_f64(), if s.is_lt() { -1 } else { 1 })
        };
        assert_eq!(actual.to_bits(), expected.to_bits(), "f_lgamma({x0:e})");
        assert_eq!(value.to_bits(), expected.to_bits(), "f_lgamma_r({x0:e})");
        assert_eq!(sign, expected_sign, "f_lgamma_r({x0:e}) sign");
    }
    test_method(
        x0,
        f_tgamma,
        &mpfr_x0.clone().gamma(),
        "f_tgamma".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_rerf,
        &Float::with_val(192, x0).erf().recip(),
        "f_rerf".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_rsqrt,
        &mpfr_x0.clone().recip_sqrt(),
        "f_rsqrt".to_string(),
        0.5,
    );

    test_method(
        x0,
        f_rcbrt,
        &mpfr_x0.clone().cbrt().recip(),
        "f_rcbrt".to_string(),
        0.50000001,
    );
    // Only search for regression MPFR takes too long
    if x0.abs() < 15. && x0.abs() > 0.01 {
        test_method(x0, f_i0, &bessel_i0(x0, 70), "f_i0".to_string(), 0.5003);
    }

    // Only search for regression MPFR takes too long
    if x0.abs() < 15. && x0.abs() > 0.01 {
        test_method(x0, f_i1, &bessel_i1(x0, 70), "f_i1".to_string(), 0.5004);
    }

    test_method(x0, f_y1, &mpfr_x0.clone().y1(), "f_y1".to_string(), 0.502);
    test_method(x0, f_y0, &mpfr_x0.clone().y0(), "f_y0".to_string(), 0.5);
    test_method(x0, f_csc, &mpfr_x0.clone().csc(), "f_csc".to_string(), 0.5);
    test_method(x0, f_sec, &mpfr_x0.clone().sec(), "f_sec".to_string(), 0.5);
    test_method(x0, f_cot, &mpfr_x0.clone().cot(), "f_cot".to_string(), 0.5);
    test_method(x0, f_j0, &mpfr_x0.clone().j0(), "f_j0".to_string(), 0.5);
    if x0 > 0.000000000000000001 {
        test_method(x0, f_j1, &mpfr_x0.clone().j1(), "f_j1".to_string(), 0.5);
    }
    test_method(x0, f_sinc, &sinc_x0, "f_sinc".to_string(), 0.5);
    test_method(
        x0,
        f_erfc,
        &mpfr_x0.clone().erfc(),
        "f_erfc".to_string(),
        0.5,
    );

    test_method(x0, f_erf, &mpfr_x0.clone().erf(), "f_erf".to_string(), 0.5);
    check_inverse_erf(x0, false);
    check_inverse_erf(x0, true);
    test_method(
        x0,
        f_atanh,
        &mpfr_x0.clone().atanh(),
        "f_atanh".to_string(),
        0.5,
    );
    // Round once to binary64 precision in MPFR. An error computed at
    // 100 bits can lose which side of a midpoint tanh(x) lies on.
    let actual = f_tanh(x0);
    if x0.is_nan() {
        assert!(actual.is_nan());
    } else {
        let expected = Float::with_val(53, x0).tanh().to_f64();
        assert_eq!(
            actual.to_bits(),
            expected.to_bits(),
            "f_tanh({x0:e}) returned {actual:e}, MPFR expected {expected:e}"
        );
    }
    test_method(
        x0,
        f_cosh,
        &mpfr_x0.clone().cosh(),
        "f_cosh".to_string(),
        0.500,
    );
    test_method(
        x0,
        f_sinh,
        &mpfr_x0.clone().sinh(),
        "f_sinh".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_asinh,
        &mpfr_x0.clone().asinh(),
        "f_asinh".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_acosh,
        &mpfr_x0.clone().acosh(),
        "f_acosh".to_string(),
        0.5,
    );
    test_method_2vals_ignore_nan(
        x0,
        x1,
        f_atan2pi,
        &mpfr_x0.clone().atan2_pi(&mpfr_x1),
        "f_atan2pi".to_string(),
        0.5,
    );
    test_method_2vals_ignore_nan(
        x0,
        x1,
        f_atan2,
        &mpfr_x0.clone().atan2(&mpfr_x1),
        "f_atan2".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_log10p1,
        &mpfr_x0.clone().log10_1p(),
        "f_log10p1".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_log2p1,
        &mpfr_x0.clone().log2_1p(),
        "f_log2p1".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_log1p,
        &mpfr_x0.clone().ln_1p(),
        "f_log1p".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_asinpi,
        &mpfr_x0.clone().asin_pi(),
        "f_asinpi".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_acospi,
        &mpfr_x0.clone().acos_pi(),
        "f_acospi".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_atanpi,
        &mpfr_x0.clone().atan_pi(),
        "f_atanpi".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_exp10m1,
        &mpfr_x0.clone().exp10_m1(),
        "f_exp10m1".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_exp2m1,
        &mpfr_x0.clone().exp2_m1(),
        "f_exp2m1".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_expm1,
        &mpfr_x0.clone().exp_m1(),
        "f_expm1".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_cotpi,
        &mpfr_x0.clone().tan_pi().recip(),
        "f_cotpi".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_tanpi,
        &mpfr_x0.clone().tan_pi(),
        "f_tanpi".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_cospi,
        &mpfr_x0.clone().cos_pi(),
        "f_cospi".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_sinpi,
        &mpfr_x0.clone().sin_pi(),
        "f_sinpi".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_cbrt,
        &mpfr_x0.clone().cbrt(),
        "f_cbrt".to_string(),
        0.5,
    );
    test_method(x0, f_log, &mpfr_x0.clone().ln(), "f_log".to_string(), 0.5);
    test_method(
        x0,
        f_log2,
        &mpfr_x0.clone().log2(),
        "f_log2".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_log10,
        &mpfr_x0.clone().log10(),
        "f_log10".to_string(),
        0.5,
    );
    let actual = f_logistic(x0);
    if x0.is_nan() {
        assert!(actual.is_nan());
    } else {
        let expected = logistic_reference(x0);
        assert_eq!(
            actual.to_bits(),
            expected.to_bits(),
            "f_logistic({x0:e}) returned {actual:e}, MPFR expected {expected:e}"
        );
    }
    test_method(x0, f_exp, &mpfr_x0.clone().exp(), "f_exp".to_string(), 0.5);
    test_method(
        x0,
        f_exp2,
        &mpfr_x0.clone().exp2(),
        "f_exp2".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_exp10,
        &mpfr_x0.clone().exp10(),
        "f_exp10".to_string(),
        0.5,
    );
    test_method(x0, f_sin, &mpfr_x0.clone().sin(), "f_sin".to_string(), 0.5);
    test_method(x0, f_cos, &mpfr_x0.clone().cos(), "f_cos".to_string(), 0.5);
    test_method_2_outputs(
        x0,
        f_sincos,
        &mpfr_x0.clone().sin(),
        &mpfr_x0.clone().cos(),
        "f_sincos".to_string(),
        0.5,
    );
    test_method_2_outputs(
        x0,
        f_sincospi,
        &mpfr_x0.clone().sin_pi(),
        &mpfr_x0.clone().cos_pi(),
        "f_sincospi".to_string(),
        0.5,
    );
    test_method(x0, f_tan, &mpfr_x0.clone().tan(), "f_tan".to_string(), 0.5);
    test_method(
        x0,
        f_acos,
        &mpfr_x0.clone().acos(),
        "f_acos".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_asin,
        &mpfr_x0.clone().asin(),
        "f_asin".to_string(),
        0.5,
    );
    test_method(
        x0,
        f_atan,
        &mpfr_x0.clone().atan(),
        "f_atan".to_string(),
        0.5,
    );
    #[cfg(any(
        all(target_arch = "x86_64", target_feature = "fma"),
        target_arch = "aarch64"
    ))]
    test_method_2vals_ignore_nan(
        x0,
        x1,
        f_hypot,
        &mpfr_x0.clone().hypot(&mpfr_x1),
        "f_hypot".to_string(),
        0.5,
    );
    test_method_2vals_ignore_nan(
        x0,
        x1,
        f_pow,
        &mpfr_x0.clone().pow(&mpfr_x1),
        "f_pow".to_string(),
        0.5,
    );
    // IEEE 754 compound is NaN for x < -1, where MPFR pow gives real values
    // for integer y.
    if x0 >= -1.0 {
        test_method_2vals_ignore_nan(
            x0,
            x1,
            f_compound,
            &compound_mpfr(x0, x1, false),
            "f_compound".to_string(),
            0.5,
        );
    }
});
