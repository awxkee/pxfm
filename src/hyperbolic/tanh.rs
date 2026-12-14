/*
 * // Copyright (c) Radzivon Bartoshyk 12/2026. All rights reserved.
 * //
 * // Redistribution and use in source and binary forms, with or without modification,
 * // are permitted provided that the following conditions are met:
 * //
 * // 1.  Redistributions of source code must retain the above copyright notice, this
 * // list of conditions and the following disclaimer.
 * //
 * // 2.  Redistributions in binary form must reproduce the above copyright notice,
 * // this list of conditions and the following disclaimer in the documentation
 * // and/or other materials provided with the distribution.
 * //
 * // 3.  Neither the name of the copyright holder nor the names of its
 * // contributors may be used to endorse or promote products derived from
 * // this software without specific prior written permission.
 * //
 * // THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * // AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * // IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
 * // DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
 * // FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
 * // DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
 * // SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
 * // CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
 * // OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
 * // OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */

use crate::double_double::DoubleDouble;
use crate::exponents::{ExpfBackend, GenericExpfBackend};
use crate::hyperbolic::hyp_core::{
    div_residual, exp_arg, exp_lo, exp2_dd, odd_series, odd_series2, pow2i,
};
use crate::hyperbolic::tanh_dyadic;

/// (tanh(x)/x - 1 + x^2/3)/x^4 in y = x^2 for y <= 1/64, relative error 2^-56 (Sollya).
static TANH_Q: crate::common::Opq<[f64; 7]> = crate::common::Opq([
    f64::from_bits(0x3fc1111111111111),
    f64::from_bits(0xbfaba1ba1ba1b83a),
    f64::from_bits(0x3f9664f488247428),
    f64::from_bits(0xbf8226e3489f007c),
    f64::from_bits(0x3f6d6d26458ec4cb),
    f64::from_bits(0xbf57d092dfc208cf),
    f64::from_bits(0x3f419b58d1dce77c),
]);

/// (tanh(x)/x - 1 + x^2/3 - 2x^4/15)/x^6 in y = x^2 for y <= 1/16, relative error
/// 2^-54.2 (Sollya).
static TANH_Q3: crate::common::Opq<[f64; 8]> = crate::common::Opq([
    f64::from_bits(0xbfaba1ba1ba1ba1c),
    f64::from_bits(0x3f9664f4882c1247),
    f64::from_bits(0xbf8226e355e7c410),
    f64::from_bits(0x3f6d6d3d0e088f06),
    f64::from_bits(0xbf57da35ae09005b),
    f64::from_bits(0x3f4355411b6868f3),
    f64::from_bits(0xbf2f3f53a79e24aa),
    f64::from_bits(0x3f17316ac5b1a8f8),
]);

const M_THIRD: DoubleDouble = DoubleDouble::from_bit_pair((0xbc75555555555555, 0xbfd5555555555555));

#[cold]
#[inline(never)]
fn tanh_hard(x: f64) -> f64 {
    f64::copysign(tanh_dyadic(x.abs()), x)
}

/// tanh for |x| < 2^-7, zero and subnormals included: x - x*y*P(y),
/// P = 1/3 - 2y/15 + 17y^2/315 - 62y^3/2835, all in double (subtracted, so that
/// -0 comes out of lb). The roundings of y, x*y, P (with 1/3) and l give below
/// 4.5*2^-53 of |x*y*P| <= 0.3334|x*y|, the rounding of l +- e 0.34*2^-53|x*y| and
/// the truncation 2^-62|x*y|: below 2^-52.1|x*y|.
#[inline(always)]
fn tanh_tiny<B: ExpfBackend>(x: f64, bk: &B) -> f64 {
    static OPQ_T: crate::common::Opq<[f64; 5]> = crate::common::Opq([
        f64::from_bits(0xbf9664f4882c10fa), // -62/2835
        f64::from_bits(0x3faba1ba1ba1ba1c), // 17/315
        f64::from_bits(0xbfc1111111111111), // -2/15
        f64::from_bits(0x3fd5555555555555), // 1/3
        f64::from_bits(0x3cb6a09e667f3bcd), // 2^-51.5
    ]);
    let k = crate::common::opaque_consts(&OPQ_T);
    let y = x * x;
    let p = bk.fma(y, bk.fma(y, bk.fma(y, k[0], k[1]), k[2]), k[3]);
    let xy = x * y;
    let l = xy * p;
    let e = xy.abs() * k[4];
    let ub = x - (l - e);
    let lb = x - (l + e);
    if ub == lb {
        return lb;
    }
    tanh_hard(x)
}

#[inline(always)]
fn tanh_gen<B: ExpfBackend>(x: f64, bk: &B) -> f64 {
    let ax = x.abs();
    let aix = ax.to_bits();
    if aix >= 0x40330fc1931f09ca {
        // |x| >= 0x1.30fc1931f09cap+4: tanh(x) rounds to +-1 to nearest
        if aix < 0x7ff0000000000000 {
            return f64::copysign(1.0 - f64::from_bits(0x3c80000000000000), x);
        }
        if aix == 0x7ff0000000000000 {
            return f64::copysign(1.0, x);
        }
        return x + x; // nan
    }
    if aix < 0x3fd0000000000000 {
        if aix < 0x3f80000000000000 {
            return tanh_tiny(x, bk);
        }
        // 2^-7 <= |x| < 1/4
        let x2 = bk.exact_mult(x, x);
        let y = x2.hi;
        let y2 = y * y;
        let y4 = y2 * y2;
        let (h, l, e) = if aix < 0x3fc0000000000000 {
            // |x| < 1/8: x + x^3*(-1/3 + y*Q(y))
            let k = crate::common::opaque_consts(&TANH_Q);
            let q = bk.fma(
                y4,
                bk.fma(y2, k[6], bk.fma(y, k[5], k[4])),
                bk.fma(y2, bk.fma(y, k[3], k[2]), bk.fma(y, k[1], k[0])),
            );
            let (h, l, x4) = odd_series(x, x2, M_THIRD, q, bk);
            // odd_series: 2^-50.6|x*x^4*Q| with Q < 0.134, and the error of q (2^-56,
            // 1.5*2^-53): below 0.92*2^-53|x|*x^4, plus 2^-102|x|
            let e = ax
                * bk.fma(
                    x4,
                    f64::from_bits(0x3cb6a09e667f3bcd), // 2^-51.5
                    f64::from_bits(0x39b0000000000000), // 2^-100
                );
            (h, l, e)
        } else {
            // 1/8 <= |x| < 1/4: x + x^3*(-1/3 + 2y/15 + y^2*Q3(y))
            let k = crate::common::opaque_consts(&TANH_Q3);
            let q = bk.fma(
                y4,
                bk.fma(y2, bk.fma(y, k[7], k[6]), bk.fma(y, k[5], k[4])),
                bk.fma(y2, bk.fma(y, k[3], k[2]), bk.fma(y, k[1], k[0])),
            );
            const C2: DoubleDouble =
                DoubleDouble::from_bit_pair((0x3c41111111111111, 0x3fc1111111111111));
            let (h, l, x6) = odd_series2(x, x2, M_THIRD, C2, q, bk);
            // odd_series2: 7*2^-53|x*x^6*Q3| with |Q3| < 0.054, and the error of q
            // (2^-54.2, 1.5*2^-53): below 0.48*2^-53|x|*x^6, plus 2^-102|x|
            let e = ax
                * bk.fma(
                    x6,
                    f64::from_bits(0x3ca6a09e667f3bcd), // 2^-53.5
                    f64::from_bits(0x39b0000000000000), // 2^-100
                );
            (h, l, e)
        };
        let ub = h + (l + e);
        let lb = h + (l - e);
        if ub == lb {
            return lb;
        }
        return tanh_hard(x);
    }
    // E = e^(2|x|) = 2^ie*(zh + lo): the absolute error of zh + lo is below 2.1*2^-68
    // (3.8*2^-68 without FMA) for zh in [1, 2), see sinh.
    let a = exp_arg(2.0 * ax, bk);
    let (ie, zh, zl) = exp2_dd(a.kd, bk);
    let lo = exp_lo(zh, zl, &a, bk);
    let sp = pow2i(ie);
    let el = lo * sp;
    if aix < 0x3fe199999999999a {
        // 1/4 <= |x| < 0.55: tanh = M/(M + 2), M = E - 1, ie is 0 or 1 and
        // mh = zh*2^ie - 1 in [0.64, 2.01] is exact
        let mh = zh * sp - 1.0;
        let s = mh + 2.0;
        let serr = (2.0 - s) + mh;
        // D = M + 2 = dh + dl normalized, so the quotient needs no second-order term
        let dh = s + el;
        let dl = ((s - dh) + el) + serr;
        let nh = mh + el;
        let nl = (mh - nh) + el;
        let rinv = 1.0 / dh;
        let qh = nh * rinv;
        // (N - qh*D)/D, with nh - qh*dh exact
        let r0 = div_residual(nh, qh, dh, bk);
        let ql = bk.fma(-qh, dl, r0 + nl) * rinv;
        // The error of M, 2^ie*2.1*2^-68 (3.8 without FMA), scaled by d(M/(M+2))/dM =
        // 2/(M + 2)^2 (below 0.285, 0.222 for ie = 1): below 2^-68.1 (2^-67.2); the
        // other roundings are below 2^-104.
        let e = if B::HAS_FMA {
            f64::from_bits(0x3bc6a09e667f3bcd) // 2^-66.5
        } else {
            f64::from_bits(0x3bd0000000000000) // 2^-66
        };
        let ub = qh + (ql + e);
        let lb = qh + (ql - e);
        if ub == lb {
            return f64::copysign(lb, x);
        }
        return tanh_hard(x);
    }
    // 0.55 <= |x| < 19.07: tanh = 1 - 2/(E + 1), E >= 3
    let eh = zh * sp;
    let s = eh + 1.0;
    if aix >= 0x4016000000000000 {
        // |x| >= 5.5: r = 2/(E + 1) < 2^-14.8 is needed only to about 2^-51 relative.
        // The roundings of s, dh and r, and that of r -+ e, with the error of E: below
        // 4.02*2^-53 relative.
        let r = 2.0 / (s + el);
        let e = r * f64::from_bits(0x3cc6a09e667f3bcd); // 2^-50.5
        let ub = 1.0 - (r - e);
        let lb = 1.0 - (r + e);
        if ub == lb {
            return f64::copysign(lb, x);
        }
        return tanh_hard(x);
    }
    let serr = (eh - s) + 1.0;
    let dh = s + el;
    let dl = ((s - dh) + el) + serr;
    let rinv = 1.0 / dh;
    let rh = 2.0 * rinv;
    // (2 - rh*D)/D, with 2 - rh*dh exact
    let r0 = div_residual(2.0, rh, dh, bk);
    let rl = bk.fma(-rh, dl, r0) * rinv;
    let hi = 1.0 - rh;
    let lo = ((1.0 - hi) - rh) - rl;
    // r = 2/(E + 1) <= 1/2 has the relative error of E, below 2.1*2^-68 (3.8 without
    // FMA), so an absolute error below rh*2^-66.9 (rh*2^-66.1); the other roundings are
    // below 2^-100.
    let e = bk.fma(
        rh,
        if B::HAS_FMA {
            f64::from_bits(0x3bd0000000000000) // 2^-66
        } else {
            f64::from_bits(0x3bd6a09e667f3bcd) // 2^-65.5
        },
        f64::from_bits(0x39b0000000000000), // 2^-100
    );
    let ub = hi + (lo + e);
    let lb = hi + (lo - e);
    if ub == lb {
        return f64::copysign(lb, x);
    }
    tanh_hard(x)
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx", enable = "fma")]
unsafe fn tanh_fma_impl(x: f64) -> f64 {
    use crate::exponents::FmaBackend;
    tanh_gen(x, &FmaBackend {})
}

/// Hyperbolic tangent
///
/// Correctly rounded (to nearest).
pub fn f_tanh(x: f64) -> f64 {
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
    {
        tanh_gen(x, &GenericExpfBackend {})
    }
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        use std::sync::OnceLock;
        static EXECUTOR: OnceLock<unsafe fn(f64) -> f64> = OnceLock::new();
        let q = EXECUTOR.get_or_init(|| {
            if std::arch::is_x86_feature_detected!("avx")
                && std::arch::is_x86_feature_detected!("fma")
            {
                tanh_fma_impl
            } else {
                fn def_tanh(x: f64) -> f64 {
                    tanh_gen(x, &GenericExpfBackend {})
                }
                def_tanh
            }
        });
        unsafe { q(x) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_tanh() {
        assert_eq!(f_tanh(1.), 0.7615941559557649);
        assert_eq!(f_tanh(-0.0).to_bits(), (-0.0f64).to_bits());
        assert_eq!(f_tanh(0.1), 0.09966799462495582);
        assert_eq!(f_tanh(0.2), 0.197375320224904);
        assert_eq!(f_tanh(0.3), 0.2913126124515909);
        assert_eq!(f_tanh(-3.0), -0.9950547536867305);
        assert_eq!(f_tanh(20.0), 1.0);
        assert!(f_tanh(f64::NAN).is_nan());
    }
}
