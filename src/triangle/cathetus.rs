/*
 * // Copyright (c) Radzivon Bartoshyk 9/2025. All rights reserved.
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
use crate::common::f_fmla;
use crate::double_double::DoubleDouble;

const EXP_MASK_F64: u64 = 0x7FF0_0000_0000_0000;

/// Returns `(r, h, hl)`: `r` = sqrt(x^2 - y^2) correctly rounded (up to a residual error
/// of about 2^-52 ulp, see below) and `h + hl` = x^2 - y^2 exactly (normalized).
///
/// Requires `x > y >= 0`, `x^2` not overflowing, and the parts of `x^2`, `y^2`
/// and of the result square that matter not underflowing (callers scale).
#[inline(always)]
fn cathetus_core(x: f64, y: f64) -> (f64, f64, f64) {
    let x2 = DoubleDouble::from_exact_mult(x, x);
    let y2 = DoubleDouble::from_exact_mult(y, y);
    // x2.hi >= y2.hi, so this is an exact Fast2Sum
    let s0 = x2.hi - y2.hi;
    let t = (x2.hi - s0) - y2.hi;
    // When y >= x/2 both s0 and x2.lo - y2.lo are exact (Sterbenz), so l is exact.
    // Otherwise, x^2 - y^2 >= 3/4 x^2 and the rounding error of l is below 2^-104 of it.
    let l = t + (x2.lo - y2.lo);
    // x^2 - y^2 = h + hl, renormalized with TwoSum (l may exceed ulp(s0) under cancellation)
    let h = s0 + l;
    let bb = h - s0;
    let hl = (s0 - (h - bb)) + (l - bb);
    let s = h.sqrt();
    // e = (h + hl) - s^2, with h - s^2 computed exactly
    #[cfg(any(
        all(
            any(target_arch = "x86", target_arch = "x86_64"),
            target_feature = "fma"
        ),
        target_arch = "aarch64"
    ))]
    let e = f_fmla(-s, s, h) + hl;
    #[cfg(not(any(
        all(
            any(target_arch = "x86", target_arch = "x86_64"),
            target_feature = "fma"
        ),
        target_arch = "aarch64"
    )))]
    let e = {
        let s2 = DoubleDouble::from_exact_mult(s, s);
        ((h - s2.hi) - s2.lo) + hl
    };
    // One Newton step: sqrt(h + hl) = s + e / (2s) - O(e^2 / s^3); |s - sqrt| < 1 ulp(s),
    // so the step and its rounding errors are each about 2^-53 ulp.
    // There are no exact midpoint cases: m^2 + y^2 = x^2 has no solution with
    // x, y of 53 bits and m of 54 bits (2-adic valuation argument), so this rounds correctly
    // unless the result is within ~2^-52 ulp of a midpoint.
    (s + e / (s + s), h, hl)
}

/// Computes the missing leg of a right triangle
///
/// Given a hypotenuse `x` and a known leg `y`, returns
/// `sqrt(x^2 - y^2)` = the length of the other leg.
///
/// Domain: requires `|x| >= |y|`. Returns NaN if the input
/// is outside this range.
pub fn f_cathetus(x: f64, y: f64) -> f64 {
    let x_bits = x.to_bits() & 0x7fff_ffff_ffff_ffff;
    let y_bits = y.to_bits() & 0x7fff_ffff_ffff_ffff;

    const LO: u64 = (1023 - 400) << 52; // 2^-400
    const HI: u64 = (1023 + 510) << 52; // 2^510
    // fast path: 2^-400 <= |x| < 2^510 and |y| < |x|, no scaling needed
    if x_bits.wrapping_sub(LO) < HI - LO && x_bits > y_bits {
        if y_bits < (1u64 << 52) {
            // y is zero or subnormal: y^2 / x^2 < 2^-244, the result is |x|
            return f64::from_bits(x_bits);
        }
        return cathetus_core(f64::from_bits(x_bits), f64::from_bits(y_bits)).0;
    }
    if x_bits < y_bits && y_bits < EXP_MASK_F64 {
        // |x| < |y| would yield sqrt(negative), undefined
        return f64::NAN;
    }
    cathetus_rare(x_bits, y_bits)
}

#[inline(always)]
fn cathetus_rare(x_bits: u64, y_bits: u64) -> f64 {
    if x_bits.max(y_bits) >= EXP_MASK_F64 {
        // x or y is inf or nan
        let x_abs = f64::from_bits(x_bits);
        let y_abs = f64::from_bits(y_bits);
        if x_abs.is_nan() || y_abs.is_nan() {
            return f64::NAN;
        }
        if x_abs.is_infinite() && y_abs.is_infinite() {
            // ∞² - ∞² is undefined
            return f64::NAN;
        }
        return f64::INFINITY;
    }
    if x_bits <= y_bits {
        // |x| == |y|: sqrt(c² - c²) = 0
        return 0.0;
    }
    let x_abs = f64::from_bits(x_bits);
    let y_abs = f64::from_bits(y_bits);
    const P700: f64 = f64::from_bits(0x6bb0000000000000); // 2^700
    const M700: f64 = f64::from_bits(0x1430000000000000); // 2^-700
    if x_bits >= (1023 + 510) << 52 {
        // |x| >= 2^510: scale down; y * 2^-700 can only underflow where y is negligible
        let r = cathetus_core(x_abs * M700, y_abs * M700).0;
        return r * P700;
    }
    // here |x| < 2^-400
    if y_bits < (1u64 << 52) && x_bits >= (53u64 << 52) {
        // y is subnormal or zero and |x| >= 2^-970: y^2 / x^2 < 2^-104, the result is |x|
        return x_abs;
    }
    // scale up, the result may be subnormal
    let (r, h, hl) = cathetus_core(x_abs * P700, y_abs * P700);
    let z = r * M700;
    if z < f64::MIN_POSITIVE {
        return cathetus_subnormal(z, h, hl);
    }
    z
}

/// The result is subnormal, so `z = r * 2^-700` was rounded twice.
/// Decide the rounding again on the 2^-374 grid of the scaled domain, using the exact
/// x^2 - y^2 = h + hl: the correct result is z, or one of its neighbors.
#[cold]
#[inline(never)]
fn cathetus_subnormal(z: f64, h: f64, hl: f64) -> f64 {
    const G: f64 = f64::from_bits(0x2890000000000000); // 2^-374, subnormal ulp in the scaled domain
    let zs = z * f64::from_bits(0x6bb0000000000000); // exact
    let z2 = DoubleDouble::from_exact_mult(zs, zs);
    let e = (h - z2.hi) + (hl - z2.lo); // x^2 - y^2 - zs^2
    // sqrt(x^2 - y^2) > zs + G/2  <=>  e - zs*G > G^2/4, likewise for zs - G/2
    let q = 0.25 * G * G;
    let tiny = f64::from_bits(1);
    if f_fmla(-zs, G, e) > q {
        z + tiny
    } else if f_fmla(zs, G, e) < q {
        z - tiny
    } else {
        z
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cathethus() {
        assert_eq!(
            f_cathetus(0.00000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000002248996583584318,
                       0.000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000002842248694776204),
            0.00000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000002248996583584318
        );
        assert_eq!(
            f_cathetus(0.00003241747618121237, 0.00003241747618121195),
            5.219099637789996e-12
        );
        assert_eq!(f_cathetus(0.000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000003382112264930946,
                              -0.00000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000005284550413954603),
                   0.000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000003381699384228079);
        // subnormal result, was double rounded
        assert_eq!(
            f_cathetus(3.1398886084118702e-308, 3.13988843248184e-308).to_bits(),
            0x1ef55576b4f
        );
        assert_eq!(f_cathetus(1.5e-323, 5e-324), 1.5e-323);
        assert_eq!(f_cathetus(1e300, 0.0), 1e300);
        assert_eq!(f_cathetus(1e-300, 5e-324), 1e-300);
        assert_eq!(f_cathetus(5e300, 3e300), 4e300);
        assert_eq!(f_cathetus(5e-300, -3e-300), 3.9999999999999994e-300);
        assert!(f_cathetus(3e-300, 5e-300).is_nan());
        assert_eq!(f_cathetus(5., 3.), 4.);
        assert_eq!(f_cathetus(5., 4.), 3.);
        assert_eq!(f_cathetus(13., 12.), 5.);
        assert_eq!(f_cathetus(65., 16.), 63.);
        assert_eq!(f_cathetus(25., 24.), 7.);
        assert!(f_cathetus(24., 25.).is_nan());
    }

    #[test]
    fn test_cathetus_edge_cases() {
        assert_eq!(f_cathetus(0.0, 0.0), 0.0);
        assert_eq!(f_cathetus(f64::INFINITY, 0.0), f64::INFINITY);
        assert_eq!(f_cathetus(0.0, f64::INFINITY), f64::INFINITY);
        assert!(f_cathetus(f64::INFINITY, f64::INFINITY).is_nan());
        assert_eq!(f_cathetus(f64::NEG_INFINITY, 0.0), f64::INFINITY);
        assert_eq!(f_cathetus(0.0, f64::NEG_INFINITY), f64::INFINITY);
        assert!(f_cathetus(f64::NEG_INFINITY, f64::NEG_INFINITY).is_nan());
        assert!(f_cathetus(f64::NAN, 1.0).is_nan());
        assert!(f_cathetus(1.0, f64::NAN).is_nan());
    }
}
