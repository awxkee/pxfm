/*
 * // Copyright (c) Radzivon Bartoshyk 7/2025. All rights reserved.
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
use crate::tangent::atan2_core::atan2f_hard;

const M: [f64; 2] = [0., 1.];
const PI: f64 = f64::from_bits(0x400921fb54442d18);
const PI2: f64 = f64::from_bits(0x3ff921fb54442d18);
const PI2L: f64 = f64::from_bits(0x3c91a62633145c07);
static OFF: [f64; 8] = [0.0, PI2, PI, PI2, -0.0, -PI2, -PI, -PI2];
static OFFL: [f64; 8] = [0.0, PI2L, 2. * PI2L, PI2L, -0.0, -PI2L, -2. * PI2L, -PI2L];
static SGN: [f64; 2] = [1., -1.];

#[inline(always)]
fn atan2f_gen_impl<Q: Fn(f64, f64, f64) -> f64>(y: f32, x: f32, fma: Q) -> f32 {
    let tx = x.to_bits();
    let ty = y.to_bits();
    let ux = tx;
    let uy = ty;
    let ax = ux & 0x7fffffff;
    let ay = uy & 0x7fffffff;
    static OPQ_K: crate::common::Opq<[f64; 4]> = crate::common::Opq([
        f64::from_bits(0x4002d97c7f3321d2),
        f64::from_bits(0x3fe921fb54442d18),
        f64::from_bits(0x400921fb54442d18),
        f64::from_bits(0x3ff921fb54442d18),
    ]);
    #[allow(unused_variables)]
    let opq_k = crate::common::opaque_consts(&OPQ_K);
    if ay >= (0xff << 23) || ax >= (0xff << 23) {
        crate::common::cold_path();
        // x or y is nan or inf
        /* we use x+y below so that the invalid exception is set
        for (x,y) = (qnan,snan) or (snan,qnan) */
        if ay > (0xff << 23) {
            return x + y;
        } // case y nan
        if ax > (0xff << 23) {
            return x + y;
        } // case x nan
        let yinf = ay == (0xff << 23);
        let xinf = ax == (0xff << 23);
        if yinf & xinf {
            return if (ux >> 31) != 0 {
                (opq_k[0] * SGN[(uy >> 31) as usize]) as f32 // +/-3pi/4
            } else {
                (opq_k[1] * SGN[(uy >> 31) as usize]) as f32 // +/-pi/4
            };
        }
        if xinf {
            return if (ux >> 31) != 0 {
                (opq_k[2] * SGN[(uy >> 31) as usize]) as f32
            } else {
                (0.0 * SGN[(uy >> 31) as usize]) as f32
            };
        }
        if yinf {
            return (opq_k[3] * SGN[(uy >> 31) as usize]) as f32;
        }
    }
    if ay == 0 {
        crate::common::cold_path();
        if ax == 0 {
            let i = (uy >> 31)
                .wrapping_mul(4)
                .wrapping_add((ux >> 31).wrapping_mul(2));
            return if (ux >> 31) != 0 {
                (OFF[i as usize] + OFFL[i as usize]) as f32
            } else {
                OFF[i as usize] as f32
            };
        }
        if (ux >> 31) == 0 {
            return (0.0 * SGN[(uy >> 31) as usize]) as f32;
        }
    }
    let gt = (ay > ax) as usize;
    let i = (uy >> 31)
        .wrapping_mul(4)
        .wrapping_add((ux >> 31).wrapping_mul(2))
        .wrapping_add(gt as u32);

    let zx = x as f64;
    let zy = y as f64;
    let mut z = fma(M[gt], zx, M[1usize.wrapping_sub(gt)] * zy)
        / fma(M[gt], zy, M[1usize.wrapping_sub(gt)] * zx);
    // z = x/y if |y| > |x|, and z = y/x otherwise
    let mut r;

    let d = ax as i32 - ay as i32;
    if d < (27 << 23) && d > (-(27 << 23)) {
        let z2 = z * z;
        let z4 = z2 * z2;
        let z8 = z4 * z4;
        /* z2 cannot underflow, since for |y|=0x1p-149 and |x|=0x1.fffffep+127
        we get |z| > 2^-277 thus z2 > 2^-554, but z4 and z8 might underflow,
        which might give spurious underflow exceptions. */

        // Numerator and denominator coefficients, interleaved. On aarch64 they
        // are read through opaque_ref so that they are loaded from memory:
        // otherwise each one is built from four mov/movk and an fmov, ~20%
        // slower on Apple M. x86 already loads them from memory.
        static C: [u64; 14] = [
            0x3ff0000000000000,
            0x3ff0000000000000,
            0x40040e0698f94c35,
            0x4006b8b143a3f6da,
            0x400248c5da347f0d,
            0x4008421201d18ed5,
            0x3fed873386572976,
            0x3ff8221d086914eb,
            0x3fc46fa40b20f1d0,
            0x3fd670657e3a07ba,
            0x3f833f5e041eed0f,
            0x3fa0f4951fd1e72d,
            0x3f1546bbf28667c5,
            0x3f4b3874b8798286,
        ];
        let c = crate::common::opaque_ref(&C);
        let c = |i: usize| f64::from_bits(c[i]);

        let mut cn0 = fma(z2, c(2), c(0));
        let cn2 = fma(z2, c(6), c(4));
        let mut cn4 = fma(z2, c(10), c(8));
        let cn6 = c(12);
        cn0 = fma(z4, cn2, cn0);
        cn4 = fma(z4, cn6, cn4);
        cn0 = fma(z8, cn4, cn0);
        let mut cd0 = fma(z2, c(3), c(1));
        let cd2 = fma(z2, c(7), c(5));
        let mut cd4 = fma(z2, c(11), c(9));
        let cd6 = c(13);
        cd0 = fma(z4, cd2, cd0);
        cd4 = fma(z4, cd6, cd4);
        cd0 = fma(z8, cd4, cd0);
        r = cn0 / cd0;
    } else {
        crate::common::cold_path();
        r = 1.;
    }
    z *= SGN[gt];
    r = fma(z, r, OFF[i as usize]);
    // r is within 64 ulps of the result (measured: 5.5 ulps; the fit is off
    // by 2^-56.4 and its positive coefficients keep the evaluation below
    // ~40 ulps), so unless r is that close to a binary32 number or midpoint,
    // r rounds correctly. Results below 2^-126 come from r = RN(y/x) alone
    // (|y/x| < 2^-26, atan(q) = q (1 - q^2/3)): no binary32 midpoint lies
    // within 2^-47 |q| of q unless q is one (then caught here).
    let res = r.to_bits();
    if ((res.wrapping_add(64)) & 0xfffffff) <= 128 {
        crate::common::cold_path();
        return atan2f_hard::<false>(y, x);
    }

    r as f32
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx", enable = "fma")]
unsafe fn atan2f_fma_impl(y: f32, x: f32) -> f32 {
    atan2f_gen_impl(y, x, f64::mul_add)
}

/// Computes atan2
///
/// Max found ULP 0.49999842
pub fn f_atan2f(y: f32, x: f32) -> f32 {
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
    {
        atan2f_gen_impl(y, x, f_fmla)
    }
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        use std::sync::OnceLock;
        static EXECUTOR: OnceLock<unsafe fn(f32, f32) -> f32> = OnceLock::new();
        let q = EXECUTOR.get_or_init(|| {
            if std::arch::is_x86_feature_detected!("avx")
                && std::arch::is_x86_feature_detected!("fma")
            {
                atan2f_fma_impl
            } else {
                fn def_atan2f(y: f32, x: f32) -> f32 {
                    atan2f_gen_impl(y, x, f_fmla)
                }
                def_atan2f
            }
        });
        unsafe { q(y, x) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn f_atan2_test() {
        assert_eq!(
            f_atan2f(
                0.000000000000000000000000000000000000017907922,
                170141180000000000000000000000000000000.
            ),
            0.
        );
        assert_eq!(f_atan2f(-3590000000., -15437000.), -1.5750962);
        assert_eq!(f_atan2f(-5., 2.), -1.19029);
    }

    #[test]
    fn f_atan2f_hard() {
        // the slow path (references: MPFR)
        let cases: [(u32, u32, u32); 6] = [
            (0x34c00003, 0x3f800003, 0x34bfffff),
            (0x34400003, 0x3f000003, 0x34bfffff),
            // y/x is a binary32 midpoint, and atan(y/x) < y/x
            (0x00000003, 0x40000000, 0x00000001),
            (0x00000001, 0x40000000, 0x00000000),
            (0x00800001, 0x40000000, 0x00400000),
            (0x3fc00000, 0x4f000000, 0x30400000),
        ];
        for (y, x, r) in cases {
            let (y, x) = (f32::from_bits(y), f32::from_bits(x));
            assert_eq!(f_atan2f(y, x).to_bits(), r, "atan2f({y:e}, {x:e})");
            assert_eq!(
                f_atan2f(-y, x).to_bits(),
                r | 0x8000_0000,
                "atan2f({:e}, {x:e})",
                -y
            );
        }
    }
}
