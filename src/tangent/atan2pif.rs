/*
 * // Copyright (c) Radzivon Bartoshyk 6/2025. All rights reserved.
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

static OFF: [f32; 8] = [0.0, 0.5, 1.0, 0.5, -0.0, -0.5, -1.0, -0.5];
static SGNF: [f32; 2] = [1., -1.];
static SGN: [f64; 2] = [1., -1.];

#[inline(always)]
fn atan2pif_gen_impl<Q: Fn(f64, f64, f64) -> f64>(y: f32, x: f32, fma: Q) -> f32 {
    let tx = x.to_bits();
    let ty: u32 = y.to_bits();
    let ux: u32 = tx;
    let uy: u32 = ty;
    let ax: u32 = ux & 0x7fff_ffff;
    let ay = uy & 0x7fff_ffff;
    if ay >= (0xff << 23) || ax >= (0xff << 23) {
        crate::common::cold_path();
        if ay > (0xff << 23) {
            return x + y;
        } // nan
        if ax > (0xff << 23) {
            return x + y;
        } // nan
        let yinf = ay == (0xff << 23);
        let xinf = ax == (0xff << 23);
        if yinf & xinf {
            return if (ux >> 31) != 0 {
                0.75 * SGNF[(uy >> 31) as usize]
            } else {
                0.25 * SGNF[(uy >> 31) as usize]
            };
        }
        if xinf {
            return if (ux >> 31) != 0 {
                SGNF[(uy >> 31) as usize]
            } else {
                0.0 * SGNF[(uy >> 31) as usize]
            };
        }
        if yinf {
            return 0.5 * SGNF[(uy >> 31) as usize];
        }
    }
    if ay == 0 {
        crate::common::cold_path();
        if (ay | ax) == 0 {
            let i: u32 = (uy >> 31) * 4 + (ux >> 31) * 2;
            return OFF[i as usize];
        }
        if (ux >> 31) == 0 {
            return 0.0 * SGNF[(uy >> 31) as usize];
        }
    }
    if ax == ay {
        crate::common::cold_path();
        static S: [f32; 4] = [0.25, 0.75, -0.25, -0.75];
        let i = (uy >> 31) * 2 + (ux >> 31);
        return S[i as usize];
    }
    let gt: usize = (ay > ax) as usize;
    let i: u32 = (uy >> 31) * 4 + (ux >> 31) * 2 + gt as u32;

    let zx = x as f64;
    let zy = y as f64;
    static M: [f64; 2] = [0., 1.];

    let mut z = fma(M[gt], zx, M[1 - gt] * zy) / fma(M[gt], zy, M[1 - gt] * zx);
    static OPQ_K: crate::common::Opq<[f64; 13]> = crate::common::Opq([
        f64::from_bits(0x3fd45f306dc9c883),
        f64::from_bits(0x3fe988d83a142ada),
        f64::from_bits(0x3fd2cc5645094ff3),
        f64::from_bits(0x3fe747bebf492057),
        f64::from_bits(0x3f6881b8058b9a0d),
        f64::from_bits(0x3faa0521c711ab66),
        f64::from_bits(0x3efb16ff514a0af0),
        f64::from_bits(0x4006b8b143a3f6da),
        f64::from_bits(0x3ff8221d086914eb),
        f64::from_bits(0x4008421201d18ed5),
        f64::from_bits(0x3fa0f4951fd1e72d),
        f64::from_bits(0x3fd670657e3a07ba),
        f64::from_bits(0x3f4b3874b8798286),
    ]);
    #[allow(unused_variables)]
    let opq_k = crate::common::opaque_consts(&OPQ_K);

    let mut r = opq_k[0];
    let z2 = z * z;
    z *= SGN[gt];
    // avoid spurious underflow in the polynomial evaluation excluding tiny arguments
    if z2 > f64::from_bits(0x3c90000000000000) {
        let z4 = z2 * z2;
        let z8 = z4 * z4;
        let mut cn0 = fma(z2, opq_k[1], r);
        let cn2 = fma(z2, opq_k[2], opq_k[3]);
        let mut cn4 = fma(z2, opq_k[4], opq_k[5]);
        let cn6 = opq_k[6];
        cn0 += z4 * cn2;
        cn4 += z4 * cn6;
        cn0 += z8 * cn4;

        let mut cd0 = fma(z2, opq_k[7], 1.0);
        let cd2 = fma(z2, opq_k[8], opq_k[9]);
        let mut cd4 = fma(z2, opq_k[10], opq_k[11]);
        let cd6 = opq_k[12];
        cd0 = fma(z4, cd2, cd0);
        cd4 = fma(z4, cd6, cd4);
        cd0 = fma(z8, cd4, cd0);

        r = cn0 / cd0;
    }
    let r = fma(z, r, OFF[i as usize] as f64);
    // r is within 64 ulps of the result (measured: 6.1 ulps; the fit is off
    // by 2^-53.7 and its positive coefficients keep the evaluation below
    // ~40 ulps), so unless r is that close to a binary32 number or midpoint,
    // r rounds correctly. That test means nothing below 2^-126, where the
    // binary32 grid is coarser: those results take the slow path too.
    let res = r.to_bits();
    if ((res.wrapping_add(64)) & 0xfffffff) <= 128 || (res << 1) < (0x381 << 53) {
        crate::common::cold_path();
        return atan2f_hard::<true>(y, x);
    }
    r as f32
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "avx", enable = "fma")]
unsafe fn atan2pif_fma_impl(y: f32, x: f32) -> f32 {
    atan2pif_gen_impl(y, x, f64::mul_add)
}

/// Computes atan(x/y) / PI
///
/// Max found ULP 0.5
pub fn f_atan2pif(y: f32, x: f32) -> f32 {
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
    {
        atan2pif_gen_impl(y, x, f_fmla)
    }
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        use std::sync::OnceLock;
        static EXECUTOR: OnceLock<unsafe fn(f32, f32) -> f32> = OnceLock::new();
        let q = EXECUTOR.get_or_init(|| {
            if std::arch::is_x86_feature_detected!("avx")
                && std::arch::is_x86_feature_detected!("fma")
            {
                atan2pif_fma_impl
            } else {
                fn def_atan2pif(y: f32, x: f32) -> f32 {
                    atan2pif_gen_impl(y, x, f_fmla)
                }
                def_atan2pif
            }
        });
        unsafe { q(y, x) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn test_atan2pif() {
        assert_eq!(f_atan2pif(0.32131, 0.987565), 0.10012555);
        assert_eq!(f_atan2pif(532.32131, 12.987565), 0.49223542);
        assert_eq!(f_atan2pif(-754.32131, 12.987565), -0.494520042);
    }

    #[test]
    fn test_atan2pif_hard() {
        // the slow path, and results below 2^-126 (references: MPFR, mpmath)
        let cases: [(u32, u32, u32); 9] = [
            (0x4980baa6, 0xcad4220a, 0x3f73bb35),
            (0x4f86a78b, 0xcb466b13, 0x3f003c09),
            (0x438eb1b3, 0x4b77ba10, 0x36bbc05c),
            (0x53916468, 0x49dd3ea0, 0x3efffff1),
            (0x539feea4, 0xcb463a9f, 0x3f000033),
            (0x3b927d78, 0x4b67f7e5, 0x2ecdd707),
            (0x000116c2, 0x3f800000, 0x000058bb),
            (0x00080000, 0x40400000, 0x0000d94d),
            (0x00000001, 0x501502f9, 0x00000000),
        ];
        for (y, x, r) in cases {
            let (y, x) = (f32::from_bits(y), f32::from_bits(x));
            assert_eq!(f_atan2pif(y, x).to_bits(), r, "atan2pif({y:e}, {x:e})");
            assert_eq!(
                f_atan2pif(-y, x).to_bits(),
                r | 0x8000_0000,
                "atan2pif({:e}, {x:e})",
                -y
            );
        }
        assert_eq!(f_atan2pif(0.0, -3.0), 1.0);
        assert_eq!(f_atan2pif(-0.0, -3.0), -1.0);
        assert_eq!(f_atan2pif(5.0, 0.0), 0.5);
        assert_eq!(f_atan2pif(-5.0, -0.0), -0.5);
    }
}
