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

//! Shared core of atan2 and atan2pi.
//!
//! With n = min(|x|, |y|) and d = max(|x|, |y|), the result is
//! sign(y) (O + s atan(n/d)), where O is 0, pi/2 or pi and s = +-1 by the
//! quadrant (see [offset]); atan2pi divides it by pi.
//!
//! Fast path: k = round(64 n/d) and c = k/64 split atan(n/d) into
//! atan(c) + atan(r), r = (n - c d) / (d + c n), |r| <= 2^-7:
//! - n - c d is a binary64 number (see the comment in [atan2_fast]), so one
//!   fma gives it exactly;
//! - d + c n is kept as a double-double, and r comes from a reciprocal of
//!   its high part, with the residual correcting the result to 2^-100;
//! - atan(r) - r is a degree-9 odd Taylor polynomial in double precision.
//!
//! The total error stays below 2^-65.9 relative, checked by a Ziv test.
//!
//! When the test fails, [atan2_accurate] redoes it in double-double
//! (2^-98), and when that fails too, [atan2_mp] decides it exactly.

use crate::common::{Al16, Opq, cold_path, opaque_consts};
use crate::double_double::DoubleDouble;
use crate::exponents::{ExpfBackend, GenericExpfBackend};
use crate::tangent::atan2_mp::{atan2_mp, atan2_mp_f32};

// mpmath, 300 bits: (lo, hi) = the double-double nearest atan(k/64),
// k = 0..64:
//   h = float(atan(k/64)); l = float(atan(k/64) - h)
static ATAN_K: Al16<[(u64, u64); 65]> = Al16([
    (0x0000000000000000, 0x0000000000000000),
    (0xbc2220c39d4dff50, 0x3f8fff555bbb729b),
    (0xbc35ec431444912c, 0x3f9ffd55bba97625),
    (0xbc086ef8f794f105, 0x3fa7fb818430da2a),
    (0xbc3c934d86d23f1d, 0x3faff55bb72cfdea),
    (0x3c5ac4ce285df847, 0x3fb3f59f0e7c559d),
    (0xbc5cfb654c0c3d98, 0x3fb7ee182602f10f),
    (0x3c5f7b8f29a05987, 0x3fbbe39ebe6f07c3),
    (0xbc4cd37686760c17, 0x3fbfd5ba9aac2f6e),
    (0xbc4b485914dacf8c, 0x3fc1e1fafb043727),
    (0x3c661a3b0ce9281b, 0x3fc3d6eee8c6626c),
    (0xbc5054ab2c010f3d, 0x3fc5c9811e3ec26a),
    (0x3c5347b0b4f881ca, 0x3fc7b97b4bce5b02),
    (0x3c4cf601e7b4348e, 0x3fc9a6a8e96c8626),
    (0x3c217b10d2e0e5ab, 0x3fcb90d7529260a2),
    (0x3c6c648d1534597e, 0x3fcd77d5df205736),
    (0x3c68ab6e3cf7afbd, 0x3fcf5b75f92c80dd),
    (0x3c762e47390cb865, 0x3fd09dc597d86362),
    (0x3c630ca4748b1bf9, 0x3fd18bf5a30bf178),
    (0xbc7077cdd36dfc81, 0x3fd278372057ef46),
    (0xbc6963a544b672d8, 0x3fd362773707ebcc),
    (0xbc75d5e43c55b3ba, 0x3fd44aa436c2af0a),
    (0xbc62566480884082, 0x3fd530ad9951cd4a),
    (0xbc7a725715711f00, 0x3fd614840309cfe2),
    (0xbc7c63aae6f6e918, 0x3fd6f61941e4def1),
    (0x3c769c885c2b249a, 0x3fd7d5604b63b3f7),
    (0x3c7b6d0ba3748fa8, 0x3fd8b24d394a1b25),
    (0x3c79e6c988fd0a77, 0x3fd98cd5454d6b18),
    (0xbc724dec1b50b7ff, 0x3fda64eec3cc23fd),
    (0x3c7ae187b1ca5040, 0x3fdb3a911da65c6c),
    (0xbc7cc1ce70934c34, 0x3fdc0db4c94ec9f0),
    (0xbc7a2cfa4418f1ad, 0x3fdcde53432c1351),
    (0x3c7a2b7f222f65e2, 0x3fddac670561bb4f),
    (0x3c70e53dc1bf3435, 0x3fde77eb7f175a34),
    (0xbc6a3992dc382a23, 0x3fdf40dd0b541418),
    (0xbc8b32c949c9d593, 0x3fe0039c73c1a40c),
    (0xbc7d5b495f6349e6, 0x3fe0657e94db30d0),
    (0x3c5974fa13b5404f, 0x3fe0c6145b5b43da),
    (0xbc52bdaee1c0ee35, 0x3fe1255d9bfbd2a9),
    (0x3c8c621cec00c301, 0x3fe1835a88be7c13),
    (0xbc5928df287a668f, 0x3fe1e00babdefeb4),
    (0x3c6c421c9f38224e, 0x3fe23b71e2cc9e6a),
    (0xbc709e73b0c6c087, 0x3fe2958e59308e31),
    (0x3c8c5d5e9ff0cf8d, 0x3fe2ee628406cbca),
    (0x3c81021137c71102, 0x3fe345f01cce37bb),
    (0xbc82304331d8bf46, 0x3fe39c391cd4171a),
    (0x3c7ecf8b492644f0, 0x3fe3f13fb89e96f4),
    (0xbc7f76d0163f79c8, 0x3fe445065b795b56),
    (0x3c72419a87f2a458, 0x3fe4978fa3269ee1),
    (0x3c84a33dbeb3796c, 0x3fe4e8de5bb6ec04),
    (0xbc81bb74abda520c, 0x3fe538f57b89061f),
    (0xbc75e5c9d8c5a950, 0x3fe587d81f732fbb),
    (0x3c60028e4bc5e7ca, 0x3fe5d58987169b18),
    (0xbc62b785350ee8c1, 0x3fe6220d115d7b8e),
    (0xbc76ea6febe8bbba, 0x3fe66d663923e087),
    (0xbc8a80386188c50e, 0x3fe6b798920b3d99),
    (0xbc78c34d25aadef6, 0x3fe700a7c5784634),
    (0x3c47b2a6165884a1, 0x3fe748978fba8e0f),
    (0x3c8406a089803740, 0x3fe78f6bbd5d315e),
    (0x3c8560821e2f3aa9, 0x3fe7d528289fa093),
    (0xbc7bf76229d3b917, 0x3fe819d0b7158a4d),
    (0x3c66b66e7fc8b8c3, 0x3fe85d69576cc2c5),
    (0xbc855b9a5e177a1b, 0x3fe89ff5ff57f1f8),
    (0xbc7ec182ab042f61, 0x3fe8e17aa99cc05e),
    (0x3c81a62633145c07, 0x3fe921fb54442d18),
]);

// The same for atan(k/64) / pi.
static ATANPI_K: Al16<[(u64, u64); 65]> = Al16([
    (0x0000000000000000, 0x0000000000000000),
    (0x3c084d6bf58b4b46, 0x3f745ec3cb8504c5),
    (0xbc2ea58dac85f494, 0x3f845d7e15904628),
    (0xbc2814e01509c3d5, 0x3f8e890fcd5255c2),
    (0x3c3981980024536d, 0x3f94586a1872c4d7),
    (0x3c28316d972adc3c, 0x3f9969c59c539c08),
    (0x3c26db98b30d2384, 0x3f9e77fc4d61a048),
    (0x3c13e7f5983da7b8, 0x3fa1c1392b680d56),
    (0x3c4b7f9255cb1f1e, 0x3fa4444750777668),
    (0x3c4f9bd1758a4b76, 0x3fa6c4dd9c9da3ce),
    (0xbc42658501bb1cf6, 0x3fa942b2da6d3f8f),
    (0xbc404fdde61976a5, 0x3fabbd7fc674e670),
    (0xbc43a82dc04d9fea, 0x3fae34ff3a10b9cc),
    (0x3c5262b7e53366a7, 0x3fb0547729579b13),
    (0x3c509d0c65946887, 0x3fb18c864aaecac3),
    (0x3c41671a059d0fe7, 0x3fb2c28e073d6f12),
    (0x3c3bbe87e7941244, 0x3fb3f670b6bdc73d),
    (0xbc5178b6247bddcd, 0x3fb528120e5938eb),
    (0x3c33e82f916a223a, 0x3fb657572a8eb16d),
    (0x3c1e1c388ce98ff1, 0x3fb78426971f3b72),
    (0x3c48d9c709ee9d4d, 0x3fb8ae6855098eec),
    (0x3c3c341ffc3be7ed, 0x3fb9d605dea189b2),
    (0x3c5d0fc645418c6d, 0x3fbafaea29d43dfb),
    (0xbc5cd172c7d80475, 0x3fbc1d01a8ac90fe),
    (0xbc316f02508c9309, 0x3fbd3c3a482f3ab5),
    (0xbc291fca880c74b3, 0x3fbe58836da75656),
    (0x3c3e691c89c7689c, 0x3fbf71cdf27e994d),
    (0xbc6f87d4f6efe4e6, 0x3fc044060f5edbe2),
    (0x3c6092920d9b2e4b, 0x3fc0cd98d1293ee4),
    (0x3c69881459792101, 0x3fc15599c69cdce9),
    (0xbc51427be420ae20, 0x3fc1dc042355a3c1),
    (0x3c1c0ff2656c4ead, 0x3fc260d3c1b330a9),
    (0x3c6995a23db6b8d4, 0x3fc2e4051d9df308),
    (0x3c6fb9fa73e9e254, 0x3fc365954ef9bea9),
    (0xbc66018902d7d361, 0x3fc3e58203d3c359),
    (0x3c6527fc97fb21a1, 0x3fc463c97a5945f3),
    (0xbc41d27868a93360, 0x3fc4e06a7aa3c7de),
    (0x3c62290efa269116, 0x3fc55b6450668a08),
    (0x3c52af8f81425f93, 0x3fc5d4b6c4888c77),
    (0x3c623a8ebf07e6d5, 0x3fc64c6216b556b2),
    (0x3c5f0066ff5b8be7, 0x3fc6c266f6edfc1e),
    (0xbc5cb3e6bf7f3c86, 0x3fc736c67f22f473),
    (0x3c40db4f7bf3aed2, 0x3fc7a9822cde870c),
    (0xbc50091817d45a80, 0x3fc81a9bdb06b243),
    (0xbc4c70e96caf7489, 0x3fc88a15bbbca864),
    (0x3c66f4ba528a5b4e, 0x3fc8f7f2525f3408),
    (0x3c297a941ea6e21a, 0x3fc964346db496e2),
    (0xbc45f74663bc1cac, 0x3fc9cedf223fc199),
    (0x3c59a97709251cae, 0x3fca37f5c4c419ef),
    (0x3c62adacca63cc6e, 0x3fca9f7be4fa6687),
    (0xbc6cff34593e3d1c, 0x3fcb05754878e5b1),
    (0xbc66b4959f0ac6d4, 0x3fcb69e5e5d00ea2),
    (0x3c5f66e6fcf5dec1, 0x3fcbccd1dfdd0272),
    (0x3c6263e64307ecbc, 0x3fcc2e3d815243c0),
    (0x3c665424747075cc, 0x3fcc8e2d3876e8e1),
    (0x3c5b7e6622dfaa4e, 0x3fcceca5931c245e),
    (0x3c641af9789432fb, 0x3fcd49ab3ac8b1bb),
    (0xbc6afade0e06fac2, 0x3fcda542f11970ab),
    (0x3c60566f85b76876, 0x3fcdff718c563e17),
    (0xbc5d62d184bfc962, 0x3fce583bf439e869),
    (0x3c6ecdb42861a8df, 0x3fceafa71eebf23a),
    (0xbc689ffaacc6a09c, 0x3fcf05b80e2ab3f7),
    (0xbc6ca0cae1136b2c, 0x3fcf5a73cca450a1),
    (0xbc628cce35652338, 0x3fcfaddf6b7cdc08),
    (0x0000000000000000, 0x3fd0000000000000),
]);

const MAGIC: f64 = f64::from_bits(0x4330_0000_0000_0000); // 2^52
const INV_PI: DoubleDouble = DoubleDouble::new(
    f64::from_bits(0xbc76b01ec5417056),
    f64::from_bits(0x3fd45f306dc9c883),
);

/// sign(y) O as a double-double, by [y < 0][quadrant]; the quadrant has bit 0
/// set when |y| > |x| and bit 1 when x < 0. O is 0, pi/2, pi, pi/2 (divided
/// by pi for atan2pi), and the angle is added with sign
/// s = -1, +1 in quadrants 1 and 2 (i.e. s < 0 when the bits differ).
#[inline(always)]
fn offset<const PI: bool>(y_neg: usize, quadrant: usize) -> DoubleDouble {
    static O: Al16<[[(u64, u64); 4]; 2]> = Al16([
        [
            (0, 0),
            (0x3c91a62633145c07, 0x3ff921fb54442d18),
            (0x3ca1a62633145c07, 0x400921fb54442d18),
            (0x3c91a62633145c07, 0x3ff921fb54442d18),
        ],
        [
            (0, 0),
            (0xbc91a62633145c07, 0xbff921fb54442d18),
            (0xbca1a62633145c07, 0xc00921fb54442d18),
            (0xbc91a62633145c07, 0xbff921fb54442d18),
        ],
    ]);
    static OPI: Al16<[[(u64, u64); 4]; 2]> = Al16([
        [
            (0, 0),
            (0, 0x3fe0000000000000),
            (0, 0x3ff0000000000000),
            (0, 0x3fe0000000000000),
        ],
        [
            (0, 0),
            (0, 0xbfe0000000000000),
            (0, 0xbff0000000000000),
            (0, 0xbfe0000000000000),
        ],
    ]);
    let t = if PI { &OPI.0 } else { &O.0 };
    DoubleDouble::from_bit_pair(t[y_neg][quadrant])
}

#[inline(always)]
fn table<const PI: bool>(k: usize) -> DoubleDouble {
    let t = if PI { &ATANPI_K.0 } else { &ATAN_K.0 };
    // k <= 64 since n <= d; the clamp turns the bounds check into a select
    DoubleDouble::from_bit_pair(t[k.min(64)])
}

/// `v` with the sign bit `sbit` (0 or 1 << 63) put on it, `v >= 0`. aarch64
/// selects between `v` and `-v` (`fcsel`, no moves between register files);
/// x86 would branch on such a select, so it ORs the bit in instead.
#[inline(always)]
fn or_sign(v: f64, sbit: u64) -> f64 {
    #[cfg(target_arch = "aarch64")]
    {
        if sbit != 0 { -v } else { v }
    }
    #[cfg(not(target_arch = "aarch64"))]
    {
        f64::from_bits(v.to_bits() | sbit)
    }
}

/// Constants of the fast path: 2^52, 64, 1/64, the error bound, and the
/// coefficients a3..a9 of atan(r) - r = r^3 (a3 + a5 r^2 + ...), divided by
/// pi for atan2pi.
static FAST: Opq<[f64; 8]> = Opq([
    f64::from_bits(0x4330000000000000),
    64.0,
    1.0 / 64.0,
    f64::from_bits(0x3bd6000000000000), // 0x1.6p-66
    f64::from_bits(0xbfd5555555555555), // -1/3
    f64::from_bits(0x3fc999999999999a), // 1/5
    f64::from_bits(0xbfc2492492492492), // -1/7
    f64::from_bits(0x3fbc71c71c71c71c), // 1/9
]);
static FAST_PI: Opq<[f64; 8]> = Opq([
    f64::from_bits(0x4330000000000000),
    64.0,
    1.0 / 64.0,
    f64::from_bits(0x3bd6000000000000), // 0x1.6p-66
    f64::from_bits(0xbfbb2995e7b7b604), // -1/(3 pi)
    f64::from_bits(0x3fb04c26be3b06cf), // 1/(5 pi)
    f64::from_bits(0xbfa7483758e69c03), // -1/(7 pi)
    f64::from_bits(0x3fa21bb945252402), // 1/(9 pi)
]);

/// The fast path for both functions, `PI` selecting atan2pi.
#[inline(always)]
pub(crate) fn atan2_fast<B: ExpfBackend, const PI: bool>(y: f64, x: f64, b: &B) -> f64 {
    const ABS: u64 = 0x7fff_ffff_ffff_ffff;
    let ux = x.to_bits();
    let uy = y.to_bits();
    let ex = (ux & ABS) >> 52;
    let ey = (uy & ABS) >> 52;
    let ed = ex.max(ey);
    // Fast path: 2^-900 <= d < 2^991 and n/d > 2^-61. That keeps every
    // intermediate below clear of underflow and overflow (including the
    // Dekker splits of the non-FMA products), and excludes zeros,
    // subnormals, infinities and NaN.
    if ed.wrapping_sub(123) > 1890 || ex.abs_diff(ey) > 60 {
        cold_path();
        return atan2_special::<PI>(y, x);
    }
    let ax = x.abs();
    let ay = y.abs();
    let swap = ax < ay;
    let n = if swap { ax } else { ay };
    let d = if swap { ay } else { ax };
    let quadrant = swap as usize | ((ux >> 63) as usize) << 1;
    let y_neg = (uy >> 63) as usize;
    // sign(y) s, as a sign bit: atan is odd, so it goes on r and atan(c)
    let sbit = (swap as u64 ^ (ux >> 63) ^ (uy >> 63)) << 63;
    let c = opaque_consts(if PI { &FAST_PI } else { &FAST });

    // kf = k = round(64 q), ties to even, from the correctly rounded q.
    let q = n / d;
    let kf = b.fma(q, c[1], c[0]) - c[0]; // 64 q is exact: one rounding
    let k = kf as usize;
    let d64 = d * c[2];

    // N = n - k d/64 is exact. With d = D 2^(ed-52), D < 2^53, and n on the
    // grid of 2^(en-52):
    // - k = 0: N = n.
    // - k >= 1: 64 q > 1/2 (ties go to 0), so q > 2^-7 and en >= ed - 7.
    //   If en = ed - 7, then q < 2^-6, k = 1 and 2^-7 < q < 2^-6, so
    //   |N| = d |q - 1/64| < 2^(ed+1-7), a multiple of 2^(ed-59): 53 bits.
    //   If en >= ed - 6, |N| <= d (2^-7 + 2^-53) < 2^(ed-5) on the grid of
    //   2^(ed-58): 53 bits again.
    let num = if B::HAS_FMA {
        b.fma(-kf, d64, n)
    } else {
        let p = b.exact_mult(kf, d64);
        // n - p.hi = N + p.lo is on the same grid and below 2^(ed-5)
        (n - p.hi) - p.lo
    };

    // sign(y) s D = ds + kf ns/64 = dh + dl, |dh + dl - D| < 2^-105 D:
    // the fast two-sum (|ds| >= |cn.hi|) is exact, and cn.lo adds one
    // rounding of at most ulp(dl) <= 2^-105 D.
    let ds = or_sign(d, sbit);
    let ns64 = n * or_sign(c[2], sbit);
    let cn = b.exact_mult(kf, ns64);
    let dh = ds + cn.hi;
    let dl = ((ds - dh) + cn.hi) + cn.lo;

    // r = N / (dh + dl) = rh + rl0 with rh = RN(N RN(1/dh)), |rl0| < 2^-51.4
    // |r|, and rl0 = (N - rh dh - rh dl) / D: the residual e = N - rh dh is
    // exact (FMA, or Dekker's product whose high part cancels with N by
    // Sterbenz), the rh dl term rounds once, and the division by dh is a
    // product by 1/dh: rl0 comes out within 2^-102 |r|.
    // atan(rh + rl0) = atan(rh) + rl0 / (1 + rh^2) - ..., so the result takes
    // rl = rl0 (1 - z), z = rh^2, off by z^2 |rl0| < 2^-79 |r|.
    let inv = 1.0 / dh;
    let rh = num * inv;
    let e = if B::HAS_FMA {
        b.fma(-rh, dh, num)
    } else {
        let p = b.exact_mult(rh, dh);
        (num - p.hi) - p.lo
    };
    let e = b.fma(-rh, dl, e);
    let z = rh * rh;
    let rl = e * inv;
    let rl = b.fma(-z, rl, rl);

    // atan(rh) - rh = rh^3 (a3 + a5 z + a7 z^2 + a9 z^3), |rh| < 2^-7
    // (1 + 2^-45): truncation < rh^11/11 < 2^-73.4 |r|. Estrin's scheme:
    // p = c3 ((a3 + a5 z) + z^2 (a7 + a9 z)) rounds six times (the z^2 term
    // is below 2^-30 of the sum), plus a3 off by 2^-54 (atan2pi: 2^-53):
    // at most 6.5 2^-53 |p| (7 2^-53), with |p| < 2^-15.58 |r|.
    let (a3, a5, a7, a9) = (c[4], c[5], c[6], c[7]);
    let z2 = z * z;
    let pq = b.fma(z2, b.fma(z, a9, a7), b.fma(z, a5, a3));
    let p = (z * rh) * pq;

    // S = sign(y) (O + s atan(c)), with a fast two-sum: |O| >= pi/2 > atan(c)
    // or O = 0. Its error is below 2^-103 |S|.
    let o = offset::<PI>(y_neg, quadrant);
    let tk = table::<PI>(k);
    let th = f64::from_bits(tk.hi.to_bits() ^ sbit);
    let tl = f64::from_bits(tk.lo.to_bits() ^ sbit);
    let sh = o.hi + th;
    let sl = ((o.hi - sh) + th) + (o.lo + tl);

    // u = r (/ pi): exact rh / pi_hi plus the small terms.
    // result = hi + lo, lo = ((sh - hi) + uh + sl + ul) + rl + p; the
    // two-sum is exact since |sh| >= |uh| or sh = 0 (|S| >= 2^-6 when
    // nonzero, |u| <= 2^-7).
    let (hi, w, rl) = if PI {
        let u = b.exact_mult(rh, INV_PI.hi);
        let hi = sh + u.hi;
        let ul = b.fma(rh, INV_PI.lo, u.lo);
        (hi, (((sh - hi) + u.hi) + sl) + ul, rl * INV_PI.hi)
    } else {
        let hi = sh + rh;
        (hi, ((sh - hi) + rh) + sl, rl)
    };

    // Error, relative to |r|: p 6.5 2^-53 2^-15.58 = 1.08 2^-66 (atan2pi:
    // 1.17 2^-66), the addition of p 2^-68.59 = 0.17 2^-66, truncation 0.01
    // 2^-66, and < 2^-100 |result| for the rest: < 1.36 2^-66. And
    // |r| < 1.00003 |result|: with O = 0, |r| <= q / (1 + qc) and
    // atan(q) >= q (1 - q^2/3) where it matters (q < 2^-6); with O != 0,
    // |result| > pi/4. The bounds add err to w before p, which only moves
    // their own rounding (counted as the addition of p above).
    let err = hi.abs() * c[3];
    let ub = hi + (((w + err) + rl) + p);
    let lb = hi + (((w - err) + rl) + p);
    if ub == lb {
        return lb;
    }
    atan2_accurate::<PI>(y, x)
}

/// Double-double version of [atan2_fast], for the same range of inputs.
#[cold]
#[inline(never)]
fn atan2_accurate<const PI: bool>(y: f64, x: f64) -> f64 {
    let (v, a) = atan2_dd::<PI>(y, x);
    // A few double-double operations of 2^-104 each on top of 2^-103 for r,
    // relative to |result| >= 0.9998 |r|: well below 2^-98.
    const EPS: f64 = f64::from_bits(0x39d0000000000000); // 2^-98
    let err = v.hi.abs() * EPS;
    let ub = v.hi + (v.lo + err);
    let lb = v.hi + (v.lo - err);
    if ub == lb {
        return lb;
    }
    atan2_mp(a.n, a.d, a.quadrant, a.y_neg, PI)
}

/// The arguments of [atan2_mp]: 0 <= n <= d, and the quadrant.
struct Reduced {
    n: f64,
    d: f64,
    quadrant: usize,
    y_neg: bool,
}

/// atan2(y, x) (/ pi) in double-double, within 2^-98 relative, for x and y
/// in the range of [atan2_fast] or both binary32 numbers, not both zero.
///
/// Out of the fast range, with binary32 arguments, n/d can be as small as
/// 2^-277: r and its powers then stay far above the subnormal range (the
/// smallest term, the low part of p, is near 2^-884), so the bound holds.
#[inline(always)]
fn atan2_dd<const PI: bool>(y: f64, x: f64) -> (DoubleDouble, Reduced) {
    const ABS: u64 = 0x7fff_ffff_ffff_ffff;
    let ux = x.to_bits();
    let uy = y.to_bits();
    let ax = ux & ABS;
    let ay = uy & ABS;
    let swap = ay > ax;
    let nb = if swap { ax } else { ay };
    let db = if swap { ay } else { ax };
    let quadrant = swap as usize | ((ux >> 63) as usize) << 1;
    let y_neg = (uy >> 63) as usize;
    let sbit = (swap as u64 ^ (ux >> 63) ^ (uy >> 63)) << 63;
    let n = f64::from_bits(nb);
    let d = f64::from_bits(db);

    let t = (n / d) * 64.0 + MAGIC;
    let k = (t.to_bits() & 0x7f) as usize;
    let kf = t - MAGIC;
    let p = DoubleDouble::from_exact_mult(kf, d * (1.0 / 64.0));
    let num = (n - p.hi) - p.lo;
    let ds = f64::from_bits(db | sbit);
    let cn = DoubleDouble::from_exact_mult(kf, f64::from_bits(nb | sbit) * (1.0 / 64.0));
    let dh = ds + cn.hi;
    let dl = ((ds - dh) + cn.hi) + cn.lo;

    // rh is the correctly rounded N/dh, so N - rh dh is exact; then
    // |rh + rl - N/(dh + dl)| < 2^-103 |r|.
    let rh = num / dh;
    let pr = DoubleDouble::from_exact_mult(rh, dh);
    let e = (num - pr.hi) - pr.lo;
    let rl = (e - rh * dl) / dh;
    let r = DoubleDouble::from_exact_add(rh, rl);

    // atan(r) = r + r^3 (a3 + a5 r^2 + ... + a15 r^12): the next term is
    // below r^17/17 < 2^-116 |r|.
    static Q: [(u64, u64); 7] = [
        (0xbc75555555555555, 0xbfd5555555555555), // -1/3
        (0xbc6999999999999a, 0x3fc999999999999a), // 1/5
        (0xbc62492492492492, 0xbfc2492492492492), // -1/7
        (0x3c5c71c71c71c71c, 0x3fbc71c71c71c71c), // 1/9
        (0x3c4745d1745d1746, 0xbfb745d1745d1746), // -1/11
        (0xbc53b13b13b13b14, 0x3fb3b13b13b13b14), // 1/13
        (0xbc31111111111111, 0xbfb1111111111111), // -1/15
    ];
    let z = DoubleDouble::quick_mult(r, r);
    let [pq] = DoubleDouble::horner_pairs(z, [&Q]);
    let p = DoubleDouble::quick_mult(DoubleDouble::quick_mult(z, r), pq);
    let mut u = DoubleDouble::add(r, p);
    if PI {
        u = DoubleDouble::quick_mult(u, INV_PI);
    }

    let o = offset::<PI>(y_neg, quadrant);
    let tk = table::<PI>(k);
    let th = f64::from_bits(tk.hi.to_bits() ^ sbit);
    let tl = f64::from_bits(tk.lo.to_bits() ^ sbit);
    let sh = o.hi + th;
    let sl = ((o.hi - sh) + th) + (o.lo + tl);
    let hi = sh + u.hi;
    let lo = (((sh - hi) + u.hi) + sl) + u.lo;
    let a = Reduced {
        n,
        d,
        quadrant,
        y_neg: y_neg != 0,
    };
    (DoubleDouble::new(lo, hi), a)
}

/// The binary32 slow path of atan2f and atan2pif, for finite y and x, not
/// both zero, and |y| != |x| for `PI`: the double-double result, rounded to
/// binary32 when its error bound allows, else the exact last phase.
#[cold]
#[inline(never)]
pub(crate) fn atan2f_hard<const PI: bool>(y: f32, x: f32) -> f32 {
    if x == 0.0 || y == 0.0 {
        // sign(y) O: pi/2 (1/2) for x = 0, pi (1) for y = 0 and x < 0, and
        // binary64 pi/2 and pi round to binary32 as the exact values do
        let quadrant = if x == 0.0 { 1 } else { 2 };
        let o = offset::<PI>(y.is_sign_negative() as usize, quadrant);
        return o.hi as f32;
    }
    let (v, a) = atan2_dd::<PI>(y as f64, x as f64);
    const EPS: f64 = f64::from_bits(0x39d0000000000000); // 2^-98, see atan2_accurate
    if let Some(r) = round_f32(v.hi, v.lo, v.hi.abs() * EPS) {
        return r;
    }
    // here n > 0: n = 0 gives the offset exactly, a binary64 number at
    // least 2^-30 away from any binary32 midpoint
    atan2_mp_f32(a.n, a.d, a.quadrant, a.y_neg, PI)
}

/// hi + lo rounded to the nearest binary32 number when every value within
/// err of it rounds the same way: hi + lo then lies on the same side of the
/// one midpoint m next to it, |hi + lo - m| > err. |lo| <= ulp(hi), and
/// err is far below the binary32 ulp.
fn round_f32(hi: f64, lo: f64, err: f64) -> Option<f32> {
    let r = hi as f32;
    let rd = r as f64;
    // which side of rd the value lies on
    let dir = if hi != rd { hi - rd } else { lo };
    if dir == 0.0 {
        // exactly r
        return Some(r);
    }
    // the neighbour of r on that side (r = 0 when |hi| < 2^-150)
    let nb = if r == 0.0 {
        f32::from_bits(1 | ((dir.to_bits() >> 32) as u32 & 0x8000_0000))
    } else if (dir > 0.0) == (r > 0.0) {
        f32::from_bits(r.to_bits() + 1)
    } else {
        f32::from_bits(r.to_bits() - 1)
    };
    // their midpoint, exact; hi lies between rd and m (or on m, for a tie),
    // and hi - m is exact (Sterbenz) unless r = 0 and |hi| < 2^-151, where
    // only its sign and a rough size matter
    let m = (rd + nb as f64) * 0.5;
    let s = (hi - m) + lo;
    if s.abs() <= 2.0 * err {
        return None;
    }
    Some(if (s > 0.0) == (rd > m) { r } else { nb })
}

/// Zeros, infinities, NaN, subnormals, |x| or |y| outside 2^-900..2^991,
/// and n/d < 2^-60.
#[cold]
#[inline(never)]
fn atan2_special<const PI: bool>(y: f64, x: f64) -> f64 {
    const ABS: u64 = 0x7fff_ffff_ffff_ffff;
    const INF: u64 = 0x7ff0_0000_0000_0000;
    if x.is_nan() || y.is_nan() {
        return x + y;
    }
    let ux = x.to_bits();
    let uy = y.to_bits();
    let ax = ux & ABS;
    let ay = uy & ABS;
    let x_neg = (ux >> 63) as usize;
    let y_neg = (uy >> 63) as usize;
    let swap = ay > ax;
    let quadrant = swap as usize | x_neg << 1;
    let with_sign = |v: f64| f64::from_bits(v.to_bits() | (uy & !ABS));
    let half = offset::<PI>(0, 1).hi; // pi/2, or 1/2
    let full = offset::<PI>(0, 2).hi; // pi, or 1

    if ay == 0 {
        // atan2(+-0, x) is +-0 for x > 0 or x = +0, +-pi otherwise
        return with_sign(if x_neg != 0 { full } else { 0.0 });
    }
    if ax == 0 {
        return with_sign(half);
    }
    if ax == INF || ay == INF {
        let v = if ax != INF {
            half
        } else if ay == INF {
            // pi/4 and 3pi/4 (1/4, 3/4)
            let quarter = if PI {
                0.25
            } else {
                f64::from_bits(0x3fe921fb54442d18)
            };
            if x_neg != 0 {
                if PI {
                    0.75
                } else {
                    f64::from_bits(0x4002d97c7f3321d2)
                }
            } else {
                quarter
            }
        } else if x_neg != 0 {
            full
        } else {
            0.0
        };
        return with_sign(v);
    }

    let nb = if swap { ax } else { ay };
    let db = if swap { ay } else { ax };
    let n = f64::from_bits(nb);
    let d = f64::from_bits(db);
    if (db >> 52) - (nb >> 52) <= 60 {
        // Out of range only by magnitude (n is subnormal only if d is tiny
        // too): scale both by the same power of two, exactly. The scaled
        // inputs fall in the fast path's range, or here again with
        // n/d < 2^-60.
        let s = if db >> 52 < 123 {
            f64::from_bits(0x6570_0000_0000_0000) // 2^600
        } else {
            f64::from_bits(0x1a70_0000_0000_0000) // 2^-600
        };
        return atan2_fast::<GenericExpfBackend, PI>(y * s, x * s, &GenericExpfBackend {});
    }

    // n/d < 2^-59 (2^-60 n's exponent field lower, subnormal n included):
    // atan(q) = q (1 - q^2/3 + ...) with q^2/3 < 2^-119.
    let q = n / d;
    if quadrant != 0 {
        // sign(y) (O +- atan(q)) with atan(q) < 2^-59: O's low part is
        // 0.2757 ulp(O) for pi/2 and pi, so O.lo +- q rounds O.hi + O.lo +- q
        // the same way as the exact value. For atan2pi O is 1/2 or 1 and
        // |q/pi| < 2^-60 is below a quarter ulp on either side: the result
        // is O.
        let o = offset::<PI>(y_neg, quadrant);
        if PI {
            return o.hi;
        }
        let sbit = (swap as u64 ^ x_neg as u64 ^ y_neg as u64) << 63;
        return o.hi + (o.lo + f64::from_bits(q.to_bits() | sbit));
    }
    if !PI {
        return with_sign(atan2_tiny(n, d, q));
    }
    // atan(q)/pi for x > 0, in double-double while q >= 2^-960; atan2_mp
    // for the rest.
    if q >= f64::from_bits(0x03f0_0000_0000_0000) {
        // Scale d to [1, 2): d is normal here, and n to at least 2^-960,
        // exactly. Then n - q d is exact and normal (also with Dekker's
        // product, whose splits stay in range).
        let e = (db >> 52) as i64 - 1023;
        let pow2 = |k: i64| f64::from_bits(((k + 1023) as u64) << 52);
        let (s1, s2) = (pow2(-e / 2), pow2(e / 2 - e));
        let (n, d) = (n * s1 * s2, d * s1 * s2);
        let p = DoubleDouble::from_exact_mult(q, d);
        let ql = ((n - p.hi) - p.lo) / d;
        let u = DoubleDouble::quick_mult(DoubleDouble::new(ql, q), INV_PI);
        // 2^-103 for q, 2^-104 for the product, 2^-119 for atan(q) - q
        const EPS: f64 = f64::from_bits(0x39d0000000000000); // 2^-98
        let err = u.hi * EPS;
        let ub = u.hi + (u.lo + err);
        let lb = u.hi + (u.lo - err);
        if ub == lb {
            return with_sign(lb);
        }
    }
    atan2_mp(n, d, 0, y_neg != 0, true)
}

/// atan(n/d) for 0 < n/d < 2^-59, given q = RN(n/d).
///
/// atan(q) - q is below q^3/3 < 2^-118 q, and n/d is never that close to a
/// rounding boundary without being on it: for a boundary m, |n/d - m| is a
/// nonzero multiple of 2^min(e_n, e_m + e_d) / d, at least 2^-108 q. On a
/// boundary, which only subnormal results allow (a normal midpoint has 54
/// significant bits, so m d cannot equal n), atan(n/d) < n/d rounds down.
fn atan2_tiny(n: f64, d: f64, q: f64) -> f64 {
    // (2^-1022 itself can be the rounded midpoint just below it)
    if q > f64::MIN_POSITIVE {
        return q;
    }
    // Is n/d = j 2^-1075 with j odd?
    let split = |v: f64| {
        let b = v.to_bits();
        let e = (b >> 52) as i64;
        let m = b & ((1u64 << 52) - 1);
        if e == 0 {
            (m, -1074)
        } else {
            (m | (1u64 << 52), e - 1075)
        }
    };
    let (mn, en) = split(n);
    let (md, ed) = split(d);
    // j = mn 2^s / md
    let s = en + 1075 - ed;
    let j = if (0..=74).contains(&s) {
        let a = (mn as u128) << s;
        if a % md as u128 != 0 {
            return q;
        }
        a / md as u128
    } else if (-63..0).contains(&s) {
        let m = (md as u128) << -s;
        if mn as u128 % m != 0 {
            return q;
        }
        mn as u128 / m
    } else {
        return q;
    };
    if j & 1 == 0 {
        return q;
    }
    f64::from_bits((j >> 1) as u64)
}
