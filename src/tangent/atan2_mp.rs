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

//! Last resort of atan2 and atan2pi: the angle in fixed point with 64-bit
//! limbs, inside a Ziv loop that doubles the precision until the result
//! provably rounds one way.
//!
//! The loop ends: for rational y/x != 0, atan(y/x) is transcendental
//! (Lindemann), and so are pi/2 +- atan(y/x) and pi +- atan(y/x). For
//! atan2pi, atan(y/x)/pi is rational only when y/x is 0 or +-1 (the rational
//! values of tan at rational multiples of pi are 0 and +-1), and the callers
//! handle |y| = |x| exactly before getting here. So the exact result is never
//! a rounding boundary, and some precision decides it.
//!
//! Only reached when the double-double path cannot decide the rounding, so
//! simplicity matters more than speed here.

/// The most limbs any level uses.
const MAXL: usize = 48;

/// Unsigned fixed-point number: the value is the integer formed by the first
/// `n` limbs (little-endian) divided by 2^F, F = 64 (n - 1). The top limb is
/// the integer part.
type Fx = [u64; MAXL];

/// Fixed-point arithmetic at `n` limbs. Every operation truncates, so each
/// one is off by less than one unit of 2^-F (an "ulp" below).
struct Ctx {
    n: usize,
    /// Round to binary32 instead of binary64.
    single: bool,
}

impl Ctx {
    /// Number of fraction bits.
    fn frac_bits(&self) -> i64 {
        64 * (self.n as i64 - 1)
    }

    fn int(&self, v: u64) -> Fx {
        let mut r = [0; MAXL];
        r[self.n - 1] = v;
        r
    }

    fn is_zero(&self, a: &Fx) -> bool {
        a[..self.n].iter().all(|&v| v == 0)
    }

    fn add(&self, a: &Fx, b: &Fx) -> Fx {
        let mut r = [0; MAXL];
        let mut carry = 0u64;
        for i in 0..self.n {
            let (s1, c1) = a[i].overflowing_add(b[i]);
            let (s2, c2) = s1.overflowing_add(carry);
            r[i] = s2;
            carry = (c1 | c2) as u64;
        }
        r
    }

    /// a - b for a >= b.
    fn sub(&self, a: &Fx, b: &Fx) -> Fx {
        let mut r = [0; MAXL];
        let mut borrow = 0u64;
        for i in 0..self.n {
            let (d1, b1) = a[i].overflowing_sub(b[i]);
            let (d2, b2) = d1.overflowing_sub(borrow);
            r[i] = d2;
            borrow = (b1 | b2) as u64;
        }
        r
    }

    fn less(&self, a: &Fx, b: &Fx) -> bool {
        for i in (0..self.n).rev() {
            if a[i] != b[i] {
                return a[i] < b[i];
            }
        }
        false
    }

    /// floor(a * b / 2^F); the product must stay below 2^64.
    fn mul(&self, a: &Fx, b: &Fx) -> Fx {
        let n = self.n;
        let mut t = [0u64; 2 * MAXL];
        for i in 0..n {
            if a[i] == 0 {
                continue;
            }
            let mut carry = 0u128;
            for j in 0..n {
                let v = a[i] as u128 * b[j] as u128 + t[i + j] as u128 + carry;
                t[i + j] = v as u64;
                carry = v >> 64;
            }
            t[i + n] = carry as u64;
        }
        let mut r = [0; MAXL];
        r[..n].copy_from_slice(&t[n - 1..2 * n - 1]);
        r
    }

    fn mul_small(&self, a: &Fx, m: u64) -> Fx {
        let mut r = [0; MAXL];
        let mut carry = 0u128;
        for i in 0..self.n {
            let v = a[i] as u128 * m as u128 + carry;
            r[i] = v as u64;
            carry = v >> 64;
        }
        r
    }

    /// floor(a / m).
    fn div_small(&self, a: &Fx, m: u64) -> Fx {
        let mut r = [0; MAXL];
        let mut rem = 0u128;
        for i in (0..self.n).rev() {
            let cur = (rem << 64) | a[i] as u128;
            r[i] = (cur / m as u128) as u64;
            rem = cur % m as u128;
        }
        r
    }

    /// floor(a / 2^s).
    fn shr(&self, a: &Fx, s: u64) -> Fx {
        let mut r = [0; MAXL];
        let (w, b) = ((s / 64) as usize, (s % 64) as u32);
        if w >= self.n {
            return r;
        }
        for i in 0..self.n - w {
            let mut v = a[i + w] >> b;
            if b != 0 && i + w + 1 < self.n {
                v |= a[i + w + 1] << (64 - b);
            }
            r[i] = v;
        }
        r
    }

    /// floor(num / den * 2^F), for den < 2^127 and num / den < 2^64.
    fn frac_div(&self, num: u128, den: u128) -> Fx {
        let mut r = [0; MAXL];
        r[self.n - 1] = (num / den) as u64;
        let mut rem = num % den;
        for i in (0..self.n - 1).rev() {
            let mut limb = 0u64;
            for _ in 0..64 {
                rem <<= 1;
                let bit = rem >= den;
                if bit {
                    rem -= den;
                }
                limb = (limb << 1) | bit as u64;
            }
            r[i] = limb;
        }
        r
    }

    /// The fixed-point value of 0 <= v < 2^64, truncated.
    fn fx_of_f64(&self, v: f64) -> Fx {
        let b = v.to_bits();
        let m = (b & ((1u64 << 52) - 1)) | (1u64 << 52);
        // v = m * 2^e, so v * 2^F = m * 2^(e + F)
        let e = (b >> 52) as i64 - 1075 + self.frac_bits();
        let mut r = [0; MAXL];
        if e >= 0 {
            let (w, s) = ((e / 64) as usize, (e % 64) as u32);
            r[w] = m << s;
            if s != 0 && w + 1 < self.n {
                r[w + 1] = m >> (64 - s);
            }
        } else if e > -64 {
            r[0] = m >> (-e);
        }
        r
    }

    /// atan(q) for 0 <= q <= 1/6 by its Taylor series. Returns the value and
    /// the error in ulps, not counting the error of q (atan' <= 1 passes it
    /// on unchanged).
    ///
    /// q2 is off by < 1 and t_j = t_(j-1) q2 by < e_(j-1) q2 + t_(j-1) + 1,
    /// so e_j < 2.1; each term t_j / (2j+1) is off by < 2.1, and once t_j
    /// truncates to 0 the rest of the series is below 3 ulps.
    fn atan_series(&self, q: &Fx) -> (Fx, u64) {
        let q2 = self.mul(q, q);
        let mut pos = *q;
        let mut neg = [0; MAXL];
        let mut t = *q;
        let mut j = 1u64;
        loop {
            t = self.mul(&t, &q2);
            if self.is_zero(&t) {
                break;
            }
            let term = self.div_small(&t, 2 * j + 1);
            if j & 1 == 1 {
                neg = self.add(&neg, &term);
            } else {
                pos = self.add(&pos, &term);
            }
            j += 1;
        }
        (self.sub(&pos, &neg), 3 * j + 3)
    }

    /// atan(1/m) for 2 <= m < 2^31, by the Taylor series of atan in 1/m: all
    /// steps are divisions by small integers. t_j = t_(j-1) / m^2 is off by
    /// < e_(j-1) / 4 + 1 < 1.4, each term by < 2.4.
    fn atan_inv(&self, m: u64) -> (Fx, u64) {
        let m2 = m * m;
        let mut t = self.div_small(&self.int(1), m);
        let mut pos = [0; MAXL];
        let mut neg = [0; MAXL];
        let mut j = 0u64;
        while !self.is_zero(&t) {
            let term = self.div_small(&t, 2 * j + 1);
            if j & 1 == 1 {
                neg = self.add(&neg, &term);
            } else {
                pos = self.add(&pos, &term);
            }
            t = self.div_small(&t, m2);
            j += 1;
        }
        (self.sub(&pos, &neg), 3 * j + 3)
    }

    /// pi / 4 = 4 atan(1/5) - atan(1/239) (Machin).
    fn pi_over_4(&self) -> (Fx, u64) {
        let (a, ea) = self.atan_inv(5);
        let (b, eb) = self.atan_inv(239);
        (self.sub(&self.mul_small(&a, 4), &b), 4 * ea + eb)
    }

    /// 1/a for 2 <= a < 4 with error ea (ulps), by Newton's iteration
    /// x <- x (2 - a x) from the double-precision guess. Each step squares
    /// the relative error and adds < 3 ulps of rounding, so after the last
    /// step the error is < 4 ulps plus ea / a^2 < ea / 4 from the error of a.
    fn recip(&self, a: &Fx, ea: u64, guess: f64) -> (Fx, u64) {
        let mut x = self.fx_of_f64(guess);
        let two = self.int(2);
        // 53 good bits at first, doubled by each step.
        let mut bits = 50i64;
        while bits < self.frac_bits() + 8 {
            let ax = self.mul(a, &x);
            x = self.mul(&x, &self.sub(&two, &ax));
            bits *= 2;
        }
        (x, 4 + ea / 4 + 1)
    }

    /// Bit length of a, 0 for zero.
    fn bit_len(&self, a: &Fx) -> i64 {
        for i in (0..self.n).rev() {
            if a[i] != 0 {
                return 64 * i as i64 + 64 - a[i].leading_zeros() as i64;
            }
        }
        0
    }

    fn bit(&self, a: &Fx, pos: i64) -> u64 {
        if pos < 0 {
            return 0;
        }
        (a[(pos / 64) as usize] >> (pos % 64)) & 1
    }

    fn any_below(&self, a: &Fx, pos: i64) -> bool {
        if pos <= 0 {
            return false;
        }
        let w = (pos / 64) as usize;
        if a[..w].iter().any(|&v| v != 0) {
            return true;
        }
        let b = pos % 64;
        b != 0 && a[w] & ((1u64 << b) - 1) != 0
    }

    /// a * 2^(e - F) rounded to nearest-even binary64, with gradual
    /// underflow. The value must be below 2^1024.
    fn to_f64(&self, a: &Fx, e: i64) -> f64 {
        let bl = self.bit_len(a);
        if bl == 0 {
            return 0.0;
        }
        let scale = e - self.frac_bits();
        // lowest kept bit of a: 53 (24) bits for normal results, down to
        // 2^-1074 (2^-149) for subnormal ones
        let (prec, emin) = if self.single { (24, -126) } else { (53, -1022) };
        let lsb = if bl - 1 + scale >= emin {
            bl - prec
        } else {
            emin - (prec - 1) - scale
        };
        let mut mant = 0u64;
        for p in (lsb.max(0)..bl).rev() {
            mant = (mant << 1) | self.bit(a, p);
        }
        if lsb < 0 {
            mant <<= -lsb;
        } else if self.bit(a, lsb - 1) == 1 && (mant & 1 == 1 || self.any_below(a, lsb - 1)) {
            mant += 1;
        }
        // mant * 2^(lsb + scale) is a binary64 (binary32) number: scale in two steps so
        // that neither step leaves the normal range before the last, exact,
        // one.
        let exp2 = lsb + scale;
        let pow2 = |k: i64| f64::from_bits(((k + 1023) as u64) << 52);
        mant as f64 * pow2(exp2 + 600) * pow2(-600)
    }

    /// Rounds v * 2^(e - F), known to within err ulps, when the whole
    /// interval rounds to one binary64 (binary32) number.
    fn round(&self, v: &Fx, e: i64, err: u64, neg: bool) -> Option<f64> {
        let mut ef = [0; MAXL];
        ef[0] = err;
        if self.less(v, &ef) {
            return None;
        }
        let lo = self.to_f64(&self.sub(v, &ef), e);
        let hi = self.to_f64(&self.add(v, &ef), e);
        if lo != hi {
            return None;
        }
        Some(if neg { -lo } else { lo })
    }
}

/// Integer significand and exponent: v = m * 2^e with m < 2^53.
fn decompose(v: f64) -> (u64, i64) {
    let b = v.to_bits();
    let e = (b >> 52) as i64;
    let m = b & ((1u64 << 52) - 1);
    if e == 0 {
        (m, -1074)
    } else {
        (m | (1u64 << 52), e - 1075)
    }
}

/// One evaluation at `n` limbs; None when the error bound straddles a
/// rounding boundary.
///
/// The result is sign(y) (O + s atan(num/den)), with 0 < num <= den finite,
/// and O, s chosen by `quadrant`, bit 0 set when |y| > |x| (the arguments were
/// swapped, O = pi/2) and bit 1 when x < 0 (O = pi): (0, +), (pi/2, -),
/// (pi, -), (pi/2, +). For `pi` the result is divided by pi.
#[allow(clippy::too_many_arguments)]
fn eval(
    n: usize,
    num: f64,
    den: f64,
    quadrant: usize,
    y_neg: bool,
    pi: bool,
    force: bool,
    single: bool,
) -> Option<f64> {
    let c = Ctx { n, single };
    let (mn, an) = decompose(num);
    let (md, ad) = decompose(den);
    let bn = 64 - mn.leading_zeros() as i64;
    let bd = 64 - md.leading_zeros() as i64;
    // 2^(delta - 1) < num / den < 2^(delta + 1)
    let delta = (bn + an) - (bd + ad);

    let mut pi4: Option<(Fx, u64)> = None;
    let mut get_pi4 = |c: &Ctx| *pi4.get_or_insert_with(|| c.pi_over_4());

    // theta = atan(num / den) = v * 2^(e - F), known to within err ulps.
    let (v, e, err) = if delta >= -8 {
        // num / den > 2^-9: exact integers N / D = num / den with
        // N, D < 2^62 (den <= 2^9 num * 2^53 / 2^53 after the shift).
        let sh = an - ad;
        let (mut nn, mut dd) = if sh >= 0 {
            ((mn as u128) << sh, md as u128)
        } else {
            (mn as u128, (md as u128) << -sh)
        };
        // atan(q) = pi/4 - atan((1 - q) / (1 + q)) brings q below 1/3.
        let quarter = 2 * nn > dd;
        if quarter {
            (nn, dd) = (dd - nn, dd + nn);
        }
        let (t, et) = match dd.checked_div(nn) {
            None => (c.int(0), 0),
            Some(m) if m < 1 << 20 => {
                // atan(q) = atan(1/m) - atan((1 - m q) / (m + q)), with
                // 0 <= (1 - m q) / (m + q) < 1/(m (m + 1)) <= 1/6 as
                // m = floor(1/q) >= 2.
                let n2 = dd - m * nn;
                let d2 = m * dd + nn;
                let (a, ea) = c.atan_inv(m as u64);
                let (b, eb) = c.atan_series(&c.frac_div(n2, d2));
                (c.sub(&a, &b), ea + eb + 1)
            }
            Some(_) => {
                let (b, eb) = c.atan_series(&c.frac_div(nn, dd));
                (b, eb + 1)
            }
        };
        if quarter {
            let (p4, ep) = get_pi4(&c);
            (c.sub(&p4, &t), 0, et + ep)
        } else {
            (t, 0, et)
        }
    } else {
        // num / den < 2^-8: atan(q) = q (1 - q^2/3 + q^4/5 - ...), with
        // q = qm * 2^delta, 1/2 < qm < 2.
        let qm = c.frac_div((mn << (53 - bn)) as u128, (md << (53 - bd)) as u128);
        let q2 = c.shr(&c.mul(&qm, &qm), (-2 * delta) as u64);
        let mut pos = c.int(1);
        let mut neg = [0; MAXL];
        let mut t = c.int(1);
        let mut j = 1u64;
        loop {
            t = c.mul(&t, &q2);
            if c.is_zero(&t) {
                break;
            }
            let term = c.div_small(&t, 2 * j + 1);
            if j & 1 == 1 {
                neg = c.add(&neg, &term);
            } else {
                pos = c.add(&pos, &term);
            }
            j += 1;
        }
        // the series is off by < 3 j + 3, qm by < 1
        let series = c.sub(&pos, &neg);
        (c.mul(&qm, &series), delta, 2 * (3 * j + 3) + 3)
    };

    // r = sign(y) (O + s theta) (/ pi) = rv * 2^(re - F)
    let (rv, re, rerr) = if quadrant == 0 {
        if pi {
            let (p4, ep) = get_pi4(&c);
            let (ip, eip) = c.recip(&c.mul_small(&p4, 4), 4 * ep, 1.0 / core::f64::consts::PI);
            // v < 2, 1/pi < 1/3
            (c.mul(&v, &ip), e, err.div_ceil(3) + 2 * eip + 1)
        } else {
            (v, e, err)
        }
    } else {
        // theta < pi/4 next to O >= pi/2: in plain fixed point
        let tf = if e < 0 { c.shr(&v, (-e) as u64) } else { v };
        let terr = (err >> (-e).min(63)) + 2;
        let add = quadrant == 3;
        let (o, oerr, t, terr) = if pi {
            let (p4, ep) = get_pi4(&c);
            let (ip, eip) = c.recip(&c.mul_small(&p4, 4), 4 * ep, 1.0 / core::f64::consts::PI);
            // O / pi is 1/2 or 1, exactly
            let o = if quadrant == 2 {
                c.int(1)
            } else {
                c.shr(&c.int(1), 1)
            };
            (o, 0, c.mul(&tf, &ip), terr.div_ceil(3) + eip + 1)
        } else {
            let (p4, ep) = get_pi4(&c);
            let k = if quadrant == 2 { 4 } else { 2 };
            (c.mul_small(&p4, k), k * ep, tf, terr)
        };
        let r = if add { c.add(&o, &t) } else { c.sub(&o, &t) };
        (r, 0, oerr + terr)
    };
    c.round(&rv, re, if force { 0 } else { rerr }, y_neg)
}

/// Correctly rounded sign(y) (O + s atan(num/den)) (/ pi for `pi`), see
/// [eval]. num and den are finite, 0 < num <= den, and num != den for `pi`.
#[cold]
#[inline(never)]
pub(crate) fn atan2_mp(num: f64, den: f64, quadrant: usize, y_neg: bool, pi: bool) -> f64 {
    ziv(num, den, quadrant, y_neg, pi, false)
}

/// [atan2_mp] rounded to binary32.
#[cold]
#[inline(never)]
pub(crate) fn atan2_mp_f32(num: f64, den: f64, quadrant: usize, y_neg: bool, pi: bool) -> f32 {
    // a binary32 number, exact in binary64
    ziv(num, den, quadrant, y_neg, pi, true) as f32
}

fn ziv(num: f64, den: f64, quadrant: usize, y_neg: bool, pi: bool, single: bool) -> f64 {
    for n in [6, 12, 24, MAXL] {
        if let Some(r) = eval(n, num, den, quadrant, y_neg, pi, false, single) {
            return r;
        }
    }
    // Past 3000 bits (never seen): round the computed value as it is.
    eval(MAXL, num, den, quadrant, y_neg, pi, true, single).unwrap_or(0.0)
}
