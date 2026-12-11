"""Check the pow reduction bounds with exact arithmetic.

Run with python3 notes/pow_bounds.py. The certificate covers the table fields
and reduction domain, and the approximation error of the real dyadic exp
polynomial before its floating-point evaluation.
"""

from fractions import Fraction
from math import comb, factorial
import math
from pathlib import Path
import re
import struct


ROOT = Path(__file__).resolve().parents[1]
TABLES = (ROOT / "src/pow_tables.rs").read_text()
POW = (ROOT / "src/pow_exec.rs").read_text()


def field_values(source, declaration):
    chunk = source.split(declaration, 1)[1].split("];", 1)[0]
    return [int(field, 16) for field in re.findall(r"0x[0-9a-f_]+", chunk)]


def f64(bits):
    return Fraction(struct.unpack(">d", bits.to_bytes(8, "big"))[0])


def verify_log_reduction():
    reciprocals = field_values(TABLES, "static POW_INVERSE:")
    assert len(reciprocals) == 182
    split = 0x16A09E667F3BCD
    for shift, first, last in ((0, 1 << 52, split - 1), (1, split, (1 << 53) - 1)):
        bucket_bits = 44 + shift
        first_bucket = first >> bucket_bits
        last_bucket = last >> bucket_bits
        assert 181 <= first_bucket <= last_bucket <= 362
        for bucket in range(first_bucket, last_bucket + 1):
            bits = reciprocals[bucket - 181]
            r = ((bits - 0x3FE0000000000000) >> 44) + 256 - 256 * shift
            assert f64(bits) == Fraction(r, 1 << (9 - shift))
            lower = max(first, bucket << bucket_bits)
            upper = min(last, ((bucket + 1) << bucket_bits) - 1)
            assert 0 < r * lower <= r * upper < 1 << 63

            # The integer residual is affine in the significand M. Its
            # spacing is divisible by the largest common power of two.
            residual = max(abs(r * m - (1 << 61)) for m in (lower, upper))
            spacing = r & -r
            assert residual.bit_length() <= 53 + spacing.bit_length() - 1
            assert Fraction(residual, 1 << 61) <= Fraction(33, 8192)

    # The high accumulation terms and their sum use the same exact grid.
    high_parts = field_values(TABLES, "static POW_LOG_INV:")[1::2]
    log2_high_match = re.search(
        r"const LOG2_DD: DoubleDouble = DoubleDouble::new\(\s*"
        r"f64::from_bits\(0x[0-9a-f]+\),\s*f64::from_bits\((0x[0-9a-f]+)\)",
        POW,
    )
    log2_high = f64(int(log2_high_match[1], 16))
    grid = 1 << 42
    assert (log2_high * grid).denominator == 1
    for bits in high_parts:
        high = f64(bits)
        assert (high * grid).denominator == 1
        assert grid * (1074 * log2_high + abs(high)) < 1 << 53


def verify_fast_exp_scale():
    source = POW.split("fn pow_exp_core(", 1)[1].split("fn round_scaled_dd(", 1)[0]

    def constant(text, name):
        match = re.search(rf"const {name}: f64 = f64::from_bits\((0x[0-9a-f]+)\)", text)
        return f64(int(match[1], 16))

    inv_log2 = constant(source, "INVLOG2")
    rho0 = constant(POW, "POW_EXP_RHO0")
    rho3 = constant(POW, "POW_EXP_RHO3")
    # RHO0 lies below log(2^-1075) and RHO3 above log(2^1024).
    ln2_lo, ln2_hi = log2_bounds()
    assert rho0 < -1075 * ln2_hi and rho3 > 1024 * ln2_hi
    lower = rho0 * inv_log2
    upper = rho3 * inv_log2
    # The product is under 2^23 in magnitude, so its binary64 rounding
    # moves it by at most 2^-30. k is that product rounded to the nearest
    # integer, so the exponent m = floor(k / 4096) stays in [-1075, 1024],
    # the range round_scaled_dd accepts.
    assert -(1 << 23) < lower < upper < 1 << 23
    eps = Fraction(1, 1 << 30)
    k_min = math.ceil(lower - eps - Fraction(1, 2))
    k_max = math.floor(upper + eps + Fraction(1, 2))
    assert k_min // 4096 >= -1075
    assert k_max // 4096 <= 1024
    # The rounding tests use the fast-path bounds 0x1.27p-64 and 0x1.57p-58,
    # derived for |r| <= 709.79, scaled by 1.05 for the wider domain.
    assert Fraction(745.14) / Fraction(709.79) < Fraction(105, 100)
    assert Fraction(0x137, 0x100) >= Fraction(0x127, 0x100) * Fraction(105, 100)
    assert Fraction(0x169, 0x100) >= Fraction(0x157, 0x100) * Fraction(105, 100)
    assert -rho0 < Fraction(745.14)


def verify_inverse_sqrt_interval():
    # Two rounded operations, sqrt(x) and division by x, give an initial
    # relative error bounded by delta. All nonzero intermediates are normal.
    # In particular r*x is near sqrt(x) even when x is subnormal.
    u = Fraction(1, 1 << 53)
    delta = 2 * u + u**2
    product = (1 + delta) ** 2
    residual = product - 1
    # rx + drx is exact by TwoProd. The two terms in h have absolute
    # bounds residual + u*product and u*product before rounding.
    terms_error = (residual + 2 * u * product) * u
    h_error = terms_error + u * (residual + terms_error)
    correction_error = (h_error + u * (residual + h_error)) / 2
    # The exact Newton iterate has relative error -(3+delta)/2*delta^2.
    # Convert this bound to units of the initial approximation r.
    newton_error = (3 + delta) * delta**2 / (2 * (1 - delta))
    correction = (residual + h_error) * (1 + u) / 2
    radius = 64 * u**2  # 2^-100
    assert correction_error + newton_error + u * (correction + radius) < radius


def verify_integer_pow_bounds():
    # quick_mul truncates its unnormalized product, which is at least
    # 2^126, by less than one unit. Expand squaring into repeated products
    # and use Bernoulli's inequality to bound the loss by n*2^-126.
    loss = Fraction(102, 1 << 126)
    assert loss / (1 - loss) * ((1 << 128) - 1) < 512
    assert 53 * 102 <= 85 * 64
    # For a non-power-of-two base, 3 is the smallest odd significand.
    assert 3**34 < 1 << 54 < 3**35
    assert 3**64 > 1 << 53


def log2_bounds():
    # log(2) = 2 * atanh(1/3). Bound the tail by a geometric series.
    terms = 64
    lower = 2 * sum(Fraction(1, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(terms))
    upper = lower + Fraction(9, 4 * (2 * terms + 1) * 3 ** (2 * terms + 1))
    # Round the enclosure outward onto a dyadic grid for the Taylor checks.
    grid = 1 << 160
    return Fraction(lower * grid // 1, grid), Fraction(-(-upper * grid // 1), grid)


def verify_exp_reduction(log2_lo, log2_hi):
    def constant(name):
        match = re.search(
            rf"const {name}: DyadicFloat128 = DyadicFloat128 \{{\s*"
            r"sign: DyadicSign::Pos,\s*exponent: (-?\d+),\s*mantissa: (0x[0-9a-f_]+)",
            POW,
        )
        return int(match[2].replace("_", ""), 16) * Fraction(2) ** int(match[1])

    inv_log2 = constant("LOG2_INV")
    log2 = constant("LOG2")
    for bound in (log2_lo, log2_hi):
        assert abs(inv_log2 - 4096 / bound) < Fraction(2) ** -52
        assert abs(log2 - bound) < Fraction(2) ** -128
    assert inv_log2 < 1 << 13

    # |x| < 2^10 in the reducer, so |k| < 2^23. A high-limb product
    # and its upper bound (high + 1)*|k| cross every power of two at
    # the same integer k. The discarded low limb cannot cause a carry.
    high, low = divmod(int(log2 * (1 << 128)), 1 << 64)
    assert low < 2 * high
    for bit in range(high.bit_length(), (high * ((1 << 23) - 1)).bit_length() + 1):
        power = 1 << bit
        assert (power + high - 1) // high == (power + high) // (high + 1)

    # Truncation costs less than 1 in k. The reciprocal constant and
    # 128-bit product contribute less than 2^-42 and 2^-103 there.
    # The split product and alignment cost less than 2^-115 in x.
    radius = Fraction(355, 1 << 21)
    assert log2_hi / 4096 * (1 + Fraction(2) ** -42 + Fraction(2) ** -103) + (
        Fraction(2) ** -115
    ) < radius
    return radius


def exp_taylor(x, degree):
    return sum(x**i / factorial(i) for i in range(degree + 1))


def verify_exp_tables(log2_lo, log2_hi):
    for j, steps in ((1, 64), (2, 4096)):
        mantissas = field_values(TABLES, f"static EXP_T{j}_2_DYADIC:")
        assert len(mantissas) == 64
        for i, mantissa in enumerate(mantissas):
            lo = Fraction(i, steps) * log2_lo
            hi = Fraction(i, steps) * log2_hi
            value = Fraction(mantissa, 1 << 127)
            assert 1 <= value < 2
            # hi < 1 makes the Taylor remainder less than twice the
            # first omitted term.
            assert value - Fraction(2) ** -128 < exp_taylor(lo, 43)
            assert exp_taylor(hi, 43) + 2 * hi**44 / factorial(44) < value + Fraction(2) ** -128


def verify_exp_polynomial(radius):
    source = re.split(r"(?:const|static) Q_2:", POW, maxsplit=1)[1].split("];", 1)[0]
    fields = re.findall(
        r"sign: DyadicSign::(Pos|Neg),\s*exponent: (-?\d+),\s*mantissa: (0x[0-9a-f_]+)",
        source,
    )
    coeffs = [
        (-1 if sign == "Neg" else 1)
        * int(mantissa.replace("_", ""), 16)
        * Fraction(2) ** int(exponent)
        for sign, exponent, mantissa in fields
    ]
    assert len(coeffs) == 8

    # Subtract a degree-11 Taylor polynomial. On each subinterval, the
    # Bernstein basis is nonnegative and sums to 1, so the largest
    # absolute Bernstein coefficient bounds the error polynomial.
    degree = 11
    error = [
        (coeffs[i] if i < len(coeffs) else 0) - Fraction(1, factorial(i))
        for i in range(degree + 1)
    ]
    width = 2 * radius / 16
    remainder = 2 * radius**12 / factorial(12)
    for segment in range(16):
        left = -radius + segment * width
        powers = [
            width**k
            * sum(error[m] * comb(m, k) * left ** (m - k) for m in range(k, degree + 1))
            for k in range(degree + 1)
        ]
        for i in range(degree + 1):
            bernstein = sum(powers[k] * Fraction(comb(i, k), comb(degree, k)) for k in range(i + 1))
            assert abs(bernstein) + remainder < Fraction(2) ** -122


def verify_no_fma_extras():
    """Extra errors of the no-FMA build, against the margin of the bounds.

    The fast-path bounds come from the CORE-MATH analysis with fused
    multiply-adds. exp_poly_1 and zl in pow_exp_core use f_fmla, which
    rounds the product too without FMA.
    """
    u = Fraction(1, 1 << 53)
    source = POW.split("fn exp_poly_1(", 1)[1].split("\n}\n", 1)[0]
    assert source.count("f_fmla(") == 3
    q = [f64(int(v, 16)) for v in re.findall(r"0x[0-9a-f]{16}", source)]
    assert len(q) == 5
    # |z| < 2^-12.905 < 1/7600
    z = Fraction(1, 7600)
    assert z**1000 > Fraction(2) ** -12905
    q1 = abs(q[3]) + abs(q[4]) * z
    q2 = abs(q[2]) + q1 * z
    # Each extra product rounding is multiplied by the remaining powers of
    # z, relative to exp(z) >= 1 - z.
    poly = u * (abs(q[4]) * z**4 + q1 * z**3 + q2 * z**2) / (1 - z)
    assert poly < Fraction(2) ** -79
    # zl: the product LOG2L k, |k| <= |r| 2^12/log(2) + 1, |r| <= 745.14,
    # rounded once more: an absolute error in z, relative in exp(z).
    source = POW.split("fn pow_exp_core(", 1)[1].split("fn round_scaled_dd(", 1)[0]
    assert "let zl = f_fmla(LOG2L, -k, r.lo);" in source
    log2l = f64(int(re.search(r"const LOG2L: f64 = f64::from_bits\((0x[0-9a-f]+)\)", source)[1], 16))
    zl = u * abs(log2l) * (Fraction(745.14) * 5910 + 1) * (1 + 2 * z)
    assert zl < Fraction(2) ** -97
    # Margins of the bounds used over the scaled CORE-MATH ones.
    for used, derived, scale in ((0x137, 0x127, -64), (0x169, 0x157, -58)):
        margin = Fraction(used - derived * Fraction(105, 100), 0x100) * Fraction(2) ** scale
        assert poly + zl < margin
    return poly


if __name__ == "__main__":
    verify_log_reduction()
    verify_fast_exp_scale()
    verify_inverse_sqrt_interval()
    verify_integer_pow_bounds()
    ln2 = log2_bounds()
    domain = verify_exp_reduction(*ln2)
    verify_exp_tables(*ln2)
    verify_exp_polynomial(domain)
    verify_no_fma_extras()
    print("Certified pow reductions, reciprocal-square-root interval, and integer-power bounds.")
