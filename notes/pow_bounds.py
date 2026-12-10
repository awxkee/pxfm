"""Check the pow reduction bounds with exact arithmetic.

Run with python3 notes/pow_bounds.py. The certificate covers the table fields
and reduction domain, and the approximation error of the real dyadic exp
polynomial before its floating-point evaluation.
"""

from fractions import Fraction
from math import comb, factorial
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
    source = POW.split("fn pow_exp_1(", 1)[1].split("fn exp_dd_fast(", 1)[0]

    def constant(name):
        match = re.search(rf"const {name}: f64 = f64::from_bits\((0x[0-9a-f]+)\)", source)
        return f64(int(match[1], 16))

    inv_log2 = constant("INVLOG2")
    lower = constant("RHO1") * inv_log2
    upper = constant("RHO2") * inv_log2
    # The product is under 2^23 in magnitude. Rounding it and then
    # rounding to the nearest integer costs less than 1 in total.
    assert -(1 << 23) < lower < upper < 1 << 23
    assert 75 * 4096 <= lower - 1 + 1023 * 4096
    assert upper + 1 + 1023 * 4096 < 2048 * 4096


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
    source = POW.split("const Q_2:", 1)[1].split("];", 1)[0]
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


if __name__ == "__main__":
    verify_log_reduction()
    verify_fast_exp_scale()
    verify_inverse_sqrt_interval()
    verify_integer_pow_bounds()
    ln2 = log2_bounds()
    domain = verify_exp_reduction(*ln2)
    verify_exp_tables(*ln2)
    verify_exp_polynomial(domain)
    print("Certified pow reductions, reciprocal-square-root interval, and integer-power bounds.")
