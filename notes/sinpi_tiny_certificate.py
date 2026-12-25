"""Certify the midpoint margin of the f64 sinpi fallback on [2^-54, 2^-42)."""

from fractions import Fraction
from math import ceil


def pow2(e):
    return Fraction(2) ** e


def atan_bounds(d):
    # The 48-term alternating sum is a lower bound and its next term
    # bounds the remainder.
    lower = sum(
        Fraction((-1) ** j, (2 * j + 1) * d ** (2 * j + 1))
        for j in range(48)
    )
    return lower, lower + Fraction(1, 97 * d ** 97)


def floor_sum(n, modulus, slope, intercept):
    """Sum floor((slope*i + intercept) / modulus) for 0 <= i < n."""
    total = 0
    while True:
        q, slope = divmod(slope, modulus)
        total += q * n * (n - 1) // 2
        q, intercept = divmod(intercept, modulus)
        total += q * n
        end = slope * n + intercept
        if end < modulus:
            return total
        n, intercept = divmod(end, modulus)
        slope, modulus = modulus, slope


def verify():
    # Machin's identity and exact rational arithmetic throughout.
    atan5_lo, atan5_hi = atan_bounds(5)
    atan239_lo, atan239_hi = atan_bounds(239)
    pi_lo = 16 * atan5_lo - 4 * atan239_hi
    pi_hi = 16 * atan5_hi - 4 * atan239_lo
    pi = Fraction(int(pi_lo * pow2(190)), 1 << 190)

    def lower_sin(x):
        return pi_lo * x - (pi_hi * x) ** 3 / 6

    split = int(pow2(54) / pi_hi)
    assert split == int(pow2(54) / pi_lo)
    modulus = 1 << 200
    midpoint = modulus // 2
    margin = pow2(-66)
    # See sinpi_kernel_bounds.py for the fixed-point error bound.
    # The magnitude of a normal result is at most 2^53 ULPs.
    assert pow2(-123) * pow2(53) < margin
    pad = pow2(-109)
    blocks = 0
    for e in range(-54, -42):
        # The q=1 and q=2 ranges overlap around the binade split to
        # cover any crossing caused by the cubic correction.
        x_step = pow2(e - 52)
        assert lower_sin(pow2(e)) > pow2(e + 1)
        assert pi_hi * pow2(e + 1) < pow2(e + 3)
        assert pi_hi * (split - 3) * x_step < pow2(e + 2)
        assert lower_sin((split + 3) * x_step) > pow2(e + 2)
        for q, start, end in [(1, 1 << 52, split + 3), (2, split - 2, 1 << 53)]:
            ulp = pow2(e + q - 52)
            max_x = pow2(e + 1)
            input_error = (
                (pi_hi - pi) * max_x
                + (pi_hi ** 3 - pi ** 3) * max_x ** 3 / 6
                + (pi_hi * max_x) ** 5 / 120
            ) / ulp
            assert input_error + Fraction((1 << 53) + 1, modulus) < pad

            # In ULP units, pi*x-(pi*x)^3/6 equals alpha*m-beta*m^3
            # for x=m*2^(e-52). Bound it by the tangent at each block
            # center and its exact cubic remainder.
            alpha = pi / pow2(q)
            beta = pi ** 3 * pow2(2 * e - 104 - q) / 6
            width = ceil(Fraction(end - start, 1 << max(5, e + 54)))
            for first in range(start, end, width):
                last = min(first + width, end)
                center = (first + last - 1) // 2
                radius = max(center - first, last - 1 - center)
                slope = int((alpha - 3 * beta * center ** 2) * modulus)
                intercept = int(2 * beta * center ** 3 * modulus)
                remainder = beta * (3 * center + radius) * radius ** 2
                lo = midpoint - ceil((margin + pad) * modulus)
                hi = midpoint + ceil((remainder + margin + pad) * modulus) + 1

                # Each difference of floor sums counts residues in [lo, hi).
                intercept = (first * slope + intercept) % modulus
                count = floor_sum(last - first, modulus, slope, intercept + modulus - lo)
                count -= floor_sum(last - first, modulus, slope, intercept + modulus - hi)
                assert count == 0, (e, q, first, last)
                blocks += 1
    print(f"Certified midpoint separation > 2^-66 ULP across {blocks:,} blocks")


if __name__ == "__main__":
    verify()
