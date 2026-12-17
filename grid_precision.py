"""Evaluate the arithmetic minimum or the shrinking two-lag schedule.

With --ratio sqrt2 the ratio is the exact irrational. Decimal and fraction
inputs denote exact rationals. The default result is the arithmetic
parameter B. Use --two-lag for an entropy bound with target centers.
"""
from argparse import ArgumentParser
from fractions import Fraction

from mpmath import iv


def denominators(ratio, limit):
    """Denominators of convergents through limit, with no duplicate 1."""
    a, b = ratio.numerator, ratio.denominator
    prev, cur = 1, 0
    while b:
        quotient, rem = divmod(a, b)
        prev, cur = cur, quotient*cur+prev
        if cur > limit:
            return
        if cur > prev:
            yield cur
        a, b = b, rem


def contribution(m, distance, log_precision):
    """distance is the distance from m*ratio to the nearest integer."""
    if not distance:
        return iv.mpf(m)
    x = iv.mpf(distance.numerator)/distance.denominator
    raw = log_precision+iv.log(iv.sin(iv.pi*x))
    return m+(raw+abs(raw))/2


def arithmetic_minimum(ratio, digits, exhaustive=False):
    """Return an interval, possible minimizers and number of candidates."""
    if not isinstance(digits, int) or digits < 1:
        raise ValueError("Use a positive integer number of decimal places.")
    old_dps = iv.dps
    try:
        iv.dps = max(60, len(str(digits))+35)
        t = iv.mpf(digits)*iv.log(10)
        if ratio == "sqrt2":
            # For sqrt(2) the first harmonic wins for every tolerance.
            raw = t+iv.log(-iv.sin(iv.pi*iv.sqrt(2)))
            return 1+(raw+abs(raw))/2, [1], 1
        x = Fraction(ratio)
        if x <= 0:
            raise ValueError("The ratio must be positive.")
        # T=digits*log(10) < 3*digits. The exact denominator gives zero sine.
        limit = min(1+3*digits, x.denominator)
        choices = range(1, limit+1) if exhaustive else denominators(x, limit)
        values = []
        for m in choices:
            f = (m*x) % 1
            val = contribution(m, min(f, 1-f), t)
            values.append((m, val))
        lo = min(v.a for _, v in values)
        hi = min(v.b for _, v in values)
        return iv.mpf([lo, hi]), [m for m, v in values if v.a <= hi], len(values)
    finally:
        iv.dps = old_dps


def two_lag(digits):
    """Step and rigorous endpoint lower bound at k=1 for errors <= 10^-digits.

    The bound assumes the two reported centers are the target correlations.
    The step is exactly the cube root of three times the error, not its
    printed rounding. See binary_bound.py for other observed centers.
    """
    if not isinstance(digits, int) or digits < 1:
        raise ValueError("Use a positive integer number of decimal places.")
    old_dps = iv.dps
    try:
        iv.dps = digits+40
        eps = iv.mpf(10)**(-digits)
        h = iv.exp(iv.log(3*eps)/3)
        r = iv.exp(-h)*iv.cos(h)
        s = iv.exp(-2*h)*iv.cos(2*h)
        if not (r > eps and 1-r > eps and (r-eps)**2 > s+eps):
            return h, iv.mpf(0)
        z = iv.sqrt((r-eps)**2-s-eps)/(1-r+eps)
        return h, (1-r-eps)*z*iv.log((1+z)/(1-z))/(2*h)
    finally:
        iv.dps = old_dps


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=int, default=637, help="Error tolerance is 10^(-digits)")
    parser.add_argument("--ratio", default="sqrt2", help="sqrt2, an exact decimal, or a positive fraction")
    parser.add_argument("--two-lag", action="store_true",
                        help="Instead evaluate the shrinking two-lag schedule at k=1")
    args = parser.parse_args()
    if args.two_lag:
        step, bound = two_lag(args.digits)
        print("At k=1, target centers at the exact step and twice that step.")
        print("Step, rounded", iv.nstr(step, 14))
        # Conservative six-place output using exact ticks.
        lo, hi = 0, 1
        while iv.mpf(hi)/10**6 < bound:
            lo, hi = hi, 2*hi
        while lo+1 < hi:
            mid = (lo+hi)//2
            if iv.mpf(mid)/10**6 < bound:
                lo = mid
            else:
                hi = mid
        print(f"Entropy rate lower bound {lo//10**6}.{lo%10**6:06d} per decay time")
        return
    result, choices, count = arithmetic_minimum(args.ratio, args.digits)
    print(f"Offset ratio {args.ratio}, tolerance 10^(-{args.digits})")
    print("Arithmetic minimum B, rounded", iv.nstr(result, 14))
    print("Candidate minimizing harmonics", choices)
    print("Harmonics checked", count)
    print("This is an asymptotic scale parameter, not an entropy estimate.")


if __name__ == "__main__":
    main()
