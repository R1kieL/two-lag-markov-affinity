"""Entropy bounds for a balanced two-valued stationary signal.

r and s are normalized correlations at h and 2h. A valid simultaneous
error rectangle is optional. The rate output is in k_B per physical time.
"""

from argparse import ArgumentParser
from fractions import Fraction as Rat

from mpmath import iv


def _enclose(x):
    return iv.mpf(x.numerator) / x.denominator


def _display(k, digits):
    m = 10**digits
    return f"{k//m}.{k%m:0{digits}d}"


def _proved_tick(test, digits):
    """Search over exact decimal grid points, always keeping a proved lower end."""
    denominator = 10**digits
    lo, hi = 0, denominator
    while test(_enclose(Rat(hi, denominator))):
        lo, hi = hi, 2*hi
    while hi-lo > 1:
        mid = (hi+lo)//2
        if test(_enclose(Rat(mid, denominator))):
            lo = mid
        else:
            hi = mid
    return lo


def binary_bounds(r, s, *, lag=1, r_error=0, s_error=0, digits=12):
    """Return conservative decimal strings for a positive gap and balanced signs."""
    r, s, lag, dr, ds = (Rat(str(v)) for v in (r, s, lag, r_error, s_error))
    if lag <= 0 or dr < 0 or ds < 0:
        raise ValueError("Lag must be positive and errors nonnegative.")
    if not isinstance(digits, int) or not 1 <= digits <= 40:
        raise ValueError("Use 1 to 40 decimal places.")
    r0 = max(Rat(0), abs(r)-dr)
    if r0 >= 1 or s-ds >= 1 or s+ds <= 2*r0-1:
        raise ValueError("The inputs violate a necessary binary feasibility condition.")
    d = r0**2-(s+ds)
    if d <= 0:
        return {name: _display(0, digits) for name in ("one_step", "continuous", "rate")}
    previous = iv.dps
    try:
        iv.dps = 90
        y = iv.sqrt(_enclose(d))
        # Form A-y via (A^2-d)/(A+y) to protect data near the flip boundary.
        floor = iv.mpf(0)
        for a in (1-r0, 1+r0):
            floor += y*iv.log((_enclose(a)+y)**2/_enclose(a*a-d))/2
        b = _enclose(2/(1-r0**2))
        # Smaller root of (1-8t)^2 = 3t(b+t)/2, rationalized.
        coeff = 16+3*b/2
        tau = 2/(coeff+iv.sqrt(coeff**2-250))
        slope = (b+tau)*_enclose(d)
        correction = _enclose(d)/(2*(4+8/y)**2)

        def below(x):
            return x < slope or x < floor+correction*iv.exp(-x/2)

        values = dict(one_step=_proved_tick(lambda x: x < floor, digits),
                      continuous=_proved_tick(below, digits),
                      rate=_proved_tick(lambda x: below(x*_enclose(lag)), digits))
        return {key: _display(value, digits) for key, value in values.items()}
    finally:
        iv.dps = previous


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("r")
    parser.add_argument("s")
    parser.add_argument("--lag", default="1")
    parser.add_argument("--r-error", default="0")
    parser.add_argument("--s-error", default="0")
    parser.add_argument("--digits", type=int, default=12)
    args = parser.parse_args()
    try:
        estimates = binary_bounds(**vars(args))
    except (ArithmeticError, ValueError) as error:
        parser.error(str(error))
    print("Balanced signs, even microscopic states, exact data or valid joint error bounds.")
    print("Discrete-time floor per observation:", estimates["one_step"])
    print("Continuous-time floor per interval:", estimates["continuous"])
    print("Continuous-time rate floor:", estimates["rate"])
    print("Entropy in k_B. A zero result is inconclusive.")
