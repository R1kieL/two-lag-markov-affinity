"""Conservative entropy-rate bound from two population correlations and a moment.

Example: python -B moment_bound.py 0.5 0.24 2 --order 4 --lag 1
Use decimal or rational strings. The third argument is an upper bound on
the absolute moment of a centered, unit-variance instantaneous probe.
"""

import argparse
from fractions import Fraction as Rational

from mpmath import iv, mp


def _interval(value):
    return iv.mpf(value.numerator)/value.denominator


def _mass(x, alpha, moment):
    """Enclose the solution from below, accepting only separated comparisons."""
    if x == 0 or moment == 1:
        return x
    low, high = Rational(0), x
    xx = _interval(x)
    yy = _interval(1-x)
    power = _interval(alpha-1)
    limit = _interval(moment)
    for _ in range(192):
        middle = (low+high)/2
        # A root exactly on the grid may give overlapping intervals.
        # In that case test the two quarter points before stopping.
        for trial in (middle, (middle+low)/2, (middle+high)/2):
            value = xx*(xx/_interval(trial))**power + yy*(yy/_interval(1-trial))**power
            if value > limit:
                low = trial
                break
            if value < limit:
                high = trial
                break
        else:
            break
        if high-low < low/2**128:
            break
    return low


def _floor_entropy(mass, multiplier, lag, digits):
    if not mass:
        return 0
    # Use 2*mass as an additional lower bound for very small arguments.
    p = _interval(mass)
    scale = multiplier*10**digits/_interval(lag)
    estimate = 2*p*scale
    if mass < 1-Rational(1, 10**65):
        root = iv.sqrt(p)
        estimate = root*iv.log((1+root)/(1-root))*scale
    tick = max(0, int(mp.mpf(estimate.a)))
    if tick > 0 and not (iv.mpf(tick) <= estimate):
        tick -= 1
    if tick > 0 and not (iv.mpf(tick) <= estimate):
        raise ArithmeticError("The requested output exceeds the working precision.")
    return tick


def rate_bound(r, s, moment, *, order=4, lag=1, r_error=0, s_error=0, digits=12):
    """Return decimal lower bounds rounded down, in units of k_B per unit time.

    Errors describe a simultaneous deterministic rectangle. No coverage
    probability is assigned here. The routine never estimates the moments.
    """
    r, s, moment, order, lag, dr, ds = (
        Rational(str(v)) for v in (r, s, moment, order, lag, r_error, s_error))
    if moment < 1 or order <= 2 or lag <= 0 or dr < 0 or ds < 0:
        raise ValueError("Require moment >= 1, order > 2, lag > 0 and nonnegative errors.")
    if not isinstance(digits, int) or not 1 <= digits <= 40:
        raise ValueError("Use 1 to 40 decimal places.")
    zero = Rational(0)
    least_square = max(zero, abs(r)-dr)**2
    if least_square >= 1 or s-ds >= 1 or s+ds <= 2*least_square-1:
        raise ValueError("The supplied rectangle misses the feasible two-lag region.")
    gap = max(zero, least_square-(s+ds))
    witnesses = {
        "gap": (gap*(1+least_square/(2-gap)), 1),
        "negative": (max(zero, -r-dr), 2),
        "rebound": (max(zero, s-ds-r-dr)/4, 2),
    }
    old_precision = iv.dps
    try:
        iv.dps = 86
        with mp.workdps(100):
            ticks = {key: _floor_entropy(_mass(x, order/2, moment), factor, lag, digits)
                     for key, (x, factor) in witnesses.items()}
    finally:
        iv.dps = old_precision
    ticks["lower_bound"] = max(ticks.values())
    scale = 10**digits
    return {key: f"{value//scale}.{value%scale:0{digits}d}" for key, value in ticks.items()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("r", help="First normalized autocorrelation")
    parser.add_argument("s", help="Second normalized autocorrelation")
    parser.add_argument("moment", help="Upper bound on the standardized absolute moment")
    parser.add_argument("--order", default="4", help="Moment order > 2 (default 4)")
    parser.add_argument("--lag", default="1", help="Physical time of the first lag")
    parser.add_argument("--r-error", default="0", help="Absolute error in r")
    parser.add_argument("--s-error", default="0", help="Absolute error in s")
    parser.add_argument("--digits", type=int, default=12)
    args = parser.parse_args()
    try:
        result = rate_bound(**vars(args))
    except (ArithmeticError, ValueError) as exc:
        parser.error(str(exc))
    for key, value in result.items():
        print(f"{key:>12}  {value}")
    print("Units: k_B per unit time. Input intervals and the moment upper bound are assumed valid.")
    print("A zero lower bound is inconclusive.")
