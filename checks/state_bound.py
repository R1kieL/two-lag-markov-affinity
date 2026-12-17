"""Finite-state certificates for two correlations of a balanced sign.

Use exact numbers or a simultaneous error rectangle, with 0 < (1-r)/2 <= .04
and 0 < B < u^2 throughout.  All decisions use exact rational inequalities.
The upper bound concerns existence of a fit, not the size of the actual chain.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, lcm

ORDER = 32
STEPS = 72


@lru_cache(maxsize=None)
def _series(n):
    """Integer coefficients for the polynomial D * U(t), plus D."""
    if n not in (3, 4, 5, 6):
        raise ValueError("Ring size must be 3, 4, 5 or 6.")
    m = n//2
    ell = n-m
    sizes = (m,)*m+(ell,)*ell
    signs = (1,)*m+(-1,)*ell
    weights = [lcm(m, ell)//k for k in sizes]
    den = 4*lcm(m, ell)*factorial(ORDER)
    v = signs
    poly = [0]
    for j in range(1, ORDER+1):
        v = tuple(2*k*(v[(i+1) % n]-v[i]) for i, k in enumerate(sizes))
        raw = sum(w*s*x for w, s, x in zip(weights, signs, v))
        poly.append(-raw*(factorial(ORDER)//factorial(j)))
    return tuple(poly), den


def _flip(n, t):
    """Taylor enclosure of stationary flip probability at time t for unit current."""
    poly, den = _series(n)
    a, b = t.numerator, t.denominator
    p, q = poly[-1], 1
    for val in reversed(poly[:-1]):
        q *= b
        p = p*a+q*val
    center = F(p, den*q)
    # The remainder uses ||Q||_infty <= 4 ceil(n/2) and Markov contraction.
    error = (4*((n+1)//2)*t)**(ORDER+1)/factorial(ORDER+1)
    return center-error, center+error


@lru_cache(maxsize=32)
def ring_second(n, u):
    """Enclose rho(2h) for a directed n-ring tuned to u, with u rational."""
    u = F(u)
    if not 0 < u <= F(1, 25):
        raise ValueError("Use a flip probability in (0, .04].")
    lo, hi = F(0), u
    # U' >= 2-8 ceil(n/2) t > 1 on [0,u]. It stays positive on [0,2u].
    for _ in range(STEPS):
        mid = (lo+hi)/2
        low, high = _flip(n, mid)
        if high < u:
            lo = mid
        elif low > u:
            hi = mid
        else:
            lo, hi = max(lo, mid-(high-u)), min(hi, mid+(u-low))
            break
    return 1-2*_flip(n, 2*hi)[1], 1-2*_flip(n, 2*lo)[0]


def five_factor(omega, upper_u):
    """B/u^3 floor for a two-state sign class, at most five states overall."""
    if not 0 < omega <= F(2, 25) or not 0 < upper_u <= F(1, 25):
        raise ValueError("The small-overlap test is outside its range.")
    t = F(21, 20)*omega
    hold = (1-2*omega)**2
    return 4*hold/(1+hold)*(1-t/2)*(1-t-omega*upper_u/hold**2)


def state_bounds(r, s, *, r_error=0, s_error=0):
    """Return a lower bound on state count and a constructive upper bound on its minimum."""
    r, s, dr, ds = (F(str(x)) for x in (r, s, r_error, s_error))
    if dr < 0 or ds < 0:
        raise ValueError("Uncertainties must be nonnegative.")
    u0, u1 = (1-r-dr)/2, (1-r+dr)/2
    if not 0 < u0 <= u1 <= F(1, 25):
        raise ValueError("Require 0 < (1-r)/2 <= .04 throughout the rectangle.")
    if (r-dr)**2 <= s+ds or 1-2*(r+dr)+s-ds <= 0:
        raise ValueError("Require a positive gap and positive double-flip probability throughout.")
    b1 = (1-2*(r-dr)+s+ds)/4
    # c = 1/u + (s-1)/(4u^2) increases with u here since B < u^2 < u/2.
    omega = 2*b1/u1**2
    lower = 4 if omega <= 1 else 3
    reasons = ["positive gap"]
    if lower == 4:
        reasons.append("singleton sign excluded")
    if lower < 4 and s+ds < ring_second(3, u1)[0]:
        lower = 4
        reasons.append("below the exact three-state frontier")
    if u1 <= F(1, 100) and s+ds < ring_second(4, u1)[0]:
        lower = 5
        reasons.append("below the exact four-state frontier")
    if omega <= F(2, 25):
        floor = five_factor(omega, u1)*u0**3
        if b1 < floor:
            lower = 6
            reasons.append("below the five-state bound")
        elif b1 < 2*floor and lower < 5:
            lower = 5
            reasons.append("two two-state classes excluded")
    upper = next((n for n in range(3, 7) if s-ds > ring_second(n, u0)[1]), None)
    if upper is not None and lower > upper:
        raise ArithmeticError("Inconsistent certificates.")
    return dict(lower=lower, upper=upper, reasons=reasons)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("r")
    parser.add_argument("s")
    parser.add_argument("--r-error", default="0")
    parser.add_argument("--s-error", default="0")
    args = parser.parse_args()
    try:
        result = state_bounds(**vars(args))
    except (ArithmeticError, ValueError) as error:
        parser.error(str(error))
    print("Balanced signs, stationary continuous-time chains, even microscopic states.")
    print("Necessary state count:", result["lower"], "or more.")
    print("Tests:", ", ".join(result["reasons"])+".")
    if result["upper"] is not None:
        print("A finite-entropy fit exists with", result["upper"], "states.")
        if result["lower"] == result["upper"]:
            print("Certified minimum:", result["lower"])
    else:
        print("No upper certificate from the rings tested through six states.")
    print("The actual chain may have more states than the smallest compatible model.")
