"""Certify a positive 160-state fit to all 32 words at times 0,1,2,3,4.

The target is the stationary square of the damped cosine paper with
decay rate one and .999 <= k <= 1. The returned intervals enclose the
exact mixing weights. Rounding them and treating them as exact would
only produce an approximate fit. No linear programming solver is used.
"""

from argparse import ArgumentParser
from fractions import Fraction as F

from mpmath import iv


RINGS = (
    ("1.75",  ".4",  "+--+--+--+"),
    ("1.875", ".4",  "+--+--+--+"),
    ("1.625", ".12", "+----+++--"),
    ("1.375", ".03", "+----++---"),
    ("1.5",   ".06", "+----++---"),
    ("1.625", ".01", "+------++-"),
    ("1.625", ".03", "+------++-"),
    ("5.875", ".03", "+---------"),
)
RESET = F(3, 400)
FOUR = ((1, 1, 1), (1, 1, 2), (1, 2, 1))


def _iv(x):
    x = F(x)
    return iv.mpf(x.numerator)/x.denominator


def labels(pattern):
    half = [1 if t == '+' else -1 for t in pattern]
    if len(half) != 10 or any(c not in "+-" for c in pattern):
        raise ValueError("Use ten explicit signs.")
    return half+[-v for v in half]


def _column(speed, ratio, pattern):
    f = labels(pattern)
    n = len(f)
    if not any(all(f[i] == f[(j-i) % n] for i in range(n)) for j in range(n)):
        raise ValueError("Missing sign-preserving reversing reflection.")
    v, b = _iv(speed), _iv(ratio)
    w = v*b
    # Translation-invariant one-lag kernel, with a Poisson-series remainder.
    order = 110
    term = [iv.exp(-v-w)]+[iv.mpf(0)]*(n-1)
    kernel = term[:]
    for step in range(1, order+1):
        term = [(v*term[i-1]+w*term[(i+1) % n])/step for i in range(n)]
        kernel = [x+y for x, y in zip(kernel, term)]
    tail = sum(term)*(v+w)/(order+1)/(1-(v+w)/(order+2))
    if not tail < iv.mpf('1e-80'):
        raise ArithmeticError("Series length insufficient.")
    kernel = [x+tail*iv.mpf([0, 1]) for x in kernel]

    def apply(values, back=False):
        return [sum(p*values[(i+(-j if back else j)) % n]
                    for j, p in enumerate(kernel)) for i in range(n)]

    def mult(left, right):
        return [x*y for x, y in zip(left, right)]

    future = [f]
    for _ in range(4):
        future.append(apply(future[-1]))
    past = apply(f, True)
    moments = [sum(mult(f, a))/n for a in future[1:]]
    products = [mult(f, past)]
    for _ in range(2):
        products.append(apply(products[-1], True))
    for x, y, z in FOUR:
        assert x == 1
        moments.append(sum(mult(products[y], mult(f, future[z])))/n)
    return [iv.mpf(1)]+moments


def _inverse():
    columns = [_column(*ring) for ring in RINGS]
    n = len(columns)
    a = [[col[i] for col in columns]+[iv.mpf(int(j == i)) for j in range(n)]
         for i in range(n)]
    for j in range(n):
        # Midpoints choose a pivot only. All inversions require strict nonzero tests.
        row = max(range(j, n), key=lambda i: float(abs(a[i][j]).mid))
        a[row], a[j] = a[j], a[row]
        pivot = a[j][j]
        if not abs(pivot) > 0:
            raise ArithmeticError("Singular or unresolved interval pivot.")
        a[j] = [x/pivot for x in a[j]]
        for i in range(n):
            if i != j:
                factor = a[i][j]
                a[i] = [x-factor*y for x, y in zip(a[i], a[j])]
    return [row[n:] for row in a]


def _target(k, derivative=False):
    """Before redraws, single interval length one, sign-symmetric and reversible."""
    gamma = _iv(RESET)
    c = [iv.cos(t*k) for t in range(5)]
    s = [iv.sin(t*k) for t in range(5)]
    b = [iv.mpf(0 if derivative else 1)]
    for t in range(1, 5):
        b.append(iv.exp(-(1-gamma)*t)*(-t*s[t] if derivative else c[t]))
    for x, y, z in FOUR:
        weight = iv.exp(-(1-gamma)*(x+z))
        inner = iv.exp(-(2-gamma)*y)
        if derivative:
            value = (-x*s[x]*c[z]-z*s[z]*c[x]
                     -inner*(x*c[x]*s[z]+z*c[z]*s[x]))
        else:
            value = c[x]*c[z]-inner*s[x]*s[z]
        b.append(weight*value)
    return b


def _apply(matrix, vector):
    return [sum(a*b for a, b in zip(row, vector)) for row in matrix]


def _costs():
    return [-_iv(v)*(1-_iv(r))*iv.log(_iv(r)) for v, r, _ in RINGS]


def _dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def certificate(k=None):
    """None proves all k in [.999,1]. A rational k yields the point enclosures."""
    if not __debug__:
        raise RuntimeError("Use assertions.")
    old = iv.dps
    try:
        iv.dps = 100
        inv = _inverse()
        costs = _costs()
        if k is not None:
            k = F(str(k))
            if not F('.999') <= k <= 1:
                raise ValueError("Use a frequency from .999 to 1 inclusive.")
            weights = _apply(inv, _target(_iv(k)))
            return weights, _dot(weights, costs)
        at_one = _apply(inv, _target(iv.mpf(1)))
        delta = iv.mpf([-1, 0])/1000
        derivative = _apply(inv, _target(1+delta, True))
        weights = [x+delta*y for x, y in zip(at_one, derivative)]
        upper = _dot(at_one, costs)+delta*_dot(derivative, costs)
        assert all(v > iv.mpf('.0008') for v in weights)
        assert upper < iv.mpf('3.61')
        return weights, upper
    finally:
        iv.dps = old


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--k")
    try:
        weights, bound = certificate(parser.parse_args().k)
    except (ArithmeticError, ValueError) as exc:
        parser.error(str(exc))
    for i, value in enumerate(weights, 1):
        print("Block", i, "weight (rounded interval display)", value)
    print("Pre-reset entropy rate (rounded interval display)", bound)
    print("The reset adds symmetric flux, so its inclusion can only lower this cost.")
