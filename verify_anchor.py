"""Finite checks for Sections 81-102 of resolution.tex.

No floating grid is used for a sign claim. The box exclusion uses exact
integer tensor Bernstein coefficients. The scalar kernel check uses
outward-rounded intervals on analytic upper bounds over 64 whole intervals.
"""
from itertools import product
from math import comb, lcm

from mpmath import iv
import sympy as sp


def transforms():
    s, x, y, a, u, c, d = sp.symbols("s x y a U c d")
    target = (s+1)/(s*s+2*s+2)

    def residual(first, second):
        return 1/s-(1-first)*(1-second)/(s*s*(1-first*second))-target

    P4 = c*d*s**3+2*(c+d)*s**2+(c+d+4)*s+4
    f = residual(1/(1+2*s+c*s*s), 1/(1+2*s+d*s*s))
    assert sp.factor(f*P4*(s*s+2*s+2) -
                     ((c+d-2*c*d)*s+4-2*(c+d))) == 0
    x, w = 1+y, 1-y
    pair = s*s+2*x*s+x
    triple = s**3+a*s**2+(2*u+w)*s+u
    P = (s**4+(a+2*x)*s**3+(2*u+2*x*a+2)*s*s
         +(x*a+(9-4*w)*u+4*w-2*w*w)*s+4*x*u)
    assert sp.expand(s*P-pair*triple+x*(w*s+u)) == 0
    A = u-w*a+2-4*y-2*y*y
    B = 2*A+4*y*(u+2-a)
    f = residual(x/pair, (w*s+u)/triple)
    assert sp.factor(f*P*(s*s+2*s+2)-A*s-B) == 0

    ell, z = sp.symbols("ell z")
    subs = {u: ell*w+z*ell**2, a: ell+2*w+(2*ell-1)*z}
    D = (1-ell)**2+y*(2*ell-1)
    T = sp.expand(triple.subs(subs).subs(s, s-ell))
    S = 2*(1-y-ell)+(2*ell-1)*z
    R = D+2*ell*(1-ell)*z
    assert sp.expand(T-s**3-S*s**2-R*s) == 0
    assert sp.expand(A.subs(subs)-z*D+4*y*y) == 0
    assert sp.expand((u+2-a).subs(subs)-y*(2-ell)-z*(1-ell)**2) == 0
    print("Four- and five-state transforms and Perron substitution passed.")


def bernstein(poly, variables):
    """Power basis on [0,1]^3 to Bernstein, up to a positive common factor."""
    raw = sp.Poly(poly, *variables)
    den, cleared = raw.clear_denoms(convert=True)
    assert den > 0
    shape = cleared.degree_list()
    scale = lcm(*(comb(n, j) for n in shape for j in range(n+1)))**3
    idx = list(product(*(range(n+1) for n in shape)))
    coeffs = []
    for row in idx:
        total = 0
        for powers, weight in cleared.terms():
            num, div = int(weight)*scale, 1
            for i, j, n in zip(row, powers, shape, strict=True):
                num *= comb(i, j)
                div *= comb(n, j)
            assert num % div == 0
            total += num//div
        coeffs.append(total)
    return idx, shape, coeffs


def bisect(data, axis):
    """Midpoint de Casteljau subdivision, clearing the denominator 2**n."""
    idx, shape, v = data
    n = shape[axis]
    if not n:
        return data, data
    step = (1, shape[2]+1, (shape[2]+1)*(shape[1]+1))[2-axis]
    left, right = [], []
    for j, t in enumerate(idx):
        k = t[axis]
        base = j-k*step
        left.append(sum(comb(k, i)*v[base+i*step] for i in range(k+1)) << (n-k))
        right.append(sum(comb(n-k, i)*v[j+i*step] for i in range(n-k+1)) << k)
    return (idx, shape, left), (idx, shape, right)


def exclusion():
    ell, y, z = sp.symbols("ell y z")
    D = (1-ell)**2+y*(2*ell-1)
    S = 2*(1-y-ell)+(2*ell-1)*z
    R = D+2*(1-ell)*ell*z
    A = z*D-4*y*y
    K = y*(2-ell)+z*(1-ell)**2
    V = (S**2-4*R)*(1-y)+2*S*z*ell**2
    tests = [S, R, 2*(S+3*ell)-1, S*S-3*R, V, -A, -(27*A+20*y*K)]

    # Small y is handled analytically in the text. Audit its three coefficients.
    quad = sp.expand(V/4)
    assert sp.expand(quad.coeff(z, 0)+y*(1-y)**2) == 0
    assert sp.expand(quad.coeff(z, 1)+(ell-1)**2*(ell+1)
                     -y*(2-ell**2-3*ell)-y*y*(2*ell-1)) == 0
    assert sp.expand(quad.coeff(z, 2)-ell**3-ell**2/2+ell-sp.Rational(1, 4)
                     +y*(ell-sp.Rational(1, 2))**2) == 0
    assert -sp.Rational(127, 128)**2+(3*sp.Rational(404, 100)
             +4*sp.Rational(404, 100)**2)/128 < -sp.Rational(1, 4)

    p, q, r = sp.symbols("p q r")
    change = {ell: 3*p/2, y: (1+127*q)/128, z: 64*r}
    stack = [([bernstein(f.subs(change), (p, q, r)) for f in tests], 0)]
    count, depth, leaves = 0, 0, 0
    while stack:
        boxes, level = stack.pop()
        depth = max(depth, level)
        count += 1
        if any(max(b[2]) < 0 for b in boxes):
            leaves += 1
            continue
        pending = [b for b in boxes if min(b[2]) <= 0]
        if not pending or level > 90:
            raise ArithmeticError("Uncertified sign box")
        axis = 2 if level < 4 else (level-4) % 3
        for child in zip(*(bisect(b, axis) for b in pending), strict=True):
            stack.append((child, level+1))
    assert count == 2*leaves-1 == 12721 and depth == 34
    print(f"Excluded all {leaves} leaf boxes in {count} nodes, depth {depth}.")


def kernel():
    iv.dps = 50
    b = iv.mpf(3)/2

    def integral(x):
        return (iv.exp(b*x)*(x*iv.sin(b)-iv.cos(b))+1)/(x*x+1)

    limits = []
    for i in range(64):
        a = 1+iv.mpf(i)/64
        if i == 0:
            ratio = 1-iv.sin(b)/b
        else:
            z = iv.sqrt(a*(a-1))
            p = iv.exp(b*z)
            ratio = (p*integral(a-1-z)-integral(a-1+z)/p)/(p-1/p)
        upper = 2*ratio*iv.exp(b/64)
        limits.append(upper.b)
        assert upper < iv.mpf(".93")
    c = iv.mpf("2.09")
    assert c**3*(c*c-3) > iv.sqrt(100+c*c) and c*b < iv.pi
    assert iv.exp(iv.mpf(".5"))/b < iv.mpf("1.11")
    assert 1-iv.mpf("1.11")*b/3 > iv.cos(b)
    print("64 interval kernel bounds passed. Largest upper endpoint", iv.nstr(max(limits), 10))


def exponents():
    # Integer thousandths. Each sum is concave on the indicated rectangle
    # because it is the minimum of affine functions. Expand the region by
    # dropping q <= p. Exact corners suffice for both entropy charges.
    for lo, hi, rows in [
            (0, 220, lambda p, q: [530, 660-p+q, 750-p]),
            (220, 250, lambda p, q: [660-p+q, 750-p]),
            (250, 302, lambda p, q: [910-2*p+q, 1000-2*p]),
            (302, 302, lambda p, q: [302])]:
        for p, q in product((lo, hi), (100, 220)):
            assert min(rows(p, q))+min(p, 2*q) > 500
        for p, q in product((max(lo, 160), hi), (0, 100)):
            assert min(rows(p, q))+min(p-q, 220+q, 340) > 500
    print("Two-rate exponent margins passed.")


if __name__ == "__main__":
    transforms()
    exclusion()
    kernel()
    exponents()
