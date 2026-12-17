"""Computer-assisted bounds for the first optimal five-reading horizon.

Run with assertions enabled. The semialgebraic tests use integer Bernstein
subdivision. The kernel test uses interval arithmetic and a Cauchy tail.
"""
from itertools import product
from math import factorial

from mpmath import iv
import sympy as sp

from verify_anchor import bernstein, bisect

R = sp.Rational
LO, HI = "0.930474576040", "0.930474576041"


def algebra():
    s, a, u, w = sp.symbols("s a U w")
    x = 2-w
    P = (s**4+(a+2*x)*s**3+(2*u+2*x*a+2)*s**2
         +(x*a+(9-4*w)*u+4*w-2*w*w)*s+4*x*u)
    full = (s*s+2*s+2)*P
    A, D = sp.symbols("A D")
    shifted = full.subs({s: s-2, a: A+R(9, 2), u: D+R(27, 8)})
    coeffs = sp.Poly(shifted, s).all_coeffs()[1:]
    # All nonintegral literals in the kernel coefficients are dyadic.
    terms, deriv = coefficients(A, D, w)
    for lhs, rhs in zip(coeffs, terms, strict=True):
        assert sp.expand(lhs-rhs) == 0
    for letter, row in zip((A, D, w), deriv, strict=True):
        for lhs, rhs in zip(coeffs, row, strict=True):
            assert sp.expand(lhs.diff(letter)-rhs) == 0
    print("Shifted kernel and all three derivatives passed.")


def local_test():
    e, d, w = sp.symbols("e d w")
    ell = R(3, 2)-e
    for sign in (1, -1):
        a = R(9, 2)+sign*d
        m = 2*ell-1
        u = R(27, 8)+(ell**2*sign*d+e**3-ell*w)/m
        z = (a-ell-2*w)/m
        assert sp.cancel(u-ell*w-ell**2*z) == 0
        A = u-w*a+2-4*(1-w)-2*(1-w)**2
        C = R(28, 5)*A+4*(1-w)*(u+2-a)
        majorant = w+d+(ell**2*d+e**3+ell*w)/m
        phi = a*a-3*(2*u+w)
        test = sp.cancel(m**2*(C+A*majorant-(R(17, 4)*phi if sign < 0 else 0)))
        _, _, values = bernstein(test.subs({d: d/8, e: e/8, w: w/8}), (e, d, w))
        assert min(values) >= 0
    print("Both local coordinate boxes passed.")


def global_test():
    ell, y, z = sp.symbols("ell y z")
    D = (1-ell)**2+y*(2*ell-1)
    S = 2*(1-y-ell)+(2*ell-1)*z
    U2 = D+2*(1-ell)*ell*z
    A = z*D-4*y*y
    K = y*(2-ell)+z*(1-ell)**2
    V = (S*S-4*U2)*(1-y)+2*S*z*ell**2
    a, w, u = S+3*ell, 1-y, ell*(1-y)+z*ell**2
    tests = [S, U2, 2*a-1, S*S-3*U2, V, -A]
    bounds = [a-4, R(11, 2)-a, u-R(9, 4), R(3, 5)-w]
    corner = [ell-R(11, 8), R(1, 8)-w, R(1, 8)-(a-R(9, 2)), R(1, 8)+(a-R(9, 2))]
    C = R(28, 5)*A+4*y*K
    slopes = [C+A*(w+i*(a-R(9, 2))+j*(u-R(27, 8)))
              for i, j in product((-1, 1), repeat=2)]
    xyz = sp.symbols("x:3")
    subst = {ell: 3*xyz[0]/2, y: (1+127*xyz[1])/128, z: 64*xyz[2]}
    initial = [bernstein(f.subs(subst), xyz) for f in tests+bounds+corner+slopes]
    stack = [(initial, 0)]
    count = depth = leaves = 0
    while stack:
        boxes, level = stack.pop()
        count += 1
        depth = max(depth, level)

        def proven(i, j):
            return all(b is None or min(b[2]) >= 0 for b in boxes[i:j])

        if (any(b is not None and max(b[2]) < 0 for b in boxes[:6])
                or (proven(6, 10) and (proven(10, 14) or proven(14, 18)))):
            leaves += 1
            continue
        if level > 65:
            raise ArithmeticError("Unresolved box")
        axis = 2 if level < 4 else (level-4) % 3
        # None means the corresponding inequality already holds on the parent.
        splits = [bisect(b, axis) if b is not None and min(b[2]) < 0
                  else (None, None) for b in boxes]
        for child in zip(*splits, strict=True):
            stack.append((child, level+1))
    assert count == 2*leaves-1 == 38803 and depth == 40
    print(f"Global sign proof passed, {count} nodes, {leaves} leaves, depth {depth}.")


def coefficients(a, d, w):
    terms = [
        a-2*w-1.5, -2*a*w-4*a+2*d+7*w+.75,
        11*a*w+4*a-4*d*w-3*d-2*w*w-12*w+31/8,
        -24*a*w+4*a+12*d*w+8*w*w+4.5*w-2,
        26*a*w-12*a-16*d*w+6*d-12*w*w+7*w-1.75,
        -12*a*w+8*a+8*d*w-4*d+8*w*w-11*w+6.5,
    ]
    deriv = [
        [1, -2*w-4, 11*w+4, -24*w+4, 26*w-12, -12*w+8],
        [0, 2, -4*w-3, 12*w, 6-16*w, 8*w-4],
        [-2, 7-2*a, 11*a-4*d-4*w-12, -24*a+12*d+16*w+4.5,
         26*a-16*d-24*w+7, -12*a+8*d+16*w-11],
    ]
    return terms, deriv


def series(box, t):
    # exp(2t) * 5! G(t) / t^5, using G with numerator one.
    coef, jac = coefficients(*box)
    c = [iv.mpf(1)]
    dc = [[iv.mpf(0)] for _ in range(3)]
    value = iv.mpf(1)
    start = 5-iv.mpf(28)/5*t
    mismatch = start
    grad = [iv.mpf(0)]*3
    weight = iv.mpf(1)
    for n in range(1, 65):
        ids = range(min(6, n))
        c.append(-sum(coef[i]*c[n-1-i] for i in ids))
        weight = weight*t/(n+5)
        value += weight*c[n]
        mismatch += weight*c[n]*(n+start)
        for k in range(3):
            row = dc[k]
            row.append(-sum(coef[i]*row[n-1-i]+jac[k][i]*c[n-1-i] for i in ids))
            grad[k] += weight*row[n]*(n+start)
    tail = iv.mpf([-1, 1])*iv.mpf("1e-32")
    return value+tail, mismatch+tail, [v+tail for v in grad]


def kernel():
    iv.dps = 50
    box = [iv.mpf(["-0.5", "1"]), iv.mpf(["-1.125", "0.625"]), iv.mpf(["0", "0.6"])]
    terms, jac = coefficients(*box)
    for row in [terms]+jac:
        assert sum(abs(x)/iv.mpf(8)**(j+1) for j, x in enumerate(row)) < iv.mpf(".6")
    # On |z|=1/8 the reciprocal and its partial derivatives have modulus < 10.
    # Beyond term 64, bound successive term ratios by 1/4 even with the n factor.
    assert R(4, 3)*10*8**65*120*71/factorial(70) < R(1, 10**32)
    origin = [iv.mpf(0)]*3
    assert series(origin, iv.mpf(LO))[1] > 0 and series(origin, iv.mpf(HI))[1] < 0
    print(f"Critical lag strictly between {LO} and {HI}.")
    time = iv.mpf([".9304", ".9305"])
    stack = [(box, 0)]
    count = 0
    while stack:
        block, level = stack.pop()
        count += 1
        value, _, grad = series(block, time)
        if value > 1 and all(abs(x) < iv.mpf(".90") for x in grad):
            continue
        if level > 20:
            raise ArithmeticError("Unresolved gradient box")
        i = (0, 2, 1)[level % 3]
        coord = block[i]
        for pair in ((coord.a, coord.mid), (coord.mid, coord.b)):
            stack.append((block[:i]+[iv.mpf(pair)]+block[i+1:], level+1))
    print(f"Critical kernel slope tests passed in {count} nodes.")


if __name__ == "__main__":
    algebra()
    local_test()
    global_test()
    kernel()
