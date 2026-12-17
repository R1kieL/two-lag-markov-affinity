"""Certificates for 'How many speeds does a random clock need?'

Python with assertions enabled. Exact and interval checks come first.
The last two groups of numerical tests are independent diagnostics.
"""
from fractions import Fraction as F
from itertools import product
from math import sqrt
from pathlib import Path

import numpy as np
from mpmath import iv
from scipy.linalg import expm

from sparse_clock import (ACTIONS, B, split, coefficients, rational_law, tick_law, four_law,
                          inverse, system)

iv.dps = 140
one = iv.mpf(1)
s = iv.sqrt(3)
r = 2+s
w = iv.log(4*one/3)
a = 1/(4*w)
b = 4*a/3
m2, m3 = 4*a*a/3, 14*a**3/9


def num(x):
    return float(x.mid)


def ivf(q):
    return one*q.numerator/q.denominator


def score(ratio, k, m, u):
    return ratio*(ratio-1)*m/2 / (ratio*(ratio**2-1)*u/12+(ratio+1)*k/4)


def mixture(t):
    lengths = (one, 2*s/3, (7-2*s)/3, r/3)
    ps = (2-s, 2-s+t*(9-5*s)/2, t*(7*s/2-6), (2*s-3)*(1-t/2))
    mean = sum(p*x for p, x in zip(ps, lengths))
    return ps, [x/mean for x in lengths]


def moments(t):
    ps, xs = mixture(t)
    return [sum(p*x**k for p, x in zip(ps, xs)) for k in (2, 3)]


def four():
    for t in (one*0, one, one/2):
        p, x = mixture(t)
        assert 1 in sum(p) and 1 in sum(u*v for u, v in zip(p, x))
        assert all(x[i] < x[i+1] for i in range(3))
        for i, counts in enumerate(((0, 0, 0, 3), (2, 2, 0, 0), (2, 1, 0, 1),
                                    (1-t/(2-t), 1+2*t/(2-t), t/(2-t), 2-2*t/(2-t)))):
            assert 0 in sum(z*n for z, n in zip(x, counts))-r*x[i]
        row = [0*one for _ in x]
        for m, counts in zip((*p[:3], t*(2*s-3)/2, (1-t)*(2*s-3)),
                             ((0, 0, 0, 3), (2, 2, 0, 0), (2, 1, 0, 1),
                              (0, 3, 1, 0), (1, 1, 0, 2))):
            row = [v+m*n for v, n in zip(row, counts)]
        assert all(0 in v-r*q for v, q in zip(row, p))
    assert mixture(21*one/100)[1][0] > a and mixture(one)[1][-1] < b
    p, x = mixture(one/2)
    for (d, e), v, z in zip(four_law(), x, p):
        assert abs(iv.mpf(str(d))-v) < iv.mpf("1e-38")
        assert abs(iv.mpf(str(e))-z) < iv.mpf("1e-38")
    u, v = moments(one/2)
    assert u > m2 and v < m3
    print("Half mixing", [(num(t), num(y)) for t, y in zip(x, p)])
    print("Moments", *map(num, (u, v, m2, m3)))

    def diff(t, k=2):
        return iv.log(score(r, k, *moments(t))/score(r, k, m2, m3))/2
    for k in (0, 2, 11*one/4):
        assert diff(21*one/100, k) < 0 < diff(one/2, k)
    lo, hi = iv.mpf("0.27408908"), iv.mpf("0.27408910")
    assert diff(lo) < 0 < diff(hi)
    print("Exact match bracket", num(lo), num(hi), "half gain", num(diff(one/2)))


def spectra():
    # For C of size 2 or 3, test det(t I-C)=0 modulo t^2-4t+1.
    def polynomial(C):
        if len(C) == 2:
            ((u, v), (y, z)) = C
            return (u*z-v*y-1, 4-u-z)
        ((aa, bb, cc), (dd, ee, ff), (gg, hh, ii)) = C
        det = aa*(ee*ii-ff*hh)-bb*(dd*ii-ff*gg)+cc*(dd*hh-ee*gg)
        tr = aa+ee+ii
        coef = aa*ee-bb*dd+aa*ii-cc*gg+ee*ii-ff*hh
        return (tr-4-det, 15-4*tr+coef)

    for size in (2, 3):
        choices = [c for c in product(range(5), repeat=size) if sum(c) in (3, 4)]
        sol = []
        count = 0
        for C in product(choices, repeat=size):
            if sum(C[0]) != 3 or C[0][0] or sum(C[-1]) != 4:
                continue
            count += 1
            if polynomial(C) != (0, 0):
                continue
            # A nonzero row of the adjugate of the transpose gives
            # a right eigenvector. Evaluate cross products by intervals.
            assert size == 3
            R = [[r*(j == i)-u for j, u in enumerate(row)] for i, row in enumerate(C)]
            y = [R[0][j]*R[1][k]-R[0][k]*R[1][j] for j, k in ((1, 2), (2, 0), (0, 1))]
            if all(0 in c for c in y):
                # Proportional first two rows cannot satisfy ordered positive
                # speeds unless the 2 by 2 subsystem passes the width test.
                raise AssertionError(("Check rank", C))
            if 0 in y[0]:
                # Exact zero by irrationality, checked below if encountered.
                raise AssertionError(("Zero first coordinate", C))
            x = [c/y[0] for c in y]
            if x[1] < 1 or x[2] < x[1] or x[2] > 4*one/3:
                continue
            assert 1 < x[1] < x[2] <= 4*one/3
            sol.append(C)
        print("Candidate rows", size, count, len(sol))
        assert sol == ([] if size == 2 else [((0, i, 3-i), (2, 2-i, i), (1, 1, 2))
                                              for i in range(3)])


def shortfall():
    # Test the two moment inequalities on whole scale intervals.
    ylist = ((one, 2*s/3, r/3), (one, 3*s-4, 3-s),
             (one, (10+2*s)/11, (2+7*s)/11))
    left = (2-s, 2-s, 2*s-3)
    for i, (y, rel) in enumerate(zip(ylist, ((-4, -3, 6), (-5, 1, 3), (6, -7, 2)))):
        C = ((0, i, 3-i), (2, 2-i, i), (1, 1, 2))
        assert 0 in sum(t*v for t, v in zip(y, rel))
        for j in range(3):
            assert 0 in sum(c*v for c, v in zip(C[j], y))-r*y[j]
            assert 0 in sum(C[k][j]*left[k] for k in range(3))-r*left[j]
        m = sum(c*v for c, v in zip(y, left))
        if not i:
            assert 1/m < a
            for j in (0, 2):
                assert 2*max(row[j] for row in C) <= abs(rel[j])
            continue
        lo, hi = a, b/y[2]
        # The scalar moments are cubics in x with no cancellation of intervals.
        def mom(k, x):
            d = sum(q*v**k for q, v in zip(rel, y))/sum(rel)
            e = sum(q*v**k for q, v in zip(left, y))
            return x**k*d+x**(k-1)*(e-d)/m
        for k in (0, 2, 11*one/4):
            def gap(x):
                return ((r*(r-1)*mom(3, x)/3+k)*m2
                        -(r*(r-1)*m3/3+k)*mom(2, x))
            # Four function values determine the Bernstein coefficients.
            f0, f1, f2, f3 = (gap(lo+(hi-lo)*j/3) for j in range(4))
            x = 27*f1-8*f0-f3
            z = 27*f2-f0-8*f3
            coef = (f0, (2*x-z)/18, (2*z-x)/18, f3)
            print("Gap polynomial", i, num(k*one), [round(num(v), 7) for v in coef])
            assert min(coef) > iv.mpf(".013")


def branches():
    small = system(32)
    inv = inverse(small)
    norm = max(sum(map(abs, row)) for row in inv)
    assert norm < 30000
    for i in range(11):
        for j in range(11):
            assert sum(small[i][k]*inv[k][j] for k in range(11)) == (i == j)
    # Infinity-norm bound for either truncation or the infinite matrix.
    err = 11*10*B**32
    assert norm*err < F(1, 10**9)
    weights = [ivf(u)+ivf(v)*w for u, v in coefficients(32)]
    assert min(weights) > iv.mpf("0.0091") and max(weights) < iv.mpf("0.24")
    print("Depth 32 norm", float(norm), "norm times error", float(norm*err))
    print([round(num(v), 9) for v in weights])
    for depth in (32, 64, 265):
        weights = coefficients(depth)
        assert all(ivf(u)+ivf(v)*w > iv.mpf("0.009") for u, v in weights)
        law = rational_law(depth)
        assert all(1 <= t <= F(4, 3) for t in law)
        assert all(ivf(u)+ivf(v)*w > 0 for u, v in law.values())
        for j, target in enumerate(((1, 0), (0, 4), (F(4, 3), 0), (F(14, 9), 0))):
            for k in (0, 1):
                assert sum(t**j*pair[k] for t, pair in law.items()) == target[k]
        T = 10**(depth//5)
        ticks = tick_law(depth, T)
        assert len(ticks) <= 2*len(law) and min(ticks) >= 0 and max(ticks) <= T
        for k, mass in enumerate((1, 0)):
            assert sum(p[k] for p in ticks.values()) == mass
            assert sum((1+F(j, 3*T))*p[k] for j, p in ticks.items()) == 4*k
        assert all(ivf(u)+ivf(v)*w > 0 for u,v in ticks.values())
        print("Depth", depth, "nodes", len(law), "ticks", len(ticks))
        if depth == 265:
            assert len(law) == 1064
            assert (1-ivf(B))*(ivf(weights[4][0])+ivf(weights[4][1])*w) > iv.mpf(".006")
    for j, first in ACTIONS:
        t = F(j)
        for k in range(265):
            y, children = split(t)
            if not k:
                children = first
            assert 0 <= y <= 7 and len(children) in (2, 3)
            assert all(0 <= v <= 7 for v in children)
            assert 21+y+sum(21+v for v in children) == (21+t)/B
            t = y


def finite_case():
    h, R, eps = one/10**36, 7*one/2, 2*one/10**108
    z = 2*R*b*h
    tail = iv.exp(z)*z**4/24
    loss = (R*(R*R-1)*m3*h**3/3+(R+1)*(eps+tail))/4
    diff = 4*(2*one/7)**265
    assert diff < 3*h**4
    L = (loss+diff)/iv.mpf(".006")
    lower_u = (R*h-m3*(R*h)**3/3-eps-tail)/2
    upper_t = 6*4*iv.sqrt(L)
    assert 0 < upper_t < lower_u
    lower = 2*lower_u*iv.log(lower_u/upper_t)/(R*h)
    print("Sparse L2 upper / h^3", num(L/h**3), "Jensen lower", num(lower))
    # Finite grid rebound using a telegraph component and a high-speed ring.
    n, sites = 1063, 10**9
    v = 3*n/a
    G = 1-6*one/n-4*iv.sqrt(3*v*b/sites)*(iv.sqrt(R)+R)
    print("Grid gap", num(G))
    assert G > iv.mpf(".91")
    price = 100*h*v*sites*iv.log(2)
    print("Grid cost upper", num(price))
    assert lower > iv.mpf("35.408") and price < iv.mpf("2.544e-22")
    # |a-1| <= 201h for the rate including the global reset.
    A = 1+iv.mpf([-201, 201])*h
    err = (abs(A**2-1)*(R*b)**2/2 + (iv.exp(z)*z**3/6+(R*h*b)**3/3+tail)/h**2
           +100*(z+R*b*h**3))
    assert err < iv.mpf("1e-28")
    assert 201-200-err > 0 and -201+b*b/2+err < 0
    assert R*(R-1)*a*a/2-(R+1)*err > 0
    assert R*(R-1)*b*b/2-100*G+(R+1)*err < 0


def common_pair():
    """Enclose the six-state fixed-point map for the identical exact targets."""
    h, R = one/10**36, 7*one/2
    z = 2*b*R*h
    step = iv.mpf([-4, 4])
    rate, g = 1+h*h*step, h*iv.mpf([1, 2])
    theta = one/1000
    beta = iv.sqrt(1-2*g*(1-theta)/rate**2)
    assert 0 < beta < 1
    price = rate*beta*(iv.log((1+beta)/(1-beta))/2 +
                       iv.log((1+theta)/(1-theta)))
    mu = [(1-theta)/4, theta/2, (1-theta)/4]*2
    f = [1, 1, 1, -1, -1, -1]
    Q = [[0*one for _ in f] for _ in f]
    J = rate*beta/4
    for i in range(6):
        j = (i+1) % 6
        d = beta if f[i] != f[j] else theta
        Q[i][j] = J*(1+d)/(2*d*mu[i])
        Q[j][i] = J*(1-d)/(2*d*mu[j])
    for i in range(6):
        Q[i][i] = -sum(Q[i])
        assert 0 in sum(mu[j]*Q[j][i] for j in range(6))
    c = [sum(Q[i][j] for j in range(6) if f[i] != f[j]) for i in range(6)]
    rc = [sum(mu[j]*Q[j][i]/mu[i] for j in range(6) if f[i] != f[j])
          for i in range(6)]
    assert 0 in 2*sum(u*t for u, t in zip(mu, c))-rate
    assert 0 in 4*sum(u*t*v for u, t, v in zip(mu, c, rc))-2*g
    deriv = 4*sum(mu[i]*f[i]*rc[i]*Q[i][j]*f[j]*c[j]
                  for i in range(6) for j in range(6))
    norm = sum(abs(v) for row in Q for v in row)
    t = b*R*h
    err = (iv.exp(z)*z**4/24+abs(deriv)*t**3/6+(norm*t)**4/24)/h**3
    assert err < iv.mpf("1e-8")
    e = iv.mpf([-1, 1])*err
    slope = (R+1)*m3/(3*m2)-(e-R*e)/(m2*R*(R-1))
    intercept = m2*slope-m3/3+e
    assert 1 < slope < 2 and -4 < intercept < 4
    print("Common exact pair", num(slope), num(intercept), float(err.b), float(price.b))
    assert price < 42


def diagnostics():
    """Independent matrix diagnostics, outside the interval certificates."""
    rng = np.random.default_rng(251216)
    cases = 0
    for n in range(4, 12):
        for _ in range(8):
            mu = rng.uniform(.25, .9, n)
            cut = rng.integers(1, n)
            mu[:cut] /= 2*mu[:cut].sum()
            mu[cut:] /= 2*mu[cut:].sum()
            f = np.where(np.arange(n) < cut, 1., -1.)
            mask = f[:, None] != f[None, :]
            F0 = rng.uniform(.1, .8, (n, n))
            F0 = F0+F0.T
            for j in range(n):
                path = rng.permutation(n)[:rng.integers(3, n+1)]
                F0[path, np.roll(path, 1)] += rng.uniform(.3, 9)
            np.fill_diagonal(F0, 0.)
            Q = F0/mu[:, None]
            np.fill_diagonal(Q, -Q.sum(axis=1))
            Q *= 10**rng.uniform(-4, .8)/np.max(-np.diag(Q))
            rev = Q.T*mu/mu[:, None]
            D = np.sqrt(Q*rev)
            np.fill_diagonal(D, Q.diagonal())
            assert np.max(abs(mu @ Q)) < 1e-12

            def parts(t):
                h = expm(D*t)
                return h*(~mask), h*mask

            def u(t):
                return mu @ (expm(Q*t)*mask).sum(axis=1)

            c = rng.uniform(.7, 1.3)
            _, V = parts(c)
            loss = u(c)-u(2*c)/2
            tol = 3e-11
            assert mu @ (V.sum(axis=1)**2) <= loss+tol
            for step in range(2, 8):
                d = c/step
                K0, V0 = parts(d)
                PAD = np.linalg.matrix_power(K0, step)
                z = parts(c-d)[0].sum(axis=1)
                C = z[:, None]*V0*z[None, :]
                assert np.all(C.sum(axis=1) <= V.sum(axis=1)+tol)
                assert (mu @ PAD @ V @ PAD).sum() <= step*(mu @ C).sum()+tol
                x, y = rng.uniform(.4, 2.1, 2)
                G = []
                for length in (x, y):
                    k = int(length/d)
                    e = parts(length-k*d)[0].sum(axis=1)
                    S = np.zeros_like(V)
                    for j in range(k):
                        tail = np.linalg.matrix_power(K0, k-j-1) @ e
                        S += np.linalg.matrix_power(K0, j) @ C @ np.diag(tail)
                    G.append(S.sum(axis=1))
                P = (u(x)+u(y)-u(x+y))/2
                assert mu @ (G[0]*G[1]) <= P+tol
                rtime = c*rng.uniform(1., 2.)
                w0 = rng.uniform(0., 1., n)**8
                assert (mu*w0) @ parts(rtime)[1].sum(axis=1) <= (
                    6*sqrt(loss)*(mu @ w0)**.25+tol)
                cases += 1
    print("Padded and unequal-length comparisons", cases)

    # Check the change of variables and the two continuous budgets.
    for fraction in (".21", ".25", ".5", ".9", "1"):
        pairs = four_law(fraction)
        x, p = map(np.array, zip(*[(float(u), float(v)) for u, v in pairs]))
        t = float(fraction)
        alpha = t/(2-t)
        rr = 2+sqrt(3)
        A = np.array([[0., 0., 0., 3.], [2., 2., 0., 0.], [2., 1., 0., 1.],
                      [1-alpha, 1+2*alpha, alpha, 2*(1-alpha)]])
        assert np.max(abs(p @ A-rr*p)) < 1e-12
        assert np.max(abs(A @ x-rr*x)) < 1e-12
        assert abs(sum(p)-1) < 1e-13 and abs(p @ x-1) < 1e-13
        for v in np.linspace(0, 20, 101):
            d = lambda q: abs(q-np.rint(q))
            assert p @ d(rr*v*x) <= rr*(p @ d(v*x))+1e-12
    print("Four-speed phase comparisons", 505)


def figure():
    """Generate the monochrome plate on page four."""
    from matplotlib import get_data_path
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    from reportlab.pdfgen.canvas import Canvas
    for face, tag in (("Book", ""), ("Bold", "Bol"), ("Italic", "Italic")):
        path = Path(get_data_path())/"fonts"/"ttf"/("STIXGeneral"+tag+".ttf")
        pdfmetrics.registerFont(TTFont(face, str(path)))
    plate = Path(__file__).resolve().parents[1] / "figures" / "sparse_clock.pdf"
    plate.parent.mkdir(exist_ok=True)
    c = Canvas(str(plate), pagesize=(460, 452), invariant=1, initialFontName="Book")
    c.setTitle("Four speeds and a recursive clock")
    c.setAuthor("")

    def label(x, y, value, size=10, font="Book", mid=False):
        c.setFont(font, size)
        (c.drawCentredString if mid else c.drawString)(x, y, str(value))

    def line(x1, y1, x2, y2, width=.55, gray=0.):
        c.setLineWidth(width)
        c.setStrokeGray(gray)
        c.line(x1, y1, x2, y2)
        c.setStrokeGray(0.)

    label(1, 437, "A     Five partitions of four later durations", 14, "Bold")
    lengths = [float(x) for x, p in four_law()]
    rows = [(1, (4, 4, 4)), (2, (1, 1, 2, 2)), (3, (1, 1, 2, 4)),
            (4, (2, 2, 2, 3)), (4, (1, 2, 4, 4))]
    for row, (first, spec) in enumerate(rows):
        y = 399-30*row
        label(0, y+6, f"Speed {first}", 11)
        start = 63
        for j in spec:
            width = lengths[j-1]*95
            c.setFillGray((1., .92, .81, .71)[j-1])
            c.rect(start, y, width, 21, fill=1, stroke=1)
            c.setFillGray(0.)
            label(start+width/2, y+6.5, j, 11, "Book", True)
            start += width
    label(63, 257, "The last two rows have the same length. Choose them with probabilities 1/3 and 2/3.",
          10.7, "Italic")
    line(1, 236, 457, 236, gray=.68)
    label(1, 211, "B     One continuing child at ratio 7/2", 14, "Bold")
    label(1, 190, "Starting at anchor 2. Filled dots return to anchors. An open dot continues the recursion.", 11)
    t = F(2)
    for j in range(5):
        y = 164-33*j
        label(1, y-3, "Level %d" % j, 11)
        u, children = split(t)
        if not j:
            children = (5, 7)
        label(76, y-4, str(t), 11, "Bold", True)
        line(105, y, 136, y)
        line(132, y+3, 136, y)
        line(132, y-3, 136, y)
        for k, index in enumerate(children):
            xx = 161+49*k
            c.circle(xx, y, 2.5, fill=1)
            label(xx+9, y-3.5, index, 11)
        c.circle(326, y, 3.5, fill=0)
        label(336, y-3.5, str(u), 11)
        label(398, y-3.5, ("1" if not j else "(2/7)"), 10)
        if j >= 2:
            label(420, y+.5, str(j), 7)
        t = u
    label(1, 3, "Each coordinate t denotes speed a (1 + t/21). The last column gives relative mass.",
          10.5, "Italic")
    c.showPage()
    c.save()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    four()
    spectra()
    shortfall()
    branches()
    finite_case()
    common_pair()
    diagnostics()
    figure()
    print("All sparse clock checks passed")
