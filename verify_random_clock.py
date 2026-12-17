"""Checks for 'Two autocorrelations under a random clock'.

The finite certificates use mpmath intervals. All search and probability
parameters are specified below. Run with Python assertions enabled.
"""
from fractions import Fraction as F
from itertools import combinations
from math import atanh, factorial, sqrt
from random import Random

from mpmath import iv
import numpy as np
from scipy.linalg import expm

iv.dps = 160
one = iv.mpf(1)
unit = iv.mpf([-1, 1])
h = one / 10**24
eps = 2*h**3


def show(v, places=10):
    return f"{float(v.mid):.{places}f}"


def target(t):
    return iv.exp(-t)*iv.cos(t)


def uniform_target(t):
    v = 2*t
    return (1+iv.exp(-v)*(iv.sin(v)-iv.cos(v)))/(2*v)


def speeds(p):
    return ((one, p), (iv.sqrt(2), 1-p))


def mean(law, fun):
    return sum(w*fun(z) for z, w in law)


def six_ring(a, g, theta, times, moment):
    """Build rates from stationary flows. No fitted correlation formula."""
    beta = iv.sqrt(1 - 2 * g * (1 - theta) / a ** 2)
    assert 0 < beta < 1 and 0 < theta < 1
    mu = [(1 - theta) / 4, theta / 2, (1 - theta) / 4] * 2
    f = [1, 1, 1, -1, -1, -1]
    J = a * beta / 4
    Q = [[0 * one for _ in f] for _ in f]
    for i in range(6):
        j = (i + 1) % 6
        b = beta if f[i] != f[j] else theta
        Q[i][j] = J * (1 + b) / (2 * b * mu[i])
        Q[j][i] = J * (1 - b) / (2 * b * mu[j])
    for i in range(6):
        Q[i][i] = -sum(Q[i])
    cost = 0 * one
    for i in range(6):
        assert 0 in sum(mu[j] * Q[j][i] for j in range(6))
        j = (i + 1) % 6
        p, q = mu[i] * Q[i][j], mu[j] * Q[j][i]
        assert p > q > 0 and 0 in p - q - J
        cost += (p - q) * iv.log(p / q)
    assert 1 in sum(mu) and 0 in sum(p * y for p, y in zip(mu, f))
    values = []
    for t in times:
        v, y = f, one
        for k in range(1, 33):
            v = [t / k * sum(c * z for c, z in zip(row, v)) for row in Q]
            y += moment(k)*sum(p * w * z for p, w, z in zip(mu, f, v))
        norm = 2 * t * sum(abs(c) for row in Q for c in row)
        tail = iv.exp(norm) * norm ** 33 / factorial(33)
        assert tail < eps * iv.mpf("1e-25")
        values.append(y + unit * tail)
    return cost, values


def band_moment(j):
    # Density 4 a / x^2 on [a, 4a/3]. The first moment is one.
    a = 1/(4*iv.log(4*one/3))
    if j == 1:
        return one
    return 4*a**j*((4*one/3)**(j-1)-1)/(j-1)


def band_target(t):
    # Exact real and imaginary coefficients of the successive powers of -1+i.
    x, y, result = 1, 0, one
    for k in range(1, 13):
        x, y = -x-y, x-y
        result += x*band_moment(k)*t**k/factorial(k)
    z = 4*t
    return result+unit*iv.exp(z)*z**13/factorial(13)


def high_cost(design):
    assert design in ("Uniform", "Band", "Tuned weights")
    uniform = design == "Uniform"
    band = design == "Band"
    p = 2-iv.sqrt(2)
    if band:
        r = 2+iv.sqrt(3)
        center, moment = band_target, band_moment
    elif uniform:
        r = 2+iv.sqrt(3)
        center = uniform_target
        moment = lambda j: (2**j)*one/(j+1)
    else:
        r = 2*iv.sqrt(2)
        center = lambda t: mean(speeds(p), lambda z: target(t*z))
        moment = lambda j: mean(speeds(p), lambda z: z**j)
    m1, m2, m3 = (moment(j) for j in range(1, 4))
    low = (1-center(h)-eps)/2
    loss = (r*(low+eps)-(1-center(r*h)-eps)/2)/2
    if band:
        overlap2 = (12-r)*loss/r**2
    elif uniform:
        overlap2 = 2*loss/r
    else:
        overlap2 = (p**2/(2*(1-p))+(1-p)**2/p)*loss
    assert 0 < overlap2 < low**2
    z = iv.sqrt(1-overlap2/low**2)
    lower = low*z*iv.log((1+z)/(1-z))/(h*m1)
    theta = h**(one/5)
    d = (1-theta)*eps
    g = (r+1)*(m3*h/3+d/(r*(r-1)*h**2))/m2
    a = 1 + (m2*g*h - m3*h**2/3 + d/h)/m1
    upper, vals = six_ring(a, g, theta, (h, r*h), moment)
    errors = [(c-center(t))/eps for c, t in zip(vals,(h, r*h))]
    assert -1 < errors[0] < 0 < errors[1] < 1 and lower < upper
    print(design,
          "lower", show(lower), "upper", show(upper),
          "signed errors",*[show(e) for e in errors])
    if band:
        assert iv.mpf("26.958148") < lower < upper < iv.mpf("27.515305")
    elif uniform:
        assert iv.mpf("26.771664") < lower < upper < iv.mpf("27.418073")
    else:
        assert iv.mpf("27.176921") < lower < upper < iv.mpf("27.493632")
    return lower, upper


def fast_ring(t, n):
    """Balanced square wave on a biased n-cycle, by its exact Fourier sum."""
    assert not n % 2
    value = 0 * one
    for j in range(1, n, 2):
        angle = iv.pi * j / n
        d = iv.sin(angle) ** 2
        value += (4 / (n ** 2 * d) * iv.exp(-6 * n * t * d)
                  * iv.cos(n * t * iv.sin(2 * angle)))
    return value


def low_cost(deterministic):
    if deterministic:
        law = [(one, one)]
        r, n, v, W = 2+iv.sqrt(3), 1024, one, 20
        def wave(t):
            return fast_ring(t, n)
    else:
        law = speeds(3*one/5)
        r, n, v, W = 2*iv.sqrt(2), 2**22, 2*one, 500
        def wave(t):
            y = v*t
            k = round(float(y.mid))
            distance = abs(y-k)
            assert distance < one/2
            return 1-4*distance+unit*4*iv.sqrt(3*y/n)
    def base(t, a):
        return mean(law, lambda z: iv.exp(-t*h*z*a))
    def slope(t, a):
        return mean(law, lambda z: -t*z*iv.exp(-t*h*z*a))
    def clock(t):
        return mean(law, lambda z: iv.exp(-h**3*t*z)*wave(t*z))
    c, d = clock(one), clock(r)
    x, y = [mean(law, lambda z: target(t*h*z)) for t in (one, r)]
    # a includes the reset rate h**2. The physical symmetric rate
    # on the two-state component is (a-h**2)/2.
    wmax = h**2*W
    assert 0 < wmax < 1
    lo, hi = one*99/100, one*101/100
    for w in (one*0, wmax):
        assert (1-w)*base(one, lo)+w*c > x > (1-w)*base(one, hi)+w*c
    a = iv.mpf([lo.a, hi.b])
    assert slope(one, a)<0 and a>h**2
    der = d-base(r, a) - slope(r, a)/slope(one, a)*(c-base(one, a))
    assert der < 0
    # At zero mass the first reading fixes a unique rate in [lo, hi].
    for _ in range(270):
        mid = (lo+hi)/2
        if base(one, mid) > x:
            lo = mid
        else:
            hi = mid
    assert base(one, lo) > x > base(one, hi)
    gap = base(r, iv.mpf([lo.a, hi.b]))-y
    assert gap > 0 and gap + wmax*der < 0
    upper = wmax*n*v*iv.log(2)/h
    print("Deterministic" if deterministic else "Weights 3/5, 2/5",
          "gap/h^2", show(gap/h**2), "derivative upper", show(der.b),
          "cost upper %.10e" % float(upper.b))
    assert upper < iv.mpf("1.420e-20" if deterministic else "2.908e-15")
    return upper



def constants():
    # Endpoint estimates in Sections 19 and 20.
    a, b, v = F(345, 100), F(37, 10), F(98, 100)

    def q3(r):
        return ((r+1)/5)**3*12/(r*(r-1))

    assert q3(a) > 1 and q3(F(4)) == 1
    assert q3(2+iv.sqrt(3)) > (one*9992/10000)**3
    assert 1/(3*b*(b-1)*(b+1)) < F(1, 100)
    assert 3*(4*v)**2/(4*(b*v-F(7, 2))) < 100
    assert 4*v**2/(2*(1-v)) < 100
    assert iv.sqrt(12*one/10000)+24*one/10000 < 38*one/1000
    assert F(3, 10) > 2*b*F(38, 1000)
    # Exact identities in Q(sqrt(2)), via expansion in the two coordinates.
    def prod(x, y):
        a, b = x
        c, d = y
        return (a*c + 2*b*d, b*c + a*d)

    def scale(n, x):
        return tuple(n*y for y in x)

    z, r, p, q = (0, 1), (0, 2), (2, -1), (-1, 1)
    assert r == scale(2, z) and prod(r, z) == (4, 0)
    assert prod(r, p) == scale(4, q) and prod(r, q) == scale(2, p)
    assert (p[0]+q[0], p[1]+q[1]) == (1, 0)

    def dist(t):
        d = abs(t-round(float(t.mid)))
        assert d < one/2
        return d

    z = iv.sqrt(2)
    for v, sign in ((201*one/100, 1), (708*one/100, -1)):
        d1, d2 = dist(v), dist(z*v)
        assert 0 < d1 < one/8 and 0 < d2 < one/4
        assert sign*(d2-z*d1) > 0
        for p in (2-z, 2-z+sign*one/1000):
            gap = mean(speeds(p), lambda u: dist(2*z*v*u)-2*z*dist(v*u))
            assert 0 in gap-(2*z+2)*(p-(2-z))*(d2-z*d1)
    r = 2+iv.sqrt(3)
    a = 1/(4*iv.log(4*one/3))
    assert a > 869*one/1000 and a*4/3 < 11587*one/10000
    assert 2 < r*3/4 and r*4/3 < 5
    c = (r-1)/2
    assert 0 in c*3+1-r*c and 0 in 1+2*c-r
    assert c > 4*one/3 and 0 in r*(1-1/r)-(2/r+3*(1-1/r))
    assert 0 in band_moment(2)-4*a**2/3
    assert 0 in band_moment(3)-14*a**3/9
    assert 0 in band_moment(3)**2/band_moment(2)**3-49*one/48
    print("Design constants, partition identities and both rotation signs passed")


def check_band():
    """Test length bias by quadrature, then round on 1 to 256 cells."""
    nodes, weights = np.polynomial.legendre.leggauss(40)
    nodes, weights = (nodes+1)/2, weights/2
    a = 1/(4*np.log(4/3))
    end = 4*a/3
    tol = 2e-12

    def integrate(f, lo=a, hi=end):
        x = lo+(hi-lo)*nodes
        return (hi-lo)*np.dot(weights, 4*a*f(x)/x**2)

    for r in (3., 3.1, 3.5, 2+sqrt(3), 3.99, 4.):
        stop = 4*a/r
        for f in (np.ones_like, np.cos, lambda x: x**2, lambda x: x**7,
                  lambda x: np.exp(-x)*np.sin(3*x)):
            total = integrate(lambda x: 3*f(r*x/3), a, stop)
            total += integrate(lambda x: 4*f(r*x/4), stop, end)
            assert abs(total-r*integrate(f)) < tol
    r = 2+sqrt(3)
    for n in (1, 2, 3, 4, 8, 16, 32, 64, 128, 256):
        grid = np.linspace(a, end, n+1)
        masses = np.zeros(n+1)
        for k, (left, right) in enumerate(zip(grid, grid[1:])):
            masses[k] += integrate(lambda x: (right-x)/(right-left), left, right)
            masses[k+1] += integrate(lambda x: (x-left)/(right-left), left, right)
        assert abs(masses.sum()-1) < tol and abs(masses @ grid-1) < tol
        assert n*min(masses) >= 3/8-tol
        assert abs(masses @ np.cos(grid)-integrate(np.cos)) <= (a/(3*n))**2/8+tol
        j = np.arange(3*n, 4*n+1)
        assert np.max(abs(grid*(3*n/a)-j)) < tol
        d = abs(r*j-np.rint(r*j))
        assert np.min(d[:-1]+d[1:]) >= 4-r-tol
        assert masses @ d >= 3*(4-r)/16-tol
    print("Length-biased partitions and 10 rounded clocks passed")


def matrix_tests():
    """Floating-point stress tests, independent of the interval examples."""
    rng = Random(20261216)
    tol = 2e-11
    tests = 0
    nodes, weights = np.polynomial.legendre.leggauss(32)
    nodes, weights = (1+nodes)/2, weights/2
    for trial in range(64):
        n = 4 + trial % 7
        cut = 1 + trial % (n-1)
        mu = np.array([rng.uniform(.5, 1.5) for _ in range(n)])
        mu[:cut] /= 2*mu[:cut].sum()
        mu[cut:] /= 2*mu[cut:].sum()
        sign = np.where(np.arange(n) < cut, 1., -1.)
        cross = sign[:, None] != sign[None, :]
        # Symmetric traffic plus oriented cycles gives nonuniform stationary laws.
        flows = np.array([[rng.uniform(.01, 1.) for _ in mu] for _ in mu])
        flows += flows.T
        np.fill_diagonal(flows, 0.)
        for _ in range(n):
            order = rng.sample(range(n), rng.randint(3, n))
            flows[order, order[1:]+order[:1]] += rng.uniform(.1, 8.)
        Q = flows/mu[:, None]
        np.fill_diagonal(Q, -Q.sum(axis=1))
        Q *= 10**rng.uniform(-3, .45)/max(-Q.diagonal())
        assert abs(mu @ sign) < tol and np.linalg.norm(mu @ Q) < tol
        adj = Q.T*mu/mu[:, None]
        D = np.sqrt(Q*adj)
        np.fill_diagonal(D, Q.diagonal())
        sigma = np.sum(mu[:, None]*Q*np.log(Q/adj))
        assert sigma > 0

        def flip(t):
            return mu @ (expm(t*Q)*cross).sum(axis=1)

        def overlap(t):
            return (expm(t*D)*cross).sum(axis=1)

        def integral(t):
            # Upper right block is the integral of the physical semigroup.
            block = np.zeros((n+1, n+1))
            block[:n, :n], block[:n, n] = Q, sign
            return (t-(mu*sign) @ expm(t*block)[:n, n])/2

        a, b = sorted(rng.uniform(.4, 1.7) for _ in range(2))
        P = expm(a*Q)
        U, V = P*(~cross), P*cross
        u, v, vb = flip(a), overlap(a), overlap(b)
        T = mu @ v
        for t in (a, b, a+b, 2*b):
            for generator in (Q, adj):
                f = expm(t*generator) @ sign
                d1 = generator @ f
                d2 = (mu*sign) @ (generator @ d1)
                assert t*t*(mu @ (d1*d1)) <= 2*(t*sigma+1-mu @ (f*f))+tol
                assert t*t*abs(d2) <= 4*t*sigma+8*(1-((mu*sign) @ f)**2)+tol
        L2 = (2*u-flip(2*a))/2
        assert mu @ (v*v) <= L2+tol
        joint = (u+flip(b)-flip(a+b))/2
        assert abs(mu @ V @ (expm(b*Q)*cross).sum(axis=1)-joint) < tol
        assert mu @ (v*vb) <= joint+tol
        K = expm((b-a)*D)*(~cross)
        assert np.all(K @ v <= vb+tol)
        prob = rng.uniform(.1, .9)
        avg_u, avg_T = prob*u+(1-prob)*flip(b), prob*T+(1-prob)*(mu @ vb)
        x = sqrt(max(0., 1-(avg_T/avg_u)**2))
        assert 2*avg_u*x*atanh(x) <= (prob*a+(1-prob)*b)*sigma+tol

        j = 2 + trial % 6
        loss = (j*u-flip(j*a))/2
        total = 0.
        for first, second in combinations(range(j), 2):
            row = mu
            for k in range(j):
                row = row @ (V if k in (first, second) else U)
            exact = row.sum()
            total += exact
            ell = second-first-1
            assert T <= (sqrt(exact)+2*sqrt(u*loss)
                         + sqrt(ell*loss*(u+a*sigma/2))+tol)
            tests += 1
        assert total <= loss+tol

        m = 1 + trial % 5
        k = int(m*b/a)
        tm = mu @ overlap(m*b)
        budget = k*u+flip(m*b-k*a)+m*b*sigma/2
        assert k*T-tm <= 2*k*sqrt(L2*budget)+tol
        assert tm <= m*(mu @ vb)+tol
        r = rng.uniform(1.1, 4.2)
        drop = integral(1.)-integral(r)/r**2
        quad = 0.
        for node, weight in zip(nodes, weights):
            t = 1+(r-1)*node
            quad += weight*(2*integral(t)-t*flip(t))/t**3
        assert drop > -tol and abs(drop-(r-1)*quad) < tol
    print(f"64 stationary generators, {tests} exact two-flip patterns, "
          "overlap transfers, curvature and uniform integrals passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    constants()
    check_band()
    for design in ("Uniform", "Band", "Tuned weights"):
        high_cost(design)
    low_cost(True)
    low_cost(False)
    matrix_tests()
