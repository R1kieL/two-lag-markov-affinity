"""Finite checks for ordered.tex. Run with the parent project's dependencies."""
from fractions import Fraction as F
from itertools import product
from math import pi, tan

import numpy as np
from scipy.linalg import eigh, expm
from scipy.optimize import brentq
from scipy.sparse.csgraph import dijkstra
from scipy.sparse import csr_matrix


def two_paths():
    """Use rational gains in units of pi. Test both extremes independently."""
    cases = swap_errors = 0
    for lc, ld in product((F(9, 10), F(17, 18), F(1)), repeat=2):
        for x, y in product((F(1, 5), F(1, 2), F(5, 6)), repeat=2):
            tc, td = x*lc, y*ld
            for d in (ld-1, 1-lc, (ld-lc)/2, ld-1-F(1, 100), 1-lc+F(1, 100)):
                gain = d-td+tc
                values = [gain+u+v for u in (td, td-ld) for v in (-tc, lc-tc)]
                valid = max(map(abs, values)) <= 1
                assert valid == (ld-1 <= d <= 1-lc)
                swap_errors += valid != (lc-1 <= d <= 1-ld)
                cases += 1
    assert swap_errors > 0
    print(f"Two path signs: {cases} exact cases, swapped endpoints fail {swap_errors}.")


def graph_example(n):
    """Directed edge list for the two cycles, gain as a fraction of pi."""
    c = list(range(n))
    large = [0]+list(range(n, 2*n-1))+[n-1]
    d = large[:]
    for j in reversed(range(n-1)):
        d.extend([2*n-1+j, j])
    assert d.pop() == 0
    t = [F(n-1, n*n)]*n+[F(1, 2*n*(n-1))]*(2*n-2)
    gains = {}
    for order, times in ((c, [F(1, n)]*n), (d, t)):
        assert sum(times) == 1 and len(set(order)) == len(order)
        for (u, v), w in zip(zip(order, order[1:]+order[:1]), times, strict=True):
            assert (u, v) not in gains
            gains[u, v], gains[v, u] = w, -w
    return gains


def check_cycles(n):
    """Enumerate every undirected simple cycle without using the classification."""
    gains = graph_example(n)
    adj = {}
    for u, v in gains:
        adj.setdefault(u, []).append(v)
    count = 0
    for start in adj:
        stack = [([start], F())]
        while stack:
            path, total = stack.pop()
            u = path[-1]
            for v in adj[u]:
                value = total+gains[u, v]
                if v == start and len(path) >= 3 and path[1] < u:
                    assert abs(value) <= 1
                    count += 1
                elif v > start and v not in path:
                    stack.append((path+[v], value))
    assert count == 2**n+n
    return count


def energy(z, steps):
    return np.sum(np.abs(np.roll(z, -1)-z)**2/steps)


def profile(z, steps):
    """Integrate the piecewise affine profile exactly apart from roundoff."""
    assert abs(steps.sum()-1) < 2e-14 and steps.min() > 0
    dz = np.roll(z, -1)-z
    mean = (steps @ (z+dz/2))
    e = energy(z, steps)
    r = np.sqrt(e)/(2*pi)
    coupling = dz.real @ (z.imag+dz.imag/2)*2
    q = 1-2*pi*coupling/e
    assert q > 0 and np.sum(steps**3) < 4*q
    return mean, r, q


def overlap(n):
    x = np.exp(-2j*pi*np.arange(n)/n)
    t = np.full(n, 1/n)
    big = 1+n*(x-1)
    ret = np.empty(2*n-2, dtype=complex)
    ret[::2] = x[:0:-1]
    ret[1::2] = (x[:0:-1]+x[-2::-1])/2
    z = np.r_[big, ret]
    h = np.r_[np.full(n, (1-1/n)/n), np.full(2*n-2, 1/(2*n*(n-1)))]
    assert abs(z[0]-x[0]) == 0 and np.array_equal(z[n::2], x[:0:-1])
    w, r, q = profile(x, t)
    W, R, Q = profile(z, h)
    assert abs(w-W)+abs(r-R) > r
    return q, Q, R/r


def test_profile():
    count = sum(check_cycles(n) for n in range(4, 11))
    print(f"Overlap: {count} simple cycles checked exactly on seven graphs.")
    last = 1.
    print("  n          q_C          q_D           R_D/R_C")
    for n in (8, 32, 128, 512, 2048, 8192):
        q, Q, ratio = overlap(n)
        assert max(q, Q) < last
        assert abs(ratio/n-1) < 2/n
        last = max(q, Q)
        print(f"{n:5d}  {q:12.6g} {Q:12.6g}  {ratio:14.7f}")


def cycle_test():
    """Check the sign, scale and coefficient in the vertex quadrature."""
    a, b = .51, 1.14
    for offset in (0j, 3+2j, 2e3-4e3j):
        last = np.inf
        for n in (24, 96, 384):
            s = np.arange(n, dtype=float)/n
            steps = (1+.45*np.cos(2*pi*s))/n
            t = np.cumsum(steps)-steps
            u = np.exp(-2j*pi*t)
            z = u+offset
            W, R, q = profile(z, steps)
            S, A = abs(W)+R, max(a, b)
            h = R/S
            P = (b*u.real*z.imag-a*u.imag*z.real)/(A*S)
            cost = []
            for sign in (-1, 1):
                psi = h*np.maximum(0, sign*P)
                y = z*psi*sign
                dz, dy = np.roll(z, -1)-z, np.roll(y, -1)-y
                exact = 2*np.sum((b*dz.real*dy.imag-a*dz.imag*dy.real)/steps)/energy(z, steps)
                w = (steps+np.roll(steps, 1))/2
                trial = (2*A/h)*(w @ (sign*P*psi))
                assert exact > 0 and abs(exact-trial) < 5*np.sqrt(q)
                cost.append(abs(exact-trial))
            assert max(cost) < last
            last = max(cost)
        print("Angular test: offset", offset, "last absolute error", last)

def stack(a, n, layers, scale):
    """Smooth angular carriers with very uneven conductance on each seam."""
    def crossing(x):
        u = x-a
        mean = 0.5-u/12+u**3/720 if abs(u) < 1e-4 else 1/u-1/np.expm1(u)
        return 2*x*mean-1

    b = brentq(crossing, .5, 1.5)
    assert abs(a-b) > .01
    M = np.sqrt(a*b)*(np.exp(-a)-np.exp(-b))/(b-a)
    d = 2*pi/n
    x, y = np.cos(d*np.arange(n)), np.sin(d*np.arange(n))
    D = a*x*x+b*y*y
    t = tan(d/2)*(b-a)*x*y/D
    c = np.cumprod((1-t)/(1+t))
    assert abs(c[-1]-1) < 1e-12
    mu = (1-np.cos(d))*(c+np.roll(c, 1))/D
    p = pi/np.sum(1/c)
    size = n*layers
    weights = np.linspace(1., 2., layers)
    mass = np.kron(weights, mu)
    conductance = np.zeros((size, size))
    flow = np.zeros_like(conductance)
    for r in range(layers):
        for i in range(n):
            u, v = r*n+i, r*n+(i+1) % n
            conductance[u, v] = conductance[v, u] = c[i]*weights[r]
            flow[u, v], flow[v, u] = p*weights[r], -p*weights[r]
            if r and (3*i+r) % 7 != 0:
                k = ((i*i+3*r*i+1) % 11)-5
                conductance[u, u-n] = conductance[u-n, u] = scale*10**(k/3)
    assert np.max(abs(flow.sum(axis=1))) < 1e-13
    # Each angular gain equals the increment of the same lifted angle on
    # every ring. A simple curve in this planar annulus winds at most once.
    assert abs(np.sum(p/c)-pi) < 2e-14
    root = np.sqrt(mass)
    h = (np.diag(conductance.sum(axis=1))-conductance)/np.outer(root, root)
    skew = flow/np.outer(root, root)
    f = np.tile(x, layers)*root
    g = np.tile(-y, layers)*root
    f /= np.linalg.norm(f)
    g /= np.linalg.norm(g)
    assert max(np.linalg.norm(h @ f-a*f), np.linalg.norm(h @ g-b*g)) < 2e-8
    vals, basis = eigh(h)
    u = vals-a
    kernel = np.empty_like(u)
    small = abs(u) < 1e-6
    kernel[small] = 1-u[small]/2+u[small]**2/6
    kernel[~small] = -np.expm1(-u[~small])/u[~small]
    result = basis @ (np.exp(-a)*kernel*(basis.T @ (skew @ f)))
    gap = 1-(np.linalg.norm(result)/M)**2
    assert 0 < gap < 1
    assert abs(g @ result/M-g @ (skew @ f)/np.sqrt(a*b)) < 1e-8
    # Independent response from a block exponential and direct physical rates.
    if layers <= 3:
        mat = np.block([[-h, skew], [np.zeros_like(h), -h]])
        direct = expm(mat)[:size, size:] @ f
        assert np.linalg.norm(result-direct) < 1e-8
    bias = .04
    eta = np.divide(flow, conductance, out=np.zeros_like(flow), where=conductance > 0)
    chi = np.ones_like(flow)
    keep = eta != 0
    chi[keep] = bias*eta[keep]/np.tanh(bias*eta[keep])
    flux = conductance*chi+bias*flow
    Q = (flux-np.diag(flux.sum(axis=1)))/mass[:, None]
    assert abs(mass @ Q).max() < 1e-9
    assert np.allclose(np.log(flux[keep]/flux.T[keep]), 2*bias*eta[keep], atol=1e-13)
    return float(gap)


def metric_check():
    """Compare the one-sided extension on a graph with zero distances."""
    n = 72
    u = np.exp(-2j*pi*np.arange(n)/n)
    z = np.r_[u, u, u+2]
    size = len(z)
    edges = [(m*n+i, m*n+(i+1) % n, 2*pi/n) for m in range(3) for i in range(n)]
    edges += [(i, i+n, 0) for i in (0, 1, 4, 8, 50, 60)]
    edges += [(n, 2*n+n//2, 0), (n+1, 2*n+n//2-1, 0)]
    lengths = [(abs(z[i]-z[j])+charge)/max(abs(z[i]), abs(z[j])) for i, j, charge in edges]
    idx = np.array([(i, j) for i, j, _ in edges])
    graph = csr_matrix((np.minimum(1., lengths), idx.T), shape=(size, size))
    dist = dijkstra(graph, directed=False)
    assert dist[1, 1+n] == 0 and np.isfinite(dist).all()
    h = np.repeat([1., 1., 1/3], n)
    vec = np.tile(u, 3)
    P = (vec.real*z.imag-.4*vec.imag*z.real)*h
    for s in (1, -1):
        bound = h*(s*P > 0)
        psi = np.minimum(.5, np.min(bound[None, :]+dist/.09, axis=1))
        assert ((0 <= psi) & (psi <= h)).all()
        assert (s*P*psi >= 0).all() and (s*P*psi).mean() > .02
        assert (np.abs(psi[:, None]-psi[None, :]) <= dist/.09+1e-12).all()
        for i, j, charge in edges:
            assert abs(z[i]*psi[i]-z[j]*psi[j]) <= (1+1/.09)*(abs(z[i]-z[j])+charge)+1e-12
    print("Both signs of the metric test passed, including coincident vertices.")


def quartic():
    """Integrate the circle coefficients using dense periodic quadrature."""
    rng = np.random.default_rng(324823)
    t = (np.arange(32)+.25)*2*pi/32
    for _ in range(240):
        cx, cy, r, a, b = rng.uniform(.03, 3, size=5)
        cx, cy = cx-1, cy-1
        x, y = cx+r*np.cos(t), cy-r*np.sin(t)
        dx, dy = -r*np.sin(t), -r*np.cos(t)
        fprime = 2*(a*x*dx+b*y*dy)
        sprime = 2*(x*dx+y*dy)
        values = [fprime*sprime, 3*x*x*dx*dx, dx*(dx*y*y+2*x*y*dy),
                  dy*(dy*x*x+2*x*y*dx)]
        integrals = 2*np.mean(values, axis=1)/r**2
        expected = [4*(a*cx**2+b*cy**2), 3*(cx**2+r*r/4), cy**2+r*r/4, cx**2+r*r/4]
        np.testing.assert_allclose(integrals, expected, rtol=3e-13, atol=1e-13)
    print("Four quartic coefficients on 240 circles passed.")


def corrected_networks():
    """Directly solve for the potential and compare signed derivatives."""
    rng = np.random.default_rng(303191)

    def lap(c):
        return np.diag(c.sum(axis=1))-c

    def solve(matrix, rhs):
        return np.r_[0., np.linalg.solve(matrix[1:, 1:], rhs[1:])]

    trials = 0
    for n in (5, 8, 13, 23):
        for _ in range(10):
            c = rng.uniform(.1, 1., (n, n))
            c = np.triu(c, 1)
            c += c.T
            flow = np.zeros_like(c)
            for _ in range(2*n):
                ids = rng.choice(n, rng.integers(3, n+1), replace=False)
                flow[ids, np.roll(ids, -1)] += rng.uniform(.2, 1.)
            flow -= flow.T.copy()
            eta = np.divide(flow, c, out=np.zeros_like(flow), where=c > 0)
            eta *= .99*pi/(n*abs(eta).max())
            flow = c*eta
            # Every original simple-cycle gain is strictly below pi by size.
            weights = rng.lognormal(0., 1.5, n)
            weights /= np.sum(weights)
            H = lap(c)/weights[:, None]
            B = flow/weights[:, None]
            u, v = rng.normal(size=(2, n))
            a, b = .41, 1.7
            f, S = a*u**2+b*v**2, u**2+v**2
            avg = (f[:, None]+f)/2
            det = np.outer(v, u)-np.outer(u, v)
            G = v*(H @ u)-u*(H @ v)
            rhs = flow @ f
            pressure = solve(lap(c), rhs)
            derivative = pressure @ (weights*G)
            np.testing.assert_allclose(weights*(B @ f), rhs, atol=1e-12)
            np.testing.assert_allclose(derivative, np.sum(np.triu(
                c*(pressure-pressure[:, None])*det, 1)), atol=2e-12)
            delta2 = (u-u[:, None])**2+(v-v[:, None])**2
            # Test the factor one half and both edge signs in Section 17.
            lhs = u @ lap(c) @ (u*f)+v @ lap(c) @ (v*f)
            np.testing.assert_allclose(lhs, np.sum(np.triu(c*avg*delta2, 1))
                                       +.5*f @ lap(c) @ S, rtol=1e-12)
            assert abs(v @ flow @ (f*u)-u @ flow @ (f*v) -
                       2*np.sum(np.triu(flow*avg*det, 1))) < 3e-12
            residual = flow @ (u*u)-2*u*(flow @ u)
            np.testing.assert_allclose(residual, (flow*(u-u[:, None])**2).sum(axis=1),
                                       atol=1e-11)
            steps = []
            for sign in (1, -1):
                s = sign*2e-4/np.max(f)
                c1 = (1+s*avg)*c
                potential = solve(lap(c1), .5*s*rhs)
                raw = c1*eta
                exact = c1*(eta+potential-potential[:, None])
                assert abs(exact.sum(axis=1)).max() < 2e-13
                assert abs(raw.sum(axis=1)).max() > 1e-11
                # Summing fundamental triangles through zero spans every cycle.
                change = np.divide(exact, c1, out=np.zeros_like(c1), where=c1 > 0)-eta
                assert abs(change+change[0, :, None]+change[:, 0][None, :]).max() < 5e-14
                steps.append(2*v @ (exact-raw) @ u/s)
                trials += 1
            np.testing.assert_allclose(np.mean(steps), derivative, rtol=1e-7, atol=1e-8)
    print("Balanced perturbations and mixed derivative on", trials, "networks/signs.")


def spectator():
    """A very slow product coordinate alone contributes zero to both sources."""
    n = 9
    c = np.roll(np.eye(n), 1, axis=1)
    lap = 2*np.eye(n)-c-c.T
    skew = (c-c.T)*pi/n
    t = np.arange(n)*2*pi/n
    for slow in (1e-3, 1e-7, 1e-11):
        h = np.kron(lap, np.eye(2))+np.kron(np.eye(n), slow*np.array([[1, -1], [-1, 1]]))
        B = np.kron(skew, np.eye(2))
        u = np.repeat(np.cos(t), 2)
        v = np.repeat(-np.sin(t)+.17*np.cos(2*t), 2)
        odd = np.tile([1., -1.], n)
        np.testing.assert_allclose(h @ odd, 2*slow*odd, atol=2e-15)
        for source in (B @ (.41*u**2+1.7*v**2), v*(h @ u)-u*(h @ v)):
            assert np.linalg.norm(source) > .1
            assert abs(source @ odd) < 2e-14
    print("Independent slow factors give zero projection for both sources.")


def quantizer(z, levels):
    """Return p and its derivative in Section 21, for varying input alphabets."""
    centers = np.unique(np.r_[levels, 0.])
    slot = np.searchsorted(centers, z)
    exterior = (slot == 0) | (slot == len(centers))
    nearest = centers[np.clip(slot, 0, len(centers)-1)]
    v = z-nearest
    out, grad = v*v/2, v.copy()
    if (~exterior).any():
        j = slot[~exterior]
        a, b = centers[j-1], centers[j]
        t = (z[~exterior]-a)/(b-a)
        out[~exterior] = (b-a)**2*t*t*(1-t)**2/2
        grad[~exterior] = (b-a)*t*(1-t)*(1-2*t)
    return out, grad


def rotation():
    rng = np.random.default_rng(71211)
    tested = 0
    for m in (2, 3, 5, 9, 12):
        for scale in (1e-5, 1., 1e5):
            alphabet = np.r_[-1., scale, rng.normal(size=m-2)]
            nodes = np.unique(np.r_[alphabet, 0.])
            w = np.sort(np.r_[rng.normal(size=900), rng.normal(size=900)*scale, nodes])
            p, grad = quantizer(w, alphabet)
            dist = np.abs(w[:, None]-nodes).min(axis=1)
            assert (p >= dist**2/8-1e-10*(1+p)).all()
            assert (p <= dist**2/2+1e-10*(1+p)).all()
            assert (abs(np.diff(grad)) <= np.diff(w)+2e-10).all()
            assert (abs(quantizer(nodes, alphabet)[0]) < 1e-20).all()
            z = rng.normal(size=2)*scale
            t = np.arange(4096)*2*pi/4096
            val = quantizer(z[0]*np.cos(t)+z[1]*np.sin(t), alphabet)[0].mean()
            assert val > (z @ z)/(12*pi*(m+1)**2)
            tested += 1
    # a=b=1. A single uniform ring gives the centered first mode, q=gamma.
    for n in (8, 17, 32, 128):
        u = np.arange(n)*2*pi/n
        gamma = (pi/n)/tan(pi/n)
        x, y = np.sqrt(2)*np.cos(u), -np.sqrt(2)*np.sin(u)
        eta = pi/n
        c = 1/(2*n*(1-np.cos(2*pi/n)))
        j = c*eta
        for t in np.arange(23)*2*pi/23:
            w = x*np.cos(t)+y*np.sin(t)
            dw = -x*np.sin(t)+y*np.cos(t)
            _, grad = quantizer(w, x)
            directed = j*n*(np.roll(w, -1)-np.roll(w, 1))
            np.testing.assert_allclose(directed, gamma*dw, rtol=1e-10, atol=1e-12)
            diffs = np.roll(w, -1)-w
            assert c*eta**2*(diffs @ diffs) <= 32*pi*pi*(1-gamma)
            assert abs(grad @ directed/n) <= .5*j*(diffs @ diffs)+1e-12
            tested += 1
    print("Rotation and moving-alphabet diagnostics:", tested)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    two_paths()
    test_profile()
    cycle_test()
    metric_check()
    quartic()
    corrected_networks()
    spectator()
    rotation()
    for decay in (.35, 2.4):
        gaps = [stack(decay, 22, layers, level) for layers, level in
                ((1, 0.), (3, .003), (3, 30.), (7, 300.))]
        assert np.ptp(gaps) < 2e-8
        print("Irregular stacks at a =", decay, "relative squared deficits", gaps)
