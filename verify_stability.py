"""Numerical and rational checks for the near-saturation results.

Only NumPy and SciPy are required. The scalar examples are synthetic.
The arguments in paper/stability.tex establish the uniform claims.
"""

from fractions import Fraction as F
from math import atan, atanh, cos, exp, pi, sin, sqrt, tan
from typing import NamedTuple

import numpy as np
from scipy.linalg import eigvalsh, expm, solve
from scipy.optimize import brentq
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply


class Ring(NamedTuple):
    n: int
    beta: float
    phi: float
    theta: float
    loss: float
    y: float
    forward: float
    reverse: float
    diss: float


def target(n, beta=1/3):
    phi = 2*n*atanh(beta)
    theta = atan(beta/tan(pi/n))
    loss = theta/tan(theta)
    escape = loss/(1-cos(2*pi/n))
    return Ring(n, beta, phi, theta, loss, exp(-loss)*sin(theta),
                escape*(1+beta)/2, escape*(1-beta)/2, phi*escape*beta/n)


def ring_matrix(r):
    eye = np.eye(r.n)
    return (r.forward*(np.roll(eye, 1, axis=1)-eye)
            + r.reverse*(np.roll(eye, -1, axis=1)-eye))


def dissipation(q, mu):
    p = mu[:, None]*q
    i, j = np.where(np.triu(p, 1) > 0)
    assert (p[j, i] > 0).all()
    return ((p[i, j]-p[j, i])*np.log(p[i, j]/p[j, i])).sum()


def moments(q, mu, f):
    assert abs(mu.sum()-1) < 1e-11 and mu.min() > 0
    assert abs(mu@f) < 1e-11 and abs(mu@(f*f)-1) < 1e-11
    assert np.linalg.norm(mu@q, np.inf) < 1e-9
    assert np.linalg.norm(q.sum(1), np.inf) < 1e-9
    values = expm_multiply(csr_matrix(q), f, start=0, stop=2, num=3)
    _, first, second = values@(mu*f)
    return first, second, first**2-second


def chain(m, r):
    """A path of m oriented triangles. The first m+1 entries are the spine."""
    assert m % 2 == 0 and r.n == 3
    mu = np.r_[np.full(m+1, 3/(4*m)), np.full(m, 1/(4*m))]
    mu[[0, m]] /= 2
    z = np.r_[(-1.)**np.arange(m+1)*(1+1j/sqrt(3)),
              (-1.)**np.arange(m)*(-1+1j*sqrt(3))]
    p = np.zeros((2*m+1, 2*m+1))
    for i in range(m):
        tip = m+1+i
        for a, b in ((i, i+1), (i+1, tip), (tip, i)):
            p[a, b] = r.loss*(1+r.beta)/(8*m)
            p[b, a] = r.loss*(1-r.beta)/(8*m)
    return (p-np.diag(p.sum(1)))/mu[:, None], mu, z


def passive(q, mu, f, fraction, conductance):
    size = len(mu)
    p = np.zeros((size+1, size+1))
    p[:-1, :-1] = fraction*mu[:, None]*q
    p[0, -1] = p[-1, 0] = conductance
    p[0, 0] -= conductance
    p[-1, -1] -= conductance
    weights = np.r_[fraction*mu, 1-fraction]
    return p/weights[:, None], weights, np.r_[f/sqrt(fraction), 0.]


def check_examples():
    assert F(3, 2)-F(3, 8) == F(9, 8)
    # Per triangle the conditional masses and the ratio to the ring flux.
    assert F(3, 4)+F(1, 4) == 1
    assert F(1, 8)*3*3 == F(9, 8)
    for beta in (0.08, 1/3, 0.90):
        r = target(3, beta)
        previous = None
        for m in (2, 8, 32, 128, 512):
            q, mu, psi = chain(m, r)
            f = psi.real
            assert np.all(np.abs(f) == 1)
            assert abs(mu@(psi**2)) < 1e-12
            assert abs(mu@abs(psi)**2-2) < 1e-12
            residual = -q@psi-(r.loss+1j*r.theta)*psi
            assert np.max(abs(np.delete(residual, [0, m]))) < 1e-12
            assert np.min(abs(residual[[0, m]])) > 0.1
            first, second, d = moments(q, mu, f)
            assert abs(dissipation(q, mu)/r.diss-9/8) < 2e-12
            error = max(abs(observed-exp(-j*r.loss)*cos(j*r.theta))
                        for j, observed in enumerate((first, second), 1))
            if previous is not None:
                assert error*3 < previous
            assert 0 < m*error < 1 and d < r.y**2
            previous = error
            if beta == 1/3:
                print(f"  m={m:3d}   d/Y^2={d/r.y**2:.9f}   m*correlation error={m*error:.8f}")
        q, mu, psi = chain(20, r)
        for fraction in (0.125, 0.6):
            pair = passive(q, mu, psi.real, fraction, 1e-8)
            moments(*pair)
            assert abs(pair[1]@(pair[2]**4)-1/fraction) < 1e-12
            assert abs(dissipation(*pair[:2])/r.diss-fraction*9/8) < 1e-12
    for n in (4, 5, 6, 8, 13):
        r = target(n)
        q, mu = ring_matrix(r), np.ones(n)/n
        phi = pi/4 if n == 4 else 0
        chi = 1 if n == 4 else 1.5
        f = sqrt(2)*np.cos(phi-2*pi*np.arange(n)/n)
        assert abs(moments(q, mu, f)[2]-r.y**2) < 1e-12
        for frac in (0.11, 0.6, 0.9):
            errors = []
            for bridge in (1e-4, 1e-6, 1e-8):
                mix = passive(q, mu, f, frac, bridge)
                errors.append(abs(moments(*mix)[2]-r.y**2))
                m4 = mix[1]@(mix[2]**4)
                assert abs(m4-chi/frac) < 1e-12
                assert abs(dissipation(*mix[:2])*m4/r.diss-chi) < 1e-11
            assert errors[-1] < 1e-7 and errors[-1] < errors[0]/1000
    print("Verified binary triangle chains, passive states and 45 diluted ring models.")

def check_cycle_spectrum(rng):
    cases = 0
    for n in range(3, 16):
        eye = np.eye(n)
        bmat = np.roll(eye, 1, axis=1)-eye
        form = 1j*(bmat-bmat.T)
        for _ in range(24):
            forces = rng.uniform(0.005, 4., n)
            bias = np.tanh(forces/2)
            k = np.tanh(forces.mean()/2)/tan(pi/n)
            hmat = (bmat.T/bias)@bmat
            top = eigvalsh(form[1:, 1:], hmat[1:, 1:])[-1]
            root = brentq(lambda x: np.arctan(bias/x).sum()-pi, 1e-14, 2*k)
            assert abs(top-root) < 1e-10
            defect = 1-np.arctan(bias/k).sum()/pi
            assert 0 <= defect <= 1-top/k+1e-10
            cases += 1
    print(f"Verified {cases} weighted-cycle sector roots by generalized eigenvalues.")


def check_fast_twins():
    r = target(5)
    n = r.n
    ring = ring_matrix(r)
    f = np.tile(sqrt(2)*np.cos(2*pi*np.arange(n)/n), 2)
    mu = np.ones(2*n)/(2*n)
    lift = np.vstack([np.eye(n)]*2)
    prev = None
    print("Fast reversible copies")
    for speed in (20, 200, 2000, 20000):
        out = speed*np.eye(n)
        q = np.block([[2*ring-out, out], [out, -out]])
        p = expm(q)
        agg = np.linalg.norm(p@lift-lift@expm(ring), 'fro')/sqrt(2*n)
        rate = np.linalg.norm(q@lift-lift@ring, 'fro')/sqrt(2*n)
        d = (f@p@f/(2*n))**2-f@p@p@f/(2*n)
        deficit = 1-sqrt(d)/r.y
        mixing = eigvalsh(-(q+q.T)/2)[1]
        assert mixing > r.loss/2 and rate > 1
        assert abs(dissipation(q, mu)-r.diss) < 1e-11
        if prev is not None:
            assert 0 < agg < prev[0]/8 and 0 < deficit < prev[1]/8
            assert abs(rate-prev[2]) < 1e-10
        prev = agg, deficit, rate
        print(f"  speed={speed:5d}  deficit={deficit:.8f}  lag={agg:.8f}  rate={rate:.6f}")


def polygon_potential(z, edges, cap):
    # Shortest paths from a common zero-cost source. Both directions of
    # every edge are used, irrespective of which has positive current.
    area = np.imag(z[edges[0]].conj()*z[edges[1]])
    budget = abs(z[edges[0]]-z[edges[1]])**2/(2*tan(pi/cap))
    dist = np.zeros(len(z))
    for _ in range(len(z)-1):
        old = dist.copy()
        np.minimum.at(dist, edges[1], old[edges[0]]+area+budget)
        np.minimum.at(dist, edges[0], old[edges[1]]-area+budget)
    assert np.max(abs(dist[edges[1]]-dist[edges[0]]-area)-budget) < 1e-9
    return dist


def check_filter_and_potential(rng):
    # Nonuniform masses, currents and edge bias on several overlapping
    # cycle families. A smaller affinity is also allowed.
    samples = 0
    tightest = 0.
    for n in (3, 4, 5, 7, 10):
        r = target(n)
        for rep in range(36):
            scale = (0.001, 0.02, 0.1, 0.3)[rep % 4]
            arms = 3
            # For n>=4 the three parallel length-two paths and the shared
            # return path generate extra simple cycles of length four.
            shared = rep % 3 != 0 and n >= 4
            length = 1 if shared else n-1
            phase = np.array(list(range(n))+list(range(1, length+1))*(arms-1))
            size = len(phase)
            p = np.zeros((size, size))
            weights = np.array([0.14, 0.31, 0.55])
            mu = np.ones(size)/n
            for branch, weight in enumerate(weights):
                start = 1 if branch == 0 else n+(branch-1)*length
                path = [0]+list(range(start, start+length))+[2 if shared else 0]
                mu[path[1:-1]] *= weight
                for i, j in zip(path, path[1:]):
                    p[i, j] = weight*r.forward/n
                    p[j, i] = weight*r.reverse/n
            if shared:
                for i in range(2, n):
                    p[i, (i+1) % n] = r.forward/n
                    p[(i+1) % n, i] = r.reverse/n
            edges = np.where(np.triu(p, 1) > 0)
            rough = scale**2*rng.random(len(edges[0]))
            p[edges] += rough
            p[edges[::-1]] += rough
            mu *= np.exp(scale*rng.normal(size=size))
            mu /= mu.sum()
            p -= np.diag(p.sum(1))
            a = -p/mu[:, None]
            h = -(p+p.T)/2/mu[:, None]
            f = np.cos(2*pi*phase/n)+scale*rng.normal(size=size)
            f -= mu@f
            f /= sqrt(mu@(f*f))
            prop = expm(-a)
            rev = (prop.T*mu)/mu[:, None]
            first = (mu*f)@prop@f
            gap = first**2-(mu*f)@prop@prop@f
            polygon_potential(f+1j*rng.normal(size=size), edges, n)
            if gap <= 0:
                continue
            wf = (prop-rev)@f/2
            magnitude = sqrt(mu@(wf*wf))
            xi = (f+1j*wf/magnitude)/sqrt(2)
            lam = r.loss+1j*r.theta
            # Evaluate the time integral with an augmented exponential.
            aux = np.zeros((size+1, size+1), dtype=complex)
            aux[:size, :size] = lam*np.eye(size)-a
            aux[:size, size] = xi
            eta = expm(aux)[:size, size]
            energy = np.vdot(eta, mu*(a@eta))
            defect = energy.real-energy.imag/tan(r.theta)
            resid = mu@abs(a@eta-lam*eta)**2
            lhs, rhs = defect+resid/27, 1-magnitude/r.y
            assert -1e-10 <= lhs <= rhs+1e-10 and rhs <= 1-sqrt(gap)/r.y+1e-11
            tightest = max(tightest, lhs/rhs)
            z = (1+r.loss)*solve(np.eye(size)+h, eta)
            potential = polygon_potential(z, edges, n)
            assert abs(np.vdot(potential, mu*(h@potential)).imag) < 1e-12
            samples += 1
    assert samples >= 90
    print(f"Filtered residual and polygon potential passed on {samples} positive-gap models. "
          f"Largest sampled budget fraction {tightest:.5f}.")


def check_levels_and_powers():
    """Test the sharp level count, radial moments and the clock perturbation."""
    from math import comb

    sample_count = 0
    for n in range(3, 19):
        r = target(n)
        # Pair indices exactly before comparing the discrete cosine levels.
        j = np.arange(n)
        offset = 0 if n % 2 else 1
        phase = offset*pi/n
        level_ids = np.minimum(j, (offset-j) % n)
        probe = sqrt(2)*np.cos(phase-2*pi*level_ids/n)
        assert len(np.unique(probe)) == (n+1)//2
        assert abs(moments(ring_matrix(r), np.ones(n)/n, probe)[2]-r.y**2) < 1e-10
        for power in range(1, n):
            expected = 0 if power % 2 else comb(power, power//2)/2**(power//2)
            assert abs(np.mean(probe**power)-expected) < 1e-9
            sample_count += 1
        for shift in (-1e-3, 1e-3):
            loss = 1-exp(-shift*r.loss)*sin((1+shift)*r.theta)/sin(r.theta)
            assert abs(loss/shift**2-(r.loss**2+r.theta**2)/2) < 1e-3
        # Make the nonzero levels scale to infinity. Passive states add
        # one zero level if the ring's measured cosine lacks it.
        for fraction in (1e-3, 1e-6):
            mix = passive(ring_matrix(r), np.ones(n)/n, probe, fraction, fraction*1e-12)
            assert abs(moments(*mix)[2]/r.y**2-1) < 1e-8
    print(f"Checked 16 alphabet thresholds, {sample_count} moments, clock shifts and rare levels.")


def check_cubic_and_multipliers(rng):
    """Stress the truncated cubic estimate and local Fourier cancellation."""
    cases = 0
    for n in range(3, 14):
        chi = 9/8 if n == 3 else 1 if n == 4 else 1.5
        r = target(n)
        omega = np.exp(-2j*pi*np.arange(n)/n)
        matrix = -ring_matrix(r)
        eigenvalues = r.forward*(1-omega)+r.reverse*(1-omega.conj())
        for _ in range(100):
            center = rng.normal()*10**rng.uniform(-2, 2)
            radius = 10**rng.uniform(-2, 2)
            m = 10**rng.uniform(-2, 2)
            mode = radius*np.exp(2j*pi*rng.random())*omega
            x = sqrt(2)*mode.real+center
            tau = x*np.minimum(x*x, 32*n*chi*m)
            assert tau@(x-center)/n >= chi*(2*m*radius**2-m*m)-1e-8
            order = int(rng.integers(1, n))
            z = mode/radius
            assert np.linalg.norm(matrix@(z**order)-eigenvalues[order]*z**order) < 1e-10
            cases += 1
    print(f"Checked {cases} shifted polygons, truncated cubic tests and higher modes.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    generator = np.random.default_rng(2049212)
    check_cycle_spectrum(generator)
    check_examples()
    check_fast_twins()
    check_filter_and_potential(generator)
    check_levels_and_powers()
    check_cubic_and_multipliers(generator)
