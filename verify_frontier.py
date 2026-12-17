"""Independent rational series and high-precision tests of the state frontier."""

from fractions import Fraction as F
from math import factorial

import mpmath as mp
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq


def volume(m):
    return F(2**(m+1)-2, factorial(m+1))


def expansion(n):
    m = n//2
    lead = F(m**m, 1+n%2)*volume(m)
    extra = F((m+1)**(m+1), m**m) if n % 2 else F(0)
    return lead, (m*m-extra)*volume(m+1)/volume(m)


def rational_series():
    # Calculate the first two coefficients of (1-2 rho(1)+rho(2))/4
    # directly from generator powers with J=t/2.  u=t+O(t^3).
    for n in range(4, 41):
        m = n//2
        size = [m]*m+[n-m]*(n-m)
        mu = [F(1, 2*k) for k in size]
        f = [1]*m+[-1]*(n-m)
        v = f[:]
        terms = {}
        for k in range(1, m+3):
            v = [size[i]*(v[(i+1) % n]-v[i]) for i in range(n)]
            corr = sum(mu[i]*f[i]*v[i] for i in range(n))/factorial(k)
            if k == 1:
                assert -corr/2 == 1
            if k == 2:
                assert corr == 0
            terms[k] = (2**k-2)*corr/4
        lead, correction = expansion(n)
        assert all(terms[k] == 0 for k in range(1, m+1))
        assert terms[m+1] == lead and terms[m+2] == -lead*correction
        assert (correction < 0) == (n in (5, 7))
    assert expansion(6) == (F(63, 4), F(27, 7))
    print("Both series coefficients proved by rational matrix powers for caps 4 through 40.")


def precise_ring(n, eta_a, eta_b, gate):
    m = n//2
    mu = [mp.mpf(1)/(2*m)]*m+[mp.mpf(1)/(2*(n-m))]*(n-m)
    signs = [1]*m+[-1]*(n-m)
    q = mp.matrix(n)
    ratios = []
    for i in range(n):
        j = (i+1) % n
        ratio = mp.mpf(gate if j in (0, m) else (eta_a if i < m else eta_b))
        ratios.append(ratio)
        q[i, j] = 1/((1-ratio)*mu[i])
        q[j, i] = ratio/((1-ratio)*mu[j])
    for i in range(n):
        q[i, i] = -sum(q[i, j] for j in range(n))
    assert mp.norm(mp.matrix(mu).T*q) < mp.eps*100
    return q, mu, signs, ratios


def probabilities(q, mu, signs, current):
    n = q.rows
    prop = mp.expm(current*q)
    # Direct sum of nonnegative paths, without loss in a difference of O(1) numbers.
    entering = [sum(mu[i]*prop[i, j] for i in range(n) if signs[i] != signs[j]) for j in range(n)]
    exiting = [sum(prop[i, j] for j in range(n) if signs[i] != signs[j]) for i in range(n)]
    return sum(entering), mp.fdot(entering, exiting)


def tune(n, u, eta_a=0, eta_b=0, gate=0):
    q, mu, signs, ratios = precise_ring(n, eta_a, eta_b, gate)
    # Newton for the flip probability, using the exact leading derivative
    # as a fixed preconditioner.  All calls here have small u.
    scale = (1-gate)/(2*(1+gate))
    current = scale*u
    for _ in range(18):
        observed, both = probabilities(q, mu, signs, current)
        if abs(observed/u-1) < mp.mpf("1e-65"):
            break
        current += scale*(u-observed)
    else:
        raise ArithmeticError("Current iteration did not converge.")
    cost = -current*sum(mp.log(z) for z in ratios) if min(ratios) > 0 else mp.inf
    return both/u**2, cost


def tune_gate(n, u, target, eta_a, eta_b, gate_scale):
    def residual(x):
        return (tune(n, u, eta_a, eta_b, gate_scale*x)[0]/target-1)
    v = mp.findroot(residual, (mp.mpf(".02"), mp.mpf("2.5")),
                    solver="secant", tol=mp.mpf("1e-45"), verify=False)
    assert v > 0 and 0 < gate_scale*v < 1
    c, entropy = tune(n, u, eta_a, eta_b, gate_scale*v)
    assert abs(c/target-1) < mp.mpf("1e-42")
    return entropy


def critical():
    mp.mp.dps = 110
    print("Same target c=(63/4)u^2. Constructed costs divided by u*log(1/u)")
    for exponent in (5, 12, 24):
        u = mp.mpf(10)**(-exponent)
        target = mp.mpf(63)*u**2/4
        c6, c7 = tune(6, u)[0], tune(7, u)[0]
        delta = target/c6-1
        assert abs(delta/u-mp.mpf(27)/7) < 30*u and c7 < c6 < target
        cost6 = tune_gate(6, u, target, u/3, u/3, u**3)
        cost7 = tune_gate(7, u, target, mp.mpf(".05"), mp.mpf(".05"), u**2)
        unit = u*mp.log(1/u)
        print(f"  1e-{exponent}: six {float(cost6/unit):.7f}, seven {float(cost7/unit):.7f}")
        assert abs(cost6/unit-5) < 4/mp.log(1/u)
        assert abs(cost7/unit-2) < 12/mp.log(1/u)
    # Probe both sides of the odd-cap crossover in the exact slack.
    n = 7
    for power in (mp.mpf(".5"), mp.mpf("1.5")):
        u = mp.mpf("1e-12")
        delta = u**power
        target = tune(n, u)[0]*(1+delta)
        cost = tune_gate(n, u, target, delta/20, min(delta/u, mp.mpf(1))/20, delta*u**2)
        asymptotic = 2+2*power+mp.mpf("1.5")*max(0, power-1)
        err = abs(cost/u-asymptotic*mp.log(1/u))
        assert err < 16
        print(f"  Odd cap 7, slack u^{float(power)}, predicted logarithmic coefficient {float(asymptotic)}.")

def local_tests():
    rng = np.random.default_rng(9017)
    ntests = 0
    for n in range(4, 11):
        m = n//2
        f = np.where(np.arange(n) < m, 1., -1.)
        mu = np.r_[np.full(m, .5/m), np.full(n-m, .5/(n-m))]
        u = 0.0001
        base = np.roll(np.eye(n), 1, axis=1)

        def measure(flux, masses):
            unit = (flux-np.diag(flux.sum(1)))/masses[:, None]

            def crossing(x):
                return expm(x*u*unit)*(f[:, None] != f[None, :])

            root = brentq(lambda x: (masses@crossing(x)).sum()/u-1., 0., 2.)
            path = crossing(root)
            return ((masses@path)@path).sum()/u**2

        ref = measure(base, mu)
        for start in range(n):
            for end in range(n):
                if end in (start, (start+1) % n):
                    continue
                # Add a noncanonical edge and close its current by the forward path.
                flux = base.copy()
                flux[start, end] += .02
                i = end
                while i != start:
                    flux[i, (i+1) % n] += .02
                    i = (i+1) % n
                assert measure(flux, mu) > ref
                ntests += 1
        for _ in range(20):
            masses = np.r_[rng.dirichlet(np.ones(m)*5), rng.dirichlet(np.ones(n-m)*5)]/2
            assert measure(base, masses) > ref
            ntests += 1
    print(f"Verified {ntests} off-cycle flux and mass perturbations with the flip probability fixed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    rational_series()
    local_tests()
    critical()
