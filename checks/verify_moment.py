"""Reproduce the moment bounds and the reversible readout constructions."""

from math import atan, cos, exp, log, pi, sin, sqrt

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

from moment_bound import rate_bound


def mass(x, alpha, moment):
    if x == 0 or moment == 1:
        return x
    if alpha == 2:
        v = moment-1
        return 2*x*x/(2*x+v+sqrt(v*v+4*v*x*(1-x)))
    # Independent log-domain scalar root.
    return exp(brentq(lambda y: x*(x/exp(y))**(alpha-1)
                      +(1-x)*((1-x)/(1-exp(y)))**(alpha-1)-moment,
                      -100, log(x), xtol=1e-14))


def mixture(square, weight, pairs, alpha, moment, tau=None):
    a, omega = square
    p = mass(weight, alpha, moment)
    assert 0 < p <= weight < 1
    if tau is None:
        tau = min(a-omega, *[loss for loss, _ in pairs])/4
    components = [(p, a, 4), *[((1-p)*share, loss, 2) for loss, share in pairs]]
    block = np.repeat(np.arange(len(components)), [m for _, _, m in components])
    mu = np.concatenate([np.full(m, prob/m) for prob, _, m in components])
    f = np.r_[sqrt(weight/p)*np.array([1, 1, -1, -1]),
              np.tile([1., -1.], len(pairs))*sqrt((1-weight)/(1-p))]
    q = tau*mu[None, :]*(block[:, None] != block[None, :])
    for pos, (prob, loss, n) in enumerate(components):
        idx = np.flatnonzero(block == pos)
        corrected = loss-tau*(1-prob)
        if pos == 0:
            q[idx, np.roll(idx, -1)] = (corrected+omega)/2
            q[idx, np.roll(idx, 1)] = (corrected-omega)/2
        else:
            q[idx, idx[::-1]] = corrected/2
    assert np.min(q) >= 0
    q -= np.diag(q.sum(axis=1))
    reflection = np.r_[[1, 0, 3, 2], np.arange(4, len(q))]
    assert abs(mu.sum()-1) < 1e-13 and np.linalg.norm(mu@q) < 1e-11
    assert abs(mu@f) < 1e-11 and abs(mu@(f*f)-1) < 1e-11
    assert abs(mu@(abs(f)**(2*alpha))/moment-1) < 1e-9
    assert np.allclose(f[reflection], f) and np.allclose(mu[reflection], mu)
    assert np.linalg.norm(q[reflection][:, reflection]-(q.T*mu)/mu[:, None]) < 1e-10
    cost = entropy(q, mu)
    internal = a-tau*(1-p)
    assert abs(cost-p*omega*log((internal+omega)/(internal-omega))) < 1e-11
    for t in (0.15, 1, 2, 3.7):
        exact = (weight*exp(-a*t)*cos(omega*t)
                 +(1-weight)*sum(share*exp(-loss*t) for loss, share in pairs))
        assert abs((mu*f)@expm(t*q)@f-exact) < 1e-11
    return p, cost, q, mu, f


def entropy(q, mu):
    p = mu[:, None]*q
    i, j = np.where(np.triu(p, 1) > 0)
    return ((p[i, j]-p[j, i])*np.log(p[i, j]/p[j, i])).sum()


def bound(r, s, moment, alpha=2, **kwargs):
    return float(rate_bound(r, s, moment, order=2*alpha, digits=26, **kwargs)["lower_bound"])


def examples():
    r, s = 0.5, 0.24
    square = (-log(0.29)/2, atan(0.4))
    for moment in (1, 1.01, 1.1, 2, 10):
        p, cost, q, mu, f = mixture(square, 0.25, [(-log(r), 1.)], 2, moment, 0.02)
        assert abs((mu*f)@expm(q)@f-r) < 1e-12
        assert abs((mu*f)@expm(2*q)@f-s) < 1e-12
        floor = bound(r, s, moment)
        assert 0 < floor < cost
        print(f"{moment:g}  {p:.10f}  {floor:.10f}  {cost:.10f}")
    assert abs(bound(r, s, 2, lag=2)*2-bound(r, s, 2)) < 1e-15
    assert 0 < bound(r, s, 2, r_error=0.001, s_error=0.001) < bound(r, s, 2)
    assert bound(r, s, 2, s_error=0.01) == 0
    for args in [(1, 0, 2), (0.5, -0.5, 2), (0.4, 0.2, 0.99)]:
        try:
            rate_bound(*args)
        except ValueError:
            continue
        raise AssertionError("Incompatible inputs were accepted.")

def boundary_tests():
    # One pair near each smooth boundary, three directions out of the corner.
    count = 0
    for hgap in (1e-6, 1e-5, 1e-4):
        for r, s, active in (
                (0.5, 0.25-hgap, (-log(0.29)/2, atan(0.4))),
                (0.5, 0.5+hgap, (3.3, pi)),
                (-hgap, 0., (2.2, 2*pi/3)),
                (0., -hgap, (2.2, 2*pi/3)),
                (0., hgap, (2.2, 2*pi/3))):
            a, omega = active
            delta = max(-r, r*r-s, s-r)
            weight = (90 if r else 500)*delta
            first = (r-weight*exp(-a)*cos(omega))/(1-weight)
            second = (s-weight*exp(-2*a)*cos(2*omega))/(1-weight)
            assert 0 < first**2 < second < first < 1
            var = second-first**2
            lo = (first-var/(1-first))/2
            hi = first+var/(first-lo)
            eta = (hi-first)/(hi-lo)
            pairs = [(-log(lo), eta), (-log(hi), 1-eta)]
            for alpha in (1.5, 2., 3.):
                for moment in (1., 1.+delta, 2.):
                    p, cost, q, mu, f = mixture(active, weight, pairs, alpha, moment)
                    assert abs((mu*f)@expm(q)@f-r) < 1e-10
                    assert abs((mu*f)@expm(2*q)@f-s) < 1e-10
                    assert 0 < bound(r, s, moment, alpha) <= cost
                    assert p <= weight*(weight/(weight+moment-1))**(1/(alpha-1))*(1+1e-8)
                    count += 1
    print(f"Verified {count} eight-state constructions at the three boundaries.")


def check_zero_boundary():
    for r, active in ((0., (2.2, 2*pi/3)), (0.5, (3.3, pi))):
        a, omega = active
        for moment in (1, 2):
            prev = np.inf
            for weight in (0.1, 0.01, 0.001):
                x = (r-weight*exp(-a)*cos(omega))/(1-weight)
                y = (r-weight*exp(-2*a)*cos(2*omega))/(1-weight)
                lo = (x-(y-x*x)/(1-x))/2
                hi = x+(y-x*x)/(x-lo)
                eta = (hi-x)/(hi-lo)
                _, cost, q, mu, f = mixture(active, weight,
                                             [(-log(lo), eta), (-log(hi), 1-eta)],
                                             2, moment)
                assert 0 < cost < prev/5 and bound(r, r, moment) == 0
                prev = cost
                for t in (1, 2):
                    assert abs((mu*f)@expm(t*q)@f-r) < 1e-10
    # A reversible chain of two symmetric pairs with different masses.
    for x, y in ((0.2, 0.2), (0.2, 0.8)):
        for moment in (1, 1.1, 3):
            w = 0.4
            p = mass(w, 2, moment)
            mu = np.repeat([p/2, (1-p)/2], 2)
            f = np.array([1., -1., 1., -1.])*np.sqrt(np.repeat([w/p, (1-w)/(1-p)], 2))
            q = np.zeros((4, 4))
            q[:2, 2:], q[2:, :2] = 0.1*mu[2:], 0.1*mu[:2]
            q[0, 1] = q[1, 0] = (-log(x)-0.1*(1-p))/2
            q[2, 3] = q[3, 2] = (-log(y)-0.1*p)/2
            q -= np.diag(q.sum(axis=1))
            assert abs(mu@(f**4)-moment) < 1e-10 and entropy(q, mu) < 1e-13
            for t in (1, 2):
                assert abs((mu*f)@expm(t*q)@f-(w*x**t+(1-w)*y**t)) < 1e-10
    print("12 boundary chains and 6 exact reversible realizations verified.")


def check_scalar():
    for alpha in (1.5, 2, 3, 4):
        for x in (0.002, 0.02, 0.2, 0.6):
            for moment in (1., 1.01, 2, 10):
                p = mass(x, alpha, moment)
                value = 2*sqrt(p)*np.arctanh(sqrt(p))
                # With r=0 and s=-x the gap is the only active term.
                actual = bound(0, -x, moment, alpha)
                assert abs(actual/value-1) < 1e-10
    print("64 independent scalar comparisons passed.")


def random_checks():
    rng = np.random.default_rng(4053)
    tested = 0
    for n in (3, 4, 6, 9, 13):
        for _ in range(60):
            q = np.exp(rng.normal(size=(n, n))*1.7)
            q -= np.diag(q.sum(axis=1))
            q *= 10**rng.uniform(-1.8, 1.2)/np.mean(-q.diagonal())
            system = q.T.copy()
            system[-1, :] = 1
            mu = np.linalg.solve(system, np.eye(n)[-1])
            f = rng.normal(size=n)
            f -= mu@f
            f /= sqrt(mu@(f*f))
            p = expm(q)
            r, s = (mu*f)@p@f, (mu*f)@p@p@f
            cost = entropy(q, mu)
            for alpha in (1.5, 2., 3.):
                lower = bound(r, s, mu@(abs(f)**(2*alpha)), alpha)
                assert 0 <= lower <= cost+1e-11
                tested += 1
    print(f"Checked {tested} moment bounds on heterogeneous generators.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    examples()
    check_scalar()
    boundary_tests()
    check_zero_boundary()
    random_checks()
