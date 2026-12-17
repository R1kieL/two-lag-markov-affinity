"""Numerical and exact checks for the balanced binary clock paper."""

from fractions import Fraction as F
from math import atanh, ceil, comb, factorial, log, log2, sqrt

import numpy as np
from mpmath import mp
from scipy.linalg import expm
from scipy.optimize import brentq

from binary_bound import binary_bounds


def measured(P, mu, f):
    """Compute consecutive flips by a nonnegative matrix product."""
    crossing = P*(f[:, None] != f[None, :])
    u = float((mu@crossing).sum())
    both = float(((mu@crossing)@crossing).sum())
    return u, both/u**2


def entropy(P, mu):
    flow = mu[:, None]*P
    i, j = np.where(np.triu(flow, 1) > 0)
    return np.dot(flow[i, j]-flow[j, i], np.log(flow[i, j]/flow[j, i]))


def discrete_and_bounds():
    f = np.array([1., 1., -1., -1.])
    g = np.array([1., -1., 1., -1.])
    mu = np.ones(4)/4
    count = 0
    for r in (-0.8, -0.2, 0., 0.5, 0.93):
        for fraction in (0.01, 0.15, 0.8, 0.999):
            y = (1-abs(r))*fraction
            p = np.zeros((4, 4))
            for i in range(4):
                p[i, i ^ 2] = (1-r+y*f[i]*g[i])/2
                p[i, i ^ 1] = 1-p[i, i ^ 2]
            assert np.linalg.norm(mu@p-mu) < 1e-14
            assert abs((mu*f)@p@f-r) < 1e-14
            s = (mu*f)@p@p@f
            assert abs(s-r*r+y*y) < 1e-13
            bounds = binary_bounds(r, s, digits=22)
            assert abs(float(bounds["one_step"])-entropy(p, mu)) < 1e-10
            assert F(bounds["continuous"]) > F(bounds["one_step"])
            count += 1
    assert binary_bounds(".5", ".24")["continuous"] == "0.027286870769"
    assert binary_bounds(".5", ".24", r_error=".001", s_error=".001")["rate"] == "0.021804059264"
    assert binary_bounds(".5", ".24", s_error=".01")["rate"] == "0.000000000000"
    assert F(binary_bounds(".5", ".24", lag=2)["rate"]) <= F("0.027286870770")/2
    for s in (".2", ".25"):
        try:
            binary_bounds(".7", s)
        except ValueError:
            continue
        raise AssertionError("Infeasible binary data accepted")
    print(f"Verified {count} exact discrete families and conservative rate calculations.")


def heterogeneous():
    rng = np.random.default_rng(134)
    count = 0
    for n in (4, 5, 6, 9, 13):
        for _ in range(30):
            # A driven cycle and heterogeneous reversible edges. Start with
            # fluxes so that both signs have exactly one half of the mass.
            m = n//2
            mu = np.r_[rng.dirichlet(np.ones(m)*15), rng.dirichlet(np.ones(n-m)*15)]/2
            f = np.where(np.arange(n) < m, 1., -1.)
            flux = np.roll(np.eye(n), 1, axis=1)
            flux += rng.uniform(0.04, 0.4)*flux.T
            noise = rng.uniform(0, 0.03/n, (n, n))
            flux += noise+noise.T
            Q = flux/mu[:, None]
            Q -= np.diag(Q.sum(1))
            Q *= rng.uniform(0.1, 1.8)/n
            P = expm(Q)
            r, s = (mu*f)@P@f, (mu*f)@P@P@f
            if r*r <= s:
                continue
            total = entropy(Q, mu)
            u, c = measured(P, mu, f)
            assert abs(r-(1-2*u)) < 1e-12 and abs(r*r-s-4*u*u*(1-c)) < 1e-12
            b = binary_bounds(r, s)
            assert 0 < float(b["one_step"]) <= entropy(P, mu)+1e-11 <= total+1e-10
            assert float(b["continuous"]) < total
            count += 1
    assert count >= 75
    print(f"Both time bounds checked on {count} positive-gap heterogeneous chains.")


def square_tuning():
    mp.dps = 80
    for z in map(mp.mpf, ("1e-14", ".1", ".5")):
        last = mp.inf
        for u in map(mp.mpf, ("1e-4", "1e-8", "1e-12")):
            e = 2*u
            T = mp.matrix([[1-e, e*z], [-e*z, 1-mp.sqrt(e)]])
            G = mp.logm(T)
            a, b, w = -G[0, 0], -G[1, 1], G[0, 1]
            assert 0 < w < min(a, b)
            f = mp.matrix([1, 1, -1, -1])
            g = mp.matrix([1, -1, 1, -1])
            Q = mp.matrix(4)
            for i in range(4):
                Q[i, i ^ 2] = (a+w*f[i]*g[i])/2
                Q[i, i ^ 1] = (b-w*f[i]*g[i])/2
                Q[i, i] = -(a+b)/2
            P = mp.expm(Q)
            r = mp.fdot(f, P*f)/4
            s = mp.fdot(f, P*P*f)/4
            assert abs(r-1+e) < mp.mpf("1e-68")
            assert abs((r*r-s)/(e*z)**2-1) < mp.mpf("1e-20")
            cost = w*(mp.atanh(w/a)+mp.atanh(w/b))
            error = cost/(e*z*mp.atanh(z))-1
            assert 0 < error < last/80
            last = error
    print("Nine square logarithms verified from four-state generators at 80 digits.")


def ring(n, m, mu, eta, ell):
    """Unit clockwise current. eta and ell are reverse/forward flux ratios."""
    flow = np.zeros((n, n))
    for i in range(n):
        j = (i+1) % n
        ratio = ell if j in (0, m) else eta
        flow[i, j] = 1/(1-ratio)
        flow[j, i] = ratio/(1-ratio)
    Q = flow/mu[:, None]
    Q -= np.diag(Q.sum(1))
    return Q


def match_u(n, m, mu, eta, ell, u):
    Q = ring(n, m, mu, eta, ell)
    f = np.where(np.arange(n) < m, 1., -1.)
    def residual(scale):
        if scale == 0:
            return -1.
        return measured(expm(u*scale*Q), mu, f)[0]/u-1
    J = u*brentq(residual, 0., 2., xtol=3e-15)
    actual_u, c = measured(expm(J*Q), mu, f)
    assert abs(actual_u/u-1) < 1e-10
    rev = np.r_[np.arange(m)[::-1], np.arange(m, n)[::-1]]
    assert np.allclose(Q[rev][:, rev], (Q.T*mu)/mu[:, None])
    assert np.allclose(mu[rev], mu) and np.array_equal(f[rev], f)
    cost = J*(-2*log(ell)-(n-2)*log(eta))
    assert abs(entropy(J*Q, mu)/cost-1) < 1e-8
    return c, cost


def growing_test():
    for c in (0.7, 0.01, 1.e-6):
        m = 4+ceil(log2(1/c))
        z = sqrt(1-c)
        previous = np.inf
        for u in (1.e-8, 1.e-10, 1.e-12):
            t = sqrt(u)
            mu = np.full(2*m, 100*t/(2*m-4))
            mu[[0, m-1, m, -1]] = (1-100*t)/4
            def trial(ell):
                return match_u(2*m, m, mu, (1-t)/(1+t), ell, u)
            ell = brentq(lambda v: trial(c*v)[0]/c-1, 0.05, 0.60, xtol=1e-13)*c
            observed, cost = trial(ell)
            assert abs(observed/c-1) < 1e-8
            rel = cost/(2*u*z*atanh(z))-1
            assert 0 < rel < previous/5
            previous = rel
        print(f"Internal stages: c={c}, states={2*m}, final relative cost excess={rel:.4g}.")

def size_tests():
    def coefficient(n):
        m = n//2
        return F(m**m*(2**(m+1)-2), factorial(m+1)*(1+n%2))
    for n in range(4, 13):
        m = n//2
        mu = np.r_[np.full(m, 0.5/m), np.full(n-m, 0.5/(n-m))]
        # The double sum on the fine grid has a closed binomial form.
        for k in (17, 23):
            cells = sum(comb(2*k-2-i-j, m-1) for i in range(k) for j in range(k))
            assert cells == comb(2*k, m+1)-2*comb(k, m+1)
        exact = coefficient(n)
        if n == 10:
            assert exact == F(19375, 72)
        prev = np.inf
        for u in (0.001, 0.0001, 0.00001):
            ratio, _ = match_u(n, m, mu, u, u**(m+1), u)
            error = abs(ratio/u**(m-1)/float(exact)-1)
            assert error < prev/4
            prev = error
        print(f"Cap {n:2d}, C={str(exact):>9s}, relative discrepancy={error:.4g}")
    for n, power, factor, eta in ((7, 2, 10, .025), (8, 2.5, 1, .1)):
        m = n//2
        mu = np.r_[np.full(m, 0.5/m), np.full(n-m, 0.5/(n-m))]
        for u in (1e-5, 1e-7, 1e-9):
            c = factor*u**power
            def trial(v):
                return match_u(n, m, mu, eta, c*v, u)
            scale = brentq(lambda v: trial(v)[0]/c-1, .0001, 1., xtol=1e-12)
            observed, cost = trial(scale)
            assert abs(observed/c-1) < 1e-9
            print(f"Matched {n} states, u={u:.0e}, c={c:.4g}, entropy={cost:.8g}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use unoptimized Python for these checks.")
    discrete_and_bounds()
    heterogeneous()
    square_tuning()
    growing_test()
    size_tests()
