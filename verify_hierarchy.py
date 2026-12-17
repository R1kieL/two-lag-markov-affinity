"""Audits for the damped cosine hierarchy, including arbitrary finite windows.

Proofs are in paper/hierarchy.tex. Matrices and identities for the witness
chains use Fractions. High-precision, finite-difference and randomized tests
supplement the proofs. The interval word certificate does not depend on SciPy.
"""

from fractions import Fraction as F
from itertools import product
from math import exp, sqrt

import mpmath as mp
import numpy as np
from scipy.linalg import expm

from finite_words import RINGS, RESET, certificate, labels
from split_clock import (affinity, boundary_trial, enclosed, exact_check,
                         example, find_five, network)
from state_bound import ring_second
from verify_curve import square


def ivq(x):
    x = F(x)
    return mp.iv.mpf(x.numerator)/x.denominator


def rational_witnesses():
    iv = mp.iv
    old = iv.dps
    try:
        iv.dps = 80
        for m, ratio, cost, price in [(1, '.9583', '5.02177620', '22.15262359'),
                                      (2, '.9169', '4.80452982', '23.20841153')]:
            args = example(m)
            net = network(*args)
            k = args[0]
            s, base, gap = enclosed(net, k)
            assert s < ivq(ratio)*base and gap > 0
            for val, display in ((s, cost), (base, '5.24037178'), (affinity(net), price),
                                 (8*iv.log((1+ivq(k))/(1-ivq(k)))/2, '21.17321930')):
                assert abs(val-ivq(display)) < ivq('5e-9')
            Q, mu, f, _ = net
            # Check all derivatives at 0 through order 20 without matrix logarithms.
            a, b = F(1), F(0)
            y = f
            for _ in range(21):
                assert sum(p*x*z for p, x, z in zip(mu, f, y)) == a
                y = [sum(q*z for q, z in zip(row, y)) for row in Q]
                a, b = -a-k*b, k*a-b
        for value, sign in [('.52367819', 1), ('.52367820', -1)]:
            k = ivq(value)
            A = iv.log((1+k)/(1-k))/2
            lhs = (1-k-k*k-k**3)/(1-k*k)**2
            rhs = (1-(1-k)*A/k)**2/2
            assert sign*(lhs-rhs) > 0
        h = ivq('.01')
        u = (1-iv.exp(-h)*iv.cos(h))/2
        s2 = iv.exp(-2*h)*iv.cos(2*h)
        assert u > ivq('.0049998') and u < ivq('.0049999')
        assert s2 > ivq('.9800026') and s2 < ivq('.9800027')
        assert ring_second(5, F('.0049998'))[1] < F('.9800019')
    finally:
        iv.dps = old
    for k in ('.52368', '.524', '.53', '.6', '.7', '.75', '.8', '.9', '.95', '.99', '.99999'):
        args = find_five(k)
        assert enclosed(network(*args), F(k), 150)[2] > 0
    print("Both rational witnesses, 42 curve coefficients, threshold bracket, two-lag test and 11 strict gains.")


def algebra():
    # Check the transform elimination and the cancellation obstruction exactly.
    for q in (F(0), F(1, 10000), F(1, 3), F(1, 2), F(7, 10), F(1)):
        def polynomials(x):
            n = 2+(1-2*q)*x
            d = (1+x)**2*n+q*x*x*(x+2)
            assert d == (1+x)**2*(x+2)-q*x*((1+x)**2+1)
            return n, d
        for x in (F(1), F(3, 2), F(2), F(7, 4)):
            n, d = polynomials(x)
            a = 1/(1+2*x+(1-q)*x*x)
            b = n/d
            assert (1-a*b)*2/(x*x+2*x+2) == a+b-2*a*b
        if 2*q != 1:
            n, d = polynomials(-2/(1-2*q))
            assert n == 0 and d == -16*q**2/(1-2*q)**3

    # Compare the elementary polynomial formula for a three-phase visit with
    # the killed-chain inverse, including a vertex spanning widely separated rates.
    rng = np.random.default_rng(315)
    for _ in range(120):
        rates = 10**rng.uniform(-2, 2, size=(3, 3))
        np.fill_diagonal(rates, 0.)
        b = 10**rng.uniform(-2, 1, size=3)
        a = b+rates.sum(1)
        T = np.diag(a)-rates
        alpha = rng.dirichlet(np.ones(3))
        n2 = alpha@b
        n1 = alpha@(b*(a.sum()-a)+rates@b)
        n0 = np.linalg.det(T)
        ell = min(np.linalg.eigvals(T).real)
        assert 0 < ell <= min(a)+1e-10
        assert alpha@np.linalg.solve(T, np.ones(3)) <= 3/ell+1e-8
        assert np.isclose(np.trace((T-np.eye(3))@(T-np.eye(3))),
                          np.sum((a-1)**2)+np.sum(rates*rates.T))
        n_at_pole = n0-ell*n1+ell**2*n2
        for i, j in product(range(3), repeat=2):
            if i != j:
                assert alpha[i]*rates[i, j]*b[j]*(a[3-i-j]-ell) <= n_at_pole+1e-7
        for x in (.1, 1., 1.6, 2.):
            den = T+x*np.eye(3)
            num = n0+n1*x+n2*x*x
            assert np.isclose(num/np.linalg.det(den), alpha@np.linalg.solve(den, b), rtol=1e-11)
    print("Rational polynomial identities, 120 independent killed-chain transform and cofactor checks.")


def tangent(k, w, r):
    c = (1-k*w)/2
    G = mp.log(c*(1-k)**2/(r*(1+k*w)*(1+k)))
    return ((1+w)*(1-k-2*r)*mp.atanh(k)+(c-r)*G
            +k*(-r*(1+w)/(1+k)+2*r/(1-k)+(w+k-c*(1+w))/(1+k*w)))


def derivatives():
    with mp.workdps(115):
        for k in map(mp.mpf, ('.18', '.45', '.52367', '.65', '.95')):
            A = mp.atanh(k)
            for t in map(mp.mpf, ('-.1', '.023', '.2')):
                def direction(v):
                    return tangent(k, v-1, (1-k)/2+t*v)
                coeff = (k**2*(1-k-k**2-k**3)/(1-k*k)**2
                         +2*(k/(1-k)-A)*t+2*t**2/(1-k)**2)
                assert abs(direction(0)) < mp.mpf('1e-90')
                assert abs(mp.diff(direction, 0)) < mp.mpf('1e-90')
                assert abs(mp.diff(direction, 0, 2)/2-coeff) < mp.mpf('1e-90')
            for w in map(mp.mpf, ('-.91', '-.3', '.12')):
                r = (1-k)*mp.mpf('.38')
                b = 1-mp.mpf('1e-33')
                q, mu, f, g = network(k, w, b, r, 1)
                cost = sum(mu[i]*q[i][j]*mp.log((mu[i]*q[i][j])/(mu[j]*q[j][i]))
                           for i in range(5) for j in range(5) if q[i][j] > 0)
                derivative = (cost-2*k*A)/mu[4]
                assert abs(derivative-tangent(k, w, r)) < mp.mpf('1e-24')
    print("15 second variations and 15 independent high-precision one-sided derivatives.")


def boundary():
    for power in (2, 6, 12, 30, 120, 500):
        with mp.workdps(power+50):
            delta = mp.mpf(10)**(-power)
            k = 1-delta
            row = []
            for m in (1, 2):
                cost, square_cost, L, (Q, mu, f, g) = boundary_trial(power, m)
                n = len(Q)
                tol = mp.mpf('1e-38')
                assert max(abs(sum(mu[j]*Q[j][i] for j in range(n))) for i in range(n)) < tol
                for i in range(n):
                    assert abs(sum(Q[i][j]*f[j] for j in range(n))+f[i]-k*g[i]) < tol
                    assert abs(sum(Q[i][j]*g[j] for j in range(n))+g[i]+k*f[i]) < tol
                assert cost < square_cost
                residual = cost-(1-m/4)*L-m*mp.log(L)/2
                assert abs(residual) < 5
                row.append(float(cost/L))
            print(f"  delta 1e-{power}: square {float(square_cost/L):.8f}, five {row[0]:.8f}, six {row[1]:.8f}")
    with mp.workdps(75):
        x = mp.sqrt(mp.mpf(3)/2)-1
        b = mp.sqrt(1+x)
        k = mp.mpf('1e-10')
        cost = k/b*(mp.atanh(k*b)+mp.atanh(k/b)+mp.atanh(k*x/b))
        coeff = (cost-2*k*k)/k**4
        assert abs(coeff-(2*mp.sqrt(6)-3)/3) < k*k and coeff < mp.mpf(2)/3
    print("Weak six-state coefficient checked independently.")


def sample_identities():
    for m in (1, 2):
        for value in ('.05', '.25', '.45', '.8', '.99'):
            k = F(value)
            # A vanishing fifth mass, including parameters where its entropy increases.
            net = network(k, -F(3, 4), 1-(1-k)/5000, (1-k)/3, m)
            exact_check(net, k)
            q, mu, f, g = [np.array(x, dtype=float) for x in net]
            g *= float(k)
            flux = mu[:, None]*q
            C, J = (flux+flux.T)/2, flux-flux.T
            I = (f[:, None] == f[None, :]) & (C > 0)
            X = (f[:, None] != f[None, :]) & (C > 0)
            k = float(k)
            u = f*g
            du = u[None, :]-u[:, None]
            su = u[None, :]+u[:, None]
            res = J+C*du
            lhs = .5*np.sum(J[I]**2/C[I])-k*k
            rhs = .5*np.sum(res[I]**2/C[I])+.5*np.sum(C[X]*su[X]**2)
            assert abs(lhs-rhs) < 2e-13
            traffic = (X*(flux+flux.T)).sum(1)
            vertex = traffic-mu*(1+k*k)+(X*flux*su).sum(1)-.5*(I*J*du).sum(1)
            assert np.max(abs(vertex-(I*res).sum(1))) < 1e-12
            assert np.max(abs(q@(f+g)+(1+k*k)*f)) < 1e-9

            if m == 2:
                continue
            # Independent matrix test of the two classes on the rare and the regular side.
            small, large = np.flatnonzero(f < 0), np.flatnonzero(f > 0)
            alpha = (X*flux).sum(0)*4
            beta = (X*flux).sum(1)*4
            u, w = alpha[small[1]], beta[small[0]]
            x = 4*flux[small[1], small[0]]
            T = -q[np.ix_(small, small)]
            c = 16*np.prod(mu[small])/((1-u)*(1-w)+x)
            assert abs(c*np.linalg.det(T)-1) < 1e-12
            for s in (1., 1.25, 1.5, 2.):
                Y = (1-f*s*np.linalg.solve(s*np.eye(5)-q, f))/2
                expected = 1+s*(s*(s+1)/((s+1)**2+k*k)-1)
                assert abs(Y@alpha-expected) < 1e-10
                for G, H, exceptional in ((small, large, w), (large, small, u)):
                    kernel = np.linalg.solve(s*np.eye(len(G))-q[np.ix_(G, G)], q[np.ix_(G, H)])
                    assert np.max(abs(Y[G]-kernel@(1-Y[H]))) < 1e-10
                    v = alpha[G]@kernel
                    assert np.sum(abs(v-v.sum()*alpha[H])) <= 2*exceptional+1e-12
                for t in (j*.01 for j in (1, 2, 3, 4, 5, 6, sqrt(2), 2*sqrt(2))):
                    assert abs((mu*f)@expm(t*q)@f-exp(-t)*np.cos(k*t)) < 1e-9
    for i in range(1, 13):
        j, r, s = F(1, i), F(1, i+1), F(i+2, 12)
        assert j**4*(r+s)**2/(4*(1/r+1/s)) == j**4*((r+s)**3-r**3-s**3)/12
    print("Poisson, vertex, visit, discount and eight-lag checks on the split networks.")


def word_distribution(mu, sign, P):
    """All ordered probabilities, without using the moment inversion."""
    vectors = np.array([mu])
    for i in range(5):
        if i:
            vectors = vectors@P
        vectors = np.vstack([v*(sign == level) for v in vectors for level in (-1, 1)])
    return vectors.sum(1)


def word_checks():
    weights, upper = certificate()
    assert min(x.a for x in weights) > mp.iv.mpf('.0008')
    assert upper < mp.iv.mpf('3.61')
    k0 = mp.iv.mpf('.999')
    assert k0*mp.iv.log((1+k0)/(1-k0))/2+k0**2 > mp.iv.mpf('4.79')
    for k in ('1', '.99999', '.9995', '.999'):
        masses, cost = certificate(k)
        mu = np.repeat([float(x.mid)/20 for x in masses], 20)
        assert abs(mu.sum()-1) < 2e-15 and min(mu) > 0
        signs = np.hstack([labels(text) for _, _, text in RINGS])
        q = np.zeros((160, 160))
        for block, (v, r, _) in enumerate(RINGS):
            ix = 20*block+np.arange(20)
            q[ix, np.roll(ix, -1)] = float(v)
            q[ix, np.roll(ix, 1)] = float(v)*float(r)
        q += float(RESET)*mu[None, :]
        q -= np.diag(q.sum(1))
        assert np.linalg.norm(mu@q) < 1e-13
        off = ~np.eye(160, dtype=bool)
        flux = mu[:, None]*q
        assert np.min(flux[off]) > 0
        entropy = (flux[off]*np.log(flux[off]/flux.T[off])).sum()
        assert entropy <= float(cost.b) < 3.61
        target, prob, f = square(float(k), 1.)
        P = expm(q)
        ref = word_distribution(prob, f, expm(target))
        fitted = word_distribution(mu, signs, P)
        assert len(fitted) == 32 and np.max(abs(ref-fitted)) < 2e-14
        assert np.max(abs(fitted-fitted[::-1])) < 1e-14
        # A different lag can distinguish these records.
        old_r = (prob*f)@expm(.1*target)@f
        new_r = (mu*signs)@expm(.1*q)@signs
        assert abs(old_r-new_r) > .001
        print(f"  k={k}: 32 words, max error {np.max(abs(ref-fitted)):.2g}, cost {entropy:.8f}, "
              f"rho(.1) changes by {new_r-old_r:+.6f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled.")
    rational_witnesses()
    algebra()
    derivatives()
    boundary()
    sample_identities()
    word_checks()
