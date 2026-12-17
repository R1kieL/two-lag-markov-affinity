"""Checks of Sections 18-28 of binary_clock.tex.

The state decisions and most elementary constants use rational arithmetic.
The independent exponential, perturbation and stationarity tests are numerical.
"""

from fractions import Fraction as R
from math import factorial

import mpmath as mp
import numpy as np
from scipy.linalg import expm, expm_frechet
from scipy.optimize import brentq

from state_bound import five_factor, ring_second, state_bounds


def constants():
    t, total, half = R('.08'), R('.084'), R('1/2')
    assert (1-total)**2 <= 1-2*t
    assert (1-R('.04')/R('.83')-R('.17'))/2 > R('.39')
    beta = t/R('.39')
    assert R('.46')-beta > R('.254')
    assert (1+half/R('.254'))*t/(half-beta) < R('.81')

    def improved(a, b):
        return 1-total/min(half-t/b, R('.92')*a)

    assert improved(R('.19'), R('.39')) > half
    assert improved(R('.39'), half) > R('.75')
    assert improved(half, R('.75')) > R('.75')
    for c, cap in [(R('.75'), R('1.6')*t), (R('1.5'), R('.105'))]:
        assert (1+total/(c/2-total))*t/((1-t)*(1-total/c)) < cap
    assert 2*(1-2*t) > R('1.6')
    assert five_factor(t, R('.04')) > R('1.43')
    # Rational upper and lower bounds on exp(.24).
    h = R('.24')
    lo = sum(h**k/factorial(k) for k in range(7))
    hi = lo+h**7/factorial(7)/(1-h/8)
    assert lo*R('.79') > 1
    bound = t*hi/((1-t)*(1-total*hi))
    assert bound < R('.13') and bound/(1-total*hi/2) < R('.14')
    assert (1-R('.28'))*(R('1.87')-R('.42')) > 1
    assert R('1.87')*(1-R('28/72')) > 1
    prev = mp.iv.dps
    try:
        iv = mp.iv
        iv.dps = 70
        theta = 3*iv.pi/10
        assert iv.exp(-2*theta*iv.cos(theta)/iv.sin(theta))*iv.sin(theta)**2 < iv.mpf('.17')
    finally:
        mp.iv.dps = prev
    print("Finite-range constants checked by fractions and a 70-digit sector enclosure.")


def state_cases():
    for n, s in enumerate(('.96028', '.96002', '.960012', '.9600048'), 3):
        for error in ('0', '1e-7'):
            row = state_bounds('.98', s, r_error=error, s_error=error)
            assert row['lower'] == row['upper'] == n
    row = state_bounds('.93', '.860147', r_error='.000015', s_error='.000015')
    assert row['lower'] == row['upper'] == 6
    row = state_bounds('.98', '.960012', r_error='1e-6', s_error='1e-6')
    assert (row['lower'], row['upper']) == (4, 5)
    assert state_bounds('.98', '.9600001')['upper'] is None
    a, b = ring_second(4, R('.01'))
    assert state_bounds('.98', (a+b)/2)['lower'] == 4  # unresolved equality
    assert state_bounds('.98', a-R('1e-24'))['lower'] == 5
    assert state_bounds('.98', b+R('1e-24'))['upper'] == 4
    for args in (('.919', '.85'), ('.98', '.96'), ('.98', '.9604'), ('1', '1')):
        try:
            state_bounds(*args)
        except ValueError:
            continue
        raise AssertionError("An out-of-range input was accepted.")
    print("Exact state minima 3, 4, 5, 6, interval tests and undecided cases checked.")


def real(x):
    return mp.mpf(x.numerator)/x.denominator


def full_chain(mu, split, forward=1, reverse=0):
    n = len(mu)
    q = mp.matrix(n)
    for i in range(n):
        q[i, (i+1) % n] = forward/mu[i]
        q[i, (i-1) % n] = reverse/mu[i]
        q[i, i] = -(forward+reverse)/mu[i]
    assert mp.norm(mp.matrix(mu).T*q) < mp.mpf('1e-65')
    return q, [1]*split+[-1]*(n-split)


def sampled(mu, f, p):
    n = len(mu)
    incoming = [sum(mu[i]*p[i, j] for i in range(n) if f[i] != f[j]) for j in range(n)]
    outgoing = [sum(p[i, j] for j in range(n) if f[i] != f[j]) for i in range(n)]
    pieces = [x*y for x, y in zip(incoming, outgoing)]
    return sum(incoming), sum(pieces), sum(x for x, z in zip(pieces, f) if z > 0)


def enclosures():
    with mp.workdps(90):
        count = 0
        for n in range(3, 7):
            m, l = n//2, (n+1)//2
            mu = [mp.mpf('.5')/m]*m+[mp.mpf('.5')/l]*l
            q, f = full_chain(mu, m)
            for u in map(R, ('1e-9', '.0012', '.01', '.035', '.04')):
                lo, hi = ring_second(n, u)
                tau = mp.findroot(lambda t: sampled(mu, f, mp.expm(q*t))[0]-real(u), real(u)/2)
                s = 1-2*sampled(mu, f, mp.expm(q*2*tau))[0]
                assert real(lo) < s < real(hi) and hi-lo < R('1e-21')
                count += 1
        for exponent in (1, 3, 6, 12, 20):
            rare = mp.mpf(10)**(-exponent)
            mu = [mp.mpf('.25')]*2+[(mp.mpf('.5')-rare)/2]*2+[rare]
            q, f = full_chain(mu, 2)
            mu_q = q*mp.mpf('.0015')
            u, b, part = sampled(mu, f, mp.expm(mu_q))
            w = 2*b/u**2
            assert w < mp.mpf('.08') and u < mp.mpf('.04')
            assert part/u**3 >= real(five_factor(R(str(w)), R(str(u))))
            for t in (mp.mpf('.12'), mp.mpf('.5'), mp.mpf('.88'), 1):
                p = mp.expm(t*mu_q)
                assert min(p[0, 0], p[1, 1]) >= (1-2*w)**2
        print(f"{count} directed-ring enclosures matched by 90-digit exponentials.")
        print("Five-state holds and lower bounds tested down to stationary mass 1e-20.")


def perturbations():
    """Vary every noncanonical edge at fixed J, then retune J by the implicit derivative."""
    rng = np.random.default_rng(1526)
    checked = 0
    for n in range(4, 11):
        m = n//2
        f = np.where(np.arange(n) < m, 1., -1.)
        cross = f[:, None] != f[None, :]
        mass = np.r_[np.full(m, .5/m), np.full(n-m, .5/(n-m))]
        ring = np.roll(np.eye(n), 1, axis=1)

        def matrix(flux, mu):
            return (flux-np.diag(flux.sum(axis=1)))/mu[:, None]

        def eval_data(trans):
            p = trans*cross
            return (mass@p).sum(), (mass@p@p).sum()

        u = .01 if n == 4 else .004
        unit = matrix(ring, mass)
        j = brentq(lambda x: eval_data(expm(unit*x))[0]-u, 0, u, xtol=1e-17)
        q = j*unit
        p = expm(q)*cross

        def derivative(delta):
            dp = expm_frechet(q, delta, compute_expm=False)*cross
            return (mass@dp).sum(), (mass@(p@dp+dp@p)).sum()

        du, db = derivative(unit)
        assert du > 0
        for i in range(n):
            for k in range(n):
                if k in (i, (i+1) % n):
                    continue
                diff = np.zeros_like(q)
                diff[i, k] = 1
                h = i
                while h != k:
                    diff[h, (h+1) % n] -= 1
                    h = (h+1) % n
                diff -= diff[cross].sum()/2*ring
                assert np.allclose(diff.sum(0), diff.sum(1))
                assert diff[cross].sum() == 0
                xu, xb = derivative(matrix(diff, mass))
                slope = xb-db*xu/du
                assert slope > 0
                if n == 4:
                    assert xu < 0 and xb > 0
                    if i == (k+1) % n:
                        a = 4*j
                        sn, co = np.sin(a), np.cos(a)
                        frac = sn*(co-sn)/a
                        pred = np.exp(-2*a)*sn/(co+sn)*(1+(frac if cross[i, k] else -frac))
                        assert abs(slope-pred) < 1e-15
                checked += 1

        if n == 4:
            # Compare B and U at fixed current under off-ring flow, then mass changes.
            for _ in range(350):
                mu = np.r_[rng.uniform(.08, .42), 0., rng.uniform(.08, .42), 0.]
                mu[[1, 3]] = .5-mu[[0, 2]]
                added = np.zeros((4, 4))
                for i in range(4):
                    for k in ((i+2) % 4, (i+3) % 4):
                        a = rng.uniform(.0001, .005)
                        added[i, k] += a
                        h = k
                        while h != i:
                            added[h, (h+1) % 4] += a
                            h = (h+1) % 4
                flow = ring*(1-added[cross].sum()/2)+added

                def data(flow, mu):
                    path = expm(j*matrix(flow, mu))*cross
                    return np.array([(mu@path).sum(), -(mu@path@path).sum()])

                assert np.all(data(flow, mu) < data(ring, mu))
                assert np.all(data(ring, mu) < data(ring, mass))
    print(f"All {checked} retuned slopes positive for caps 4 through 10, plus 350 square comparisons.")


def split():
    """Resolve the two stationary branches independently of the asymptotic expansion."""
    with mp.workdps(95):
        u = mp.mpf('.01')
        a = mp.findroot(lambda t: mp.exp(-t)*mp.cos(t)-1+2*u, 2*u)
        sn, co = mp.sin(a), mp.cos(a)
        j0 = a/4
        b0 = (1-2*(1-2*u)+mp.exp(-2*a)*mp.cos(2*a))/4
        base = mp.exp(-2*a)*sn/(co+sn)
        gi, gg = (base*(1+sign*sn*(co-sn)/a) for sign in (-1, 1))
        hi = mp.exp(-a)*(sn/a-co)
        hg = 2*mp.exp(-a)*sn-hi
        dj = 2*mp.exp(-a)*(co+sn)
        ell = hi/(gi*dj)+(1-hg/dj)/gg
        penalty = 4*mp.log((gi+gg)/(2*mp.sqrt(gi*gg)))
        assert 97.68409 < gg/gi < 97.68411 and 6.43162 < penalty < 6.43164
        print(f"Square: gate/internal sensitivity {float(gg/gi):.8f}, equal-flux penalty {float(penalty):.8f}.")

        for power in (11, 18, 30):
            eps = mp.mpf(10)**(-power)
            lead = 4*mp.log(4*j0*mp.sqrt(gi*gg)/eps)

            def rates(z, p, r):
                x, y = eps*p/(2*gi), eps*r/(2*gg)
                return j0+eps*z-2*y, x, y

            def functions(z, p, r):
                j, x, y = rates(z, p, r)
                freq = 4*mp.sqrt(j*j-(x-y)**2)

                def flip(t):
                    rho = mp.exp(-4*(j+x+y)*t)*(mp.cos(freq*t)+4*(x-y)*mp.sin(freq*t)/freq)
                    return (1-rho)/2

                aff = 2*mp.log((j+x)*(j+y)/(x*y))
                return (flip(1)-u)/eps, (flip(1)-flip(2)/2-b0)/eps-1, aff, aff*j

            def stationarity(z, p, r, cost):
                point = [z, p, r]
                mat = mp.matrix(3)
                for col in range(3):
                    def displaced(delta):
                        arg = point[:]
                        arg[col] += delta
                        return functions(*arg)
                    for row, item in enumerate((0, 1, cost)):
                        mat[row, col] = mp.diff(lambda d: displaced(d)[item], 0)
                return (*functions(*point)[:2], mp.det(mat))

            roots = []
            for cost in (2, 3):
                root = mp.findroot(lambda z, p, r: stationarity(z, p, r, cost),
                                   (1, mp.mpf('.5'), mp.mpf('.5')), tol=mp.mpf('1e-55'),
                                   verify=False)
                assert max(map(abs, stationarity(*root, cost))) < mp.mpf('1e-46')
                j, x, y = rates(*root)
                assert min(j, x, y) > 0
                # Cross-check against the full four-state generator, with no plane reduction.
                mu = [mp.mpf('.25')]*4
                q = mp.matrix(4)
                for i in range(4):
                    rev = (x, y)[i % 2]
                    k = (i+1) % 4
                    q[i, k], q[k, i] = 4*(j+rev), 4*rev
                for i in range(4):
                    q[i, i] = -sum(q[i, k] for k in range(4))
                observed, both, _ = sampled(mu, [1, 1, -1, -1], mp.expm(q))
                assert max(abs(observed-u), abs(both-b0-eps))/eps < mp.mpf('1e-45')
                roots.append((root[1], *functions(*root)[2:]))
            (pf, ff, sf), (ps, fs, ss) = roots
            assert pf > ps and ff < fs and ss < sf
            assert max(abs(ff-lead), abs(ss/j0-lead)) < 1e6*eps*power
            # The corrected ratio keeps the additive constant inside the logarithm.
            split_ratio = (pf-ps)/(ell*eps*lead/(16*j0))
            assert abs(split_ratio-1) < 1e7*eps*power**2
            print(f"  epsilon=1e-{power}: p_F-p_Sigma={float(pf-ps):.9g}, corrected ratio {float(split_ratio):.10f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    constants()
    state_cases()
    enclosures()
    perturbations()
    split()
