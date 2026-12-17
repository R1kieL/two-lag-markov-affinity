"""Checks for entropy_prefactor.tex. No optimizer is used to certify separation."""

from math import atanh, exp, log, sqrt

import numpy as np
from mpmath import iv
from scipy.linalg import eigh, expm
from scipy.optimize import brentq, minimize_scalar

from entropy_figures import competitor, optimum, response


def interval_separation():
    iv.dps = 80
    b = iv.mpf(13)/20
    e4 = iv.exp(-iv.mpf(4))
    den = iv.exp(-b)-e4
    value = ((4-b)/den)**2
    slope = 2*value*(iv.exp(-b)/den-1/(4-b))
    assert slope > 65 and value-b*slope > 1
    w = iv.mpf(4)/5
    phase = iv.sqrt(w*w-iv.mpf(1)/16)
    def corr(t):
        return iv.exp(-iv.mpf(5)*t/4)*(iv.cos(t*phase)-iv.sin(t*phase)/(4*phase))
    sigma = sum(w*iv.log((a+w)/(a-w))/2 for a in (iv.mpf(3)/2, iv.mpf(1)))
    assert corr(1) > iv.mpf(".14") and corr(2) < -iv.mpf(".0227")
    assert sigma < iv.mpf("1.355") and 2*corr(1) > e4
    assert sigma/(-corr(2)) < 60
    assert abs(float((sigma/(2*e4*corr(1)-corr(2)-e4**2)).mid)-competitor(4)) < 1e-11
    print("Interval separation proved for 0 < r <= exp(-4).")
    print(f"  Tangent slope {float(slope.mid):.9f}, intercept {float((value-b*slope).mid):.9f}.")


def square(a, b, w):
    f = np.array([1., 1., -1., -1.])
    g = np.array([1., -1., 1., -1.])
    assert 0 < w < min(a, b)
    Q = np.zeros((4, 4))
    for i in range(4):
        Q[i, i ^ 2] = (a+w*f[i]*g[i])/2
        Q[i, i ^ 1] = (b-w*f[i]*g[i])/2
        Q[i, i] = -(a+b)/2
    return Q, f


def cost(Q, mu):
    p = mu[:, None]*Q
    i, j = np.where(np.triu(p, 1) > 0)
    return ((p[i, j]-p[j, i])*np.log(p[i, j]/p[j, i])).sum()


def regular_squares():
    for a in (0.05, .5, log(2), 1., 3., 4., 6.):
        r = exp(-a)
        fit = minimize_scalar(lambda b: -response(a, b), bounds=(1e-8, 5),
                              method="bounded", options={"xatol": 1e-11})
        b = fit.x
        limit = 1/optimum(a)
        assert abs(fit.fun+1/limit) < 1e-11
        assert limit >= 4*np.e-1e-10
        if a == .5:
            assert abs(limit-4*np.e) < 1e-10
        for w in (.002, .0002):
            def adjust(aa):
                Q, f = square(aa, b, w)
                return f@expm(Q)@f/4-r
            aa = brentq(adjust, a*.9, a*1.1, xtol=1e-14)
            Q, f = square(aa, b, w)
            P = expm(Q)
            # The skew norm avoids subtracting nearly equal correlations.
            d = np.linalg.norm((P-P.T)@f/2)**2/4
            assert abs(d-(r*r-f@P@P@f/4)) < 1e-13
            sigma = cost(Q, np.ones(4)/4)
            assert abs(sigma-w*(atanh(w/aa)+atanh(w/b))) < 1e-13
            assert abs(sigma/d/limit-1) < 200*w*w
        print(f"a={a:.6f}, b={b:.8f}, regular coefficient={limit:.8f}")


def dilution():
    Q, f = square(1.5, 1., .8)
    P = expm(Q)
    r1, r2 = f@P@f/4, f@P@P@f/4
    gap = r1*r1-r2
    r = exp(-4)
    limit = competitor(4)
    active_cost = cost(Q, np.ones(4)/4)
    tangent = 2*r*r1-r2-r*r
    assert abs(active_cost/tangent-limit) < 1e-10
    count = 0
    for d in (1e-5, 1e-7, 1e-9):
        reset = d*d
        first, target_gap = r*exp(reset), d*exp(2*reset)
        coeff = 2*first*r1-r2-first**2+target_gap
        w = 2*target_gap/(coeff+sqrt(coeff**2-4*gap*target_gap))
        v = (first-w*r1)/(1-w)
        for alpha in (1.5, 2., 3.):
            p = alpha/(alpha-1)
            for moment in (1., 1.+2*d, 2., 1.e4):
                if moment == 1:
                    mass = w
                else:
                    def equation(y):
                        return w*(w/exp(y))**(alpha-1)+(1-w)*((1-w)/(1-exp(y)))**(alpha-1)-moment
                    mass = exp(brentq(equation, -130., log(w), xtol=1e-14))
                mu = np.r_[np.full(4, mass/4), np.full(2, (1-mass)/2)]
                obs = np.r_[f*sqrt(w/mass), np.array([1., -1.])*sqrt((1-w)/(1-mass))]
                q = np.zeros((6, 6))
                q[:4, :4] = Q
                q[4:, 4:] = log(v)*np.array([[1., -1.], [-1., 1.]])/2
                q += reset*(mu[None, :]-np.eye(6))
                tau = [1, 0, 3, 2, 4, 5]
                # Under the adopted signs g changes sign and f is preserved.
                assert np.linalg.norm(q[tau][:, tau]-(q.T*mu)/mu[:, None]) < 1e-12
                assert np.array_equal(obs[tau], obs)
                assert abs(mu@obs) < 1e-11 and abs(mu@obs**2-1) < 1e-11
                assert abs(mu@abs(obs)**(2*alpha)/moment-1) < 1e-9
                prop = expm(q)
                assert abs((mu*obs)@prop@obs-r) < 1e-12
                assert abs((mu*obs)@prop@prop@obs-(r*r-d)) < 1e-12
                sigma = cost(q, mu)
                if moment == 1:
                    assert abs(sigma/d/limit-1) < 50*d
                elif moment >= 2:
                    leading = active_cost*(d/tangent)**p/(moment-1)**(p-1)
                    assert abs(sigma/leading-1) < 0.02
                count += 1
    print(f"Verified {count} six-state matches. Binary trial coefficient at a=4: {limit:.10f}.")

def leaf_completion(rng):
    for n in (4, 7, 13):
        m = rng.uniform(.5, 2., n)
        p = rng.uniform(.01, .2, (n, n))
        p += p.T
        p += .1*np.roll(np.eye(n), 1, axis=1)
        p -= np.diag(p.sum(1))
        A = -p/m[:, None]
        sigma = cost(-A, m)
        m /= sigma
        Ar = (A.T*m)/m[:, None]
        H, B = (A+Ar)/2, (A-Ar)/2
        X = rng.normal(size=n)
        a = .92
        r = exp(-a)
        seed = rng.normal(size=n)
        original = [(expm(-G)-r*np.eye(n))@X for G in (A, Ar)]
        for exponent in (2, 4, 6):
            rho = 10.**(-exponent)
            low = rho**2*seed
            v = X-low
            u = H@low-a*low
            y = -np.sign(u)*(2*abs(v)+abs(u)/rho)
            delta = u/(v-y)
            ml = -m*u/(a*y)
            back = m*delta/ml
            assert min(ml) > 0 and 0 < min(delta) <= max(delta) <= rho
            assert max(back) <= 2*a
            full = np.r_[m, ml]
            probe = np.r_[v, y]
            enlarged = np.block([[A+np.diag(delta), -np.diag(delta)],
                                 [-np.diag(back), np.diag(back)]])
            reverse = (enlarged.T*full)/full[:, None]
            assert np.linalg.norm(full@enlarged) < 1e-11
            assert abs(cost(-enlarged, full)-1) < 1e-12
            for k, (old, new) in enumerate(((A, enlarged), (Ar, reverse))):
                error = new@probe-a*probe-np.r_[old@X-a*X-(-1)**k*B@low, np.zeros(n)]
                assert np.linalg.norm(error) < 1e-12
                lift = np.eye(2*n, n)
                diff = (new@lift-lift@old)*np.sqrt(full[:, None]/m)
                assert np.linalg.norm(diff, 2) <= sqrt(rho**2+2*a*rho)+1e-13
                change = expm(-new)@probe-r*probe-lift@original[k]
                bound = sqrt(rho**2+2*a*rho)*2*sqrt(m@(X*X))+max(abs(low))/sqrt(2)
                assert sqrt(full@(change**2)) < bound
    print("Leaf equations, costs, coupling norm and both propagated residuals verified.")


def electrical_checks(rng):
    for n in (4, 6, 10, 18):
        a = .7
        mu = rng.uniform(.5, 1.5, n//2)
        mu = np.tile(mu/(2*mu.sum()), 2)
        f = np.repeat([1., -1.], n//2)
        # All vertices have opposite-sign exit rate a/2.
        p = a*np.outer(mu, mu)
        same = f[:, None] == f[None, :]
        noise = rng.uniform(.05, 5, (n, n))
        p[same] *= (noise+noise.T)[same]/2
        p -= np.diag(p.sum(1))
        H = -p/mu[:, None]
        assert np.linalg.norm(H@f-a*f) < 1e-10
        rates, V = eigh(-p, np.diag(mu))
        rates[0] = 0.
        psi = np.array([exp(-a) if abs(a-x) < 1e-9 else
                        (exp(-x)-exp(-a))/(a-x) for x in rates])
        heat = (V*psi)@V.T@np.diag(mu)
        for _ in range(40):
            j = np.zeros_like(p)
            for _ in range(n):
                seq = rng.permutation(n)
                j[seq, np.roll(seq, -1)] += rng.normal()
            j -= j.T
            scale = 0.3/max(abs(j[p > 0])/p[p > 0])
            j *= scale
            skew = -j/mu[:, None]
            sigma = cost(-(H+skew), mu)
            gain = mu@(heat@skew@f)**2/sigma
            assert gain <= optimum(a)+1e-10
            g = rng.normal(size=n)
            U = (g[:, None]+g[None, :])*(f[None, :]-f[:, None])/2
            Vedge = (f[:, None]+f[None, :])*(g[None, :]-g[:, None])/2
            assert abs((j*(U+Vedge)).sum()) < 1e-12
            x = a*(mu@g**2)
            y = g@(-p)@g
            assert (g@(j@f))**2 <= sigma*x*y/(x+y)+1e-10
    print("160 weighted electrical comparisons and scalar gain bounds verified.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use unoptimized Python for these checks.")
    generator = np.random.default_rng(25221)
    interval_separation()
    regular_squares()
    dilution()
    leaf_completion(generator)
    electrical_checks(generator)
