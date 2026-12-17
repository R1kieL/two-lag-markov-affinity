"""Independent checks of the three-state reduction in binary_clock.tex."""

from fractions import Fraction
from math import atan2, log, pi, sin, sqrt

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm

from state_bound import state_bounds
from triangle_cost import triangle_costs


def physical(p, z, a, entrance, exit_, backward):
    """Construct the original, generally asymmetric, generator from rate fluxes."""
    mu = np.array([p, (1-p)*z, (1-p)*(1-z)])
    j = a*p*(1-p)
    flux = j*np.array([[0, entrance, 1-entrance],
                       [exit_, 0, entrance-exit_+backward],
                       [1-exit_, backward, 0]])
    q = (flux-np.diag(flux.sum(1)))/mu[:, None]
    assert np.linalg.norm(mu@q) < 1e-12
    log_edge = np.log((flux+np.eye(3))/(flux.T+np.eye(3)))
    affinity = log_edge[0, 1]+log_edge[1, 2]+log_edge[2, 0]
    entropy = (flux*log_edge).sum()

    def corr(t):
        return (expm(t*q)[0, 0]-p)/(1-p)

    return corr, affinity, entropy, q


def reduction():
    rng = np.random.default_rng(1528)
    count = 320
    for _ in range(count):
        p, z = rng.uniform(.04, .96, size=2)
        a = 10**rng.uniform(-1.5, .6)
        A = rng.uniform(z+.001, .9999)
        E = rng.uniform(.0001, z-.001)
        Z = rng.uniform(.001, .7)
        old, pay_f, pay_s, _ = physical(p, z, a, A, E, Z)
        v, w = (A-z)/z, (z-E)/(1-z)
        bias = sqrt(v*w)
        k = sqrt(p)*bias
        tau = p*(1+v+w+Z/(z*(1-z)))
        plane = a*np.array([[-1, -k], [k, -tau]])
        new, f, s, mat = physical(p, .5, a, (1+bias)/2, (1-bias)/2,
                                  (tau/p-1-2*bias)/4)
        assert f <= pay_f+1e-12 and s <= pay_s+1e-12
        expected = 4*np.arctanh(bias)+2*np.arctanh(2*p*bias/(tau-p))
        assert np.isclose(f, expected, rtol=1e-11)
        assert np.isclose(s, expected*a*p*(1-p)*bias, rtol=1e-11)
        mu = np.array([p, (1-p)/2, (1-p)/2])
        rev = (mat.T*mu)/mu[:, None]
        assert np.allclose(rev, mat[[0, 2, 1]][:, [0, 2, 1]])
        for t in (.01, .2, 1., 2., 6.):
            r = old(t)
            assert abs(new(t)-r) < 2e-11
            assert abs(expm(t*plane)[0, 0]-r) < 2e-11
    print(f"{count} heterogeneous triangles: full curve checks, both costs, reverse permutation.")


def first_pass():
    count = 0
    for p in (1/3, .5, .8):
        for k in (.25*sqrt(p), .52*sqrt(p)):
            tau = max(1., p+2*sqrt(p)*k+.06)
            b = (tau-1)/(2*k)
            assert abs(b) < 1
            plane = np.array([[-1., -k], [k, -tau]])
            for angle in (.8, 2.45, 3.4, 5.9, 7.1):
                def integral(z):
                    return quad(lambda t: 1/(1-b*sin(2*t)), 0, z, epsabs=1e-12)[0]
                old_time = integral(angle)/k
                r, y = expm(old_time*plane)[:, 0]
                theta = atan2(abs(y), r)
                assert (theta > pi/2) == (r < 0)
                i = integral(theta)
                h = quad(lambda t: 2*b*sin(t)**2/(1-b*sin(2*t)), 0, theta)[0]
                loss = -log(np.hypot(r, y))
                new_k = i/(loss-h)
                new_tau = 1+2*b*new_k
                new_time = i/new_k
                mat = np.array([[-1., -new_k], [new_k, -new_tau]])
                assert np.allclose(expm(new_time*mat)[:, 0], [r, abs(y)], atol=1e-25, rtol=1e-9)
                assert np.isclose(h, b*i+log(1-b*sin(2*theta))/2, atol=2e-12)
                if angle > pi:
                    assert new_k < k and new_time*new_k < old_time*k
                    assert new_k/(new_tau-p) < k/(tau-p)
                else:
                    assert abs(new_k-k) < 2e-10
                count += 1
    print(f"{count} polar reductions include negative correlations and later angular passages.")


def check_one(r, s, p):
    result = triangle_costs(r, s, singleton=p, digits=13)
    assert mp.mpf(result["entropy"]["b"][1]) < mp.mpf(result["affinity"]["b"][0])

    def number(x):
        q = Fraction(x)
        return mp.mpf(q.numerator)/q.denominator
    r, s, p = map(number, (r, s, p))
    y = mp.sqrt(r*r-s)
    theta = mp.atan2(y, r)
    loss = -mp.log(r*r+y*y)/2
    for key in ("affinity", "entropy"):
        # Only the enclosing b interval comes from the calculator. Reintegrate,
        # build the whole generator and compute the costs directly from its edges.
        b = sum(map(number, result[key]["b"]))/2
        i = mp.quad(lambda t: 1/(1-b*mp.sin(2*t)), [0, theta])
        d = mp.quad(lambda t: 2*b*mp.sin(t)**2/(1-b*mp.sin(2*t)), [0, theta])
        k = i/(loss-d)
        a, bias, tau = i/k, k/mp.sqrt(p), 1+2*b*k
        z = (tau/p-1-2*bias)/4
        assert z > 0 and 0 < bias < 1
        mu = [p, (1-p)/2, (1-p)/2]
        plus, minus = (1+bias)/2, (1-bias)/2
        flux = a*p*(1-p)*mp.matrix([[0, plus, minus], [minus, 0, z+bias], [plus, z, 0]])
        q = mp.matrix(3)
        aff, ent = 0, 0
        for j in range(3):
            l = (j+1) % 3
            factor = mp.log(flux[j, l]/flux[l, j])
            aff += factor
            ent += (flux[j, l]-flux[l, j])*factor
            for l in range(3):
                q[j, l] = flux[j, l]/mu[j]
            q[j, j] = -sum(q[j, :])
        assert mp.norm(mp.matrix(mu).T*q) < mp.mpf("1e-54")
        for t, target in [(1, r), (2, s)]:
            assert abs((mp.expm(t*q)[0, 0]-p)/(1-p)-target) < mp.mpf("1e-51")
        lo, hi = map(number, result[key]["minimum"])
        # For these test cases the midpoint cost also lies within the output ticks.
        assert lo < (ent if key == "entropy" else aff) < hi


def certification():
    with mp.workdps(80):
        cases = [('.5', '.24', '1/2'), ('.8', '.6397', '1/9'),
                 ('.05', '0', '1/3'), ('0', '-.002', '1/3'),
                 ('0', '-1e-10', '1/2'), ('.8', '.6397', '.99'),
                 ('.98', '.96028', '.7')]
        for case in cases:
            check_one(*case)
    row = triangle_costs('.5', '.24')
    assert row["affinity"]["minimum"] == ('3.2156455339', '3.2156455340')
    assert row["entropy"]["minimum"] == ('0.2526381829', '0.2526381830')
    assert row["affinity"]["b"] == ('0.7394341290', '0.7394341291')
    assert row["entropy"]["b"] == ('0.4032740306', '0.4032740307')
    for r, s in [('.98', '.960205'), ('.5', '.01'), ('0', '-.002')]:
        try:
            triangle_costs(r, s)
        except ValueError as err:
            assert "No three-state" in str(err)
        else:
            raise AssertionError("The triangle should be infeasible.")
    assert state_bounds('.98', '.960205')['lower'] == 4
    assert state_bounds('.98', '.96021')['upper'] == 3
    print("Fourteen independent 80-digit full-network fits agree with interval results.")
    print("Exact three-state exclusion extends above the singleton floor c = .5.")


def exact_law():
    # P_eta in Aznagulov, arXiv:2609.14623v2, Prop. 11. Time unit unchanged.
    for eta in (.01, .05, .2, .7, .95):
        q = (1-eta)/(1+eta)
        j = (1+eta)/3
        a = 9*j/2
        _, aff, ent, mat = physical(1/3, .5, a, (1+q)/2, (1-q)/2, (2-2*q)/4)
        assert np.allclose(mat[0], [-1-eta, 1, eta])
        assert np.allclose(mat[1:, 1:], [[-1-eta, 1], [eta, -1-eta]])
        assert abs(aff-3*log(1/eta)) < 1e-12
        assert abs(ent-(1-eta)*log(1/eta)) < 1e-12
    print("Five renewal-law triangles reproduce the canonical rates and both exact-law costs.")


def upgrade():
    rng = np.random.default_rng(1534)
    states = np.array([[1., 1.], [1., -1.], [-1., 1.], [-1., -1.]])
    f = states[:, 0]
    for _ in range(200):
        z, a = rng.uniform(.01, .99), rng.uniform(.05, 3.)
        A, E, Z = rng.uniform(z+.001, 1.), rng.uniform(.0001, z-.001), rng.uniform(.001, 1.)
        old, aff, ent, _ = physical(.5, z, a, A, E, Z)
        v, w = (A-z)/z, (z-E)/(1-z)
        k = sqrt(v*w/2)
        tau = (1+v+w+Z/(z*(1-z)))/2
        q = np.zeros((4, 4))
        for i, (x, y) in enumerate(states):
            q[i, i ^ 2] = a*(1-k*x*y)/2
            q[i, i ^ 1] = a*(tau+k*x*y)/2
            q[i, i] = -q[i].sum()
        assert np.allclose(q.sum(0), 0)
        assert np.allclose(q.T, q[[1, 0, 3, 2]][:, [1, 0, 3, 2]])
        for t in (.002, .4, 1., 2., 11.):
            assert abs(f@expm(t*q)@f/4-old(t)) < 2e-11
        edges = q > 0
        sigma = (q[edges]*np.log(q[edges]/q.T[edges])).sum()/4
        cycle = [0, 1, 3, 2, 0]
        price = sum(log(q[i, j]/q[j, i]) for i, j in zip(cycle, cycle[1:]))
        assert 0 < price < 9/(8*sqrt(2))*aff and 0 < sigma < 9/16*ent
        assert abs(sigma-a*k*price/4) < 1e-10
    iv = mp.iv
    previous = iv.dps
    try:
        iv.dps = 70
        a = -iv.log(iv.mpf('.26'))/2
        b = iv.atan2(iv.mpf('.2'), iv.mpf(1))
        price = 4*iv.log((a+b)/(a-b))
        assert price < iv.mpf('2.415400') < iv.mpf('.76')*iv.mpf('3.2156455339')
        assert price*b/4 < iv.mpf('.119198') < iv.mpf('.48')*iv.mpf('.2526381829')
    finally:
        iv.dps = previous
    print("200 whole-curve transfers and the two-lag square comparison checked.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    reduction()
    first_pass()
    certification()
    exact_law()
    upgrade()
