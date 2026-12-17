"""Independent checks for the sharp sector and Markov gap inequalities."""

from fractions import Fraction as F
from math import atan, atanh, cos, exp, pi, sin, tan

import numpy as np
from mpmath import iv, mp
from scipy.linalg import expm


def check_scalar_lemma():
    """Prove every rounded endpoint on page 3 with integer arithmetic."""
    cases = ((0, 9, 296, 286), (9, 11, 268, 256), (11, 12, 252, 206))
    for start, stop, lhs, rhs in cases:
        a, b = F(start, 20), F(stop, 20)
        m, t = 1-b, 1-25*a*a/9
        # The right side after replacing q,M is increasing in t up to 1.
        assert m > 0 and 16*b*b*m >= (1-m)**2
        assert 16*m > F(lhs, 100)**2
        # Bound the expression inside the outer square root by moving
        # its sole irrational term to the other side before squaring.
        slack = (F(rhs, 100)-1)**2 - t*(1+(1-t)/m)
        assert slack > 0 and m*slack**2 > (4*t*b)**2
    assert F(1, 2) - F(4, 24) / F(3, 5)**2 == F(1, 27)
    print("Three scalar intervals and the final residual coefficient proved by fractions.")


def check_sample():
    """Enclose data, finite caps and the no-cap limit by interval arithmetic."""
    iv.dps = 85
    omega = iv.sin(2*iv.pi/5)
    alpha = 3*(1-iv.cos(2*iv.pi/5))
    k = omega / alpha
    theta = iv.atan2(omega, alpha)
    h = theta / omega
    x, y = iv.exp(-h*alpha)*iv.cos(theta), iv.exp(-h*alpha)*iv.sin(theta)
    s = x**2 - y**2
    for value, nearest, digits in ((h, 452278994780, 12), (x, 355914514519, 12),
                                   (s, 100011049117, 12), (y*y, 26664092528, 12),
                                   (2*iv.pi*k, 2882688, 6)):
        assert abs(value*10**digits-nearest) < iv.mpf("0.5")
    print(f"Five-state sample: h={float(h.mid):.15f}, r={float(x.mid):.15f}, "
          f"s={float(s.mid):.15f}, d={float((y**2).mid):.15f}.")
    for n, nearest in ((3, 6503621), (4, 3966261), (5, 3465736), (10, 3003808)):
        bias = k*iv.sin(iv.pi/n)/iv.cos(iv.pi/n)
        assert 0 < bias < 1
        cost = n*iv.log((1+bias)/(1-bias))
        if n == 5:
            assert abs(cost-5*iv.log(2)) < iv.mpf("1e-75")
        assert abs(cost*10**6-nearest) < iv.mpf("0.5")
        print(f"  Cap {n}: {float(cost.mid):.12f}")
    print(f"  Unrestricted: {float((2*iv.pi*k).mid):.12f}")


def check_growth():
    """Check the fifth-order envelope width with high-precision scalar data."""
    mp.dps = 85
    cases = 0
    for n in (3, 4, 5, 15, None):
        slope = mp.tan(mp.pi/n) if n else mp.mpf(0)
        leading = 2*n*slope if n else 2*mp.pi

        def phi(k):
            return 2*n*mp.atanh(k*slope) if n else 2*mp.pi*k

        for shift in (-1, 0, 1):
            previous = None
            for exponent in (2, 4, 6, 9):
                y = mp.mpf(10)**(-exponent)
                theta = mp.findroot(lambda t: mp.exp(-t/mp.tan(t))*mp.sin(t)-y, mp.e*y)
                exact = phi(mp.tan(theta))
                r = 1/mp.e + shift*y**2
                upper = phi(mp.atan(y/r)/(-mp.log(r*r+y*y)/2))
                expansion = leading*mp.e*y*(1+(1+2*slope**2)*mp.e**2*y**2/6)
                scaled = (upper-exact)/y**5
                assert 0 < scaled < 10000
                assert abs(exact-expansion) < 10000*y**5
                if exponent == 9:
                    assert abs(scaled/previous-1) < mp.mpf("1e-8")
                previous = scaled
                cases += 1
    print(f"Checked {cases} small-gap brackets, including the first correction at r=1/e.")


def form(matrix, vector):
    return np.vdot(vector, matrix @ vector).real


def least_eigenvalue(matrix):
    return np.linalg.eigvalsh((matrix+matrix.conj().T)/2)[0]


def check_sector():
    """Stress the operator estimate on noncommuting positive forms.

    This is a diagnostic at double precision. The dimension-independent
    inequalities in the paper rely on the analytic proof.
    """
    rng = np.random.default_rng(305802)
    count, pairs = 0, 0
    min_slack = np.inf
    for n in (2, 3, 5, 9, 16):
        eye = np.eye(n)
        for theta in (1e-4, 0.08, 0.43, pi/4, 1.2, 1.49, pi/2-1e-5):
            loss = theta/tan(theta)
            radius = exp(-loss)
            bound = radius*sin(theta)
            lam = loss+1j*theta
            phase = sin(theta)-1j*cos(theta)
            for rep in range(10):
                def psd():
                    basis = rng.normal(size=(n, n))+1j*rng.normal(size=(n, n))
                    unitary = np.linalg.qr(basis)[0]
                    spectrum = 10.**rng.uniform(-2, 1.6, n)
                    if rep % 2 == 0:
                        spectrum[:n//2] = 0
                    return (unitary*spectrum) @ unitary.conj().T

                e, f = psd(), psd()
                a = lam*e + lam.conjugate()*f
                b = a - lam*eye
                p = expm(-a)
                skew = (p-p.conj().T)/(2j)
                for sign in (1, -1):
                    target = np.exp(-loss-sign*1j*theta)
                    diff = p-target*eye
                    residual = bound*eye+sign*skew-bound/(27*radius**2)*diff.conj().T@diff
                    slack = least_eigenvalue(residual)
                    assert slack > -2e-10
                    min_slack = min(min_slack, slack)
                for index in (1, 2, 3, 11, 91):
                    omega = 2*pi*index
                    t = b/omega
                    w = rng.normal(size=n)+1j*rng.normal(size=n)
                    w /= np.linalg.norm(w)
                    u, v = t@w, w+t@(t@w)
                    energy = form(e, w)+form(f, u)
                    pair = 2*phase/omega*np.linalg.solve(eye+t@t, t)
                    coef = 4*loss*sin(theta)/omega**2
                    assert abs(form(pair, v)-coef*(energy-1)) < 2e-11*(1+np.linalg.norm(v)**2)
                    assert least_eigenvalue(pair) >= -25*coef/9 - 2e-10
                    assert np.linalg.norm(v)**2 >= 0.36*(1-energy)-1e-12
                    pairs += 1
                count += 1
    print(f"Checked both operator signs on {count} complex matrices and {pairs} pole pairs. "
          f"Smallest sampled residual eigenvalue {min_slack:.4g}.")

def check_rings():
    """Build generators from rates, using all states for both time directions."""
    cases = 0
    omega = sin(2*pi/5)
    alpha = 3*(1-cos(2*pi/5))
    for k in (omega/alpha, 0.01, 0.2, 0.56, 0.97, 1.25, 2.25, 5.0):
        angle = atan(k)
        loss = angle/k
        y = exp(-loss)*sin(angle)
        h = angle/omega
        previous = np.inf
        for n in (3, 4, 5, 6, 10, 19, 32, 64):
            bias = k*tan(pi/n)
            if bias >= 1:
                continue
            total = loss/(h*(1-cos(2*pi/n)))
            forward, reverse = total*(1+bias)/2, total*(1-bias)/2
            if n == 5 and k == omega/alpha:
                assert abs(forward-2)+abs(reverse-1) < 1e-13
            eye = np.eye(n)
            q = forward*np.roll(eye, 1, axis=1)+reverse*np.roll(eye, -1, axis=1)-total*eye
            probe = np.cos(2*pi*np.arange(n)/n)*np.sqrt(2/n)
            other = np.sin(2*pi*np.arange(n)/n)*np.sqrt(2/n)
            assert np.linalg.norm(q.sum(axis=0)) < 1e-10
            cost = n*np.log(forward/reverse)
            assert abs(cost-2*n*atanh(bias)) < 1e-11 and 2*pi*k < cost < previous
            previous = cost
            p = expm(h*q)
            r, s = form(p, probe), form(p@p, probe)
            assert abs(r*r-s-y*y) < 1e-10
            assert abs(abs(probe @ (p-p.T) @ other)-2*y) < 1e-10
            assert abs(np.linalg.norm(p-p.T, ord=2)-2*y) < 1e-10
            for time in (0.125, 0.5, 1., 2., 3.125, 9.):
                observed = form(expm(time*h*q), probe)
                assert abs(observed-exp(-loss*time)*cos(angle*time)) < 1e-10
            cases += 1
    print(f"{cases} independent ring realizations verified, including six lags, "
          "the optimal cross-correlation difference and the gap.")


def check_minimizers():
    """Test both kinds of cycle overlap and a phase shift at exact equality."""
    runs = 0
    for n in (3, 4, 5, 8):
        gamma = 2*pi/n
        forward, reverse = 2., 1.
        decay, frequency = 3*(1-cos(gamma)), sin(gamma)
        theta = atan(frequency/decay)
        lag = theta/frequency
        for shared_path in (False, True):
            if shared_path and n == 3:
                # Duplicating one vertex makes an additional four-cycle.
                continue
            # Distinct paths from phase zero to the next common phase.
            branch_length = 1 if shared_path else n-1
            weights = [0.14, 0.31, 0.55]
            phases = list(range(n)) + list(range(1, branch_length+1))*2
            q = np.zeros((len(phases), len(phases)))
            for branch, weight in enumerate(weights):
                first = 1 if branch == 0 else n+(branch-1)*branch_length
                path = [0]+list(range(first, first+branch_length))+[2 if shared_path else 0]
                for i, j in zip(path, path[1:]):
                    q[i, j] = forward*(weight if i == 0 else 1)
                    q[j, i] = reverse*(weight if j == path[-1] else 1)
            if shared_path:
                for i in range(2, n):
                    j = (i+1) % n
                    q[i, j], q[j, i] = forward, reverse
            q -= np.diag(q.sum(axis=1))
            lift = np.eye(n)[phases]
            ring = forward*np.roll(np.eye(n), 1, axis=1)+reverse*np.roll(np.eye(n), -1, axis=1)
            ring -= (forward+reverse)*np.eye(n)
            assert np.linalg.norm(q@lift-lift@ring) < 1e-12
            # Enumerate simple cycles with their least vertex first.
            lengths, costs = [], []

            def walk(path, cost):
                i = path[-1]
                for j in np.flatnonzero(q[i] > 0):
                    new_cost = cost+np.log(q[i, j]/q[j, i])
                    if j == path[0] and len(path) >= 3:
                        lengths.append(len(path))
                        costs.append(abs(new_cost))
                    if j > path[0] and j not in path:
                        walk(path+[j], new_cost)

            for start in range(len(phases)):
                walk([start], 0.)
            assert max(lengths) == n and abs(max(costs)-n*np.log(2)) < 1e-12
            # Recover stationary probabilities independently from the full matrix.
            system = q.T.copy()
            system[-1] = 1
            mu = np.linalg.solve(system, np.eye(len(phases))[-1])
            assert min(mu) > 0 and np.linalg.norm(mu@lift-1/n) < 1e-12
            p = expm(lag*q)
            for phi in (0, pi/(2*n)):
                values = np.sqrt(2)*np.cos(phi-gamma*np.arange(n))
                assert (len(set(np.round(values, 10))) == n) == (phi != 0)
                probe = lift@values
                r = (mu*probe)@p@probe
                s = (mu*probe)@p@p@probe
                assert abs(r-exp(-lag*decay)*cos(theta)) < 1e-12
                assert abs(r*r-s-(exp(-lag*decay)*sin(theta))**2) < 1e-12
            runs += 1
    print(f"Verified cycle caps, costs, phase shifts and exact aggregation for {runs} multicycle networks.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without Python optimization so every assertion is checked.")
    check_scalar_lemma()
    check_sample()
    check_growth()
    check_sector()
    check_rings()
    check_minimizers()
