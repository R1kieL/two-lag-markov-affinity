"""Independent checks for 'Two autocorrelations on a shared clock'.

The certificates use mpmath intervals. The bridge and design checks are
diagnostics on finite inputs. Enable assertions when running this file.
"""
from math import log
from random import Random

import numpy as np
from mpmath import iv
from scipy.linalg import expm


iv.dps = 145
one = iv.mpf(1)
unit = iv.mpf([-1, 1])
epsilon = 16 * one / (3 * 10 ** 72)


def target(t):
    return iv.exp(-t) * iv.cos(t)


def six_ring(a, g, theta, times, eps):
    """Build rates from stationary flows. No fitted correlation formula."""
    beta = iv.sqrt(1 - 2 * g * (1 - theta) / a ** 2)
    assert 0 < beta < 1 and 0 < theta < 1
    mu = [(1 - theta) / 4, theta / 2, (1 - theta) / 4] * 2
    f = [1, 1, 1, -1, -1, -1]
    J = a * beta / 4
    Q = [[0 * one for _ in f] for _ in f]
    for i in range(6):
        j = (i + 1) % 6
        b = beta if f[i] != f[j] else theta
        Q[i][j] = J * (1 + b) / (2 * b * mu[i])
        Q[j][i] = J * (1 - b) / (2 * b * mu[j])
    for i in range(6):
        Q[i][i] = -sum(Q[i])
    cost = 0 * one
    for i in range(6):
        assert 0 in sum(mu[j] * Q[j][i] for j in range(6))
        j = (i + 1) % 6
        p, q = mu[i] * Q[i][j], mu[j] * Q[j][i]
        assert p > q > 0 and 0 in p - q - J
        cost += (p - q) * iv.log(p / q)
    assert 1 in sum(mu) and 0 in sum(p * y for p, y in zip(mu, f))
    values = []
    for t in times:
        v, y = f, one
        for k in range(1, 32):
            v = [t / k * sum(c * z for c, z in zip(row, v)) for row in Q]
            y += sum(p * w * z for p, w, z in zip(mu, f, v))
        norm = t * sum(abs(c) for row in Q for c in row)
        tail = iv.exp(norm) * norm ** 32 / iv.factorial(32)
        assert tail < eps * iv.mpf("1e-25")
        values.append(y + unit * tail)
    return cost, values


# Section 22, outward endpoints in millionths.
TABLE = {1: (27355977, 27356023), 2: (27298532, 27298584),
         5: (27090973, 27091033), 10: (26886296, 26886362),
         100: (26137470, 26137560)}


def fixed_speed(k):
    # Same tolerance for all rows. Compare a continuum lower bound to a
    # single physical model at the lower endpoint of the speed interval.
    u = ((k + 1) * epsilon / (4*k*k)) ** (one / 3)
    v = k * u
    d0 = 1 - 16*v**2/3 - epsilon/(4*u)
    assert d0 > 0 and 4*v < 1
    sec = 5 * (u / 3 + epsilon/(12*u**2))
    assert 0 in sec - 5 * (v/3 + epsilon/(12*v**2))
    z = iv.sqrt(1 - (2*sec + v**2/9) / d0**2)
    assert 0 < z < 1
    lower = d0 * z * iv.log((1 + z)/(1 - z))/2
    theta = v ** (one / 5)
    d = (1 - theta) * epsilon
    g = 5 * (u/3 + d/(12*u**2))
    a = 1 + g*u - u**2/3 + d/u
    upper, corrs = six_ring(a, g, theta, (u, 4*u), epsilon)
    errs = [(c - target(t))/epsilon for c, t in zip(corrs, (u, 4*u))]
    assert -1 < errs[0] < 0 < errs[1] < 1
    assert lower < upper
    lo, hi = TABLE[k]
    assert lo < 10**6 * lower and 10**6 * upper < hi
    print("k=%4d   u=%.12e   lower=%.12f   upper=%.12f" %
          (k, float(u.mid), float(lower.mid), float(upper.mid)))
    return lower, upper


def fast_ring(t, n):
    """Balanced square wave on a biased n-cycle, by its exact Fourier sum."""
    assert not n % 2
    value = 0 * one
    for j in range(1, n, 2):
        angle = iv.pi * j / n
        d = iv.sin(angle) ** 2
        value += (4 / (n ** 2 * d) * iv.exp(-6 * n * t * d)
                  * iv.cos(n * t * iv.sin(2 * angle)))
    return value


def separate_speeds():
    # At exactly the nominal settings of the k=2 row choose speeds 8/7 and 1.
    h, r, n = 8 * one / (7 * 10 ** 24), 7 * one / 2, 512
    assert 4 * one / 10**24 in r*h
    c, d = fast_ring(one, n), fast_ring(r, n)
    gain = 1 - d - r * (1 - c)
    assert gain > 0
    w0 = r * (r-1)/(2*gain)
    a0 = one/2 + w0*(c-1)

    def rem(s):
        return s**2*a0 - s**3/2 + s*(w0-1)

    w1 = (rem(r)-r*rem(one))/gain
    a1 = rem(one) + w1*(c-1)
    a = 1 + h*a0 + h**2*a1
    w = h**2*(w0+h*w1)
    assert a > 0 and 0 < w < 1
    for s, val in ((one, c), (r, d)):
        t = s*h
        exact = iv.exp(-h**2*t)*((1-w)*iv.exp(-a*t)+w*val)
        assert abs(exact - target(t)) < iv.mpf('1e-18') * epsilon
    cap = w * n * iv.log(2) / h
    assert cap < iv.mpf("2.579e-21")
    print("Rectangle cost upper bound %.15e" % float(cap.b))


def examples():
    for k in (1, 2, 5, 10, 100):
        fixed_speed(k)
    separate_speeds()

def threshold(x, m, eps=0):
    y = m*x
    p, q = target(x)-eps, target(y)+eps
    r = iv.log(q)/iv.log(p)
    assert 0 < q < p < 1 and r > m
    excess = r*x - y
    t0 = excess/(r-1)
    A = excess/(y**2-r*x**2 + 2*excess**2/(r-1))
    assert 0 < t0 < x and 2*A*y < 1

    def cal(t, scale):
        return t + scale*(2*(t-t0)**2 - t**2)

    a = -iv.log(p)/cal(x, A)
    assert a > 0 and 0 in iv.exp(-a*cal(y, A))-q
    assert (cal(y, A*iv.mpf('.999'))-r*cal(x, A*iv.mpf('.999'))) < 0
    return A, t0


def thresholds():
    bounds = [510463528276, 500078265739, 500000753326, 500000007503]
    for digit in (1,2,3,4):
        h = one/10**digit
        A, t0 = threshold(h,4)
        assert bounds[digit-1] < 10**12 * A < bounds[digit-1]+1
        print("Threshold m=4, x=1e-%d: %.15f  switch %.15f" %
              (digit, float(A.mid), float(t0.mid)))
    for m in (2,3,4,5,9):
        h = one/10**15
        A, _ = threshold(h,m)
        assert abs((A-one/2)/h**2-(m-1)**2*one/12) < iv.mpf('1e-12')
        B, _ = threshold(h,m,h**3)
        assert 0 < B < A


def divergence(flow, base):
    mask = flow > 0
    return (base-flow).sum() + (flow[mask]*np.log(flow[mask]/base[mask])).sum()


def rule(n):
    nodes, weights = np.polynomial.legendre.leggauss(n)
    return (nodes+1)/2, weights/2


RULES = [rule(28), rule(56)]


def bridge_example(mu, Q, f, times, heights, warp):
    """Compare conditional flows in both orientations, including the end gaps."""
    dt = np.diff(times)
    masks = [f == v for v in heights]
    n = len(f)
    ref = [expm(t*Q) for t in dt]
    forward, backward = [mu*masks[0]], [masks[-1].astype(float)]
    for i, P in enumerate(ref):
        forward.append((forward[-1]@P)*masks[i+1])
    for i in reversed(range(len(dt))):
        backward.insert(0, masks[i]*(ref[i]@backward[0]))
    mass = forward[-1].sum()
    assert abs(mass-mu@backward[0]) < 1e-12
    start, finish = forward[1].sum(), mu@backward[3]
    rates = Q.copy()
    np.fill_diagonal(rates, 0.)
    rev = rates.T * mu / mu[:,None]
    kill = .5*((np.sqrt(rates)-np.sqrt(rev))**2).sum(1)
    logratio = np.log((rates+np.eye(n))/(rev+np.eye(n)))
    theta = max(abs(dt[i]/warp[i]-1) for i in (1,2))
    changed = mu*masks[0]
    for i, t in enumerate(warp):
        changed = (changed@expm(t*Q))*masks[i+1]
    q = changed.sum()
    total = np.zeros(6)
    for idx in (1,2):
        length = dt[idx]
        speed = length/warp[idx]
        assert .25 <= speed <= 8

        def integrand(t):
            a = forward[idx]@expm(t*Q)
            b = expm((length-t)*Q)@backward[idx+1]
            state = a*b/mass
            flow = a[:,None]*rates*b/mass
            assert abs(state.sum()-1) < 1e-9
            outgoing = state[:,None]*rates
            incoming = state[:,None]*rev
            C = flow+(speed-1)*np.maximum(flow-flow.T,0.)
            assert np.max(abs((C-C.T)-speed*(flow-flow.T))) < 2e-10
            traffic = .5*((flow-flow.T)**2/(flow+flow.T+np.eye(n))).sum()
            return np.array([divergence(flow,outgoing), divergence(flow.T,incoming),
                             state@kill,(flow*logratio).sum(), traffic,
                             divergence(C,outgoing)/speed])

        # Smooth both logarithmic endpoint singularities before quadrature.
        def integrate(rule):
            integral = np.zeros(6)
            for v, weight in zip(*rule):
                point = v**3 * (10 - 15*v + 6*v*v)
                jac = 30*v*v*(1-v)**2
                integral += length*jac*weight*integrand(length*point)
            return integral

        coarse, fine = (integrate(rule) for rule in RULES)
        assert np.max(abs(coarse-fine)) < 2e-6
        total += fine
    fcost, bcost, hazard, ell, traffic, cf = total
    tol = 2e-6
    assert fcost >= -tol and bcost >= -tol
    assert fcost <= log(start/mass)+tol and bcost <= log(finish/mass)+tol
    assert hazard <= fcost+ell/2+tol
    assert traffic <= 6*(fcost+bcost+2*hazard)+tol
    assert cf <= 92*fcost + 12*theta**2*traffic+tol
    assert log(mass/q) <= cf-fcost+tol
    return mass, q


def test_bridges():
    rng = Random(6240783)
    count = 0
    for trial in range(8):
        n = 4 + 2*(trial % 3)
        f = np.repeat([1,-1],n//2)
        mu = np.array([rng.uniform(.1,1.) for _ in f])
        for sign in (1,-1):
            mu[f==sign] /= 2*mu[f==sign].sum()
        w = np.full((n,n),.002)
        for _ in range(n):
            cycle = rng.sample(range(n),rng.randint(3,n))
            w[cycle,np.roll(cycle,1)] += rng.random()
        Q = w / mu[:,None]
        Q -= np.diag(Q.sum(1))
        Q *= 10**rng.uniform(-1.4,.2)/(-np.diag(Q)).max()
        m = 2 + trial % 4
        step = rng.uniform(.01,.48)
        center = m + (step if trial % 2 else -step)
        times = [0., step, .75, center, center+step]
        probs = np.zeros((2,2))
        for i in (0,1):
            for j in (0,1):
                labels = [(-1)**i, -(-1)**i, -1, (-1)**j, -(-1)**j]
                warp = [step,1+i*step-step,m-1-j*step,step]
                for sign in (1,-1):
                    p, _ = bridge_example(mu,Q,f,times,sign*np.asarray(labels),warp)
                    probs[i,j] += p
                    count += 1

        def flip(t):
            return mu@(expm(t*Q)*(f[:,None] != f)).sum(1)

        second = flip(center+step) - 2*flip(center) + flip(center-step)
        assert abs(second-2*(probs[0,0]-probs[1,0]-probs[0,1]+probs[1,1])) < 1e-11
    print("Conditional paths tested in both directions:",count)


def optimize():
    # Normalize the lowest clock speed to one.
    count = 0
    for k in (1, 1.01, 1.2, 2, 10, 100, 1e5):
        def worst(m, scale):
            a = (3*(k+1)/(k*k*m*(m-1)))**(1/3)
            def objective(t):
                return (m+1)*(t/3+1/(m*(m-1)*t*t))
            return max(objective(a*scale),objective(k*a*scale))
        values = [worst(m,1.) for m in range(2,81)]
        assert np.argmin(values)+2 == 4
        for m in range(2,81):
            for i in range(-8,9):
                assert worst(m,1+i/20.) >= worst(m,1.)*(1-1e-12)
                count += 1
    print("Endpoint comparisons:", count)
    # Independent bisection for the varying-speed design threshold.
    regimes = [0, 0, 0]
    for beta in (.22, .51, 2/3, .8, 1., 1.5, 1.9, 2., 2.41):
        for k in (30, 60, 90, 120, 150):
            eps = 10.**(-k)
            low, high = eps**(1/3), 1.
            for _ in range(120):
                t = (low*high)**.5
                v = (3+beta)*log(t)-log(eps)
                logphi = 0 if v >= 0 else v-log(1-v)
                if 3*log(eps)+logphi > 11*log(t):
                    low = t
                else:
                    high = t
            if beta <= 2/3:
                assert abs(log(high)-3*log(eps)/11) < 1e-10
                regimes[0] += 1
            elif beta < 2 and (2-beta)*(-log(eps))/3 > log(1-beta*log(eps)/3):
                logerr = (8-beta)*log(high) + log(1+log(eps)-(3+beta)*log(high))
                assert abs(logerr-2*log(eps)) < 1e-10
                regimes[1] += 1
            else:
                # The cube-root constraint can still bind close to beta=2.
                assert abs(log(high)-log(eps)/3) < 1e-10
                regimes[2] += 1
    print("Speed-drift tests by regime:", regimes)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    examples()
    thresholds()
    optimize()
    test_bridges()
