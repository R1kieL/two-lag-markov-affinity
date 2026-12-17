"""Independent numerical and interval checks for the four-state curve paper."""

from itertools import permutations
from math import atan, atanh, cos, log, pi, sin, sqrt

import mpmath as mp
import numpy as np
from scipy.linalg import expm, null_space
from scipy.optimize import root

from curve_cost import four_samples


def model(q):
    rates = np.asarray(q, dtype=float).copy()
    np.fill_diagonal(rates, 0.)
    return rates-np.diag(rates.sum(1))


def square(k, tau):
    signs = np.array([[1., 1.], [1., -1.], [-1., 1.], [-1., -1.]])
    rates = np.zeros((4, 4))
    for i, (f, g) in enumerate(signs):
        rates[i, i ^ 2] = (1-k*f*g)/2
        rates[i, i ^ 1] = (tau+k*f*g)/2
    return model(rates), np.full(4, .25), signs[:, 0]


def six(k, tau, x):
    b = sqrt(1+x)
    q = np.zeros((6, 6))
    f = np.array([1., 1., 1., -1., -1., -1.])
    u = np.tile([-b, 0., b], 2)
    for i in range(6):
        q[i, 5-i] = (1-k*u[i])/2
    for j in (1, 4):
        for s in (1, -1):
            q[j+s, j] = tau+s*k/b
            q[j, j+s] = tau/(2*x)-s*k/(2*b)
    mu = np.tile([.5, x, .5], 2)/(2*b*b)
    return model(q), mu, f


def costs(q, mu):
    p = mu[:, None]*q
    edges = p > 0
    entropy = np.sum(p[edges]*np.log(p[edges]/p.T[edges]))
    # Enumerate every simple cycle up to rotation, including chords.
    n = len(mu)
    price = 0.
    ls = np.zeros_like(q)
    ls[edges] = np.log(q[edges]/q.T[edges])
    for k in range(3, n+1):
        for v in permutations(range(n), k):
            if min(v) != v[0]:
                continue
            chain = list(zip(v, v[1:]+v[:1]))
            if all(q[i, j] > 0 for i, j in chain):
                price = max(price, sum(ls[i, j] for i, j in chain))
    return price, entropy


def compare(q, mu, f, k, tau):
    assert np.min(q-np.diag(q.diagonal())) >= -1e-13
    assert abs(mu@f) < 1e-13 and abs(mu.sum()-1) < 1e-13
    assert np.linalg.norm(mu@q) < 1e-12 and np.linalg.norm(q.sum(1)) < 1e-12
    plane = np.array([[-1., -k], [k, -tau]])
    for t in (.003, .16, .7, 1., 3., 9.):
        assert abs((f*mu)@expm(t*q)@f-expm(t*plane)[0, 0]) < 2e-12


def constructions():
    rng = np.random.default_rng(15916)
    for i in range(80):
        tau = rng.uniform(.6, 2.4)
        k = rng.uniform(.02, min(.86, (tau-.5)/sqrt(2), .8*tau))
        x = rng.uniform(.005, min(1.5, .9*(1/k**2-1)))
        if not i:
            k, tau, x = .1, .65, 1.
        net = square(k, tau)
        compare(*net, k, tau)
        f4, cost4 = costs(*net[:2])
        assert abs(f4-4*(atanh(k)+atanh(k/tau))) < 1e-12
        assert abs(cost4-k*f4/4) < 1e-12
        net = six(k, tau, x)
        compare(*net, k, tau)
        f6, cost6 = costs(*net[:2])
        b, z = sqrt(1+x), k/tau
        expect = atanh(k*b)+atanh(z/b)+atanh(z*x/b)
        assert abs(f6-4*expect) < 1e-11 and abs(cost6-k*expect/b) < 1e-12
        if not i:
            q, mu, _ = net
            rev = (mu[:, None]*q).T/mu[:, None]
            order = [2, 1, 0, 5, 4, 3]
            assert np.allclose(q[order][:, order], rev) and cost6 < cost4
    with mp.workdps(75):
        for k, tau in (('.13', '.7'), ('.21', '1.1'), ('.65', '1.32'),
                       ('.9', '1'), ('.02', '2'), ('.99', '1')):
            k, tau = mp.mpf(k), mp.mpf(tau)
            z = k/tau

            def entropy(x):
                b = mp.sqrt(1+x)
                return k*(mp.atanh(k*b)+mp.atanh(z/b)+mp.atanh(z*x/b))/b

            def psi(t):
                return t/(1-t*t)-mp.atanh(t)

            diff = k*(psi(k)-psi(z)-2*(mp.atanh(z)-z))/2
            assert abs(mp.diff(entropy, 0)-diff) < mp.mpf('1e-65')
            assert mp.diff(entropy, mp.mpf('.001'), 2) > 0
            if tau == 1:
                assert entropy(mp.mpf('.00001')) < entropy(0)
    print("80 pairs of square/hexagon generators, every simple cycle, six derivative tests.")


def current_audit(q, mu, f):
    """Independently remove monochromatic cycles before charging the internal edges."""
    n = len(mu)
    q = q/(-(mu*f)@q@f)
    rates = mu[:, None]*q
    c, j = (rates+rates.T)/2, rates-rates.T
    cross = f[:, None] != f[None, :]
    same = ~cross & ~np.eye(n, dtype=bool)
    keep = np.maximum(j, 0.)
    # List simple positive cycles and subtract internally first, then mixed.
    retained = np.zeros_like(q)
    through, cap = 0., 0
    for mixed in (False, True):
        for length in range(3, n+1):
            for nodes in permutations(range(n), length):
                if min(nodes) != nodes[0] or (len(set(f[list(nodes)])) > 1) != mixed:
                    continue
                row, col = list(nodes), list(nodes[1:]+nodes[:1])
                mass = np.min(keep[row, col])
                if mass <= 0:
                    continue
                keep[row, col] -= mass
                if mixed:
                    retained[row, col] += mass
                    through += mass*np.log(rates[row, col]/rates[col, row]).sum()
                    cap = max(cap, length)
    assert np.max(keep) < 1e-12
    jp = retained-retained.T
    assert np.max(abs(jp[cross]-j[cross])) < 1e-12
    e = abs(j[cross]).sum()
    assert 0 < e < 1
    total = abs(jp[same]).sum()
    assert total < (cap-2)*e/2+1e-11
    gate = (rates[cross]*np.log(rates[cross]/rates.T[cross])).sum()
    assert gate >= e*atanh(e)-1e-11
    gap = 1-(f*mu)@q@q@f
    if gap > 0:
        assert gate+1e-11 >= sqrt(gap)*atanh(sqrt(gap))
    contribution = .5*np.sum(jp[same]**2/c[same])
    gen = -q+np.ones((n, 1))*mu
    for discount in (0., .05, 1., 5.):
        v = np.linalg.solve(gen+discount*np.eye(n), f)
        v0 = (mu*f)@v
        d = 1/v0-1-discount
        g = v/v0-f
        energy = (mu*g)@(discount*g-q@g)
        split = -.5*np.sum((jp*f[:, None]*(g[None, :]-g[:, None]))[same])
        assert abs(2*split-energy-d) < 1e-10 and d < contribution+1e-10
        if d > 0:
            assert through+1e-11 >= gate+total*atanh(d/total)
    return gap > 0


def current_examples():
    rng = np.random.default_rng(4004)
    count = positive = 0
    for n in range(4, 7):
        f = np.where(np.arange(n) < n//2, 1., -1.)
        for i in range(42):
            mu = np.r_[rng.dirichlet([8]*int(n//2))/2, rng.dirichlet([8]*(n-n//2))/2]
            flux = rng.uniform(.03, .12, size=(n, n))
            flux += flux.T.copy()
            for _ in range(rng.integers(1, 6)):
                cycle = rng.choice(n, size=rng.integers(3, n+1), replace=False)
                flux[cycle, np.roll(cycle, 1)] += rng.uniform(.2, 1.2)
            if i % 2:
                flux[np.arange(n), np.roll(np.arange(n), 1)] += 3
            positive += int(current_audit(model(flux/mu[:, None]), mu, f))
            count += 1
    assert positive > 30
    print(f"{count} net-current decompositions, {positive} positive curvature gaps, four discounts each.")


def plane_tests():
    rng = np.random.default_rng(4104)
    kinds = {}
    for split in (1, 2):
        f = np.where(np.arange(4) < split, 1., -1.)
        for _ in range(1200):
            mu = np.r_[rng.dirichlet([100]*split), rng.dirichlet([100]*(4-split))]/2
            basis = null_space(np.vstack((np.sqrt(mu), np.sqrt(mu)*f)))/np.sqrt(mu)[:, None]
            angle = rng.uniform(0, 2*pi)
            basis = basis@np.array([[cos(angle), sin(angle)], [-sin(angle), cos(angle)]])
            u = np.column_stack((f, basis))
            tau = rng.uniform(.6, .99)
            k = rng.uniform(.01, (tau-.5)/sqrt(2))
            stretch = rng.uniform(.5, 1.8)
            center = np.array([[-1., -k/stretch, rng.uniform(-.3, .3)],
                               [k*stretch, -tau, rng.uniform(-.25, .25)],
                               [0, 0, -rng.uniform(.65, 1.4)]])
            q = u@center@u.T*mu
            if (q-np.diag(q.diagonal())+np.eye(4)).min() < .00001:
                continue
            if split == 1:
                q = (mu[:, None]*q).T/mu[:, None]
            compare(q, mu, f, k, tau)
            price, diss = costs(q, mu)
            target = 4*(atanh(k)+atanh(k/tau))
            assert price > target and diss > k*target/4
            kinds[split] = kinds.get(split, 0)+1
    assert min(kinds.values()) > 35 and len(kinds) == 2
    print(f"Nonuniform hidden modes in both time directions, singleton {kinds[1]}, paired {kinds[2]}.")


def geometry():
    rng = np.random.default_rng(3482)
    for _ in range(1500):
        tau = rng.uniform(.50001, .999999)
        k = rng.uniform(.0000001, (tau-.5)/sqrt(2))
        z = k/tau
        ratio = (tau*tau-k*k)/(1-k*k)
        nu = k/(ratio+tau)
        lam = nu*ratio
        p = atanh(k)+atanh(z)
        # Independent optimization variables partition a fixed affinity budget.
        vals = np.tanh(2*p*rng.dirichlet([2]*4))
        assert .25 <= ratio < 1 and abs(lam/k+nu/z-1) < 1e-12
        assert abs((lam+nu)/np.tanh(p)+2*sqrt(lam*nu)/np.sinh(p)-1) < 1e-11
        s = rng.uniform(.001, 3.)
        cross, inner = vals[:2].mean(), vals[2:].mean()
        for excess in (s*s, max(0., 1-s*s)):
            assert (lam+nu*excess)/cross+nu*s*s/inner >= s-1e-12
    print("1500 independent tests of the geometric cycle comparison.")


def alias_and_missing():
    a, b = -log(.26)/2, atan(.2)
    observed = np.array([.5, .24, .11, .0476])
    c = 1.1*a

    def values(x, delta):
        u, v, w = x
        mat = np.array([[-u, -w, delta], [w, -v, 0.], [delta, 0., -c]])
        f = np.array([1., 1., -1., -1.])
        g = np.array([1., -1., 1., -1.])
        basis = np.column_stack((f, g, f*g))
        generator = basis@mat@basis.T/4
        assert np.min(generator-np.diag(generator.diagonal())+np.eye(4)) > 0
        return np.array([f@expm(j*generator)@f/4 for j in range(1, 5)])

    delta = .058
    sol = root(lambda x: values(x, delta)[:3]-observed[:3], [a, a, b], tol=1e-12)
    changed = values(sol.x, delta)
    assert np.max(abs(changed[:3]-observed[:3])) < 1e-13
    assert abs(changed[3]-observed[3]) > 1e-9
    # A slow grid can alias two distinct generator frequencies.
    alpha, beta = 7., .4
    fits = []
    for w in (beta, 2*pi-beta):
        q, mu, f = square(w/alpha, 1.)
        fits.append([f@expm(alpha*t*q)@f/4 for t in (.5, 1, 2, 3, 4)])
    assert np.max(abs(np.subtract(fits[0][1:], fits[1][1:]))) < 1e-13
    assert abs(fits[0][0]-fits[1][0]) > .05
    print(f"First three preserved, r4 changes by {changed[3]-observed[3]:.9g}. Aliasing example checked.")


def certified():
    data = ('.5', '.24', '.11', '.0476')
    exact = four_samples(*data)
    assert exact['affinity'] == ('2.4153990389', '2.4153990390')
    assert exact['entropy'] == ('0.1191972613', '0.1191972614')
    calibration = [(6, 3, 4, '2.30146', '0.067767'), (7, 7, 5, '2.40409', '0.094825'),
                   (8, 16, 6, '2.41426', '0.107545'), (9, 34, 7, '2.41528', '0.113719')]
    for power, n, j, af, sig in calibration:
        eps = f'1e-{power}'
        row = four_samples(*data, error=eps, mesh=n, shift=j)
        assert row['affinity'].startswith(af) and row['entropy'].startswith(sig)
        assert row['mode'] == 'floor' and row['mesh'] == n
    assert four_samples(*data, error='.001')['affinity'] is None
    assert four_samples(*data, error='1e-15')['entropy'].startswith('0.1191')
    miss = four_samples('.5', '.24', '.11000001', '.0476', error='1e-8')
    assert miss['effective_error'] == '1/50000000'
    for args in (('.5', '.24', '.11', '.048'), ('.5', '.25', '.1', '.04')):
        try:
            four_samples(*args)
        except ValueError:
            continue
        raise AssertionError("Out-of-scope exact samples accepted.")
    # Independent enclosures for the strict gain, including the reversible-sign trial.
    iv = mp.iv
    previous = iv.dps
    try:
        iv.dps = 70

        def A(x):
            return iv.log((1+x)/(1-x))/2

        a = -iv.log(iv.mpf('.26'))/2
        k = iv.atan2(iv.mpf('.2'), iv.mpf(1))/a
        r = iv.sqrt(2)*k
        tri = 4*A(r)+2*A(2*r)
        sq = 8*A(k)
        b = iv.sqrt(iv.mpf('1.2'))
        six_aff = 4*(A(k*b)+A(k/b)+A(k/(5*b)))
        for cost, tick in ((tri, '4.13342822'), (a*r*tri/4, '.28847142'),
                           (sq, '2.41539904'), (a*k*sq/4, '.11919726'),
                           (six_aff, '2.64232481'), (a*k*six_aff/(4*b), '.11903453')):
            assert abs(cost-iv.mpf(tick)) < iv.mpf('5e-9')
        assert six_aff/b < sq < six_aff
        k = iv.mpf('.1')
        z = k/iv.mpf('.65')
        r = iv.sqrt(2)
        assert (A(k*r)+2*A(z/r))/r < A(k)+A(z)
    finally:
        iv.dps = previous
    print("Exact costs, four error radii, inconclusive cases and strict improvements enclosed.")


def hidden_root():
    """Test the rational estimates on spectra with arbitrarily slow or fast third poles."""
    with mp.workdps(85):
        xi = mp.mpc('.5', '.1')
        alpha, beta = -mp.log(abs(xi)), mp.arg(xi)
        tests = 0
        for third in (mp.exp(-1000), mp.mpf('.49'), 1-mp.mpf('1e-35')):
            for n, j in ((3, 4), (16, 6), (150, 11)):
                eps = mp.mpf('1e-8')
                lam = xi+eps*mp.mpc('.1', '-.07')
                mass = eps/4
                vals = [lam, lam.conjugate(), third, xi, xi.conjugate()]
                weights = [(1-mass)/2]*2+[mass, -mp.mpf('.5'), -mp.mpf('.5')]

                def diff(fun):
                    return mp.fdot(weights, list(map(fun, vals)))

                for t in range(5):
                    assert abs(diff(lambda w: w**t)) < eps
                c = 2*(1+abs(xi))**2*(1+abs(lam))**2
                small = c/(xi.real*lam.real)**2
                t = mp.mpf(1)/n
                k = 1+t/(2**j)
                big = k**n
                cl = c*(1+big+big**2+big**3)/((big-1)*(big-max(abs(xi), abs(lam)))**4)
                bound = eps*(n*big*cl/k+(n-1)*small/k)
                assert abs(diff(lambda w: 1/(k-w**t))) < bound
                assert abs(diff(lambda w: w**t)) < eps*small
                assert abs(diff(lambda w: w**(2*t))) < eps*small
                assert abs((xi**t).real-mp.exp(-alpha*t)*mp.cos(beta*t)) < mp.mpf('1e-75')
                tests += 1
        print(f"{tests} spectral error tests through real roots exp(-1000) and 1-1e-35.")


def four_times():
    """Directly compare all sign words with their reversed words."""
    rng = np.random.default_rng(2112)
    tests = 0
    for k, tau in ((.1, .65), (.29, 1.), (.3, 1.3)):
        for x in (.2, .65, 1., 1.3):
            q, mu, f = six(k, tau, x)
            u = np.tile([-sqrt(1+x), 0., sqrt(1+x)], 2)
            v, g = u*u-1, f*u
            w = f*v
            gamma = 1+tau+tau/x
            assert np.allclose(q@w, k*(x-1)*g-gamma*w)
            odd = np.array([[-1, -k, 0], [k, -tau, 0], [0, 1, -gamma]])
            even = np.array([[-1-tau, -k], [k, -tau*(1+1/x)]])
            for _ in range(3):
                r, s = rng.uniform(.25, 1.3, 2)
                t = r+rng.uniform(.35, .9)
                p, h, m = [expm(q*z) for z in (t, s, r)]

                def words(a, b):
                    out = np.zeros((2, 2, 2))
                    for i, j, l in np.ndindex(out.shape):
                        mask = [f == 2*y-1 for y in (i, j, l)]
                        out[i, j, l] = (((mu*mask[0])@a)*mask[1])@b@mask[2]
                    return out

                assert np.max(abs(words(p, h)-words(h, p).transpose(2, 1, 0))) < 1e-12

                def product(left, right):
                    return ((((mu*f)@left)*f)@h)@(f*(right@f))

                direct = product(p, m)-product(m, p)
                _, yt, wt = expm(t*odd)[:, 0]
                _, yr, wr = expm(r*odd)[:, 0]
                vs = expm(s*even)[1, 0]
                formula = k*(1-x)*vs*(wt*yr-wr*yt)
                assert abs(formula-direct) < 2e-14
                if x != 1:
                    assert (1-x)*direct > 0
                tests += 1
    with mp.workdps(75):
        a = -mp.log(mp.mpf('.26'))/2
        k, x = mp.atan(mp.mpf('.2'))/a, mp.mpf('.2')
        b = mp.sqrt(1+x)
        q = mp.matrix(6)
        for i in range(6):
            q[i, 5-i] = (1-k*b*(i % 3-1))/2
        for i in (1, 4):
            for sign in (-1, 1):
                q[i, i+sign] = 1/(2*x)-sign*k/(2*b)
                q[i+sign, i] = 1+sign*k/b
        for i in range(6):
            q[i, i] = -sum(q[i, :])
        mu = mp.matrix([mp.mpf('.5'), x, mp.mpf('.5')]*2)/(2*b*b)
        d = mp.diag([1]*3+[-1]*3)
        p = mp.expm(a*q)
        val = (mu.T*d*(p*p*d*p*d*p-p*d*p*d*p*p)*d*mp.ones(6, 1))[0]
        assert mp.mpf('8.44389e-7') < val < mp.mpf('8.44390e-7')
    print(f"{tests} sign-law and fourth-order tests. Example reversal difference {float(val):.10g}.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled.")
    constructions()
    current_examples()
    plane_tests()
    geometry()
    alias_and_missing()
    certified()
    hidden_root()
    four_times()
