"""Audit the strong-driving paper. Run with Python 3.12 and mpmath.

All identities in fractions are exact. High-precision checks of the entropy
expansions use trial networks. They do not optimize over arbitrary chains.
"""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import prod
from random import Random

from mpmath import mp


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def apply(a, x):
    return [dot(row, x) for row in a]


def trans(a):
    return list(zip(*a))


def matmul(a, b):
    return [apply(trans(b), row) for row in a]


def det(a):
    n = len(a)
    return sum((-1)**sum(p[i] > p[j] for i, j in combinations(range(n), 2))
               * prod(a[i][j] for i, j in enumerate(p))
               for p in permutations(range(n)))


def shift(a, s, sign=1):
    return [[s*(i == j)+sign*x for j, x in enumerate(row)]
            for i, row in enumerate(a)]


def sub(a, rows, cols):
    return [[a[i][j] for j in cols] for i in rows]


def adj(a):
    def drop(i):
        return [j for j in range(len(a)) if j != i]
    return [[(-1)**(i+j)*det(sub(a, drop(j), drop(i))) for j in range(len(a))]
            for i in range(len(a))]


def close_diagonal(q):
    for i, row in enumerate(q):
        row[i] = -sum(x for j, x in enumerate(row) if i != j)


def check_chain(q, mu, f, k, finite=True):
    n = len(q)
    assert sum(mu) == 1 and min(mu) > 0 and dot(mu, f) == 0
    assert all(sum(row) == 0 for row in q) and not any(apply(trans(q), mu))
    assert all(q[i][j] >= 0 for i, j in permutations(range(n), 2))
    if finite:
        assert all(bool(q[i][j]) == bool(q[j][i]) for i, j in combinations(range(n), 2))
    for start in range(n):
        seen = {start}
        for _ in range(n):
            seen |= {j for i in seen for j in range(n) if q[i][j] > 0}
        assert len(seen) == n
    v = f
    a, b = F(1), F(0)
    for _ in range(24):
        assert dot(mu, [x*y for x, y in zip(f, v)]) == a
        v = apply(q, v)
        a, b = -a-k*b, -b+k*a


def six():
    q = [[F(0)]*6 for _ in range(6)]
    for i, j, a, b in [(0, 1, 5, 2), (1, 0, 1, 2), (1, 2, 8, 5),
                       (1, 4, 3, 10), (1, 5, 3, 10), (2, 1, 1, 10),
                       (2, 4, 1, 60), (2, 5, 41, 60), (3, 0, 4, 3),
                       (3, 4, 1, 6), (4, 3, 9, 4), (4, 5, 1, 12),
                       (5, 4, 7, 6)]:
        q[i][j] = F(a, b)
    close_diagonal(q)
    return q, [F(i, 16) for i in (2, 2, 4, 3, 2, 3)], [1]*3+[-1]*3


def reset(q, mu, delta):
    return [[(1-delta)*v+delta*(mu[j]-(i == j)) for j, v in enumerate(row)]
            for i, row in enumerate(q)]


def check_six():
    q, mu, f = six()
    check_chain(q, mu, f, F(1), finite=False)
    for k in (F(1, 10), F(3, 5), F(99, 100), F(9999999, 10000000)):
        check_chain(reset(q, mu, 1-k), mu, f, k)
    a, b = range(3), range(3, 6)
    # Seven evaluations suffice for the degree-six polynomial identities.
    for s in map(F, range(7)):
        z = shift(q, s, -1)
        assert det(z) == s*(s+4)*(s*s+2*s+2)*(s*s+5*s+7)
        x, y = sub(z, a, a), sub(z, b, b)
        u, w = sub(q, a, b), sub(q, b, a)
        da, db = 2*s**3+12*s*s+19*s+8, 2*s**3+10*s*s+15*s+7
        assert 2*det(x) == da and 2*det(y) == db
        e = apply(matmul(adj(x), u), [1]*3)[0]
        r = apply(matmul(adj(y), w), [1]*3)
        assert 2*e == 3*s+8 and 2*dot([F(0), F(1, 6), F(5, 6)], r) == s+7
        assert 4*dot(matmul(adj(x), u)[0], r) == (3*s+8)*(s+7)+6*s*s
    return q, mu


def five(d, v):
    """Exact rational input gives exact rates, including the matching root."""
    k, m, c = 1-d, 1-v/2, 1+d/3
    mass = [F(1), F(1), m, m, v]
    mu, f = [x/4 for x in mass], [1, 1, -1, -1, -1]

    def cross(a):
        u = [a, -a, c, c*(v/m-1), -c]
        b = [(1-k*x)/2 for x in u]
        q = [[F(0)]*5 for _ in range(5)]
        q[0][4] = v*d/2
        q[0][3] = b[0]-q[0][4]
        q[1][2], q[2][1], q[3][0], q[4][0] = b[1:]
        bal = k*(dot(mass, [x*x for x in u])-4)
        bal += 2*sum(mass[i]*q[i][j]*(u[i]+u[j]) for i, j in permutations(range(5), 2))
        return bal, q, [x*y for x, y in zip(f, u)]

    b0, b1 = cross(F(0))[0], cross(F(1))[0]
    assert cross(F(2))[0] == 2*b1-b0
    a = b0/(b0-b1)
    balance, q, g = cross(a)
    assert balance == 0
    for i, j in [(0, 1), (1, 0), (2, 3), (4, 3)]:
        q[i][j] = (-k*f[i]-g[i]-sum(q[i][t]*(g[t]-g[i]) for t in range(5)))/(g[j]-g[i])
    for i in (2, 4):
        q[3][i] = (mass[i]*sum(q[i])-dot(mass, trans(q)[i]))/m
    close_diagonal(q)
    assert apply(q, f) == [-x+k*y for x, y in zip(f, g)]
    assert apply(q, g) == [-k*x-y for x, y in zip(f, g)]
    assert dot(mu, g) == 0 and dot(mu, [x*y for x, y in zip(f, g)]) == 0
    return q, mu, f


def check_minors():
    """Stress-test the bordered determinant, its signs and the shifted cubic."""
    rng = Random(525607)
    a, b = range(2), range(2, 5)
    ident = [[F(i == j) for i in b] for j in b]
    for _ in range(50):
        q = [[F(rng.randint(1, 11), 7) for _ in range(5)] for _ in range(5)]
        close_diagonal(q)
        u, w = sub(q, a, b), sub(q, b, a)
        for s in [F(-1), F(1, 2), F(-3, 4)]:
            z = shift(q, s, -1)
            for row in z[:2]:
                row[0] += 2
                row[1] += 3
            M, t = sub(z, a, a), sub(z, b, b)
            y = matmul(matmul(u, adj(t)), w)
            # Z is the determinant of the bordered matrix with zero AA block.
            Z = det([[F(0), F(0)]+row[2:] for row in z[:2]]+z[2:])
            assert Z*det(t) == det(y)
            assert det(z) == (det(t)*det(M)-M[1][1]*y[0][0]-M[0][0]*y[1][1]
                              + M[0][1]*y[1][0]+M[1][0]*y[0][1]+Z)
            r, h, v = (t[i][i] for i in range(3))
            dt = sum(dot(x, y) for x, y in zip(adj(t), ident))
            (a1, a2, a3, a4, a5, a6) = (-t[i][j] for i, j in permutations(range(3), 2))
            assert det(t) == (v*dt-v*v*(r+h)-(h-v)*a2*a5-(r-v)*a4*a6
                              - a1*a4*a5-a3*a2*a6)
            G = [[v/det(t) for v in row] for row in adj(t)]
            assert G[0][1]*(a3*v+a4*a5) == G[1][0]*(a1*v+a2*a6)


def number(x):
    return mp.mpf(x.numerator)/x.denominator


def entropy(q, mu):
    return sum(number(mu[i]*q[i][j])*mp.log(number((mu[i]*q[i][j])/(mu[j]*q[j][i])))
               for i, j in permutations(range(len(q)), 2) if q[i][j] > 0)


def check_samples():
    """Six unequal lags and a positive realization of an undetectable mode."""
    with mp.workdps(85):
        zero, one = mp.mpf(0), mp.mpf(1)
        k, tau, amp, a = mp.mpf('.95'), mp.mpf('1e-5'), mp.mpf('1e-10'), mp.mpf(40)
        eta = 1+k
        times = list(map(mp.mpf, ['0', '.25', '.8', '1.12', '1.58', '2.1', '2.85']))

        def target(t):
            return mp.exp(-t)*mp.cos(k*t)

        def mismatches(alpha, omega, c, s, c1, c2, b):
            return [mp.exp(-alpha*t)*(c*mp.cos(omega*t)+s*mp.sin(omega*t))
                    + c1*mp.exp(-eta*t)
                    + mp.exp(-a*t)*(c2*mp.cos(b*t)+amp*mp.sin(b*t))-target(t)
                    for t in times]

        params = mp.findroot(mismatches, (one, k, one, zero, zero, zero, 4*mp.pi))
        assert max(abs(v) for v in mismatches(*params)) < mp.mpf('1e-70')
        alpha, omega, c, s, c1, c2, b = params
        # Basis columns are 1, f, g, fg, and two orthogonal copy contrasts.
        f = mp.matrix([1, 1, 1, 1, -1, -1])
        g = mp.matrix([1, 1, 1, -1, -1, 1])
        basis = mp.matrix([[1]*6, list(f), list(g), [f[i]*g[i] for i in range(6)],
                           [mp.sqrt(6), -mp.sqrt(6), 0, 0, 0, 0],
                           [mp.sqrt(2), mp.sqrt(2), -2*mp.sqrt(2), 0, 0, 0]]).T
        mu = mp.matrix([1, 1, 1, 3, 3, 3])/12
        mass = mp.diag(mu)
        tol = mp.mpf('1e-65')
        assert mp.norm(basis.T*mass*basis-mp.eye(6)) < tol
        w = mp.matrix([0, 1, 0, tau, tau, 0])
        ell = mp.matrix([0, c, s, c1/tau, c2/tau, amp/tau])
        transform = mp.eye(6)
        transform[:, 1] = w
        for j in range(2, 6):
            transform[:, j] -= w*ell[j]
        block = mp.diag([0, -alpha, -alpha, -eta, -a, -a])
        block[1, 2], block[2, 1], block[4, 5], block[5, 4] = -omega, omega, -b, b
        q = basis*(transform**-1)*block*transform*basis.T*mass
        min_rate = min(q[i, j] for i, j in permutations(range(6), 2))
        assert min_rate > 0 and mp.norm(q*mp.ones(6, 1)) < tol and mp.norm(mu.T*q) < tol

        def error(t):
            return abs((f.T*mass*mp.expm(t*q)*f)[0]-target(t))

        observed = max(map(error, times))
        hidden = error(mp.mpf('.025'))
        assert observed < tol and hidden > mp.mpf('1e-11')
        print("Six unequal lags. Smallest rate", mp.nstr(min_rate, 12),
              "maximum error", mp.nstr(observed, 5), "error at .025", mp.nstr(hidden, 12))
        return q, mu


def check_mass_penalty():
    """Change the minimum stationary mass while retaining the target."""
    with mp.workdps(65):
        for p in (120, 1000):
            d = F(1, 10**p)
            L = p*mp.log(10)
            baseline, mass, _ = five(d, F(str(2/L)))
            s = entropy(baseline, mass)
            for y in (mp.mpf('.5'), mp.mpf(2), mp.mpf(3)):
                q, mu, _ = five(d, F(str(2*y/L)))
                extra = entropy(q, mu)-s
                limit = (y-1-mp.log(y))/2
                assert abs(2*L*number(min(mu))-y) < mp.mpf('1e-60')
                assert abs(extra-limit) < 4*mp.log(L)/L
                if p == 1000:
                    print("Mass ratio", mp.nstr(y, 4), "excess", mp.nstr(extra, 9),
                          "predicted limit", mp.nstr(limit, 9))


def test():
    check_samples()
    check_mass_penalty()
    check_minors()
    q, mu = check_six()
    for v in (F(1, 20), F(1, 10), F(1, 4), F(2, 5)):
        for d in (F(1, 10**6), F(1, 10**9)):
            check_chain(*five(d, v), 1-d)

    with mp.workdps(65):
        # Conservative constants in the triangle estimate.
        assert 200*mp.pi/mp.sqrt(3) > 362
        assert max(8.1/362, 12.1/724)*mp.sqrt(2) < mp.mpf('.032')
        assert mp.exp(-mp.mpf('.25'))*mp.sin('.225') > mp.mpf('.173')
        assert mp.exp(-mp.mpf('.25'))*mp.cos('.25') > mp.mpf('.754')
        assert 3*F(173, 1000)/4 - F(246, 1000)**2/(4*F(173, 1000)) > F(4, 100)
        assert F(32, 1000) < F(4, 100)*F(968, 1000)
        c5 = (2+mp.log(mp.mpf(27)/4))/4
        c6 = sum(number(mu[i]*q[i][j])*mp.log(number(q[i][j]/mu[j] if not q[j][i]
                 else (mu[i]*q[i][j])/(mu[j]*q[j][i])))
                 for i, j in permutations(range(6), 2) if q[i][j] > 0)
        print("Residual entropy of the two constructions")
        print("        p       five          six          L^2 p_ji     x/delta")
        for p in (2, 6, 12, 30, 120, 500, 1000):
            d = F(1, 10**p)
            L = mp.log(10)*p
            v = F(str(2/L))
            t, m, f = five(d, v)
            if p <= 12:
                check_chain(t, m, f, 1-d)
            assert all(x >= 0 for i, row in enumerate(t) for j, x in enumerate(row) if i != j)
            s5 = entropy(t, m)-3*L/4-mp.log(L)/2
            s6 = entropy(reset(q, mu, d), mu)-L/2
            r, x = 4*L**2*number(m[3]*t[3][2]), number(t[1][0]/d)
            print(f"{p:9d} {float(s5):12.8f} {float(s6):12.8f} {float(r):13.8f} {float(x):12.8f}")
            assert abs(s6-c6) < 15*number(d)*(1+L)+mp.mpf('1e-58')
        assert abs(s5-c5) < mp.mpf('.002') and abs(r-1) < mp.mpf('.001')
        assert abs(x-mp.mpf(2)/3) < mp.mpf('.001')
        print("   limits", mp.nstr(c5, 14), mp.nstr(c6, 14), "  1      2/3")
    print("Exact generators, visits, minors and asymptotic checks passed.")


if __name__ == "__main__":
    test()
