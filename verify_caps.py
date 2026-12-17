"""Checks for the cycle cap results in Sections 17 onward of prefactor.tex.

The sector and price brackets use interval arithmetic. A separate diagnostic
generates the actual chains and tests both rates, stationarity and convergence.
"""
from functools import lru_cache
from math import cos, pi, sin, sqrt, tan

from mpmath import iv

PAIRS = ((3, 3), (1, 3), (3, 4), (4, 4), (1, 4), (2, 4), (5, 5))
# Entries are (phase at entry in degrees, negative x offset times alpha,
# y offset times alpha+1, exit index, number of sides).
SPECS = ((54, 0, 72, 1, 5), (18, 0, 36, 2, 5),
         (72, 36, 0, 3, 5), (36, 72, 0, 4, 5), (60, 60, 0, 4, 6))
RATIOS = ("1.38196601", "2.09398188", "2.23606798", "3.61803399",
          "4.68078795", "5.48211572", "2.00000000")


def shape(j, alpha):
    deg, px, qy, exit_index, n = SPECS[j-1]
    p = iv.cos(iv.pi*px/180) if px else 0
    q = iv.cos(iv.pi*qy/180) if qy else 0
    corners = []
    for k in range(n):
        t = iv.pi*(deg*n+360*k)/(180*n)
        x, y = iv.cos(t), iv.sin(t)
        X, Y = alpha*x-p, (alpha+1)*y+q
        corners.append((X, Y, x*Y-y*X, x*X+y*Y))
    return corners, exit_index


def join(pair, alpha):
    (x, y, *_), (u, v, *_) = (shape(j, alpha)[0][0] for j in pair)
    return x*v+y*u


def root(pair):
    return _root(pair, iv.dps)


@lru_cache(maxsize=32)
def _root(pair, precision):
    assert iv.dps == precision
    lo, hi = iv.mpf("0.1"), iv.mpf(4)
    assert join(pair, lo) < 0 < join(pair, hi)
    # Divide at two interior probes to handle an exact midpoint root.
    for _ in range(105):
        mid = (lo+hi)/2
        value = join(pair, mid)
        if value < 0:
            lo = mid
        elif value > 0:
            hi = mid
        else:
            assert 0 in value
            lo, hi = (lo+mid)/2, (hi+mid)/2
            assert join(pair, lo) < 0 < join(pair, hi)
    assert join(pair, lo) < 0 < join(pair, hi)
    return iv.mpf([lo.a, hi.b])


def exact_identities():
    """Reduce at a primitive 60th root of unity. Angles are multiples of 6 degrees."""
    from sympy import Poly, cyclotomic_poly, symbols
    z, a = symbols("z a")
    phi = cyclotomic_poly(60, z)

    def zero(value):
        assert Poly(value, z, a, domain="QQ").rem(Poly(phi, z, a, domain="QQ")).is_zero

    def unit(deg):
        assert deg % 6 == 0
        k = (deg // 6) % 60
        # z**15 is i. Keep only nonnegative powers.
        return (z**k+z**((-k) % 60))/2, (z**((15-k) % 60)-z**((15+k) % 60))/2

    entries = []
    for j, (deg, px, qy, end, n) in enumerate(SPECS, 1):
        p = unit(px)[0] if px else 0
        q = unit(qy)[0] if qy else 0
        for i in range(n):
            x, y = unit(deg+360*i//n)
            X, Y = a*x-p, (a+1)*y+q
            P = x*Y-y*X
            if i == 0:
                first = P
                entries.append((X, Y))
            elif i == end:
                zero(P+first)
                sign = -1 if j in (1, 2) else 1
                zero(X-sign*entries[-1][0])
                zero(Y+sign*entries[-1][1])
            else:
                zero(P)
            if j == 3 and i == 4:
                zero(X.subs(a, p))
                zero(Y.subs(a, p))

    for pair, alpha in (((3, 4), unit(36)[0]), ((5, 5), 1),
                        ((3, 3), 1+2*unit(36)[0]), ((4, 4), 2-2*unit(36)[0])):
        (X, Y), (U, V) = (entries[j-1] for j in pair)
        zero((X*V+Y*U).subs(a, alpha))
    print("Exact corner, reflection and special join identities modulo Phi_60.")


def resonances():
    iv.dps = 95
    for pair, target in zip(PAIRS, RATIOS):
        alpha = root(pair)
        ratio = 1+1/alpha
        assert abs(ratio-iv.mpf(target)) < iv.mpf("0.000000005")
        if pair == (3, 4):
            assert 0 in alpha-iv.cos(iv.pi/5)
        for j in pair:
            terms, exit_index = shape(j, alpha)
            for i, (_, _, cross, dot) in enumerate(terms):
                if i == 0:
                    assert cross > 0
                elif i == exit_index:
                    assert cross < 0 and 0 in cross+terms[0][2]
                else:
                    assert 0 in cross
                if pair == (3, 4) and j == 3 and i == 4:
                    assert 0 in dot
                else:
                    assert dot > 0
        print("Join", pair, "rate ratio", target, "alpha", float(alpha.mid))


def fixed_pair(lag, pair, lo, hi, price, sector_of_log):
    ratio = 1+1/root(pair)
    h = iv.mpf(lag)/1000
    t = 2*iv.pi/5
    radius = iv.exp(-3*h*(1-iv.cos(t)))
    r, y = radius*iv.cos(h*iv.sin(t)), radius*iv.sin(h*iv.sin(t))
    # The sign on the two z faces selects the required ratio.
    def mismatch(z):
        a, b, _, _ = sector_of_log(r, y, iv.mpf(z))
        return b-ratio*a
    assert mismatch(lo) > 0 > mismatch(hi)
    a, b, w, k = sector_of_log(r, y, iv.mpf([lo, hi]))
    bias = k*iv.sin(iv.pi/5)/iv.cos(iv.pi/5)
    cost = 5*iv.log((1+bias)/(1-bias))
    assert 0 < bias < 1 and cost < iv.mpf(price)
    print(lag, "z-bracket", lo, hi, "cost", float(cost.a), float(cost.b))
    return cost


CASES = ((100, (2, 4), "0.32225119248", "0.32225119251", "2.241740"),
         (359, (3, 3), "0.33330399313", "0.33330399317", "3.409300"))


def make_chain(pair, count, bias=.19):
    """Return masses, two coordinates, reversible and biased row generators."""
    import numpy as np
    alpha = float(root(pair).mid)
    n = SPECS[pair[0]-1][-1]
    size = 1+(n-1)*count
    mu, points = np.zeros(size), np.zeros((size, 2))
    sym, flow = np.zeros((size, size)), np.zeros((size, size))
    base = np.array([alpha, alpha+1])
    exit_site, fresh = 0, 1
    for m in range(count):
        j = pair[m % 2]
        deg, px, qy, end, _ = SPECS[j-1]
        p = cos(pi*px/180) if px else 0.
        q = cos(pi*qy/180) if qy else 0.
        t = pi*deg/180+2*pi*np.arange(n)/n
        u = np.column_stack((np.cos(t), np.sin(t)))
        z = u+np.array([-p, q])/base
        r = 1/np.linalg.norm(z[0]*base)
        if m and np.linalg.norm(r*z[0]-points[exit_site]) > 1e-8:
            z, u = -z, -u
        if m:
            assert np.linalg.norm(r*z[0]-points[exit_site]) < 1e-11
        ids = [exit_site]+list(range(fresh, fresh+n-1))
        fresh += n-1
        exit_site = ids[end]
        points[ids] = r*z
        cross = u[:, 0]*z[:, 1]*base[1]-u[:, 1]*z[:, 0]*base[0]
        conductance = 1/(r*r*cross[0])
        lap = 2*(1-cos(2*pi/n))
        for k, i in enumerate(ids):
            l = ids[(k+1) % n]
            sym[i, l] = sym[l, i] = conductance
            flow[i, l], flow[l, i] = conductance, -conductance
            if pair == (3, 4) and j == 3 and k == 4:
                mu[i] = count
                points[i] = 0
            else:
                R = base*z[k]
                mu[i] += lap*conductance*(u[k] @ R)/(R @ R)
    assert np.all(mu > 0)
    np.fill_diagonal(sym, -sym.sum(axis=1))
    return mu, points, sym/mu[:, None], (sym+bias*flow)/mu[:, None]


def test_chains():
    import numpy as np
    from scipy.sparse import csr_matrix
    from scipy.sparse.linalg import expm_multiply
    from scipy.linalg import expm
    iv.dps = 85
    for pair in PAIRS:
        alpha = float(root(pair).mid)
        n = SPECS[pair[0]-1][-1]
        bias = .19
        w = bias*sqrt(alpha*(alpha+1))/tan(pi/n)
        block = np.array([[-alpha, w], [-w, -alpha-1]])
        prev = None
        for count in (8, 32, 128):
            mu, z, rev, Q = make_chain(pair, count, bias)
            assert np.linalg.norm(mu @ Q) < 1e-10
            assert abs(Q.sum(axis=1)).max() < 1e-11
            actual = mu[:, None]*Q
            mask = actual > 0
            assert (actual.T[mask] > 0).all()
            ratios = np.abs(np.log(actual[mask]/actual.T[mask]))
            assert abs(ratios-2*np.arctanh(bias)).max() < 1e-12
            z -= (mu @ z)/mu.sum()
            z /= np.sqrt(mu @ (z*z))
            assert abs(z[:, 0] @ (mu*z[:, 1])) < 2e-11
            residual = np.sqrt(mu @ (Q @ z-z @ block)**2).max()
            norms = []
            for time in (0.2, 0.7, 1.4):
                y = expm_multiply(time*csr_matrix(Q), z)
                norms.append(abs(z.T @ (mu[:, None]*y)-expm(time*block)).max())
            if prev:
                assert residual < .56*prev[0] and max(norms) < .65*prev[1]
            prev = residual, max(norms)
        print("Finite chain diagnostic", pair, "128 cells", prev)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    from verify_finite_gap import sector_of_log
    exact_identities()
    resonances()
    for case in CASES:
        fixed_pair(*case, sector_of_log)
    test_chains()
