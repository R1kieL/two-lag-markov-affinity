"""Checks for the unrestricted two-time design.

The continuum lower test and the endpoint witnesses are interval calculations.
The combinatorial and scaling tests do not use the analytic optimization code.
"""
from itertools import product
from math import log
from random import Random

from mpmath import iv, mp

iv.dps = 270
mp.dps = 245
one = iv.mpf(1)
unit = iv.mpf([-1, 1])


def target(t):
    return iv.exp(-t) * iv.cos(t)


def continuum_floor(x, a, b, eps):
    """One certificate valid simultaneously for a <= v <= b."""
    D = 2 ** 50
    cap = 50 * one
    G = b / 3 + eps / a ** 2 + eps / (x * a) + (1 + eps / x + 2 * cap) * x / a ** 2
    alpha = 1 - D * x / a
    d = 1 - x ** 2 - eps / x - b * G / alpha
    assert x < a < b < 1 and d > 0 and alpha > 0
    z = iv.sqrt(1 - 2 * G / (alpha ** 2 * d ** 2 * (1 - one / D)))
    assert 0 < z < 1
    value = d * z * iv.log((1 + z) / (1 - z)) / 2
    assert value < cap
    return value


def candidate(t, theta):
    """Numerical search only. Return a decimal, independently tested below."""
    def residual(g):
        b = mp.sqrt(1 - 2 * (1 - theta) * g)
        mu = [(1 - theta) / 4, theta / 2, (1 - theta) / 4]
        q = mp.matrix(3)
        # Restrict to functions antisymmetric under a half turn.
        for i in range(3):
            for step in (-1, 1):
                j = i + step
                cross = j < 0 or j == 3
                bias = b if cross else theta
                rate = b * (1 + step * bias) / (8 * bias * mu[i])
                q[i, j % 3] += -rate if cross else rate
                q[i, i] -= rate
        return 2 * mp.fdot(mu, mp.expm(t * q) * mp.matrix([1, 1, 1])) - mp.exp(-t) * mp.cos(t)
    start = t / 3
    root = mp.findroot(lambda z: residual(z * start) / t ** 3, (.9, 1.1),
                       tol=mp.mpf("1e-130"), verify=False)
    return mp.nstr(start * root, 150)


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
        for k in range(1, 73):
            v = [t / k * sum(c * z for c, z in zip(row, v)) for row in Q]
            y += sum(p * w * z for p, w, z in zip(mu, f, v))
        norm = t * sum(abs(c) for row in Q for c in row)
        tail = iv.exp(norm) * norm ** 73 / iv.factorial(73)
        assert tail < eps * iv.mpf("1e-25")
        values.append(y + unit * tail)
    return cost, values


# Page 17, outward endpoints in millionths.
TABLE = {12: (14364566, 14367099), 18: (21272322, 21272573),
         24: (28180077, 28180080)}


def certified_examples():
    for k in (12, 18, 24):
        W = one / 10 ** k
        a = W / 1000
        b = 2 * W + a
        eps = W ** 8
        x = one / 10 ** (9 * k // 2)
        theta = f"1e-{k // 4}"
        g = iv.mpf(candidate(mp.mpf("2.001") * mp.mpf(10) ** (-k), mp.mpf(theta)))
        lower = continuum_floor(x, a, b, eps)
        upper, corrs = six_ring(one, g, iv.mpf(theta), (x, b), eps)
        errors = [abs(c - target(t)) / eps for c, t in zip(corrs, (x, b))]
        assert all(e < 1 for e in errors) and lower < upper
        lo, hi = TABLE[k]
        assert lo < lower * 10 ** 6 and upper * 10 ** 6 < hi
        print("W=1e-%d: %.12f <= floor <= %.12f, errors/eps %.3e, %.3e" %
              (k, float(lower.mid), float(upper.mid), *(float(e.b) for e in errors)))


def search(mask, K):
    """Bisection on 2K+1 bits. Return the index, then all midpoint locations."""
    value = lambda i: (mask >> i) & 1
    start = 0 if value(0) != value(K) else K
    stop = start + K
    if value(start) == value(stop):
        return None, []
    mids = []
    while stop - start > 1:
        mid = (stop + start) // 2
        mids.append(mid)
        if value(start) != value(mid):
            stop = mid
        else:
            start = mid
    assert value(start) != value(start + 1)
    return start, mids


def exhaustive_checks():
    K = 8
    found = 0
    for mask in range(1 << (2*K + 1)):
        i, mids = search(mask, K)
        coarse = {(mask >> j) & 1 for j in (0, K, 2*K)}
        assert (i is not None) == (len(coarse) == 2)
        if i is not None:
            found += 1
            assert len(mids) == 3 and len(set(mids)) == 3
            # A repeat at the same offset has no flip. Moving just the
            # middle test by one substep gives a double flip.
            assert ((mask >> i) & 3) in (1, 2)
    assert found == 3 * (1 << 15)
    tests = 0
    for l in (4, 6, 8):
        for late in (l, l + 1):
            length = 2 * l + late + 1
            # All columns with at most one change in this window.
            cols = {(1 << j) - 1 for j in range(length + 1)}
            cols |= {((1 << length)-1) ^ v for v in cols}
            assert len(cols) == 2 * length
            for u, v, w in product(cols, repeat=3):
                tests += 1
                first = ((u ^ v) >> l) & 1
                last = ((v ^ w) >> (l + late)) & 1
                if late == l + 1:
                    first = ((v ^ w) >> l) & 1
                    last = ((u ^ v) >> (l + late)) & 1
                if first and last:
                    nonconstant = (u ^ v) | (v ^ w)
                    assert nonconstant.bit_count() >= l - 1
    print("Exhausted", 2 ** 17, "fine rows and", tests, "triples of columns.")


def array_checks():
    rng = Random(12345607)
    K, l = 8, 2048
    history = l // 128
    samples = 0
    # Each column changes once. Repeats in the tested window are deliberate.
    for late in (l, l + 1):
        for case in range(12):
            size = 2 * l + late + 1
            # Only offsets within a row are modelled. Its right endpoint
            # is the first entry of the next row.
            starts = [rng.randrange(2) for _ in range(2*K+1)]
            cuts = [rng.randrange(size + 1) for _ in starts]
            starts[0], starts[K], starts[2*K] = 0, 1, 0
            for k in (0, K, 2*K):
                cuts[k] = rng.randrange(l + late + 1, size + 1)
            rows = [sum((s ^ (j >= c)) << i for i, (s, c) in enumerate(zip(starts, cuts)))
                    for j in range(size + 1)]
            keys = [(a & (1 | (1 << K) | (1 << (2*K))), b & 1)
                    for a, b in zip(rows, rows[1:])]
            success = 0
            errors = [0]*3
            changes = [0]*3
            for j in range(size - 1):
                for depth in range(3):
                    step = K >> (depth + 1)
                    changes[depth] += sum(((rows[j] ^ rows[j+1]) >> k) & 1
                                          for k in range(step, 2*K, 2*step))
            for j in range(history - 1, size - 5):
                if keys[j][1] != (rows[j] & 1) or len(set(keys[j-history+1:j+1])) > 1:
                    continue
                i, mids = search(rows[j], K)
                if i is None:
                    continue
                samples += 1
                for depth, k in enumerate(mids):
                    errors[depth] += ((rows[j] ^ rows[j+5]) >> k) & 1
                triple = [(rows[j+d] >> (i + (d == 3))) & 1 for d in (2, 3, 4)]
                success += triple[0] == triple[2] != triple[1]
            assert success >= l//2
            assert all(e <= 5*c for e, c in zip(errors, changes))
    print("Marked windows checked:", samples)


def scale_checks():
    def phi(z):
        return 1 if z >= 1 else z / (1 - log(z))

    cases = [0]*4
    for exponent in (12, 24, 60, 120):
        eps = 10. ** -exponent
        for i in range(4, 141):
            # Bisect the defining inequality in log units to avoid underflow.
            w = eps ** (i / 100)
            def score(t):
                return 3*log(eps) + log(phi(w*t**2/eps)) - 11*log(t)
            left, right = max(w, eps ** (1/3)), 1.
            for _ in range(110):
                mid = (left * right) ** .5
                if score(mid) > 0:
                    left = mid
                else:
                    right = mid
            t = right
            if w <= eps * (1 + log(eps**(1/3)/w)):
                cases[0] += 1
                assert abs(log(t/eps**(1/3))) < 1e-10
            elif w < eps**(5/11):
                cases[1] += 1
                assert abs(9*log(t) + log(1+log(eps/(w*t*t)))
                           - 2*log(eps) - log(w)) < 1e-9
            elif w <= eps**(3/11):
                cases[2] += 1
                assert abs(log(t / eps**(3/11))) < 1e-10
            else:
                cases[3] += 1
                assert abs(log(t/w)) < 1e-10
            h = max(eps/t**2, t**(5/3))
            assert h <= t*(1+1e-10)
            assert eps <= h*t**2*(1+1e-10)
            assert 3*log(h) + log(phi(w/h)) <= 5*log(t)+1e-9
    assert all(cases)
    print("Scales checked in the four regimes:", cases)


def timing_rectangle_checks():
    """Compare the implicit test, reduced formulas and direct design bounds."""
    from math import ceil

    def phi(z):
        if z <= 0:
            return 0.
        return 1. if z >= 1 else z / (1 - log(z))

    def scale(eps, w, u, floor, reduced=False):
        lo, hi = max(eps**(1/3), w, u, floor), 1.
        for _ in range(105):
            t = (lo*hi)**.5
            p = max(eps/t**2, u, floor)
            arg = t*u/p**2 + (0. if reduced else w/p)
            if p**3*phi(arg) > t**5:
                lo = t
            else:
                hi = t
        return hi

    cases = [0]*4
    total = 0
    for j in (12, 24, 48, 72):
        eps = 10.**-j
        for i in range(4, 141):
            w = eps**(i/100)
            same = scale(eps, w, w, 0.)
            t = scale(eps, w, w, 0., True)
            assert 1-1e-11 <= same/t <= 4+1e-11
            if w <= eps*(1+log(eps**(1/3)/w)):
                cases[0] += 1
                assert abs(log(t/eps**(1/3))) < 1e-10
            elif w < eps**(7/11):
                cases[1] += 1
                assert abs(6*log(t) + log(1+log(eps**2/(t**5*w)))
                           - log(eps) - log(w)) < 1e-9
            elif w <= eps**(5/11):
                cases[2] += 1
                assert abs(log(t/eps**(3/11))) < 1e-10
            else:
                cases[3] += 1
                assert abs(log(t/w**.6)) < 1e-10
            base = scale(eps, w, 0., 0.)
            for exponent in (.17, .4, .8):
                floor = eps**exponent
                limited = scale(eps, w, 0., floor)
                expected = max(base, floor, (floor**3 * phi(w/floor))**.2)
                assert abs(log(limited/expected)) < 1e-10
                u = w**(1.38-exponent)
                t = scale(eps, w, u, floor)
                p = max(eps/t**2, u, floor)
                x = 2*max(p, t**(5/3))
                y = x * ceil(8*t/x)
                assert x-u >= floor*(1-1e-11)
                assert x+u < y-w and y+w <= (11+1e-10)*t
                assert eps <= (x-u)*(y-w)*t
                # Bound every possible ratio's distance using the nominal multiple.
                off = min(.5, (w+y*u/x)/(x-u))
                assert (x+u)**3*phi(off) <= 500*t**5
                total += 1
    assert all(cases)
    print("Equal radii by regime:", cases, "minimum-lag and two-radius cases:", total)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    certified_examples()
    exhaustive_checks()
    array_checks()
    scale_checks()
    timing_rectangle_checks()
