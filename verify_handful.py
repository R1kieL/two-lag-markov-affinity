"""Independent checks for 'Choosing two lags for a binary clock'.

Run with assertions enabled. The first three checks enclose explicit examples
with interval arithmetic. The matrix tests are numerical diagnostics.
"""
from math import comb, factorial, sqrt
from random import Random

import numpy as np
from mpmath import iv
from scipy.linalg import expm

iv.dps = 105
one = iv.mpf(1)


def show(z, places=10):
    return f"{float(z.mid):.{places}f}"


def target(t):
    return iv.exp(-t) * iv.cos(t)


def integer_lower(h, m, eps):
    """Bisection from the certified side of the implicit two-lag bound."""
    u = (1 - target(h) - eps) / 2
    v = (1 - target(m * h) - eps) / 2
    hi_u = u + eps
    loss = (m * hi_u - v) / 2
    assert u > 0 and loss > 0

    def excludes(trial):
        a = iv.sqrt(loss / comb(m, 2))
        if m > 2:
            a += iv.sqrt(hi_u * loss)
            a += iv.sqrt(loss * (m - 2) * (hi_u + h * trial / 2))
        z = iv.sqrt(1 - (a / u) ** 2)
        assert z > 0 and z < 1
        return 2 * u * z * iv.log((1 + z) / (1 - z)) / (2 * h) > trial

    lo, hi = 0 * one, 100 * one
    for _ in range(90):
        trial = (lo + hi) / 2
        if excludes(trial):
            lo = trial
        else:
            hi = trial
    assert excludes(lo)
    return lo


def check_ring(h, m, eps):
    """Six-state trial. Compute correlations directly, without eigensolvers."""
    theta = h ** (one / 5)
    g = (m + 1) * (h / 3 + (1 - theta) * eps / (m * (m - 1) * h ** 2))
    a = 1 + g * h - h ** 2 / 3 + (1 - theta) * eps / h
    beta = iv.sqrt(1 - 2 * g * (1 - theta) / a ** 2)
    assert 0 < beta < 1 and 0 < theta < 1
    pi = [(1 - theta) / 4, theta / 2, (1 - theta) / 4] * 2
    assert 1 in sum(pi)
    f = [1, 1, 1, -1, -1, -1]
    current = a * beta / 4
    q = [[0 * one for _ in f] for _ in f]
    for i in range(6):
        j = (i + 1) % 6
        b = beta if f[i] != f[j] else theta
        q[i][j] = current * (1 + b) / (2 * b * pi[i])
        q[j][i] = current * (1 - b) / (2 * b * pi[j])
    for i in range(6):
        q[i][i] = -sum(q[i])
    sigma = 0 * one
    for i in range(6):
        assert 0 in sum(pi[j] * q[j][i] for j in range(6))
        j = (i + 1) % 6
        p, r = pi[i] * q[i][j], pi[j] * q[j][i]
        assert p > r > 0
        sigma += (p - r) * iv.log(p / r)
    form = a * beta * (iv.log((1 + beta) / (1 - beta)) / 2
                       + iv.log((1 + theta) / (1 - theta)))
    assert 0 in sigma - form

    def mv(vec):
        return [sum(c * v for c, v in zip(row, vec)) for row in q]

    def corr(vec):
        return sum(p * s * v for p, s, v in zip(pi, f, vec))

    assert 0 in corr(mv(f)) + a and 0 in corr(mv(mv(f))) - 2 * g
    errors = []
    for t in (h, m * h):
        v = f
        value = one
        n = 42
        for k in range(1, n + 1):
            v = [t * u / k for u in mv(v)]
            value += corr(v)
        # A sum of absolute row sums dominates the infinity norm.
        z = t * sum(abs(c) for row in q for c in row)
        tail = iv.exp(z) * z ** (n + 1) / factorial(n + 1)
        assert tail < eps * iv.mpf("1e-25")
        err = (value - target(t) + iv.mpf([-1, 1]) * tail) / eps
        assert abs(err) < 1
        errors.append(err)
    assert errors[0] < 0 < errors[1]
    return sigma, errors


def dyadic_bounds(h, m, eps):
    """Two finite lower bounds using only the first and last observations."""
    assert m >= 2 and (m & (m - 1)) == 0
    q = target(h) - eps
    c = 1 - q
    d = (1 - target(m * h) - eps) / m
    assert 0 < m * c < 1 and d > 0
    gap = q ** m - target(m * h) - eps
    scale = m * c - 1 + q ** m
    assert 0 < gap < scale

    def F(s):
        assert 0 < s < 1
        z = iv.sqrt(s)
        return z * iv.log((1 + z) / (1 - z)) / 2

    first = c / h * F(gap / (comb(m, 2) * c ** 2))
    arg = 1 - (scale - gap) / (comb(m, 2) * d ** 2)
    second = d / h * F(arg) if arg > 0 else 0 * one
    return first, second


TABLE = {
    # Outward endpoints on page 13, in millionths.
    12: [(13660725, 13672694), (13699979, 13711110),
         (13703938, 13714560), (13697899, 13708181)],
    24: [(27476235, 27476284), (27515496, 27515541),
         (27519449, 27519492), (27513426, 27513468)],
}


def integer_examples():
    for power in (6, 12, 24):
        eps = 2 * one / 10 ** (3 * power)
        bounds = {}
        for m in (2, 3, 4, 5):
            h = (6 * eps / (m * (m - 1))) ** (one / 3)
            lower = integer_lower(h, m, eps)
            upper, (err1, err2) = check_ring(h, m, eps)
            approx = iv.log(4 / ((m + 1) * h)) / 2
            assert 0 < lower < upper
            print(f"eps=2e-{3*power:<2d} m={m}  lower {show(lower)}  upper {show(upper)}"
                  f"  asymptote {show(approx)}  errors/eps {show(err1, 7)}, {show(err2, 7)}")
            if m in (2, 4):
                first, second = dyadic_bounds(h, m, eps)
                assert first < upper and second < upper
                if m == 4:
                    assert second > lower
                    print("  Independent doubling lower bound", show(second, 12))
                    lower = second
            if power in TABLE:
                lo, hi = TABLE[power][m - 2]
                assert lo < 10 ** 6 * lower and 10 ** 6 * upper < hi
            bounds[m] = lower, upper
        if power == 12:
            assert bounds[4][0] > bounds[2][1] + iv.mpf("0.03")
        if power == 24:
            for m in (2, 3, 5):
                assert bounds[4][0] > bounds[m][1]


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


def fractional_example():
    # Match first through third order. Then enclose both actual observations.
    h, r, n = one / 10 ** 12, 2 + iv.sqrt(3), 1024
    eps = 2 * h ** 3
    c, d = fast_ring(one, n), fast_ring(r, n)
    gain = 1 - d - r * (1 - c)
    assert gain > 0
    w0 = r * (r - 1) / (2 * gain)
    a0 = one / 2 + w0 * (c - 1)

    def remainder(s):
        return s ** 2 * a0 - s ** 3 / 2 + s * (w0 - 1)

    w1 = (remainder(r) - r * remainder(one)) / gain
    a1 = remainder(one) + w1 * (c - 1)
    a = 1 + h * a0 + h ** 2 * a1
    w = h ** 2 * (w0 + h * w1)
    assert a > 0 and 0 < w < 1
    for s, val in ((one, c), (r, d)):
        t = s * h
        exact = iv.exp(-h ** 2 * t) * ((1 - w) * iv.exp(-a * t) + w * val)
        err = abs(exact - target(t)) / eps
        assert err < iv.mpf("1e-6")
        print("Fractional ring, t/h =", show(s), "error/eps <=", show(err, 14))
    upper = w * n * iv.log(2) / h
    lower = ((target(h) - eps) ** r - target(r * h) - eps) / (2 * r * h)
    assert iv.mpf("6.82e-13") < lower < upper < iv.mpf("8.53e-9")
    print("Fractional ring, gain", show(gain), "lower", show(lower, 16),
          "upper", show(upper, 16))


def boundary_example():
    """Enclose the threshold, then fit with a uniform four-state ring."""
    h, m = one / 10 ** 8, 4
    first, last = target(h), target(m * h)

    def deficit(tol):
        return (first - tol) ** m - last - tol

    lo, hi = 0 * one, 2 * h ** 2
    for _ in range(200):
        t = (lo + hi) / 2
        if deficit(t) > 0:
            lo = t
        else:
            hi = t
    assert deficit(lo) > 0 and deficit(hi) < 0 and hi - lo < iv.mpf("1e-75")
    # A reversible telegraph at the upper bracket, with its first reading
    # a little above the bottom of the allowed interval.
    adjusted = first - hi - deficit(hi) / (2 * m)
    assert 0 < adjusted < 1
    assert abs(adjusted - first) < hi and abs(adjusted ** m - last) < hi
    # Work on the whole enclosure for eps_star - h**5.
    eps = iv.mpf([lo.a, hi.b]) - h ** 5
    q = first - eps
    gap = deficit(eps)
    assert iv.mpf("4.99999") < gap / h ** 5 < 5
    K = 1 / iv.sqrt(h)
    b = iv.mpf("1.001") * gap / (comb(m, 2) * h ** 2)
    j = iv.sqrt(b)
    a = -iv.log(q) / h - iv.mpf("0.50005") * b * h
    assert 0 < j < a < K
    price = j / 2 * (iv.log((a + j) / (a - j)) + iv.log((K + j) / (K - j)))
    lower, _ = dyadic_bounds(h, m, eps)
    assert iv.mpf("8.3333e-25") < lower < price < iv.mpf("8.343e-25")
    # Build all physical rates and fold by the two independent sign columns.
    Q = [[0 * one for _ in range(4)] for _ in range(4)]
    for i in range(4):
        k = (i + 1) % 4
        rate = a if i % 2 else K
        Q[i][k], Q[k][i] = (rate + j) / 2, (rate - j) / 2
    for i in range(4):
        Q[i][i] = -sum(Q[i])
    f, g = [1, 1, -1, -1], [1, -1, -1, 1]
    for i, row in enumerate(Q):
        assert 0 in sum(Q[l][i] for l in range(4))
        assert 0 in sum(r * u for r, u in zip(row, f)) + a * f[i] - j * g[i]
        assert 0 in sum(r * u for r, u in zip(row, g)) + j * f[i] + K * g[i]
    for s in (one, m):
        t = s * h
        v, u, corr = one, 0 * one, one
        for k in range(1, 32):
            v, u = (t / k * (-a * v - j * u), t / k * (j * v - K * u))
            corr += v
        z = t * (K + j)
        tail = iv.exp(z) * z ** 32 / factorial(32)
        err = abs(corr - target(t)) + tail
        assert err < eps and eps - err > iv.mpf("1e-45")
    print("Below the threshold, cost times 1e25 in",
          show(lower * 10 ** 25), show(price * 10 ** 25))


def matrix_tests():
    rng = Random(816712)
    cases = 0
    worst = 0.0
    for _ in range(160):
        n = rng.randrange(4, 14, 2)
        half = n // 2
        pi = np.array([rng.uniform(.25, 2) for _ in range(n)])
        for group in (slice(half), slice(half, n)):
            pi[group] /= 2 * pi[group].sum()
        f = np.repeat([1., -1.], half)
        same = f[:, None] == f
        flows = np.full((n, n), .01)
        for _ in range(3 * n):
            cycle = rng.sample(range(n), rng.randint(2, n))
            flows[cycle, np.roll(cycle, 1)] += rng.uniform(.1, 3)
        sigma = (flows * np.log(flows / flows.T)).sum()
        q = flows / pi[:, None]
        q -= np.diag(q.sum(1))
        rev = q.T * pi / pi[:, None]
        gen = np.sqrt(q * rev)
        np.fill_diagonal(gen, np.diag(q))
        h = 10 ** rng.uniform(-4.5, -1.9)
        p, pr, k0 = expm(h * q), expm(h * rev), expm(h * gen)
        assert np.max(k0 - np.sqrt(p * pr)) < 2e-13
        assert pi @ k0.sum(1) >= np.exp(-h * sigma / 2) - 2e-13
        s, sr, k = p * same, pr * same, k0 * same
        assert np.linalg.eigvalsh(np.sqrt(pi[:, None] / pi) * k)[0] > -2e-13
        a, b = (p - s).sum(1), (pr - sr).sum(1)
        u, overlap = pi @ a, pi @ np.sqrt(a * b)
        for m in (2, 3, 4, 7):
            v = pi @ (np.linalg.matrix_power(p, m) * ~same).sum(1)
            loss = (m * u - v) / 2
            first_two = 0.
            past = np.ones(n)
            for j in range(1, m):
                bj = (pr - sr) @ past
                past = sr @ past
                g = np.sqrt(a * bj)
                for d in range(m - j):
                    lhs = (pi * bj) @ np.linalg.matrix_power(s, d) @ a
                    rhs = (pi * g) @ np.linalg.matrix_power(k, d) @ g
                    assert lhs >= rhs - 2e-13
                    first_two += lhs
            assert first_two <= loss + 2e-12
            cap = sqrt(loss / comb(m, 2)) + sqrt(u * loss)
            cap += sqrt(loss * (m - 2) * (u + h * sigma / 2))
            assert overlap <= cap + 2e-12
            if m == 2:
                assert abs(first_two - loss) < 2e-12
            # Check the logarithmic derivative bound for arbitrary scales.
            t = m * h
            v = expm(t * q) @ f
            corr = (pi * f) @ v
            energy = (1 - corr ** 2) / 2
            derivative = abs(t * ((pi * f) @ (q @ v)))
            assert derivative <= energy + sqrt(t * sigma * energy) + 2e-12
            worst = max(worst, overlap / cap)
            cases += 1
    print(f"{cases} first-pair and time-derivative diagnostics, max overlap/cap {worst:.6f}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions before running this verifier.")
    integer_examples()
    fractional_example()
    boundary_example()
    matrix_tests()
