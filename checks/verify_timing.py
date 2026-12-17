"""Time alignment for a binary clock.

Run with assertions enabled. The finite examples use interval arithmetic.
The tests of the path estimates and time changes are numerical diagnostics.
"""
from math import log
from random import Random

import numpy as np
from mpmath import iv
from scipy.linalg import expm
from scipy.integrate import solve_ivp

iv.dps = 150
one = iv.mpf(1)
unit = iv.mpf([-1, 1])
x = one / 10 ** 24
eps = 2 * x ** 3
sites = 2 ** 18


def show(v, k=10):
    return f"{float(v.mid):.{k}f}"


def target(t):
    return iv.exp(-t) * iv.cos(t)


def aligned_lower():
    """Two applications of the doubled-lag entropy inequality."""
    c = 1 - target(x) + eps
    d = (1 - target(4 * x) - eps) / 4
    assert 0 < d < c < 1 / 8
    z = iv.sqrt(1 - (4 * c - 4 * d) / (6 * d ** 2))
    assert 0 < z < 1
    return d / x * z * iv.log((1 + z) / (1 - z)) / 2


def rotation(s, direction, count=sites):
    """Enclose a Fourier sum of size count using the Poisson tails instead."""
    v = 1 + direction * one / 12
    mean = v * s
    # The graph of distance to the nearest integer is affine in this cell.
    center = 1 if s == 1 else 4
    offset = direction * (mean - center)
    assert 0 < offset < one / 2
    d = iv.mpf(".083") if center == 1 else iv.mpf(".166")
    assert d < offset and d < one / 2 - offset
    tilt = iv.mpf(".012") if center == 1 else iv.mpf(".006")
    excess = 0 * one
    for sign in (-1, 1):
        z = sign * tilt
        log_mgf = count * v * s * (7 * (iv.exp(z) - 1) / 2
                                    + 5 * (iv.exp(-z) - 1) / 2 - z)
        # E[(W-d)_+] <= exp(log E exp(a W)-ad) / a, a=n*tilt.
        excess += iv.exp(log_mgf - count * tilt * d) / (count * tilt)
    # Both distance and its affine continuation are 1-Lipschitz.
    error = 8 * excess
    assert error < iv.mpf("1e-52")
    return 1 - 4 * offset, error


def six_ring(a, g, theta, times):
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
        for k in range(1, 25):
            v = [t / k * sum(c * z for c, z in zip(row, v)) for row in Q]
            y += sum(p * w * z for p, w, z in zip(mu, f, v))
        norm = t * sum(abs(c) for row in Q for c in row)
        tail = iv.exp(norm) * norm ** 25 / iv.factorial(25)
        assert tail < eps * iv.mpf("1e-25")
        values.append(y + unit * tail)
    return cost, values


def trial(power, direction):
    assert direction in (-1, 1)
    r = 4 + direction * 10 ** power * x ** 2
    y = r * x
    v = 1 + direction * one / 12
    cost_rot = sites * v * iv.log(7 * one / 5) / x
    w = 1 / (2 * cost_rot)
    assert 0 < w < 1
    rot = [rotation(s, direction) for s in (one, r)]
    theta = x ** (one / 5)
    target_values = [target(x) - (1 - theta) * eps, target(y) + (1 - theta) * eps]
    times = (x, y)
    slopes = []
    for t, rho, (c, _) in zip(times, target_values, rot):
        val = (iv.exp(t * x ** 2) * rho - w * c) / (1 - w)
        slopes.append((val - 1) / t)
    g = (slopes[1] - slopes[0]) / (y - x)
    a = g * x - slopes[0]
    cost, values = six_ring(a, g, theta, times)
    errors = []
    for t, y0, (c, e) in zip(times, values, rot):
        got = iv.exp(-t * x ** 2) * ((1 - w) * y0 + w * (c + unit * e))
        err = (got - target(t)) / eps
        assert abs(err) < 1
        errors.append(err)
    assert errors[0] < 0 < errors[1]
    return (1 - w) * cost + w * cost_rot, errors


# Pairs of upper cost and lower saving in millionths, earlier then later.
TABLE = {
    7: ((26907374, 612075), (26981172, 538277)),
    8: ((25807292, 1712158), (25889739, 1629711)),
    9: ((24661423, 2858026), (24744848, 2774602)),
}


def examples():
    floor = aligned_lower()
    assert floor > iv.mpf("27.519449")
    print("Aligned lower", show(floor, 12))
    for p in (7, 8, 9):
        for direction in (-1, 1):
            upper, errors = trial(p, direction)
            print(f"Shift {direction:+d}e{p-72}  price {show(upper)}",
                  "certified loss at least", show(floor - upper),
                  "signed errors", show(errors[0]), show(errors[1]))
            assert upper < floor
            cap, saving = TABLE[p][int(direction > 0)]
            assert upper * 10 ** 6 < cap and (floor - upper) * 10 ** 6 > saving
    for m in range(2, 17):
        d = one / (2 * (m + iv.sqrt(m)))
        assert 0 in one / 2 - m * d - iv.sqrt(m) * d
        if m == 4:
            for sign, threshold in ((-1, 14520), (1, 20280)):
                K = 8 * (1 + sign * d) ** 2 / d ** 2
                assert threshold in 15 * K


def ent(alpha, mu):
    pos = alpha > 0
    if not np.any(pos):
        return 0.
    return alpha[pos] @ np.log(alpha[pos] / mu[pos] / alpha.sum())


def auxiliary_step(alpha, q, mu, reference, duration):
    """Integrate the nonlinear marginal ODE and its likelihood cost."""
    n = len(mu)
    rates = q.copy()
    np.fill_diagonal(rates, 0.)
    theta = duration / reference - 1
    assert abs(theta) <= .5
    balance = mu[:, None] * rates
    log_ratio = np.log((balance + np.eye(n)) / (balance.T + np.eye(n)))
    e = (rates * log_ratio).sum(1)
    assert np.min(e) > -1e-11

    def ode(t, y):
        a = y[:n]
        flow = a[:, None] * rates
        total = flow + flow.T
        frac = np.divide(flow - flow.T, total, where=total > 0,
                         out=np.zeros_like(flow))
        factor = 1 + theta * frac
        controlled = factor * flow
        velocity = controlled.sum(0) - controlled.sum(1)
        cost = (flow * (factor * np.log(factor) - factor + 1)).sum()
        action = (1 + theta) * (a @ e)
        return np.r_[velocity, cost, action]

    sol = solve_ivp(ode, (0, reference), np.r_[alpha, 0., 0.],
                    method="DOP853", rtol=1e-10, atol=1e-15)
    assert sol.success
    got, kl, action = sol.y[:n, -1], sol.y[-2, -1], sol.y[-1, -1]
    expected = alpha @ expm(duration * q)
    assert np.max(abs(got - expected)) < 2e-11
    assert -2e-13 <= kl <= theta ** 2 * (action + ent(alpha, mu)
                                         - ent(expected, mu)) + 2e-12
    return expected, kl, action


def mark_classes(mu, q, f, h, i, rare):
    """Construct sublaws at 1/2 from the stationary signs at -1/2,0,h,1/2."""
    half, step, rest = (expm(t * q) for t in (.5, h, .5 - h))
    back = expm(q).T * mu / mu[:, None]
    diff = f[:, None] != f
    heavy = (back * diff).sum(1) > np.sqrt(mu @ (expm(q) * diff).sum(1))
    for sign in (1, -1):
        labelled = np.zeros(len(mu))
        for past in (1, -1):
            a = (mu * (f == past)) @ half
            first = sign if i == 0 else -sign
            a = (a * (f == first)) @ step
            a = (a * (f == -first)) @ rest
            labelled += a * ((f == past) | heavy) if rare else a
        yield sign, labelled


def diagnostics():
    rng = Random(702462)
    count, shifts = 0, 0
    for case in range(18):
        n = rng.randrange(4, 12, 2)
        f = np.repeat([1., -1.], n // 2)
        mu = np.array([rng.uniform(.1, 1) for _ in f])
        for sign in (1, -1):
            mu[f == sign] /= 2 * mu[f == sign].sum()
        flow = np.full((n, n), .004)
        for _ in range(n):
            cycle = rng.sample(range(n), rng.randint(3, n))
            flow[cycle, np.roll(cycle, 1)] += rng.uniform(.05, 1)
        q = flow / mu[:, None]
        q -= np.diag(q.sum(1))
        q *= 10 ** rng.uniform(-1.8, .2) / (-np.diag(q)).max()
        rev = q.T * mu / mu[:, None]
        D = np.sqrt(q * rev)
        np.fill_diagonal(D, np.diag(q))
        diff = f[:, None] != f

        def flip(t):
            return mu @ (expm(t * q) * diff).sum(1)

        for t in (.5, .61, .8, .97):
            H = expm(t * D)
            G = expm((1 - t) * D)
            assert abs(mu @ ((H @ G) * diff).sum(1)
                       - mu @ (expm(D) * diff).sum(1)) < 1e-12
            for sign in (1., -1.):
                high = (f == sign) & (H @ (f != sign) > .02)
                left = (mu * high) @ H @ high
                right = (mu * high) @ G @ high
                assert left <= right + 1e-12
                assert .02 * right <= mu @ (expm(D) * diff).sum(1) + 1e-12
        h = rng.uniform(.01, .125)
        m = 2 + case % 3
        v = h * (case // 3 % 3 - 1)
        loss = (m * flip(1) - flip(m)) / 2
        for rare in (False, True):
            probs = np.zeros((2, 2))
            for row, i in enumerate((0., h)):
                classes = list(mark_classes(mu, q, f, h, i, rare))
                mass = sum(a.sum() for _, a in classes)
                assert mass <= flip(h) + 1e-12
                for col, j in enumerate((m + v, m + v + h)):
                    p = qref = kl = action = 0.
                    for sign, alpha in classes:
                        mid, k1, c1 = auxiliary_step(alpha, q, mu, .5 + i, .5)
                        end, k2, c2 = auxiliary_step(mid * (f != sign), q, mu,
                                                     m - 1, j - 1)
                        # Retain the second class in the transport, too.
                        _, k3, c3 = auxiliary_step(mid * (f == sign), q, mu,
                                                   m - 1, j - 1)
                        p += end @ (f == sign)
                        ref_mid = alpha @ expm((.5 + i) * q)
                        qref += (ref_mid * (f != sign)) @ expm((m - 1) * q) @ (f == sign)
                        kl += k1 + k2 + k3
                        action += ent(alpha, mu) + c1 + c2 + c3
                        shifts += 3
                    assert qref <= loss + 1e-12
                    binary = p * log(p / qref) + (1 - p) * log((1 - p) / (1 - qref))
                    assert binary <= kl + 2e-12
                    assert kl <= (2 * h) ** 2 * (action + mass * log(2)) + 2e-12
                    probs[row, col] = p
                    count += 1
            if not rare:
                second = flip(m + v + h) - 2 * flip(m + v) + flip(m + v - h)
                mixed = probs[0, 0] + probs[1, 1] - probs[0, 1] - probs[1, 0]
                assert abs(second - 2 * mixed) < 2e-12
    print(count, "marked comparisons and", shifts, "single-interval changes passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    examples()
    diagnostics()
