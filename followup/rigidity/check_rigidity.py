"""Finite identity checks and adversarial examples for rigidity.tex.

Run with assertions enabled. The exact checks use rational arithmetic or
polynomial identities. Numerical tests include negative controls. No finite
suite can establish the uniform limits or rule out every counterexample.
"""

from fractions import Fraction as F
from itertools import product
from math import pi

import mpmath as mp
import numpy as np
from scipy.linalg import eigh, expm, expm_frechet
import sympy as sp


def close(actual, expected, tol=5e-11):
    np.testing.assert_allclose(actual, expected, atol=tol, rtol=tol)


def detours():
    """Enumerate every undirected simple cycle in a chain of diamonds.

    Gains here are in units of pi. The closing edge has zero current.
    Each diamond can be traversed on either of two internally disjoint arcs.
    """
    cases = 0
    for size in range(2, 6):
        for gain in (F(2, size), F(2, size) + F(1, 500)):
            adj = {i: {} for i in range(3 * size + 1)}

            def put(i, j, val):
                adj[i][j], adj[j][i] = val, -val

            for i in range(size):
                for sign in (-1, 1):
                    middle = size + 1 + 2 * i + (sign > 0)
                    put(i, middle, sign * gain / 4)
                    put(middle, i + 1, sign * gain / 4)
            put(size, 0, F(0))
            cycles = []

            def visit(path, total):
                i = path[-1]
                for j, val in adj[i].items():
                    if j == path[0] and len(path) > 2 and path[1] < i:
                        cycles.append((path, total + val))
                    elif j > path[0] and j not in path:
                        visit(path + [j], total + val)

            for v in adj:
                visit([v], F(0))
            assert len(cycles) == size + 2 ** size
            mixed = [g if path[1] != size else -g for path, g in cycles
                     if len(path) == 2 * size + 1]
            assert max(mixed) - min(mixed) == size * gain
            assert (max(abs(g) for _, g in cycles) <= 1) == (gain == F(2, size))
            cases += len(cycles)
    print(f"  {cases} simple cycles, tight and violated detour budgets")


def conductance_derivative():
    """Compute the corrected current by two independent constrained solves."""
    # Two squares share two opposite vertices. Their circulation space
    # has a third independent cycle absent from the chosen decomposition.
    edges = [(0, 2), (2, 1), (1, 3), (3, 0), (0, 4), (4, 1), (1, 5), (5, 0)]
    incidence = sp.zeros(8, 6)
    for i, (x, y) in enumerate(edges):
        incidence[i, x], incidence[i, y] = -1, 1
    d = incidence[:, 1:]  # Ground vertex 0.
    C = sp.Matrix([[1, 1, 1, 1, 0, 0, 0, 0],
                   [0, 0, 0, 0, 1, 1, 1, 1],
                   [1, 1, 0, 0, -1, -1, 0, 0]])
    assert C * d == sp.zeros(3, 5)
    c = sp.diag(11, 6, 9, 7, 10, 9, 5, 7)
    current = C.T * sp.Matrix([1, 2, 0])
    theta = c.inv() * current
    X = sp.Matrix([2, -1, 0, 3, -1, 4])
    Y = sp.Matrix([0, 0, -3, 2, -1, 1])
    area = sp.Matrix([Y[i] * X[j] - X[i] * Y[j] for i, j in edges])
    speed = (incidence * X).applyfunc(lambda q: q**2) + (incidence * Y).applyfunc(lambda q: q**2)
    # Balance of c*theta alone does not cancel the cross term in Section 11.
    bad_gamma = area - 2 * theta
    assert bad_gamma.dot(c * theta) != 0
    chosen = C[:2, :]
    means = [a / b for a, b in zip(chosen * area, chosen * theta)]
    K = sp.diag(*(chosen.T * sp.Matrix(means))) * theta
    gamma = area - K
    assert chosen * gamma == sp.zeros(2, 1) and (C * gamma)[2] != 0
    assert gamma.dot(c * K) == 0 and d.T * c * K == sp.zeros(5, 1)
    f = sp.Matrix([a / b for a, b in zip(gamma, theta)])
    projected = d * (d.T * c * d).inv() * d.T * c * gamma
    residual = gamma - projected
    assert residual.norm() != 0 and projected.norm() != 0
    assert d.T * c * residual == sp.zeros(5, 1)
    t = sp.Symbol("t")
    changed = c * (sp.eye(8) + t * sp.diag(*f))
    # Solve in cycle coordinates, preserving each cycle sum exactly.
    # Differentiate C c(t)^(-1) C.T a(t) = C theta at zero.
    deriv = C.T * (C * c.inv() * C.T).inv() * C * gamma
    assert deriv == c * residual
    variation = (c * f).dot(speed) / 2 - deriv.dot(area)
    assert variation == (c * f).dot(speed) / 2 - residual.dot(c * residual)
    for dt in (sp.Rational(-1, 500), sp.Rational(1, 500)):
        c1 = changed.subs(t, dt)
        assert all(a > 0 for a in c1.diagonal())
        p = d * (d.T * c1 * d).inv() * d.T * c * gamma
        eta = theta - dt * p
        assert C * eta == C * theta
        new_flow = C.T * (C * c1.inv() * C.T).inv() * C * theta
        assert c1 * eta == new_flow
        assert d.T * c1 * eta == sp.zeros(5, 1)
        assert d.T * c1 * (theta + dt * p) != sp.zeros(5, 1)
    print("  exact projection, derivative, budget and wrong-sign control")


def reversal_average():
    """Exact integration of the loss over a logarithmic interval.

    Each row denotes the three equal edges of a directed triangle. Conductance
    on each is 3m, so m disjoint triangles with q=1 have unit dual norm.
    """
    for m in (4, 16, 64, 256):
        j = [F(1, 2**i) for i in range(1, m+1)]
        lo, hi = j[-1], F(1)
        integral = sum(x * (1 / max(x, lo) - 1 / hi) / m for x in j)
        assert F(1) - F(1, m) < integral < 1
        losses = [sum(x / t for x in j if x <= t) / m for t in j]
        assert max(losses) < F(2, m)
        # Take all the unit dual mass on a triangle instead. Choosing its
        # baseline flow equal to t*|q| at a preassigned t gives loss t^2.
        t = F(1, 17)
        q, c = F(1), F(3)
        assert 3 * q**2 / c == 1 and 3 * t * q * (t * q) / c == t**2
    print("  exact reversal integrals on 4, 16, 64 and 256 current scales")


def cayley_algebra():
    """Check the time change in the polynomial ring, including its inverse.

    A, B and W, V stand for conjugate pairs. Derivatives act only on the
    rotating pair A, B. No particular amplitude, center or window is fixed.
    """
    A, B, W, V, offset = sp.symbols("A B W V d")
    i = sp.I
    d = 1 + (W * V + A * B) / 2 - i * offset
    dc = d + 2 * i * offset
    H, Hc = d + V * A, dc + W * B
    P = offset - (V * A - W * B) / (2 * i)
    Z = W + A
    Q = d * dc - W * V * A * B

    def zero(a):
        assert sp.cancel(a) == 0

    def derivative(a):
        return -2 * i * (A * sp.diff(a, A) - B * sp.diff(a, B))

    zero(H - (1 + Z * (V + B) / 2 - i * P))
    zero(Q - 1 - W * V - A * B - (W * V - A * B) ** 2 / 4 - offset**2)
    zero(derivative(P) - V * A - W * B)
    rho = Q / (H * Hc)
    imag = (derivative(H) / H - derivative(Hc) / Hc) / (2 * i)
    zero(1 + imag - rho)
    phase = A * Hc / H
    # The clock-corrected phase is an eigenfunction, and each transformed
    # coordinate is affine in it, with coefficients constant along the circle.
    zero(derivative(phase) + 2 * i * rho * phase)
    zero(Q / H - (dc - V * phase))
    zero(Q * Z / H - ((W * dc - W * A * B) + (d - W * V) * phase))
    zero((d - W * V) * (dc - W * V) + W * V - Q + W * V)
    v1 = -2 * i * phase * (d - W * V) / Q
    v2 = 2 * i * phase * V / Q
    zero(derivative(Z / H) - rho * v1)
    zero(derivative(1 / H) - rho * v2)
    l = 1 - imag / rho
    zero(l * rho - 1)
    zero(i * H * (v1 - Z * v2) / 2 - A * l)
    assert sp.cancel(1 - imag - rho) != 0
    print("  exact Cayley phase, speed, two harmonics, inverse and wrong sign")


def extreme_clocks():
    """High precision at almost singular clocks, tiny circles and large offsets."""
    cases = 0
    low, high = mp.inf, -mp.inf
    with mp.workdps(110):
        for w, radius, offset in (("1e12", "1e12", "0"), ("1e12", "1e-9", "7"),
                                  ("5.1", "4.8", "1e19"), ("1e-12", "3", "-1e-12"),
                                  ("2.4", "1e-14", "-65"), ("0", "1", "0")):
            w, R, offset = map(mp.mpf, (w, radius, offset))

            def forward(t):
                A = R * mp.exp(-2j * t)
                z = w + A
                p = offset - mp.im(w * A)
                h = 1 + abs(z)**2 / 2 - 1j * p
                return z / h, 1 / h, t + mp.arg(h)

            for t in (mp.mpf("0"), mp.pi/2, mp.pi/2 + mp.mpf("1e-13"), mp.mpf("1.023")):
                x, y, _ = forward(t)
                a, b, rho = [mp.diff(lambda v: forward(v)[j], t) for j in range(3)]
                low, high = min(low, rho), max(high, rho)
                assert rho > 0 and rho < 10 * (1 + R**2)
                a, b = a / rho, b / rho
                assert abs(a)**2 + abs(b)**2 <= 4
                z = x / y
                l = 1 + mp.im(b / y)
                rot = 1j * (a - z * b) / (2 * y * l)
                recovered_w = z - rot
                recovered_d = -mp.im(1 / y) + mp.im(mp.conj(recovered_w) * rot)
                for err in (l * rho - 1, recovered_w - w, abs(rot) - R, recovered_d - offset):
                    assert abs(err) < mp.mpf("1e-52"), err
                cases += 1
    print(f"  {cases} high-precision inversions, clock derivative {float(low):.3g} to {float(high):.3g}")


def translate_sums():
    """Stress the two different summations in the proof of Section 18."""
    rng = np.random.default_rng(6066)
    reversed_steps = 0
    clipped = 0
    for n in range(180):
        D = rng.choice([1, 1.25, 10, 120])
        windows = D * np.arange(-2048, 2049)
        z = 10.0 ** rng.uniform(-4, 4) * np.exp(2j * pi * rng.random())
        p = rng.normal() * D
        dz = 10.0 ** rng.uniform(-4, 3) * np.exp(2j * pi * rng.random())
        dp = rng.choice([-1., 1.]) * 10.0 ** rng.uniform(-4, 4)
        theta = 0. if n % 6 == 0 else 10.0 ** rng.uniform(-8, 0)

        def chart(x, y):
            h = 1 + abs(x)**2 / 2 - 1j * (y - windows)
            return np.column_stack((x / h, 1 / h)), np.angle(h)

        def distances(v, w):
            return np.linalg.norm(v[0] - w[0], axis=1), w[1] - v[1]

        start, split, end = chart(z, p), chart(z + dz, p), chart(z + dz, p + dp)
        u, lam = distances(start, end)
        uz, lz = distances(start, split)
        up, lp = distances(split, end)
        assert np.sum(up + abs(lp)) <= 30 * abs(dp)
        assert np.sum((uz + abs(lz))**2) <= 100 * abs(dz)**2
        assert np.sum((u + abs(lam))**2) <= 100 * (abs(dz)**2 + dp**2)
        beta = theta + lam
        tau = np.maximum(beta, u / 20)
        reversed_steps += np.count_nonzero(beta < 0)
        clipped += np.count_nonzero(tau > beta)
        cost = tau - beta + np.divide(u**2, tau, out=np.zeros_like(u), where=tau > 0)
        assert np.all(cost >= 0)
        assert np.all(cost <= 25 * (u + abs(lam)) + 1e-14)
        if theta:
            assert cost.sum() * theta <= 1000 * (abs(dz)**2 + dp**2)
            assert cost.sum() <= 1000 * (abs(dz)**2 / theta + abs(dp))
    assert clipped > reversed_steps > 0
    print(f"  {180 * len(windows)} translate-edge pairs with {reversed_steps} negative signed steps")


def clock_convergence():
    """Use nonuniform meshes and the actual endpoint interpolation of Sections 16-21."""
    W, R, offset = 0.65 + 0.49j, 1.2, -0.65
    S = np.hypot(abs(W), R)
    g = np.sqrt(S) / (1 + S**2)**1.5
    # A test using a nonradial Phi probes both reconstructed coordinates.
    def phi(z):
        return 0.7 * z.real**2 + 1.4 * z.imag**2 + z.real * z.imag

    previous = None
    for n in (32, 128, 512, 2048):
        grid = np.arange(n + 1) / n
        times = pi * grid + 0.27 * np.sin(2 * pi * grid)
        theta = np.diff(times)
        rot = R * np.exp(-2j * times)
        z = W + rot
        p = offset - np.imag(W.conjugate() * rot)
        # Use the average over the step, not a left-endpoint value.
        gamma = -np.imag(W.conjugate() * np.diff(rot))
        close(gamma.sum(), 0)
        close(gamma, np.diff(p))
        h = 1 + abs(z)**2 / 2 - 1j * p
        U = np.column_stack((z / h, 1 / h))
        beta = theta + np.diff(np.angle(h))
        delta = np.diff(U, axis=0)
        tau = np.maximum(beta, np.linalg.norm(delta, axis=1) / 20)
        close(tau.sum(), pi)
        speed = delta / tau[:, None]
        area = -np.sum(np.imag(U[:-1].conjugate() * U[1:]))
        energy = np.sum(tau[:, None] * abs(speed)**2) / 2
        assert energy > area > 0
        u1, u2 = ((U[:-1] + U[1:]) / 2).T
        v1, v2 = speed.T
        l = 1 + np.imag(v2 / u2)
        z_mid = u1 / u2
        A = 0.5j * (v1 - z_mid * v2) / (u2 * l)
        W_mid = z_mid - A
        avg = phi(W_mid) + 1.05 * abs(A)**2
        S_mid = np.hypot(abs(W_mid), abs(A))
        factor = np.sqrt(S_mid) / (1 + S_mid**2)**1.5
        recovered = -2 * tau * l * (phi(z_mid) - avg) / factor
        step = (phi(z[:-1]) + phi(z[1:])) / 2
        k = -2 * theta * (step - np.average(step, weights=theta)) / g
        close(k.sum(), 0)
        error = np.linalg.norm((recovered - k) / np.sqrt(theta))
        if previous:
            assert error < previous[0] / 8
            assert energy - area < previous[1] / 8
        previous = error, energy - area
    print(f"  nonuniform clocks, n={n}, area error={energy-area:.3g}, increment error={error:.3g}")


def layer_thresholds():
    """Cross tiny gaps on both sides of a layer threshold in Section 7."""
    rng = np.random.default_rng(956)
    t = 0.0003  # s = 1
    wrong = 0

    def unit(x):
        return x / np.linalg.norm(x)

    parent = np.zeros(2)
    direction = np.array([0., 1.])
    for _ in range(80):
        center = parent + 3 * rng.normal(size=2)
        child = center + 3 * rng.normal(size=2)
        n = unit(direction + t * (center - parent))
        n2 = unit(n + t * (child - center))
        for step in np.geomspace(1e-8, 1., 17):
            x = center + rng.normal(size=2)
            delta = step * unit(rng.normal(size=2))
            y = x + delta
            # Depth changes by 0.8 times the edge length.
            nx = unit(n + t * (x - center))
            ny = unit(n + t * (y - center))
            before = unit(direction + t * (x - parent))
            after = unit(n2 + t * (y - child))
            a = nx + 0.45 * step * (before - nx)
            b = ny + 0.35 * step * (after - ny)
            leading = t * (delta - n * (n @ delta))
            bound = 1000 * t**2 * step
            assert np.linalg.norm((b - a) - leading) <= bound
            # A discontinuous choice of the chart cannot handle short edges.
            wrong += np.linalg.norm((after - nx) - leading) > bound
        parent, direction = center, n
    assert wrong > 200
    print(f"  1360 threshold crossings, {wrong} rejected without interpolation")


def rare_equality():
    """A ring connected reversibly to one idle state.

    In lag units the two decay rates are both exactly one. A simple cycle
    through the idle state can only use a proper arc of the ring, so all
    signed gains are bounded by pi.
    """
    for n, p in ((12, 0.2), (60, 1e-5), (240, 1e-12), (960, 1e-18)):
        leave = 1 / n**2
        theta = pi / n
        c = (1 - leave) / (4 * np.sin(theta)**2)
        Z = np.sqrt(2 / p) * np.exp(-2j * theta * np.arange(n))
        plus, minus = np.roll(Z, -1), np.roll(Z, 1)
        HZ = c * (2 * Z - plus - minus) + leave * Z
        BZ = c * theta * (plus - minus)
        energy = p * np.mean((HZ * Z.conjugate()).real) / 2
        cross = p * np.mean(Z.imag * BZ.real)
        close(energy, 1)
        close(cross, (1 - leave) * theta / np.tan(theta))
        close(p**2 * np.mean(Z.real**4), 1.5)
        residual = np.sqrt(p * np.mean(abs(HZ - Z)**2))
        assert residual < 2e-9
        # Dyadic copy at the escaping amplitude keeps the energy and the signal.
        scale = 2. ** np.floor(np.log2(np.sqrt(2 / p)))
        close((p * scale**2) * np.mean((Z.real / scale)**2), 1)
        assert 1 <= np.sqrt(2 / p) / scale < 2
    print(f"  rare ring with mass {p:.0e}, pairing={cross:.9f}, fourth moment={1.5/p:.3g}")


def example_price():
    """Bracket the partner and unrounded barrier in Section 5 by interval arithmetic."""
    old = mp.iv.dps
    try:
        mp.iv.dps = 50
        iv = mp.iv
        a = iv.mpf(2)
        lo, hi = "0.8410674024807822", "0.8410674024807823"

        def crossing(b):
            x = b - a
            return 2 * b * (1 / x - 1 / (iv.exp(x) - 1)) - 1

        assert crossing(iv.mpf(lo)) < 0 < crossing(iv.mpf(hi))
        b = iv.mpf([lo, hi])
        gain = iv.sqrt(a * b) * (iv.exp(-a) - iv.exp(-b)) / (b - a)
        price = 2 * iv.pi / gain
        assert price > iv.mpf("18.9732243484807")
        assert price < iv.mpf("18.9732243484809")
    finally:
        mp.iv.dps = old
    print("  18.9732243484807 < 2 pi / M(2) < 18.9732243484809")


def log_mean_response():
    """Compare fluxes, semigroups, the derivative and the two decay coordinates."""
    rng = np.random.default_rng(1572)
    templates = ((0, 1, 2), (1, 2, 3), (0, 4, 3, 1), (0, 2, 3, 4))
    tested = 0
    for _ in range(12):
        mu = rng.uniform(0.5, 2., 5)
        mu /= mu.sum()
        root = np.sqrt(mu)
        c = rng.uniform(0.1, 3., (5, 5))
        c = (c + c.T) / 80
        np.fill_diagonal(c, 0.)
        j = np.zeros_like(c)
        for cycle in templates:
            weight = rng.uniform(-2., 2.)
            for x, y in zip(cycle, cycle[1:] + cycle[:1]):
                j[x, y] += weight
                j[y, x] -= weight
        # Sufficient condition for every simple cycle, in either orientation.
        j *= (pi / 5) / np.max(np.abs(j[c > 0] / c[c > 0]))
        eta = np.divide(j, c, out=np.zeros_like(c), where=c > 0)
        scale = np.outer(root, root)
        H = (np.diag(c.sum(axis=1)) - c) / scale
        B = j / scale
        rates, vec = eigh(H)
        rates, vec = rates[1:], vec[:, 1:]
        J = (vec.T @ B @ vec) / np.sqrt(np.outer(rates, rates))
        assert np.linalg.norm(J, 2) < 1
        R = expm_frechet(-H, B, compute_expm=False)
        close(R, -R.T)
        for i, a in enumerate(rates):
            f = vec[:, i]
            delta = rates - a
            kernel = np.sqrt(a * rates) * np.exp(-a)
            kernel *= np.divide(-np.expm1(-delta), delta, out=np.ones_like(delta), where=delta != 0)
            close(R @ f, vec @ (kernel * J[:, i]))
            tested += 1

        def propagator(t):
            z = t * eta
            correction = np.divide(z, np.tanh(z), out=np.ones_like(z), where=z != 0)
            flux = c * correction + t * j
            assert np.min(flux[c > 0]) > 0
            close(np.log(flux[c > 0] / flux.T[c > 0]), 2 * z[c > 0])
            Q = (flux - np.diag(flux.sum(axis=1))) / scale
            return expm(Q)

        f = vec[:, 0]
        last = np.inf
        for t in (0.04, 0.01, 0.0025):
            P = propagator(t)
            close(P.T, propagator(-t))
            r, s = f @ P @ f, f @ P @ P @ f
            S, skew = (P + P.T) / 2, (P - P.T) / 2
            close(r**2 - s, np.linalg.norm(skew @ f)**2 - np.linalg.norm(S @ f - r * f)**2)
            err = np.linalg.norm(skew / t - R)
            assert err < last / 10
            last = err
    print(f"  {tested} exact-mode comparisons with the Frechet derivative")


def variable_duration():
    """Check the sign of the length correction, and the rank test at equal rates."""
    neg = 0
    a = np.exp(-2j * pi * np.arange(128) / 128)
    for length in np.linspace(0.2 * pi, 3 * pi, 64):
        for height in (0.1, 0.9):
            z = np.column_stack((height * a + 0.05 * a**2, 0.3 * a))
            dz = np.roll(z, -1, axis=0) - z
            dt = length / len(z)
            assert np.max(np.linalg.norm(dz, axis=1)) < 20 * dt
            energy = np.sum(abs(dz)**2) / (2 * dt)
            area = -np.imag(np.vdot(z, dz))
            defect = energy - area
            neg += defect < 0
            assert defect + 2000 * max(length - pi, 0.) >= 0
    assert neg > 40
    for ratio in (0.5, 0.9, 1., 1.2, 2.):
        F0 = a.real**2 + ratio * a.imag**2
        cov = np.cov(np.array([F0, F0**2]), bias=True)
        # The centered circle has F0 = mean + b*cos(2t).
        # Orthogonal second and fourth harmonics give det = b^6/16.
        expected = ((1 - ratio) / 2)**6 / 16
        close(np.linalg.det(cov), expected, 3e-15)
        assert (np.linalg.eigvalsh(cov)[0] < 1e-18) == (ratio == 1)
    print(f"  {neg} negative uncorrected actions and five covariance checks")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without Python optimization to keep the checks active")
    print("Exact rational or polynomial checks")
    detours()
    conductance_derivative()
    reversal_average()
    cayley_algebra()
    print("Interval check")
    example_price()
    print("Numerical stress tests")
    log_mean_response()
    layer_thresholds()
    rare_equality()
    variable_duration()
    extreme_clocks()
    translate_sums()
    clock_convergence()
    print("Rigidity checks passed")
