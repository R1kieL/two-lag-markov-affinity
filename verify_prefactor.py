"""Independent finite-network checks and interval enclosures for the manuscript."""

from math import acos, atanh, cos, exp, pi, sin, sqrt, tan

import numpy as np
from mpmath import iv
from scipy.linalg import expm, expm_frechet, logm
from scipy.optimize import brentq, minimize_scalar

from envelope import coupling, loaded_efficiency, optimal_partner, smooth_efficiency
from mode_bounds import smooth_cost_interval


def weighted_ring(a, b, n, design):
    """Return masses, edge conductances and both exact eigenmodes on an n-cycle."""
    assert n % 4 == 0
    delta = 2 * pi / n
    theta = np.arange(n) * delta
    f, g = np.cos(theta), np.sin(theta)
    if design == "smooth":
        profile = a * f**2 + b * g**2
        tilt = np.tan(delta / 2) * (b - a) * f * g / profile
        assert np.max(abs(tilt)) < 1
        c = np.exp(np.cumsum(np.log1p(-tilt) - np.log1p(tilt)))
        assert abs(c[-1] - 1) < 1e-12
        mass = (1 - cos(delta)) * (c + np.roll(c, 1)) / profile
    elif design == "loaded":
        slow, fast = sorted((a, b))
        scale = acos(1 - slow / fast * (1 - cos(delta))) / delta
        f = np.sin(scale * (pi / 2 - np.minimum(theta, 2 * pi - theta)))
        c = np.ones(n)
        mass = np.full(n, 2 * (1 - cos(delta)) / fast)
        mass[[0, n // 2]] = 2 * (1 - f[1] / f[0]) / slow
        if a > b:
            f, g = g, f
    else:
        raise ValueError(design)
    return mass, c, f, g


def ring_matrices(mass, c, t):
    """Generator and its derivative at zero, in the Euclidean representation."""
    n = len(c)
    j = pi / np.sum(1 / c)
    equilibrium = c if t == 0 else t * j / np.tanh(t * j / c)
    plus, minus = equilibrium + t * j, equilibrium - t * j
    assert min(plus.min(), minus.min()) > 0
    np.testing.assert_allclose(np.log(plus / minus).sum(), 2 * pi * t, atol=2e-13)
    i = np.arange(n)
    following = (i + 1) % n
    flux = np.zeros((n, n))
    flux[i, following], flux[following, i] = plus, minus
    np.fill_diagonal(flux, -flux.sum(axis=1))
    skew = np.zeros_like(flux)
    skew[i, following], skew[following, i] = j, -j
    assert np.max(abs(flux.sum(axis=0))) < 2e-12
    denominator = np.sqrt(np.outer(mass, mass))
    return flux / denominator, skew / denominator


def unit_mode(mass, probe):
    vector = np.sqrt(mass) * probe
    return vector / np.linalg.norm(vector)


def check_ring_modes():
    cases = 0
    for kind, limit in (("smooth", smooth_efficiency), ("loaded", loaded_efficiency)):
        for a, b in ((0.21, 1.19), (1.0, 1.0), (2.3, 0.81), (0.8, 1.04)):
            last = None
            for n in (16, 64, 256):
                mass, c, f, g = weighted_ring(a, b, n, kind)
                f, g = unit_mode(mass, f), unit_mode(mass, g)
                generator, skew = ring_matrices(mass, c, 0)
                np.testing.assert_allclose(generator @ f, -a * f, atol=8e-11)
                np.testing.assert_allclose(generator @ g, -b * g, atol=8e-11)
                assert abs(f @ g) < 1e-13
                gain = abs(f @ skew @ g) / sqrt(a * b)
                error = abs(gain - limit(a, b))
                if last is not None:
                    assert error < last / 8
                last = error
                if n == 16:
                    response = expm_frechet(generator, skew, compute_expm=False)
                    np.testing.assert_allclose(abs(g @ response @ f), gain * coupling(a, b), rtol=1e-11)
                cases += 1
            assert last < 0.00025
    print(f"{cases} weighted rings verified, including both eigenmodes and both orderings.")


def check_exact_clock():
    a, b = 0.8, 1.04
    r = exp(-a)
    mass, c, f, _ = weighted_ring(a, b, 20, "smooth")
    f = unit_mode(mass, f)
    generator, skew = ring_matrices(mass, c, 0)
    response = expm_frechet(generator, skew, compute_expm=False)
    gain = np.linalg.norm(response @ f)
    previous = None
    for t in (0.08, 0.04, 0.02, 0.01):
        q, _ = ring_matrices(mass, c, t)
        scale = brentq(lambda clock: f @ expm(clock * q) @ f - r, 0.8, 1.2, xtol=1e-14)
        p = expm(scale * q)
        assert abs(f @ p @ f - r) < 3e-13
        gap = r**2 - f @ p @ p @ f
        assert gap > 0
        error = abs(sqrt(gap) / t - gain)
        if previous is not None:
            assert 3.8 < previous / error < 4.2
        previous = error
    print(f"Exact-clock response {gain:.10f}, final discrepancy {previous:.2e}.")


def check_leaves():
    a = 0.8
    rng = np.random.default_rng(830)
    mass, c, f, _ = weighted_ring(a, 1.17, 12, "smooth")
    q, skew = ring_matrices(mass, c, 0)
    original = expm_frechet(q, skew, compute_expm=False)
    n = len(f)
    perturbation = rng.normal(size=n)
    for size in (1e-3, 1e-5, 1e-7):
        parent = unit_mode(mass, f + size * perturbation)
        values = parent / np.sqrt(mass)
        residual = (-q @ parent - a * parent) / np.sqrt(mass)
        delta = np.linalg.norm(np.sqrt(mass) * residual)
        child = np.sign(residual) * (2 * np.abs(values) + np.abs(residual) / delta)
        contact = mass * residual / (child - values)
        child_mass = mass * residual / (a * child)
        assert np.all(contact > 0) and np.all(child_mass > 0)
        assert np.max(contact / mass) <= delta * (1 + 1e-12)
        assert np.max(contact / child_mass) <= 2 * a * (1 + 1e-12)
        cross = np.diag(contact / np.sqrt(mass * child_mass))
        enlarged = np.block([[q - np.diag(contact / mass), cross],
                             [cross, -np.diag(contact / child_mass)]])
        full = np.r_[parent, child * np.sqrt(child_mass)]
        np.testing.assert_allclose(enlarged @ full, -a * full, atol=1e-12)
        extended_skew = np.zeros_like(enlarged)
        extended_skew[:n, :n] = skew
        extended = expm_frechet(enlarged, extended_skew, compute_expm=False)
        assert np.linalg.norm((extended @ full)[:n] - original @ parent) < 4 * delta
    print("Pendant completion verified at three residual scales.")


def check_cycle_allocation():
    """Two cycles share an arc, with a third block and one bridge at cut vertices."""
    terms = [([0, 1, 2, 3, 4], 0.8), ([0, 1, 2, 5, 6], 0.3), ([4, 7, 8], 0.4)]
    n = 10
    currents = np.zeros((n, n))
    for cycle, amount in terms:
        tail = np.array(cycle)
        currents[tail, np.roll(tail, -1)] += amount
    edges = np.argwhere(currents > 0)
    conductance = np.zeros_like(currents)
    conductance[tuple(edges.T)] = np.linspace(1.6, 3.2, len(edges))
    conductance[4, 9] = 1.2
    skew = currents - currents.T
    np.testing.assert_allclose(skew.sum(axis=1), 0, atol=1e-14)
    theta = np.divide(currents, conductance, out=np.zeros_like(currents), where=conductance > 0)
    allocated = np.zeros_like(currents)
    probe = np.random.default_rng(701).normal(size=(2, n))
    x, y = probe
    coupling_sum = 0.0
    for cycle, amount in terms:
        tail = np.array(cycle)
        head = np.roll(tail, -1)
        length = theta[tail, head].sum()
        assert length <= pi
        shares = amount / theta[tail, head]
        allocated[tail, head] += shares
        dx, dy = x[head] - x[tail], y[head] - y[tail]
        weight = np.dot(shares, dx**2 + dy**2) / 2
        integral = np.dot(dx, (y[head] + y[tail]) / 2) * amount / (weight * length)
        contribution = amount * np.sum(x[head] * y[tail] - x[tail] * y[head])
        np.testing.assert_allclose(2 * length * integral, contribution / weight, atol=1e-14)
        assert abs(contribution) <= weight
        coupling_sum += contribution
    np.testing.assert_allclose(coupling_sum, y @ skew @ x, atol=1e-14)
    allocated[4, 9] = conductance[4, 9]
    np.testing.assert_allclose(allocated, conductance, atol=1e-14)
    print("Overlapping cycle allocations recover both the edge energies and the skew coupling.")


def embed_block(block, n):
    """Realize a two-mode block by a triangle or square with positive stationary fluxes."""
    a, b = -block[0, 0], -block[1, 1]
    k = abs(block[1, 0]) / sqrt(a * b)
    delta = k * tan(pi / n)
    assert 0 <= delta < 1
    if n == 3:
        y = 3 / min(a, b)
        x = 2 / (max(a, b) - 1 / y)
        mass = np.array([x, y, y])
        first, second = np.array([0, 1, -1]), np.array([-2 * y / x, 1, 1])
        if a > b:
            first, second = second, first
    else:
        assert n == 4
        mass = np.array([2 / a, 2 / b, 2 / a, 2 / b])
        first, second = np.array([1, 0, -1, 0]), np.array([0, 1, 0, -1])
    modes = np.column_stack((unit_mode(mass, first), unit_mode(mass, second)))
    j = np.arange(n)
    flux = -2 * np.eye(n)
    flux[j, (j + 1) % n] = 1 + delta
    flux[j, (j - 1) % n] = 1 - delta
    q = flux / mass[:, None]
    np.testing.assert_allclose(mass @ q, 0, atol=1e-12)
    generator = flux / np.sqrt(np.outer(mass, mass))
    if (modes[:, 1] @ generator @ modes[:, 0]) * block[1, 0] < 0:
        modes[:, 1] *= -1
    np.testing.assert_allclose(generator @ modes, modes @ block, atol=1e-12)
    cycle_cost = np.log(q[j, (j + 1) % n] / q[(j + 1) % n, j]).sum()
    np.testing.assert_allclose(cycle_cost, 2 * n * atanh(delta), atol=1e-12)
    return generator, modes, cycle_cost


def check_short_cycles():
    for a in (0.01, 0.21, 1.0, 1.4, 6.0):
        b = optimal_partner(a)
        for n in (3, 4):
            k = 0.2
            w = k * sqrt(a * b)
            generator, basis, _ = embed_block(np.array([[-a, -w], [w, -b]]), n)
            equilibrium = (generator + generator.T) / 2
            gamma = pi / (n * tan(pi / n))
            skew = (generator - generator.T) * (gamma / (2 * k))
            response = expm_frechet(equilibrium, skew, compute_expm=False)
            np.testing.assert_allclose(np.linalg.norm(response @ basis[:, 0]),
                                       gamma * coupling(a, b), rtol=2e-12)
    print("Triangle and square gains match the exact cycle-length bounds at five decay rates.")


def check_two_dimensional_log():
    theta = 2 * pi / 5
    for h in (0.1, 0.359):
        radius = exp(-3 * h * (1 - cos(theta)))
        r = radius * cos(h * sin(theta))
        y = radius * sin(h * sin(theta))

        def cost(z):
            t = np.array([[r, -y], [y, z]])
            matrix = logm(t)
            if np.iscomplexobj(matrix) or np.linalg.eigvalsh(matrix + matrix.T)[-1] >= 0:
                return float("inf")
            np.testing.assert_allclose(expm(matrix), t, atol=1e-12)
            return abs(matrix[1, 0]) / sqrt(matrix[0, 0] * matrix[1, 1])

        x = y**2 / (1 - r**2)
        result = minimize_scalar(cost, method="bounded", bounds=(0.01, 0.95),
                                 options={"xatol": 1e-12})
        assert result.success and 2 * sqrt(x) / (1 - x) < result.fun < cost(r * x)
        z = 0.31068281 if h == 0.1 else 0.34565832
        assert abs(cost(z) - result.fun) < 1e-10
        block = logm(np.array([[r, -y], [y, z]]))
        for n in (3, 4):
            generator, basis, affinity = embed_block(block, n)
            f = basis[:, 0]
            np.testing.assert_allclose([f @ expm(generator) @ f, f @ expm(2 * generator) @ f],
                                       [r, r * r - y * y], atol=1e-13, rtol=0)
        print(f"h={h}: log K={cost(r*x):.9f}, trial z={z:.8f}, "
              f"2 pi K={2*pi*cost(z):.9f}, square affinity={affinity:.9f}")


def interval_smooth(a, b):
    """Binomial series for <D^-1/2> and <cos(2 theta) D^-1/2> with a tail bound."""
    eta = (a - b) / (a + b)
    ratio = abs(eta)
    assert ratio < 1
    inverse, mixed = iv.mpf(0), iv.mpf(0)
    moment, coefficient = iv.mpf(1), iv.mpf(1)
    for n in range(1500):
        if n % 2 == 0:
            inverse += coefficient * moment
            moment *= iv.mpf(n + 1) / (n + 2)
        else:
            mixed += coefficient * moment
        coefficient *= -eta * (2 * n + 1) / (2 * n + 2)
        if abs(coefficient) < iv.mpf("1e-38"):
            break
    tail = abs(coefficient) / (1 - ratio)
    assert tail < iv.mpf("1e-34")
    inverse += iv.mpf([-1, 1]) * tail
    mixed += iv.mpf([-1, 1]) * tail
    direct = inverse + eta * mixed
    return 1 / (direct * iv.sqrt(inverse**2 - mixed**2))


def interval_table():
    """Bound both the scalar envelope and the response retained by a specific ring."""
    iv.dps = 90
    theta = 2 * iv.pi / 5
    input_values = [("0.1", iv.mpf("0.1"), "0.8819"), ("0.5", iv.mpf("0.5"), "1.02254")]
    for label, b in (("0.100", "1.0264"), ("0.359", "1.0153")):
        h = iv.mpf(label)
        r = iv.exp(-3 * h * (1 - iv.cos(theta))) * iv.cos(h * iv.sin(theta))
        input_values.append(("ring " + label, r, b))
    for label, r, choice in input_values:
        a = -iv.log(r)

        def gain(b):
            return iv.sqrt(a * b) * (r - iv.exp(-b)) / (b - a)

        def root_test(b):
            return 2 * b * (1 / (b - a) - 1 / iv.expm1(b - a)) - 1

        b0 = optimal_partner(float(a.mid))
        bracket = iv.mpf([b0 - 1e-11, b0 + 1e-11])
        assert root_test(bracket.a) < 0 and root_test(bracket.b) > 0
        lower = 2 * iv.pi / gain(bracket)
        b = iv.mpf(choice)
        projection = 2 * iv.pi / (gain(b) * interval_smooth(a, b))
        ring_lower, upper = smooth_cost_interval(a, b, count=10)
        assert lower < ring_lower < upper < projection
        assert upper.b - ring_lower.a < 4e-8
        assert lower.delta < 1e-7 and upper.delta < 1e-7 and lower < upper
        # Outward decimal endpoints, with comparisons made again in interval arithmetic.
        left = int(float(lower.a) * 1e5)
        right = int(float(upper.b) * 1e5) + 1
        assert iv.mpf(left) / 100000 < lower and iv.mpf(right) / 100000 > upper
        print(f"{label}: {left / 1e5:.5f} < C < {right / 1e5:.5f}, b = {choice}, "
              f"full-ring uncertainty {float(upper.b - ring_lower.a):.2e}")
        # The proof uses finite-ring convergence. Test the limiting normalization separately.
        errors = []
        for n in (32, 64, 128):
            mass, c, f, _ = weighted_ring(float(a.mid), float(b.mid), n, "smooth")
            generator, skew = ring_matrices(mass, c, 0.0)
            response = expm_frechet(generator, skew, compute_expm=False)
            cost = 2 * pi / np.linalg.norm(response @ unit_mode(mass, f))
            errors.append(abs(cost - float(upper.b)))
        assert all(3.7 < x / y < 4.3 for x, y in zip(errors, errors[1:]))
    iv.dps = 15


if __name__ == "__main__":
    check_ring_modes()
    check_exact_clock()
    check_leaves()
    check_cycle_allocation()
    check_short_cycles()
    check_two_dimensional_log()
    interval_table()
