"""Verify the drive-mixture program and the shared tests, and draw three network families."""

from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, hstack, vstack


def star_cost(n, edges, drive):
    """Solve the block program. Input drive is eta divided by pi, with one oriented row per edge."""
    edges = np.asarray(edges, dtype=int)
    values = np.asarray(drive, dtype=float)
    if edges.shape != (values.size, 2) or not np.isfinite(values).all():
        raise ValueError("Supply pairs of endpoints and one finite value per edge.")
    if np.any(edges < 0) or np.any(edges >= n) or np.any(edges[:, 0] == edges[:, 1]):
        raise ValueError("Invalid endpoint in a loop-free graph.")
    rows = np.repeat(np.arange(len(edges)), 2)
    signs = np.tile([1.0, -1.0], len(edges))
    incidence = coo_matrix((signs, (rows, edges.ravel())), shape=(len(edges), n)).tocsr()
    capacities = -0.5 * abs(incidence)
    constraints = vstack([hstack([incidence, capacities]), hstack([-incidence, capacities])])
    bounds = [(0, 0)] + [(None, None)] * (n - 1) + [(0, None)] * n
    solution = linprog(np.r_[np.zeros(n), np.ones(n)], A_ub=constraints,
                       b_ub=np.r_[-values, values], bounds=bounds, method="highs")
    if not solution.success:
        raise RuntimeError(solution.message)
    potential, weights = np.split(solution.x, 2)
    residual = np.abs(values + incidence @ potential) + capacities @ weights
    assert np.max(residual) < 1e-8
    return solution.fun


def bundle(paths):
    edges, drives = [], []
    for i in range(paths):
        edges.extend([(0, i + 2), (i + 2, 1)])
        drives.extend([0.25 * (-1)**i] * 2)
    return paths + 2, edges, drives


def necklace(n):
    edges = []
    for i in range(n):
        for middle in (n + 2 * i, n + 2 * i + 1):
            edges.extend([(i, middle), (middle, (i + 1) % n)])
    return 3 * n, edges, [1 / (2 * n)] * len(edges)


def layers(m, n):
    edges, drives = [], []
    for layer in range(m):
        for i in range(n):
            v = n * layer + i
            edges.append((v, n * layer + (i + 1) % n))
            drives.append(1 / n)
            if layer:
                edges.append((v - n, v))
                drives.append(0.0)
    return m * n, edges, drives


def check_linear_program():
    rng = np.random.default_rng(102)
    examples = [(bundle(40), 1), (necklace(23), 1), (layers(3, 12), 3), (layers(9, 35), 9)]
    # A convex mixture of independent star-supported cochains in a dense block.
    edges = [(i, j) for i in range(12) for j in range(i + 1, 12)]
    values = [0.5 * float(i == 0) * (-1)**j + 0.5 * float(i == 2) * (-1)**j for i, j in edges]
    examples.append(((12, edges, 0.5 * np.array(values)), 1))
    for (n, edges, values), target in examples:
        observed = star_cost(n, edges, values)
        np.testing.assert_allclose(observed, target, rtol=1e-9)
        gauge = rng.normal(size=n)
        shifted = [d + gauge[i] - gauge[j] for d, (i, j) in zip(values, edges, strict=True)]
        np.testing.assert_allclose(star_cost(n, edges, shifted), target, rtol=1e-9)
    print("Five linear programs and five independent gauge transforms verified.")


def check_phase_test():
    """Stress the two pulse signs, arbitrary entry phases and widely displaced circles."""
    a, b = 0.3, 1.15
    u = np.arange(1024) / 1024
    t = np.pi * u
    phase = np.exp(-2j * t)
    lowest = np.inf
    for angle in (0, 0.63, 2.1):
        wave = np.exp(1j * angle) * phase
        for offset in (0, 0.6 + 0.1j, 2.8j, 1e7 - 3e6j):
            z = offset + wave
            w = z[0]
            displacement = (1 - phase) * (z - w)
            np.testing.assert_allclose(displacement, 4 * np.sin(t)**2 * wave, atol=5e-9)
            numerator = b * displacement.real * z.imag - a * displacement.imag * z.real
            denom = 4 * max(a, b) * (abs(w)**2 + np.abs(z)**2)
            for sign in (-1, 1):
                pulse = sign * np.maximum(sign * numerator, 0) / denom
                for entry in (0, 137, 797):
                    phi = np.sin(t - t[entry])**2 * pulse
                    assert phi[entry] == phi[0] == 0 and np.max(abs(phi)) <= 1
                    torque = b * wave.real * z.imag - a * wave.imag * z.real
                    lowest = min(lowest, np.mean(torque * phi))
    assert lowest > 0
    print(f"72 signed angular tests, smallest sampled integral {lowest:.8f}.")


def check_links():
    rng = np.random.default_rng(661)
    for n in (7, 27, 103):
        z = rng.normal(size=(12, n, 2))
        conductance = rng.uniform(0.5, 2.0, size=(11, n))
        centroids = z.mean(axis=1)
        left = conductance.sum(axis=1) * np.sum(np.diff(centroids, axis=0)**2, axis=1)
        right = np.sum(conductance * np.sum(np.diff(z, axis=0)**2, axis=2), axis=1)
        assert np.all(left <= 4 * right)
    print("Verified the centroid-energy estimate on 33 nonuniform seams.")


def transfer_constant(n, edges, conductance, averages, seams):
    """Largest ratio of the lifted mean-difference form to the full graph energy."""
    def form(size, links, weights):
        laplacian = np.zeros((size, size))
        for (u, v), weight in zip(links, weights, strict=True):
            laplacian[u, u] += weight
            laplacian[v, v] += weight
            laplacian[u, v] -= weight
            laplacian[v, u] -= weight
        return laplacian

    energy = form(n, edges, conductance)
    coarse = form(len(averages), seams.keys(), seams.values())
    numerator = averages.T @ coarse @ averages
    np.testing.assert_allclose(averages.sum(axis=1), 1, atol=1e-14)
    return eigvalsh(numerator[1:, 1:], energy[1:, 1:], subset_by_index=(n - 2, n - 2))[0]


def check_detours():
    rng = np.random.default_rng(403)
    for m, n in ((3, 10), (5, 24), (8, 40)):
        size, edges, _ = layers(m, n)
        averages = np.kron(np.eye(m), np.ones((1, n)) / n)
        values = []
        for scale, weak in ((1, 1.0), (1, 0.001), (1, 1e-8), (1, 0.0), (2000, 0.0)):
            conductance = []
            seams = {}
            for u, v in edges:
                i, j = u // n, v // n
                if i == j:
                    conductance.append(1.0)
                else:
                    weight = scale * (1.0 if (i + u) % 2 == 0 else weak)
                    seams[i, j] = seams.get((i, j), 0.0) + weight
                    conductance.append(weight)
            value = transfer_constant(size, edges, conductance, averages, seams)
            assert 1 - 1e-10 <= value <= max(4, 6 * scale) + 1e-8
            lam = 4 * np.cos(np.pi / (2 * m))**2
            fraction = lam / (lam + 8 / (scale * (1 + weak)))
            exact = 1 / (1 - ((1 - weak) / (1 + weak))**2 * fraction)
            np.testing.assert_allclose(value, exact, rtol=1e-9)
            values.append(value)

            def average(field):
                return np.mean([np.roll(field, k, axis=1) for k in range(0, n, 2)], axis=0)

            def energy(field, weights):
                flat = field.ravel()
                du = flat[np.array(edges)[:, 0]] - flat[np.array(edges)[:, 1]]
                return np.dot(weights, abs(du)**2)

            random_field = rng.normal(size=(m, n)) + 1j * rng.normal(size=(m, n))
            averaged = average(random_field)
            assert energy(averaged, conductance) <= energy(random_field, conductance)
            radial = np.array([u // n != v // n for u, v in edges])
            perturbed = np.array(conductance) * radial * rng.uniform(1, 3, size=len(edges))
            assert energy(averaged, perturbed) <= 3 * energy(random_field, perturbed)
            offset = rng.normal(size=(m, 1))
            harmonic = offset + rng.normal(size=(m, 1)) * np.exp(2j * np.pi * np.arange(n) / n)
            np.testing.assert_allclose(average(harmonic), np.broadcast_to(offset, (m, n)), atol=1e-14)
        assert abs(values[0] - 1) < 1e-10
        print(f"{m} rings of {n} sites: transfer constants " + ", ".join(f"{v:.7f}" for v in values))


def draw_networks():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection

    ink, teal, rust, gray = "#181818", "#252525", "#686868", "#b4b4b4"
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.25))
    fig.subplots_adjust(left=0.02, right=0.98, top=0.82, bottom=0.12, wspace=0.12)

    def draw(axis, graph, positions, marked, title, label):
        _, edges, drive = graph
        points = np.asarray(positions)
        lines = [points[[i, j]] for i, j in edges]
        colors = [teal if flow else gray for flow in drive]
        axis.add_collection(LineCollection(lines, colors=colors, linewidths=1.4))
        axis.scatter(*points.T, s=11, c=ink, zorder=3)
        if marked:
            axis.scatter(*points[marked].T, s=32, c=rust, zorder=4)
        axis.set_aspect("equal")
        axis.set(xlim=(-1.18, 1.18), ylim=(-1.15, 1.15))
        axis.axis("off")
        axis.set_title(title, size=9, weight="bold", color=ink, pad=3)
        axis.text(0.5, -0.065, label, size=8.2, color=ink, ha="center", transform=axis.transAxes)

    pos = [(-1, 0), (1, 0)] + [(0, y) for y in np.linspace(-1, 1, 6)]
    draw(axes[0], bundle(6), pos, [0, 1], "Parallel paths", "Two junctions per cycle")
    n = 7
    pos = [np.exp(2j * np.pi * i / n) * 0.82 for i in range(n)]
    for i in range(n):
        pos.extend(rad * np.exp(2j * np.pi * (i + 0.5) / n) for rad in (0.54, 1.02))
    coords = np.column_stack((np.real(pos), np.imag(pos)))
    draw(axes[1], necklace(n), coords, [0], "Diamond necklace", "One common state")
    pos = [rad * np.exp(2j * np.pi * i / 12) for rad in (0.40, 0.7, 1.0) for i in range(12)]
    coords = np.column_stack((np.real(pos), np.imag(pos)))
    draw(axes[2], layers(3, 12), coords, [], "Coupled rings", "Balanced radial links")
    path = Path(__file__).resolve().parents[1] / "figures" / "networks.pdf"
    path.parent.mkdir(exist_ok=True)
    fig.savefig(path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)
    print(path)


if __name__ == "__main__":
    check_linear_program()
    check_phase_test()
    check_links()
    check_detours()
    draw_networks()
