"""Reproduce the three-point bounds, their equality cases and the ring example."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from math import atan, cos, exp, expm1, log, pi, sin, sqrt, tan

import numpy as np
from scipy.linalg import eigh, expm, null_space, solve
from scipy.optimize import brentq, minimize_scalar


def region_estimates(r, s):
    """Return the required K, the coefficient of V/L² in h sigma, and the active test."""
    terms = [0.0, -r, (r * r - s) / (1 - r * r), (s - r) / (1 - r)]
    z = max(terms)
    coefficient = max(0.0, -16 * r, 8 * (r * r - s), 4 * (s - r))
    return 2 * sqrt(z) / (1 - z), coefficient, terms.index(z)


def implied_sector_constants(r, s):
    """Return the three lower bounds on K for nondegenerate correlations."""
    x = max(0.0, r * r - s) / ((1 - r) * (1 + r))
    if x >= 1:
        raise ValueError("The data are outside the finite-K domain.")
    return (2 * sqrt(x), 2 * sqrt(x / (1 - x)), 2 * sqrt(x) / (1 - x))


def check_exact_extremizers():
    count = 0
    for t in map(Fraction, ("1/5", "1/2", "1", "3/2", "4")):
        r = (1 - t * t) / (1 + t * t)
        root_A = 2 * t / (1 + t * t)
        for q in map(Fraction, ("1/12", "1/3", "2/3", "19/20")):
            x = q * q
            a, z = root_A * q, r * x
            s = r * r - a * a
            g11, g22, g12 = 1 - r * r - a * a, 1 - z * z - a * a, a * (r - z)
            det_g = g11 * g22 - g12 * g12
            k = 2 * q / (1 - x)
            assert (r * r - s) / (1 - r * r) == x
            assert g11 > 0 and det_g == root_A**2 * (1 - x) ** 2 > 0
            assert 4 * a * a == k * k * det_g
            count += 1
    print(f"Verified {count} two-dimensional extremizers by exact rational arithmetic.")


def check_five_state_ring():
    theta = 2 * pi / 5
    alpha, omega = 3 * (1 - cos(theta)), sin(theta)

    def correlations(h):
        return exp(-alpha * h) * cos(omega * h), exp(-2 * alpha * h) * cos(2 * omega * h)

    def gap(h):
        return exp(-2 * alpha * h) * sin(omega * h) ** 2

    half_lobe = pi / (2 * omega)
    bound_lag = brentq(
        lambda h: omega * (-expm1(-2 * alpha * h)) - alpha * tan(omega * h),
        1e-7, half_lobe - 1e-7, xtol=5e-15,
    )
    gap_lag = atan(omega / alpha) / omega
    search_interval = (1e-6, 2 * half_lobe)
    for index in range(3):
        optimum = minimize_scalar(
            lambda h: -implied_sector_constants(*correlations(h))[index],
            bounds=search_interval, method="bounded", options={"xatol": 1e-12},
        )
        assert optimum.success and abs(optimum.x - bound_lag) < 1e-7
    optimum = minimize_scalar(lambda h: -gap(h), bounds=search_interval, method="bounded")
    assert optimum.success and abs(optimum.x - gap_lag) < 2e-6

    j = np.arange(5)
    generator = -3 * np.eye(5)
    generator[j, (j + 1) % 5], generator[j, (j - 1) % 5] = 2, 1
    probe = np.cos(j * theta)
    probe /= np.linalg.norm(probe)
    print("lag            gap             original       adjoint        determinant")
    for h in (0.1, 0.36, bound_lag, gap_lag):
        p = expm(h * generator)
        r, s = correlations(h)
        np.testing.assert_allclose([probe @ p @ probe, probe @ p @ p @ probe], [r, s], atol=1e-14, rtol=0)
        assert abs((r * r - s) - gap(h)) < 5e-16
        bounds = [2 * pi * k for k in implied_sector_constants(r, s)]
        assert bounds[0] < bounds[1] < bounds[2] < 5 * log(2)
        print(f"{h:.10f}   {gap(h):.10f}    " + "    ".join(f"{value:.10f}" for value in bounds))
    print(f"True cycle affinity: {5 * log(2):.10f}")


def inverse_sqrt(matrix):
    eigenvalues, axes = eigh(matrix)
    assert eigenvalues[0] > 0
    return (axes / np.sqrt(eigenvalues)) @ axes.T


def check_markov_chains(region=False):
    if region:
        rng = np.random.default_rng(1202)
        sizes = range(3, 12)
        lags = (0.03, 0.14, 0.4, 1.0, 1.55, 2.5)
    else:
        rng = np.random.default_rng(13207)
        sizes = range(3, 8)
        lags = (0.035, 0.1, 0.36, 0.8, 1.2)
    active_tests = Counter()
    cases = positive = 0
    for n in sizes:
        j = np.arange(n)
        for trial in range(10):
            if region:
                rates = rng.lognormal(0, 1, (n, n))
                if trial < 6:
                    rates.fill(0)
                    rates[j, (j + 1) % n] = rng.lognormal(0.9, 0.32, n)
                    rates[j, (j - 1) % n] = rng.lognormal(-1.7, 0.42, n)
                np.fill_diagonal(rates, 0)
            elif trial % 2 == 0:
                rates = np.zeros((n, n))
                rates[j, (j + 1) % n] = rng.lognormal(0.7, 0.55, n)
                rates[j, (j - 1) % n] = rng.lognormal(-0.4, 0.55, n)
            else:
                rates = rng.lognormal(0, 0.85, (n, n))
                np.fill_diagonal(rates, 0)
            generator = rates - np.diag(rates.sum(axis=1))
            system = generator.T.copy()
            system[-1] = 1
            rhs = np.zeros(n)
            rhs[-1] = 1
            root_pi = np.sqrt(solve(system, rhs))
            flux = root_pi[:, None] ** 2 * rates
            forward = flux > 0
            sigma = np.sum(flux[forward] * np.log(flux[forward] / flux.T[forward]))
            basis = null_space(root_pi[None, :])
            centered = basis.T @ (root_pi[:, None] * generator / root_pi[None, :]) @ basis
            dissipation = -(centered + centered.T) / 2
            inv_d = inverse_sqrt(dissipation)
            k_generator = np.linalg.norm(inv_d @ ((centered - centered.T) / 2) @ inv_d, 2)
            _, modes = eigh(dissipation)
            random_probe = rng.normal(size=n - 1)
            probes = (modes[:, 0], modes[:, -1], random_probe / np.linalg.norm(random_probe))
            for h in lags:
                p = expm(h * centered)
                inv_g = inverse_sqrt(np.eye(n - 1) - p.T @ p)
                k_lag = np.linalg.norm(inv_g @ (p - p.T) @ inv_g, 2)
                assert k_lag <= k_generator + 1e-10
                for f in probes:
                    r, s = f @ p @ f, f @ p @ p @ f
                    k1, k2, k3 = implied_sector_constants(r, s)
                    assert k1 <= k2 + 1e-12 and k2 <= k3 + 1e-12
                    assert k3 <= k_lag + 1e-10
                    required_k, coefficient, active = region_estimates(r, s)
                    full_range = np.ptp((basis @ f) / root_pi)
                    assert required_k <= k_generator + 1e-10
                    assert coefficient / full_range**2 <= h * sigma + 1e-10
                    active_tests[active] += 1
                    cases += 1
                    positive += int(r * r - s > 1e-12)
    print(f"Verified {cases} Markov chain/probe/lag combinations, including {positive} positive gaps.")
    if region:
        assert len(active_tests) == 4
        labels = ("zero", "negative", "log-convexity", "rebound")
        print("Active tests:", {label: active_tests[i] for i, label in enumerate(labels)})


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--region", action="store_true", help="Exercise all terms of the two-lag bounds.")
    args = parser.parse_args()
    check_exact_extremizers()
    check_five_state_ring()
    check_markov_chains(region=args.region)
