"""Check the two-lag classification directly on finite Markov generators."""

from dataclasses import dataclass
from math import acos, atan, cos, exp, floor, log, pi, sin, sqrt
from pathlib import Path

import matplotlib
import numpy as np
from scipy.linalg import expm

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter


@dataclass(frozen=True)
class Mode:
    weight: float
    decay: float
    frequency: float


def affinity_floor(r, s):
    z = max(0.0, -r, (r * r - s) / (1 - r * r), (s - r) / (1 - r))
    return 4 * pi * sqrt(z) / (1 - z)


def components_for_pair(r, s):
    """Use unit lag, with a common decay and two phases."""
    b = sqrt((1 + max(s, 2 * r * r - s)) / 2)
    c = sqrt((1 + s / b**2) / 2)
    return [
        Mode((1 + sign * r / (b * c)) / 2, -log(b), acos(sign * c))
        for sign in (1, -1)
    ]


def construct(modes, escape, occupancy, sizes=None):
    if sizes is None:
        sizes = []
        for mode in modes:
            angle = atan((mode.decay - escape) / mode.frequency) if mode.frequency else pi / 2
            sizes.append(max(3, 1 + floor(pi / angle)))
    total = 1 + sum(sizes)
    q = np.zeros((total, total))
    mass = np.zeros(total)
    mass[0] = 1 - occupancy
    probe = np.zeros(total)
    reflection = np.zeros(total, dtype=int)
    affinities = []
    entropy = 0.0
    offset = 1
    for mode, n in zip(modes, sizes, strict=True):
        theta = 2 * pi / n
        rate_sum = (mode.decay - escape) / (1 - cos(theta))
        rate_diff = mode.frequency / sin(theta)
        p, reverse = (rate_sum + rate_diff) / 2, (rate_sum - rate_diff) / 2
        assert min(p, reverse, mode.weight, escape) > 0
        sites = np.arange(n) + offset
        mass[sites] = occupancy * mode.weight / n
        q[sites, np.roll(sites, -1)] = p
        q[sites, np.roll(sites, 1)] = reverse
        q[sites, 0] = escape
        q[0, sites] = escape * mass[sites] / mass[0]
        probe[sites] = np.cos(theta * np.arange(n))
        reflection[sites] = offset + (-np.arange(n)) % n
        affinities.append(n * abs(log(p / reverse)))
        entropy += occupancy * mode.weight * rate_diff * log(p / reverse)
        offset += n
    np.fill_diagonal(q, -q.sum(axis=1))
    np.testing.assert_allclose(mass.sum(), 1, atol=1e-13)
    np.testing.assert_allclose(mass @ q, 0, atol=1e-11)
    np.testing.assert_allclose(mass @ probe, 0, atol=1e-13)
    np.testing.assert_allclose(mass @ (probe**2), occupancy / 2, rtol=1e-13)
    np.testing.assert_allclose(probe[reflection], probe, atol=1e-13)
    adjoint = (q.T * mass[None, :]) / mass[:, None]
    np.testing.assert_allclose(q[np.ix_(reflection, reflection)], adjoint, atol=1e-12)
    flux = mass[:, None] * q
    forward = flux > 0
    entropy_direct = np.sum(flux[forward] * np.log(flux[forward] / flux.T[forward]))
    np.testing.assert_allclose(entropy_direct, entropy, rtol=1e-10, atol=1e-13)
    return q, mass, probe, max(affinities), entropy


def verify_pair(model, lag, r, s):
    q, mass, probe, affinity, entropy = model
    var = mass @ (probe**2)
    p = expm(lag * q)
    first = p @ probe
    measured = [(mass * probe) @ first / var, (mass * probe) @ (p @ first) / var]
    np.testing.assert_allclose(measured, [r, s], atol=2e-12, rtol=1e-11)
    assert affinity_floor(r, s) <= affinity + 1e-10
    bound = var / np.ptp(probe) ** 2 * max(0, 8 * (r * r - s), -16 * r, 4 * (s - r))
    assert bound <= lag * entropy + 1e-11


def check_constructions():
    pairs = [(-0.4, -0.26), (-0.35, 0.4), (0, 0), (0, -0.18), (0.5, 0.25),
             (0.4, 0.32), (0.5, 0.5), (0.6, 0.68), (0.37, -0.11), (0.5, 0.17)]
    for r, s in pairs:
        modes = components_for_pair(r, s)
        for epsilon in (0.7, 0.007):
            model = construct(modes, modes[0].decay / 5, epsilon)
            verify_pair(model, 1, r, s)
    for r, s in ((0.3, 0.09), (0.25, 0.18), (0.7, 0.56)):
        if s == r * r:
            modes = [Mode(1, -log(r), 0)]
        else:
            u = (r - s) / (2 * (1 - r))
            v = (s - r * u) / (r - u)
            weight = (v - r) / (v - u)
            modes = [Mode(weight, -log(u), 0), Mode(1 - weight, -log(v), 0)]
        model = construct(modes, min(m.decay for m in modes) / 2, 0.4)
        verify_pair(model, 1, r, s)
        assert model[3] == model[4] == 0
    print(f"Verified {len(pairs)} general pairs at two occupancies and 3 equilibrium realizations.")


def check_boundary():
    for r in (0, 0.2, 0.75):
        previous = float("inf")
        for exponent in (8, 12, 18, 25):
            b = exp(-exponent)
            if r == 0:
                modes = [Mode(1 / 3, exponent, 0), Mode(2 / 3, exponent, 2 * pi / 3)]
            else:
                u = r * (1 + b) / (r + b)
                weight = (r + b) / (u + b)
                modes = [Mode(weight, -log(u), 0), Mode(1 - weight, exponent, pi)]
            model = construct(modes, min(m.decay for m in modes) / 2, 0.5, [3, 3])
            verify_pair(model, 1, r, r)
            assert 0 < model[3] < previous
            previous = model[3]
    print("Verified exact-pair boundary sequences at r = s = 0, 0.2 and 0.75.")


def check_six_states():
    theta = 2 * pi / 5
    gamma = 1 - cos(theta)
    mode = Mode(1, 3 * gamma, sin(theta))

    def rho(t):
        return exp(-mode.decay * t) * cos(mode.frequency * t)

    for epsilon in (0.8, 0.08, 0.008, 0.0008):
        model = construct([mode], gamma, epsilon, [5])
        np.testing.assert_allclose([model[3], model[4]], [5 * log(3), epsilon * log(3)], rtol=1e-13)
        for h in (0.03, 0.1, 0.36, 0.55, 1.8, 3.0):
            verify_pair(model, h, rho(h), rho(2 * h))
    r, s = rho(0.36), rho(0.72)
    print(f"Six-state family, h = 0.36: r={r:.10f}, s={s:.10f}, floor={affinity_floor(r, s):.10f}")
    return r, s


def draw_figure(r, s):
    ink, boundary, secondary = "#141414", "#333333", "#505050"
    with plt.rc_context({"font.size": 10, "text.color": ink, "axes.labelcolor": ink,
                         "xtick.color": ink, "ytick.color": ink, "axes.edgecolor": "#888888"}):
        fig, (plane, cost) = plt.subplots(1, 2, figsize=(11, 4.65), layout="constrained")
        fig.set_constrained_layout_pads(w_pad=0.14, h_pad=0.12, wspace=0.07)
        a = np.linspace(-1, 1, 801)
        u = np.linspace(0, 1, 401)
        plane.fill_between(a, 2 * a**2 - 1, 1, color="#ededed")
        plane.fill_between(u, u**2, u, color="#afafaf")
        plane.plot(a, 2 * a**2 - 1, "--", lw=1, color="#858585")
        plane.plot([-1, 1], [1, 1], "--", lw=1, color="#858585")
        plane.plot(u, u**2, lw=1.5, color=boundary)
        plane.plot(u, u, "--", lw=1.5, color=boundary)
        plane.annotate("Detailed balance\npossible", xy=(0.52, 0.40), xytext=(0.01, 0.77),
                       ha="center", va="center", color=boundary, weight="bold",
                       arrowprops={"arrowstyle": "->", "color": boundary})
        plane.text(-0.30, 0.13, "Positive affinity\nlower bound", color=secondary, ha="center",
                   va="center", weight="bold")
        plane.scatter(r, s, color=ink, edgecolor="white", s=43, zorder=4)
        plane.annotate("Six-state family", xy=(r, s), xytext=(0.13, -0.33),
                       arrowprops={"arrowstyle": "->", "color": ink}, ha="center")
        plane.text(-0.72, -0.67, "Infeasible", color="#5e5e5e", ha="center")
        plane.set(xlim=(-1.03, 1.03), ylim=(-1.03, 1.03), xlabel=r"$r=\rho(h)$", ylabel=r"$s=\rho(2h)$")
        plane.set_xticks([-1, -0.5, 0, 0.5, 1])
        plane.set_yticks([-1, -0.5, 0, 0.5, 1])
        plane.set_title("Which pairs force a positive affinity?", loc="left", weight="bold", pad=12)
        eps = np.linspace(0, 1, 101)[1:-1]
        cost.plot(eps, eps * log(3), color=ink, lw=2.5)
        cost.set(xlim=(0, 1), ylim=(0, 1.13), xlabel=r"Stationary probability on the ring, $\epsilon$",
                 ylabel=r"Entropy production rate, $\sigma$  ($k_B$ per unit time)")
        cost.set_title("Same normalized curve, different dissipation", loc="left", weight="bold", pad=12)
        cost.xaxis.set_major_formatter(PercentFormatter(xmax=1))
        cost.set_axisbelow(True)
        cost.grid(axis="y", alpha=0.28)
        cost.text(0.05, 0.91, r"$\sigma=\epsilon\,\log 3$", fontsize=15)
        cost.text(0.05, 0.78, r"$\mathcal{F}_{\max}=5\log 3$  for every $\epsilon$", fontsize=11)
        cost.text(0.95, 0.20, "At lag 0.36", ha="right", color="#555555")
        cost.text(0.95, 0.10, f"r = {r:.4f}    s = {s:.4f}", ha="right", weight="bold")
        for axis in (plane, cost):
            axis.spines[["top", "right"]].set_visible(False)
        fig.savefig(Path(__file__).resolve().parents[1] / "figures" / "two_lags.png", dpi=160, facecolor="white")
        plt.close(fig)


if __name__ == "__main__":
    check_constructions()
    check_boundary()
    draw_figure(*check_six_states())
