"""Check the fixed-gap dual certificates and the dimension counterexample."""

import argparse
import json
from pathlib import Path

from mpmath import iv, mp


def prove_positive(matrix):
    """Sylvester's criterion using integer-preserving symmetric Bareiss elimination."""
    a = [row.copy() for row in matrix]
    n = len(a)
    assert all(len(row) == n for row in a)
    assert all(type(a[i][j]) is int and a[i][j] == a[j][i] for i in range(n) for j in range(n))
    previous = 1
    for k in range(n):
        pivot = a[k][k]
        if pivot <= 0:
            raise ValueError(f"Leading principal minor {k + 1} is nonpositive.")
        for i in range(k + 1, n):
            for j in range(k + 1, i + 1):
                value = a[i][j] * pivot - a[i][k] * a[j][k]
                quotient, remainder = divmod(value, previous)
                assert remainder == 0
                a[i][j] = quotient
        previous = pivot


def verify_dual(path, lag, expected_k):
    data = json.loads(path.read_text(encoding="ascii"))
    m, scale = data["steps"], data["scale"]
    assert m == 40 and data["k_millionths"] == expected_k and scale == 10**13
    n = 2 * m
    rows = data["V_lower"]
    assert len(rows) == n and all(len(row) == i + 1 for i, row in enumerate(rows))
    v = [[rows[max(i, j)][min(i, j)] for j in range(n)] for i in range(n)]
    prove_positive(v)
    denominator = 10**6
    p = [[0] * (n + 1) for _ in range(n + 1)]
    p[0][0] = denominator * data["A"]
    p[0][m] = denominator * data["B"]
    p[0][n] = denominator * scale
    for i in range(n):
        sign = (-1)**i
        for j in range(n):
            value = v[i][j]
            p[i][j] -= expected_k * value
            p[i + 1][j + 1] += expected_k * value
            p[i][j + 1] -= sign * denominator * value
            p[i + 1][j] += sign * denominator * value
    # Twice the symmetric slack on the same-parity blocks.
    for parity in (0, 1):
        ids = range(parity, n + 1, 2)
        prove_positive([[p[i][j] + p[j][i] for j in ids] for i in ids])
    a, b = iv.mpf(data["A"]) / scale, iv.mpf(data["B"]) / scale
    h = iv.mpf(lag) / 1000
    theta = 2 * iv.pi / 5
    radius = iv.exp(-3 * h * (1 - iv.cos(theta)))
    r = radius * iv.cos(h * iv.sin(theta))
    y = radius * iv.sin(h * iv.sin(theta))
    s = r**2 - y**2
    margin = -(s + a + b * r)
    assert margin > iv.mpf("1e-7")
    return r, y, iv.mpf(expected_k) / denominator, margin


def sector_of_log(r, y, z):
    """Exact principal-log formula for T = [[r,-y],[y,z]]."""
    center = (r + z) / 2
    determinant = r * z + y**2
    discriminant = center**2 - determinant
    assert center > 0 and 0 < determinant < 1
    if discriminant > 0:
        delta = iv.sqrt(discriminant)
        slope = iv.log((center + delta) / (center - delta)) / (2 * delta)
    elif discriminant < 0:
        delta = iv.sqrt(-discriminant)
        slope = iv.atan2(delta, center) / delta
    else:
        raise ValueError("The eigenvalue discriminant is not separated from zero.")
    loss = -iv.log(determinant) / 2
    a = loss - slope * (r - z) / 2
    b = loss + slope * (r - z) / 2
    w = y * slope
    assert a > 0 and b > 0
    return a, b, w, w / iv.sqrt(a * b)


def check_positive_examples(directory):
    examples = ((100, 303400, "0.31068281", "0.303421912", "0.00723", "1.906318"),
                (359, 451725, "0.34565832", "0.451770027", "0.00997", "2.838271"))
    for lag, expected_k, z, ceiling, width, affinity_floor in examples:
        r, y, lower, margin = verify_dual(directory / f"lag_{lag}.json", lag, expected_k)
        _, _, _, upper = sector_of_log(r, y, iv.mpf(z))
        assert 0 < upper - lower < lower / 10000
        assert upper < iv.mpf(ceiling)
        assert 100*(upper/lower-1) < iv.mpf(width)
        assert 2*iv.pi*lower > iv.mpf(affinity_floor)
        print(f"h={lag / 1000}: exact PSD checks passed. Margin > {float(margin.a)*0.999:.7g}.")
        print(f"  K > {expected_k}/1000000, trial {float(upper.mid):.12f}, "
              f"relative width {float((upper/lower - 1).b)*100:.7f}%.")
        print(f"  2 pi K endpoints {float((2*iv.pi*lower).mid):.10f}, {float((2*iv.pi*upper).mid):.10f}.")
        for n in (3, 4, 5):
            angle = iv.pi / n
            factor = iv.sin(angle) / iv.cos(angle)
            left = n * iv.log((1 + lower * factor) / (1 - lower * factor))
            if n < 5:
                right = n * iv.log((1 + upper * factor) / (1 - upper * factor))
            else:
                from verify_caps import CASES, fixed_pair
                case = next(row for row in CASES if row[0] == lag)
                right = fixed_pair(*case, sector_of_log)
            left_tick = int(float(left.a) * 1e5)
            right_tick = int(float(right.b) * 1e5) + 1
            assert iv.mpf(left_tick) / 100000 < left < right < iv.mpf(right_tick) / 100000
            if n == 5:
                lo, hi = {100: (224111, 224174), 359: (340806, 340930)}[lag]
                assert (left_tick, right_tick) == (lo, hi)
                assert (hi-lo)*100000 < lo*(29 if lag == 100 else 37)
            print(f"  {left_tick/1e5:.5f} < F(cap {n}) < {right_tick/1e5:.5f}")


def check_five_state_example():
    """The fifth state is a reversible hub. The other four carry all circulation."""
    p = iv.mpf(1) / 10**6
    u = iv.mpf(3) / 4
    weight = p / (u + 2 * p)
    s = 3 * p**2 / 4
    y2 = 4 * p**2 + (weight * u**2 - s) / (1 - weight)
    a, b, w, k = sector_of_log(-2 * p, iv.sqrt(y2), iv.mpf(1) / 4)
    two_floor = (3 * iv.pi / 4) / (-iv.log(p / 2))
    gamma = iv.mpf(1) / 10
    bias = w / iv.sqrt((a - gamma) * (b - gamma))
    affinity = 4 * iv.log((1 + bias) / (1 - bias))
    assert two_floor > iv.mpf("0.1623") and k < iv.mpf("0.00984") and two_floor > iv.mpf("16.5") * k
    assert 0 < bias < 1 and affinity < iv.mpf("0.08202")
    print(f"Counterexample: two-dimensional lower endpoint {float(two_floor.a):.9f} (rounded), "
          f"three-dimensional K = {float(k.mid):.11f}, five-state affinity = {float(affinity.mid):.11f}.")
    # Independently recompute the observation from the complete row generator.
    a, b, bias, weight, gamma = (mp.mpf(x.mid) for x in (a, b, bias, weight, gamma))
    pi4 = [2/(a - gamma), 2/(b - gamma)] * 2
    pi4 = [z / sum(pi4) for z in pi4]
    exit_hub = -mp.log(mp.mpf(3)/4) - gamma
    active = exit_hub / (gamma + exit_hub)
    stationary = [active * z for z in pi4] + [1 - active]
    q = mp.matrix(5)
    for i in range(4):
        rate = (a if i % 2 == 0 else b) - gamma
        q[i, (i+1) % 4] = rate * (1 + bias) / 2
        q[i, (i-1) % 4] = rate * (1 - bias) / 2
        q[i, 4] = gamma
        q[4, i] = exit_hub * pi4[i]
    for i in range(5):
        q[i, i] = -sum(q[i, j] for j in range(5))
    assert min(q[i, j] for i in range(5) for j in range(5) if i != j) >= 0
    assert mp.norm(mp.matrix(stationary).T * q) < mp.mpf("1e-60")
    first = mp.matrix([1, 0, -1, 0, 0]) / mp.sqrt(2 * stationary[0])
    slow = mp.matrix([mp.sqrt((1-active)/active)] * 4 + [-mp.sqrt(active/(1-active))])
    f = mp.sqrt(1 - weight) * first + mp.sqrt(weight) * slow
    assert abs(mp.fdot(stationary, f)) < mp.mpf("1e-60")
    p_exact = mp.mpf(1) / 10**6
    for t, expected in enumerate((1, -p_exact, 3 * p_exact**2 / 4)):
        evolved = mp.expm(t * q) * f
        corr = sum(stationary[i] * f[i] * evolved[i] for i in range(5))
        assert abs(corr - expected) < mp.mpf("1e-60")
    # Every hub cycle uses one, two or three consecutive ring edges.
    costs = []
    for start in range(4):
        for length in range(1, 5):
            arc = [(start+j) % 4 for j in range(length+1)]
            cycle = arc if length == 4 else [4] + arc + [4]
            costs.append(abs(sum(mp.log(q[i, j]/q[j, i]) for i, j in zip(cycle, cycle[1:]))))
    assert abs(max(costs) - mp.mpf(affinity.mid)) < mp.mpf("1e-60")
    print("  Direct five-state check passed at 60 decimal places, including all simple-cycle costs.")


def check_origin():
    """Exercise both endpoints and the interior of the optimal partner arc."""
    b0 = mp.findroot(lambda b: mp.exp(b) * (1 - b) + 2 * b - 1, (1, 2))
    examples = [(-1, 0, b0), (-1, -mp.mpf("0.4"), mp.log(mp.mpf("2.5"))),
                (1, -1, mp.mpf("0.5")), (0, 1, b0)]
    for first, second, b in examples:
        q = mp.exp(-b)
        optimum = max((second - first) / (b * q * (1 - q)), -second / (b * q**2))
        trial = mp.mpf("1.2") * optimum
        d1, d2 = first + trial * b * q, second + trial * b * q**2
        u = (1 + d2 / d1) / 2
        last = mp.inf
        for scale in (20, 60, 120):
            epsilon = mp.exp(-scale)
            r, s = epsilon * first, epsilon * second
            weight = epsilon * d2 / u**2
            x = (r - weight * u) / (1 - weight)
            y = mp.sqrt(x*x - (s - weight * u*u) / (1 - weight))
            center = (x + q) / 2
            det = x * q + y*y
            large = center + mp.sqrt(center**2 - det)
            small = det / large
            slope = mp.log(large / small) / (large - small)
            fast = -mp.log(large) + slope * (large - x)
            slow = -mp.log(large) + slope * (large - q)
            skew = y * slope
            observed = mp.expm(mp.matrix([[-fast, -skew], [skew, -slow]]))
            for j, target in ((1, r), (2, s)):
                measured = (1 - weight) * (observed**j)[0, 0] + weight * u**j
                assert abs(measured - target) < epsilon * mp.mpf("1e-25")
            error = abs(skew / mp.sqrt(fast * slow * trial * epsilon * scale) - 1)
            assert error < last
            last = error
        assert last < mp.mpf("0.04")
    print(f"Origin: 12 exact matches checked. b0={float(b0):.10f}, "
          f"negative-axis coefficient={float(1/mp.sqrt(b0*(mp.exp(-b0)-mp.exp(-2*b0)))):.10f}.")


def check_parabolic_modes():
    """Check the finite weighted rings used for the unrestricted Markov ceiling."""
    b = mp.mpf("1.4")
    for half in (2, 3, 5, 8):
        n = 2 * half
        x = mp.matrix([i*(half-i) for i in range(half)] + [-i*(half-i) for i in range(half)])
        y = mp.matrix([1-mp.mpf(2)*i/half for i in range(half)] +
                      [-1+mp.mpf(2)*i/half for i in range(half)])
        laplacian, circulation = mp.matrix(n), mp.matrix(n)
        for i in range(n):
            laplacian[i, i] = 2
            laplacian[i, (i+1) % n] = laplacian[i, (i-1) % n] = -1
            circulation[i, (i+1) % n], circulation[i, (i-1) % n] = mp.pi/n, -mp.pi/n
        energy_x, energy_y = mp.fdot(x, laplacian*x), mp.fdot(y, laplacian*y)
        gamma = abs(mp.fdot(y, circulation*x)) / mp.sqrt(energy_x*energy_y)
        expected = mp.pi / (2*mp.sqrt(3)) * mp.sqrt(1 - mp.mpf(1)/half**2)
        assert abs(gamma - expected) < mp.mpf("1e-70")
        last = mp.inf
        for a in (100, 10000, 1000000):
            masses = [4/(half*b)] + [mp.mpf(2)/(a*i*(half-i)) for i in range(1, half)]
            masses *= 2
            assert mp.norm(laplacian*x - a*mp.diag(masses)*x) < mp.mpf("1e-70")
            inv = mp.diag([1/mp.sqrt(z) for z in masses])
            rates, modes = mp.eigsy(inv * laplacian * inv)
            slow = inv * modes[:, 1]
            gain = abs(mp.fdot(slow, circulation*x)) / mp.sqrt(energy_x * rates[1])
            error = abs(gain - gamma) + abs(rates[1] - b)
            # At four sites the slow profile and its rate are already exact.
            if half == 2:
                assert error < mp.mpf("1e-70")
            else:
                assert error < last / 90
            assert abs(rates[2] - a) < mp.mpf("1e-70")
            last = error
        assert last < mp.mpf("0.0001")
    print("Verified the fast profile, slow limit and circulation on 4, 6, 10 and 16 sites.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without Python optimization so every assertion is checked.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificates", type=Path, default=Path(__file__).with_name("certificates"))
    options = parser.parse_args()
    mp.dps, iv.dps = 85, 90
    check_positive_examples(options.certificates)
    check_five_state_example()
    check_origin()
    check_parabolic_modes()
