"""Interval certificates for the full response on the smooth weighted cycles."""

from mpmath import iv, mp


def weighted_powers(a, b, degree):
    """Enclose <y^j/sqrt(D)> for y=sin²(theta), D=a(1-y)+by."""
    high, low = (a, b) if a > b else (b, a)
    ratio = 1 - low / high
    assert 0 <= ratio < 1
    average_y = iv.mpf(1)
    result = []
    for j in range(degree + 1):
        # Expand about the larger endpoint. Each term is nonnegative.
        # The mixed cosine/sine integrals are beta moments.
        term = average_y
        total = iv.mpf(0)
        for n in range(5000):
            total += term
            numerator = 2 * (n + j) + 1 if a > b else 2 * n + 1
            term *= ratio * (2 * n + 1) * numerator / (4 * (n + 1) * (n + j + 1))
            if term < iv.mpf("1e-62"):
                break
        tail = term / (1 - ratio)
        assert tail < iv.mpf("1e-57")
        result.append((total + iv.mpf([0, 1]) * tail) / iv.sqrt(high))
        average_y *= iv.mpf(2 * j + 1) / (2 * j + 2)
    return result


def next_polynomial(coefs, a, b):
    """Apply the transformed generator to a polynomial in y, in ascending order."""
    q = [iv.mpf(0)] * (len(coefs) + 1)
    for j, term in enumerate(coefs):
        q[j] += (2 * j + 1) * a * term
        q[j + 1] += (2 * j + 4) * (b - a) * term
    result = [(2 * j + 1) * term for j, term in enumerate(q)]
    for j in range(1, len(q)):
        result[j - 1] -= 2 * j * q[j]
    return result


def residual_moments(a, b, degree):
    powers = weighted_powers(a, b, degree + 3)
    delta = b - a
    rate = 1 / (a * powers[0] + delta * powers[1])
    mass_x = powers[1] / a
    mass_y = (powers[0] - powers[1]) / b
    partner_weight = rate**2 / (4 * mass_x * mass_y)
    integrals = [
        a**2 * powers[j + 1] + 2 * a * delta * powers[j + 2] + delta**2 * powers[j + 3]
        for j in range(degree + 1)
    ]
    poly = [iv.mpf(1)]
    moments = []
    for k in range(degree + 1):
        total = sum(x * y for x, y in zip(poly, integrals))
        moments.append(rate**2 * total / mass_x - partner_weight * b**k)
        assert moments[-1] > 0
        poly = next_polynomial(poly, a, b)
    return partner_weight, moments


def trial_nodes(moments, count):
    """Choose good trial nodes. The final certificate only requires distinct positive nodes."""
    with mp.workdps(60):
        centers = [mp.mpf(z.mid) for z in moments]
        gram = mp.matrix(count, count)
        shifted = mp.matrix(count, count)
        for row in range(count):
            for col in range(count):
                gram[row, col] = centers[row + col]
                shifted[row, col] = centers[row + col + 1]
        inv = mp.cholesky(gram) ** -1
        values = mp.eigsy(inv * shifted * inv.T, eigvals_only=True)
        nodes = [iv.mpf(mp.nstr(z, 22)) for z in values]
    assert nodes[0] > 0 and all(x < y for x, y in zip(nodes, nodes[1:]))
    return nodes


def phi(a, x):
    """Squared divided difference and its derivative."""
    v = (iv.exp(-a) - iv.exp(-x)) / (x - a)
    return v**2, 2 * v * (iv.exp(-x) - v) / (x - a)


def hermite_integral(a, moments, count, upper):
    """Integrate a sign-certified polynomial via Lagrange cardinal functions."""
    at_zero = phi(a, iv.mpf(0))[0]
    total = at_zero * moments[0] if upper else iv.mpf(0)
    data = moments[1:] if upper else moments
    nodes = trial_nodes(data, count)
    for i, x in enumerate(nodes):
        # Form the square of the i-th Lagrange polynomial.
        square = [iv.mpf(1)]
        slope = iv.mpf(0)
        for j, y in enumerate(nodes):
            if i == j:
                continue
            slope += 1 / (x - y)
            for _ in range(2):
                product = [iv.mpf(0)] * (len(square) + 1)
                for k, coefficient in enumerate(square):
                    product[k] -= y * coefficient / (x - y)
                    product[k + 1] += coefficient / (x - y)
                square = product
        weight = sum(c * data[k] for k, c in enumerate(square))
        first = sum(c * (data[k + 1] - x * data[k]) for k, c in enumerate(square))
        value, deriv = phi(a, x)
        if upper:
            value = (value - at_zero) / x
            deriv = (deriv - value) / x
        total += value * (weight - 2 * slope * first) + deriv * first
    return total


def smooth_cost_interval(a, b, count=6):
    """Bound 2 pi / gain for the full smooth-ring limit at the chosen a,b."""
    partner, moments = residual_moments(a, b, 2 * count)
    base = partner * phi(a, b)[0]
    low = hermite_integral(a, moments, count, upper=False)
    high = hermite_integral(a, moments, count, upper=True)
    assert 0 < low < high
    return 2 * iv.pi / iv.sqrt(base + high), 2 * iv.pi / iv.sqrt(base + low)
