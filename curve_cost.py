"""Four-sample costs for a balanced binary observable, at most four states.

Supply the normalized correlations at h, 2h, 3h and 4h as decimals or fractions.
The exact case tests a damped cosine recurrence. With simultaneous absolute
errors we enclose the data in a box about that recurrence. A failed test is
inconclusive. See Sections 12-17 of paper/curve.tex.
"""

from argparse import ArgumentParser
from fractions import Fraction as F

from mpmath import iv


def _iv(x):
    return iv.mpf(x.numerator)/x.denominator


def _atanh(x):
    if not (x >= 0 and x < 1):
        raise ArithmeticError("The bias is outside the certified finite-cost range.")
    return iv.log((1+x)/(1-x))/2


def _decimal(n, digits):
    scale = 10**digits
    return f"{n//scale}.{n%scale:0{digits}d}"


def _display(value, digits, exact):
    if value is None:
        return None
    scale = 10**digits
    lo, hi = 0, scale
    for _ in range(512):
        if value < _iv(F(hi, scale)):
            break
        hi *= 2
    else:
        raise ArithmeticError("Could not enclose a finite cost.")
    while hi-lo > 1:
        mid = (lo+hi)//2
        if _iv(F(mid, scale)) < value:
            lo = mid
        else:
            hi = mid
    low = _decimal(lo, digits)
    if not exact:
        return low
    for end in (lo+1, lo+2):
        if value < _iv(F(end, scale)):
            return low, _decimal(end, digits)
    raise ArithmeticError("Insufficient precision for the requested interval.")


def _disk(x, y, radius, error):
    """Certified radius for the nonreal root in the upper half plane."""
    w = iv.sqrt(1+((1+x)/y)**2)
    delta = 8*error*w/y**2
    if not delta < y:
        return None
    for _ in range(5):
        candidate = 2*(1+radius+delta)**2*error*w/(y*(2*y-delta))
        if candidate < delta:
            delta = candidate
    if not (delta < x and radius+delta < 1 and -iv.log(radius-delta) < iv.pi):
        return None
    return delta


def _entropy(x, radius, beta, error, delta, mesh, shift):
    """Try one auxiliary spacing and discount. A positive return is a floor."""
    upper = radius+delta
    c = 2*(1+radius)**2*(1+upper)**2
    c0 = c/(x*(x-delta))**2
    n = mesh
    k = 1+_iv(F(1, n*2**shift))
    big = k**n
    cl = c*(1+big+big**2+big**3)/((big-1)*(big-upper)**4)
    remainder = error*(n*big*cl/k+(n-1)*c0/k)
    r = iv.exp(iv.log(radius)/n)
    u, v = r*iv.cos(beta/n), r*r*iv.cos(2*beta/n)
    edge = error*c0
    amin, amax = 1-u-edge, 1-u+edge
    gap = (u-edge)**2-v-edge
    if not (amin > 0 and u > edge and gap > 0):
        return None
    bias = iv.sqrt(gap)/amax
    if not (bias > 0 and bias < 1):
        return None
    vplus = (k-u)/((k-u)**2+(r*iv.sin(beta/n))**2)+remainder
    discount = (1/vplus-k+1-amax)/amax
    if not discount > 0:
        return None
    # Either choice is permissible if the smaller member is enclosed from below.
    d = min(discount.a, (bias**2).a)
    return n*amin*bias*(_atanh(bias)+_atanh(d/bias))


def _meshes(epsilon):
    # These choices affect strength only. No test relies on search convergence.
    scale = 1
    while epsilon*scale**3 < 1 and scale < 10**8:
        scale *= 2
    center = max(2, scale//40)
    for n in sorted({2, 3, *(max(2, center*i//4) for i in (1, 2, 3, 4, 5, 6, 8, 12))}):
        mid = n.bit_length()
        for shift in range(max(0, mid-1), mid+4):
            yield n, shift


def four_samples(r1, r2, r3, r4, *, error=0, mesh=None, shift=None, digits=10):
    """Return exact-data minimum intervals or one-sided bounds for valid joint errors."""
    x, r2, r3, r4, err = (F(str(t)) for t in (r1, r2, r3, r4, error))
    if err < 0 or not isinstance(digits, int) or not 1 <= digits <= 24:
        raise ValueError("Use nonnegative error and 1 to 24 decimal places.")
    if (mesh is None) != (shift is None):
        raise ValueError("Supply both mesh and shift or leave both unset.")
    if mesh is not None and not (isinstance(mesh, int) and 2 <= mesh <= 10**8
                                 and isinstance(shift, int) and 0 <= shift <= 256):
        raise ValueError("Choose an integer mesh in [2, 10^8] and shift in [0, 256].")
    gap = x*x-r2
    radius2 = x*x+gap
    if not (gap > 0 and radius2 < 1):
        raise ValueError("This cosine test requires r1^2 > r2 and 2 r1^2 - r2 < 1.")
    third = 2*x*r2-radius2*x
    fourth = 2*x*third-radius2*r2
    residual = max(abs(r3-third), abs(r4-fourth))
    if err == 0 and residual:
        raise ValueError("Exact samples do not obey the cosine recurrence. This test is inconclusive.")
    epsilon = err+residual
    previous = iv.dps
    try:
        iv.dps = 110
        x0, y, radius = _iv(x), iv.sqrt(_iv(gap)), iv.sqrt(_iv(radius2))
        alpha, beta = -iv.log(radius), iv.atan2(y, x0)
        if epsilon == 0:
            if beta >= alpha:
                raise ValueError("No finite-cost fit under the four-state cap.")
            if not beta < alpha:
                raise ArithmeticError("The sector threshold is unresolved.")
            return dict(mode="minimum", affinity=_display(8*_atanh(beta/alpha), digits, True),
                        entropy=_display(2*beta*_atanh(beta/alpha), digits, True))
        result = dict(mode="floor", effective_error=str(epsilon), affinity=None,
                      entropy=None, mesh=None, shift=None)
        if not x > 0 or not (beta < alpha and alpha < iv.pi):
            return result
        delta = _disk(x0, y, radius, _iv(epsilon))
        if delta is None:
            return result
        angle = beta-iv.atan2(delta, iv.sqrt(_iv(radius2)-delta**2))
        if angle > 0:
            price = 8*_atanh(angle/(-iv.log(radius-delta)))
            result["affinity"] = _display(price, digits, False)
        settings = [(mesh, shift)] if mesh is not None else _meshes(epsilon)
        best = None
        for n, j in settings:
            value = _entropy(x0, radius, beta, _iv(epsilon), delta, n, j)
            if value is not None and (best is None or value > best):
                best = value
                result.update(mesh=n, shift=j)
        result["entropy"] = _display(best, digits, False)
        return result
    finally:
        iv.dps = previous


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for i in range(1, 5):
        parser.add_argument(f"r{i}")
    parser.add_argument("--error", default="0")
    parser.add_argument("--digits", type=int, default=10)
    parser.add_argument("--mesh", type=int)
    parser.add_argument("--shift", type=int)
    try:
        row = four_samples(**vars(parser.parse_args()))
    except (ArithmeticError, ValueError) as exc:
        parser.error(str(exc))
    print("Balanced signs, at most four states, stationary continuous time, even states.")
    if row["mode"] == "floor":
        print("Simultaneous error radius about the fitted cosine:", row["effective_error"])
    for key, label in (("affinity", "Cycle affinity"), ("entropy", "Entropy per lag (k_B)")):
        if row["mode"] == "minimum":
            print(f"{label}: {row[key][0]} < minimum < {row[key][1]}")
        elif row[key] is None:
            print(f"{label}: inconclusive")
        else:
            print(f"{label}: at least {row[key]}")
    if row.get("mesh") is not None:
        print("Auxiliary mesh and shift:", row["mesh"], row["shift"])
