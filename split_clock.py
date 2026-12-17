"""Exact five- and six-state replacements for a balanced damped cosine.

Use --k for a certified five-state search. The two built-in rational examples
in Section 2 of paper/hierarchy.tex are printed by default. All times use a
unit exponential decay rate. Multiply the entire generator by a to get
exp(-a t) cos(a k t). A failure to find an improvement is inconclusive.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import permutations

import mpmath as mp
from mpmath import iv


def network(k, w, b, r, sides=1):
    """Return row generator, masses, signs and the companion observable.

    Pass Fractions for exact rational arithmetic, or mpf at working precision.
    Order is U+, V+, U-, V-, X+, then X- if present.
    """
    if sides not in (1, 2) or not (0 < k < b < 1 and -b < w < b and r > 0):
        raise ValueError("Inadmissible split parameters.")
    d = k*(1-b*b)/((b+w)*(1-k*b+2*r))
    zero, quarter = 0*k, (1+0*k)/4
    e = d/sides
    n = 4+sides
    mu = []
    for i in (0, 1):
        mass = e if i < sides else zero
        mu.extend([quarter-mass*(1+w/b)/2, quarter-mass*(1-w/b)/2])
    mu.extend([e]*sides)
    if min(mu) <= 0:
        raise ValueError("Nonpositive mass.")
    f = [1, 1, -1, -1, 1, -1][:n]
    g = [b, -b, -b, b, w, -w][:n]
    Q = [[zero]*n for i in range(n)]
    c = (1-k*w)/2
    for i in (0, 1):
        u, v, x = 2*i, 2*i+1, 4+i
        y = zero
        if 1-i < sides:
            y = Q[u][5-i] = e*r/mu[u]
        Q[u][3-2*i] = (1-k*b)/2-y
        Q[v][2-2*i] = (1+k*b)/2
        numerator = k+b-y*(b+w)
        if i < sides:
            Q[x][2-2*i] = c
            Q[u][x] = numerator/(b-w)
            Q[v][x] = (b-k)/(b+w)
            rate = (mu[u]*Q[u][x]+mu[v]*Q[v][x])/e+r
            Q[x][u] = ((b+w)*rate-w-k)/(2*b)
            Q[x][v] = rate-c-Q[x][u]
        else:
            Q[u][v], Q[v][u] = numerator/(2*b), (b-k)/(2*b)
    if sum(q > 0 for row in Q for q in row) != 8+4*sides:
        raise ValueError("A specified rate is nonpositive.")
    for i, row in enumerate(Q):
        row[i] = -sum(row)
    return Q, mu, f, g


def exact_check(net, k):
    """Verify stationarity and the invariant two-dimensional action by identities."""
    Q, mu, f, g = net
    if not all(isinstance(x, F) for row in Q for x in row):
        raise TypeError("The identity check requires rational entries.")
    n = len(Q)
    if sum(mu) != 1 or min(mu) <= 0:
        raise ArithmeticError("Invalid stationary distribution.")
    if sum(p*z for p, z in zip(mu, f)) or sum(p*x*y for p, x, y in zip(mu, f, g)):
        raise ArithmeticError("Incorrect mean or projection.")
    for i in range(n):
        if sum(Q[i]) or sum(mu[j]*Q[j][i] for j in range(n)):
            raise ArithmeticError("Balance check failed.")
        if sum(x*y for x, y in zip(Q[i], f)) != -f[i]+k*g[i]:
            raise ArithmeticError("First action mismatch.")
        if sum(x*y for x, y in zip(Q[i], g)) != -k*f[i]-g[i]:
            raise ArithmeticError("Second action mismatch.")


def _iv(q):
    return iv.mpf(q.numerator)/q.denominator


def _entropy(net, log):
    Q, mu = net[:2]
    value = 0
    for i in range(len(Q)):
        for j in range(i):
            x, y = mu[i]*Q[i][j], mu[j]*Q[j][i]
            if x != y:
                value += (x-y)*log(x/y)
    return value


def enclosed(net, k, precision=90):
    """Rational arithmetic for fluxes, outward intervals for logarithms."""
    exact_check(net, k)
    previous = iv.dps
    try:
        iv.dps = precision
        Q, mu = net[:2]
        entropy = iv.mpf(0)
        for i in range(len(Q)):
            for j in range(i):
                x, y = mu[i]*Q[i][j], mu[j]*Q[j][i]
                if x != y:
                    entropy += _iv(x-y)*iv.log(_iv(x/y))
        square = _iv(k)*iv.log(_iv((1+k)/(1-k)))
        return entropy, square, square-entropy
    finally:
        iv.dps = previous


def affinity(net):
    """For rational rates, maximize the cycle product exactly before the log."""
    Q = net[0]
    best = F(1)
    for size in range(3, len(Q)+1):
        for nodes in permutations(range(len(Q)), size):
            if nodes[0] != min(nodes):
                continue
            product = F(1)
            for i, j in zip(nodes, nodes[1:]+nodes[:1]):
                if not Q[i][j]:
                    break
                product *= Q[i][j]/Q[j][i]
            else:
                best = max(best, product)
    return iv.log(_iv(best))


def example(sides):
    k, w, r = F(99, 100), -F(2, 3), F(1, 200)
    return (k, w, F(1)-F(sides, 2000), r, sides)


def boundary_trial(power, sides):
    """Evaluate the explicit approach to k=1-10**(-power) at extra precision."""
    if not isinstance(power, int) or not 2 <= power <= 2000:
        raise ValueError("Use an integer power from 2 to 2000.")
    with mp.workdps(power+65):
        delta = mp.mpf(10)**(-power)
        k = 1-delta
        L = -mp.log(delta)
        v, r = 1/L, delta/4
        w, d = v-1, sides*(1-v)/4
        c = (1-k*w)/2
        disc = (d*(c+r))**2+(1-d)*k*(k*(1-d*w*w)-2*d*w*(c+r))
        b = (mp.sqrt(disc)-d*(c+r))/((1-d)*k)
        net = network(k, w, b, r, sides)
        return _entropy(net, mp.log), 2*k*mp.atanh(k), L, net


def find_five(k):
    """Find exact rates with a strict interval gain. This is not an optimizer."""
    k = F(str(k))
    if not F('.52367819') < k < 1:
        raise ValueError("The constructive search covers only frequencies above .52367819 and below 1.")
    with mp.workdps(85):
        x = mp.mpf(k.numerator)/k.denominator
        if x >= 1:
            raise ArithmeticError("Frequency too close to one at working precision.")
        t = ((1-x)**2*mp.atanh(x)-x*(1-x))/2
        slope = F(mp.nstr(t, 55))
    best, best_gain = None, 0
    for j in range(1, 46):
        v = F(1, 2**j)
        w = v-1
        r = (1-k)/2+slope*v
        if r <= 0:
            continue
        for shift in range(3, 2*j+22, 2):
            # Approach the e=0 limit along the derivative's improving direction.
            b = 1-v*(1-k+2*r)/(2*k*2**shift)
            params = (k, w, b, r, 1)
            try:
                net = network(*params)
            except ValueError:
                continue
            gain = enclosed(net, k, 160)[2]
            if gain > 0:
                if gain > best_gain:
                    best, best_gain = params, gain
                break
        if best is not None and j >= 6:
            break
    if best is None:
        raise ArithmeticError("No strict improvement certified by this search.")
    return best


def report(params, rates):
    k, w, b, r, sides = params
    net = network(*params)
    entropy, base, gain = enclosed(net, k, 160)
    if not gain > 0:
        raise ArithmeticError("No strict gain.")
    print(f"{4+sides} states, k={k}. Strict gain verified. Display values are rounded.")
    print("Four-state minimum:", mp.nstr(mp.mpf(base.mid), 14))
    print("Trial entropy:", mp.nstr(mp.mpf(entropy.mid), 14))
    print("Saving:", mp.nstr(mp.mpf(gain.mid), 12))
    print("Trial maximum cycle affinity:", mp.nstr(mp.mpf(affinity(net).mid), 12))
    if rates:
        print(f"Exact construction w={w}, b={b}, r={r}")
        print("Stationary probabilities:", *(str(x) for x in net[1]))
        print("Signs:", *net[2])
        print("Row generator:")
        for row in net[0]:
            print(*(str(x) for x in row))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--k")
    group.add_argument("--power", type=int)
    parser.add_argument("--rates", action="store_true")
    args = parser.parse_args()
    try:
        if args.k is not None:
            report(find_five(args.k), args.rates)
        elif args.power is not None:
            if args.rates:
                parser.error("Use --rates only with rational examples.")
            for sides in (1, 2):
                cost, base, L, _ = boundary_trial(args.power, sides)
                print(f"{4+sides} states: trial/L {float(cost/L):.10f}, square/L {float(base/L):.10f}")
        else:
            for sides in (1, 2):
                report(example(sides), args.rates)
    except (ArithmeticError, ValueError) as err:
        parser.error(str(err))
