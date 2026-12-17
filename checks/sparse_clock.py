"""Sparse random clocks for the two autocorrelation experiment.

All speed multipliers have mean one. The rational recursion specifies exact
nodes in units of a = 1/(4 log(4/3)) and weights affine in log(4/3).
Decimal output is only a display approximation.
"""
from argparse import ArgumentParser
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import lru_cache

# (starting anchor, other children) at depth zero. One child continues.
ACTIONS = ((0, (1, 6)), (1, (5, 5)), (2, (5, 7)), (2, (6, 6)),
           (3, (0, 0, 0)), (4, (1, 1, 1)), (5, (1, 1, 4)),
           (5, (2, 2, 2)), (6, (0, 4, 4)), (6, (2, 2, 4)), (7, (1, 5, 5)))
B = F(2, 7)


def split(t):
    """Return the continuing coordinate and the closest anchor children."""
    z = (21+t)*F(7, 2)
    n = 3 if z < 84 else 4
    u = z-21*n
    j = u//n
    k = int(u-n*j)
    return j+u % 1, (j,)*(n-1-k)+(j+1,)*k


@lru_cache(maxsize=32)
def column(j, depth):
    """Anchor balance contributions and four moments of one geometric branch."""
    balance = [F(0)]*7
    moments = [F(0)]*4
    t, weight = F(j), F(1)
    for i in range(depth):
        x = (21+t)/21
        for k in range(4):
            moments[k] += weight*x**k
        t, children = split(t)
        weight *= B
        if i:
            for child in children:
                if child < 7:
                    balance[child] -= weight
    return tuple(balance+[u*(1-B)/(1-weight) for u in moments])


def system(depth):
    cols = []
    for j, children in ACTIONS:
        v = list(column(j, depth))
        if j < 7:
            v[j] += 1
        for child in children:
            if child < 7:
                v[child] -= B
        cols.append(v)
    return list(zip(*cols))


def inverse(matrix):
    n = len(matrix)
    a = [list(row)+[F(i == j) for j in range(n)] for i, row in enumerate(matrix)]
    for i in range(n):
        k = max(range(i, n), key=lambda j: abs(a[j][i]))
        if not a[k][i]:
            raise ArithmeticError("Singular branch system")
        a[i], a[k] = a[k], a[i]
        a[i] = [x/a[i][i] for x in a[i]]
        for j in range(n):
            if j != i and a[j][i]:
                v = a[j][i]
                a[j] = [x-v*y for x, y in zip(a[j], a[i])]
    return [row[n:] for row in a]


def coefficients(depth):
    """Each mass is u+v*log(4/3). The depth-independent proof covers depth >=32."""
    if type(depth) is not int or depth < 32:
        raise ValueError("Use an integer depth of at least 32")
    return [(v[7]+F(4, 3)*v[9]+F(14, 9)*v[10], 4*v[8])
            for v in inverse(system(depth))]


def rational_law(depth):
    """Map a rational speed in units of a to its two weight coefficients."""
    starts = [[F(0), F(0)] for _ in range(8)]
    for (j, _), (u, v) in zip(ACTIONS, coefficients(depth)):
        starts[j][0] += u
        starts[j][1] += v
    out = {}
    for j, (u, v) in enumerate(starts):
        t, weight = F(j), (1-B)/(1-B**depth)
        for _ in range(depth):
            x = (21+t)/21
            p, q = out.get(x, (F(0), F(0)))
            out[x] = p+u*weight, q+v*weight
            t, _ = split(t)
            weight *= B
    return dict(sorted(out.items()))


def tick_law(depth, ticks):
    """Exact probabilities u+v*log(4/3) at tick index j (0 through ticks)."""
    if type(ticks) is not int or ticks < 1:
        raise ValueError("Use a positive integer tick count")
    law = {}
    for x, (u, v) in rational_law(depth).items():
        y = 3*ticks*(x-1)
        i = y//1
        right = y-i
        for j, fraction in ((i, 1-right), (i+1, right)):
            if fraction:
                p, q = law.get(j, (F(0), F(0)))
                law[j] = p+u*fraction, q+v*fraction
    return dict(sorted(law.items()))


def four_law(mixing="0.5", digits=40):
    """Return decimal (speed, mass) pairs for r = 2 + sqrt(3)."""
    with localcontext() as ctx:
        ctx.prec = digits+18
        t = Decimal(str(mixing))
        if not Decimal("0.21") <= t <= 1:
            raise ValueError("Use a mixture from 0.21 to 1 for this band")
        s = Decimal(3).sqrt()
        x = [1, 2*s/3, (7-2*s)/3, (2+s)/3]
        p = [2-s, 2-s+t*(9-5*s)/2, t*(7*s/2-6), (2*s-3)*(1-t/2)]
        mean = sum(a*b for a, b in zip(x, p))
        ctx.prec = digits
        return [(a/mean, +b) for a, b in zip(x, p)]


def branch_law(depth, digits=40):
    """Display the 7/2 clock. Use rational_law for an exact description."""
    def dec(v):
        return Decimal(v.numerator)/v.denominator

    with localcontext() as ctx:
        ctx.prec = digits+20
        w = (Decimal(4)/3).ln()
        entries = [(dec(x)/(4*w), dec(u)+dec(v)*w)
                   for x, (u, v) in rational_law(depth).items()]
        ctx.prec = digits
        return [(+x, +p) for x, p in entries]


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--depth", type=int, help="Use the 7/2 design at this depth")
    parser.add_argument("--mix", default=None, help="Four-speed mixture fraction")
    parser.add_argument("--exact", action="store_true", help="Print rational coefficients for 7/2")
    parser.add_argument("--ticks", type=int, help="Round the 7/2 rule to this many tick intervals")
    parser.add_argument("--digits", type=int, default=40)
    parser.add_argument("--all", action="store_true", help="Print every node")
    args = parser.parse_args()
    if args.digits < 10:
        parser.error("Use at least 10 display digits")
    if args.depth is not None and args.depth < 32:
        parser.error("Use depth >= 32")
    if args.mix is not None and args.depth is not None:
        parser.error("--mix belongs to the four-speed law")
    if args.ticks is not None or args.exact:
        if args.depth is None or (args.ticks is not None and args.ticks <= 0):
            parser.error("Use --depth and a positive tick count when specifying --ticks")
        table = (tick_law(args.depth, args.ticks) if args.ticks is not None
                 else rational_law(args.depth))
        print("tick_index,u,v" if args.ticks else "relative_speed,u,v")
        for key, (u, v) in table.items():
            print(f"{key},{u},{v}")
        raise SystemExit
    data = (four_law(args.mix or "0.5", args.digits) if args.depth is None
            else branch_law(args.depth, args.digits))
    print("Distinct exact positions", len(data))
    if len(set(x for x, _ in data)) < len(data):
        print("Some positions agree at display precision. Use --exact for the full law.")
    print("Speed, probability")
    if len(data) <= 8 or args.all:
        for x, p in data:
            print(f"{x}, {p}")
    else:
        for x, p in data[:3]+data[-3:]:
            print(f"{x}, {p}")
        print("Only the first and last three are shown. Use --all for the full list.")
