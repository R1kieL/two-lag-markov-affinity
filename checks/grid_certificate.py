"""Certified six-state generator for a completely invisible damped sine.

Run with Python 3.12 and mpmath 1.3.0. Newton iteration proposes a center.
The proof uses an interval contraction for 1-10**(-90) <= k <= 1. Printed
decimal rates are for orientation only. The defining root is exact.
"""
from argparse import ArgumentParser
from itertools import combinations

from mpmath import iv, mp

N = 22
F = (1, 1, -1, -1, 1, 1)
G = (1, -1, -1, 1, 1, 1)
D = tuple(x*y for x, y in zip(F, G))
COPIES = (0, 4, 5)
GROUPS = (COPIES, (1,), (2,), (3,))
B3 = ((-9, 3, 6), (7, -8, 1), (2, 5, -7))
R = range(6)


def dot(x, y):
    return sum(i*j for i, j in zip(x, y, strict=True))


def product(x, y):
    return [[dot(row, col) for col in zip(*y)] for row in x]


def trace(x):
    return sum(x[i][i] for i in R)


class Endpoint:
    """Polynomial system for fixed b, a, and sine strength u."""
    def __init__(self, num, b, u, k=1):
        self.num, self.b, self.u = num, b, u
        self.a = a = 1+4*b+b*b
        self.alpha = [num.mpf(x)/6 for x in (3, 2, 1)]
        self.q = (2/((a-2)**2+b*b)-1/((a-1)**2+b*b))/4
        self.internal = [[num.mpf(B3[i][j])/3 for j in range(3)] for i in range(3)]
        self.lap = [[num.mpf(1)/3-(i == j) for j in range(3)] for i in range(3)]
        # pi = alpha (I-S)^(-1), evaluated using the two internal modes.
        self.pi = []
        for j in range(3):
            skew = sum(self.alpha[i]*(self.internal[i][j]-4*self.lap[i][j])
                       for i in range(3))
            self.pi.append(num.mpf(1)/3+((self.alpha[j]-num.mpf(1)/3)*a+b*skew)/(a*a+b*b))
        self.traces = [-2-2*a, 2*(1-k*k+a*a-b*b), 2*(3*k*k-1)-2*a**3+6*a*b*b,
                       2*(1-6*k*k+k**4)+2*(a**4-6*a*a*b*b+b**4)]
        self.moments = [-1-u, 1-k*k+2*a*u, 3*k*k-1-u*(3*a*a-b*b)]

    def initial(self):
        z = self.num.mpf(0)
        mass = [self.pi[0]/4]+[self.num.mpf(1)/4]*3+[x/4 for x in self.pi[1:]]
        return [z]*9+mass+list(D)+[self.num.mpf(2)]

    def generator(self, x):
        p, m, r2, s1, s3, w0, w4, db, dl = x[:9]
        w = [w0, w4, -(self.pi[0]*w0+self.pi[1]*w4)/self.pi[2]]
        fixed = self.u*self.q
        forward = [1+p, 1+p, 1+m, 1+m]
        reverse = [fixed, fixed, r2, fixed]
        skip = [fixed, s1, fixed, s3]
        q = [[self.num.mpf(0)]*6 for _ in R]
        for j, row in enumerate(GROUPS):
            for i, v in enumerate(row):
                for step, rate in [(1, forward[j]+(w[i] if j == 0 else 0)),
                                   (-1, reverse[j]), (2, skip[j])]:
                    dest = (j+step) % 4
                    for n, y in enumerate(GROUPS[dest]):
                        q[v][y] = rate*(self.alpha[n] if dest == 0 else 1)
                    q[v][v] -= rate
        for i, v in enumerate(COPIES):
            for j, y in enumerate(COPIES):
                q[v][y] += ((self.b+db)*self.internal[i][j]
                            + (self.b**2+dl)*self.lap[i][j])
        return q

    def equations(self, x):
        q = self.generator(x)
        mu, d, eta = x[9:15], x[15:21], x[21]
        mf = [m*f for m, f in zip(mu, F)]
        out = [sum(mu)-1, sum(mf), d[1]+1, dot(mf, d)]
        out += [dot(mu, col) for col in list(zip(*q))[:5]]
        out += [dot(q[i], d)+eta*d[i] for i in R]
        # Zero and -eta are already present. Four traces specify the rest.
        q2 = product(q, q)
        powers = (q, q2, product(q2, q), product(q2, q2))
        out += [trace(v)-(-eta)**i-self.traces[i-1] for i, v in enumerate(powers, 1)]
        out += [dot(mf, [dot(row, F) for row in v])-m
                for v, m in zip(powers[:3], self.moments)]
        assert len(out) == N
        return self.num.matrix(out)

    def jacobian(self, x):
        # This centered stencil differentiates degree <=4 polynomials exactly.
        # A unit step avoids subtraction at subnormal distances.
        j = self.num.matrix(N)
        for i in range(N):
            def shifted(step):
                y = list(x)
                y[i] += step
                return self.equations(y)
            j[:, i] = (8*(shifted(1)-shifted(-1))-(shifted(2)-shifted(-2)))/12
        return j


def newton(model):
    x = mp.matrix(model.initial())
    for _ in range(15):
        dx = mp.lu_solve(model.jacobian(x), -model.equations(x))
        x += dx
        if max(abs(t) for t in dx) < mp.mpf('1e-115'):
            return x
    raise ArithmeticError("Newton did not converge")


def entropy(model, x):
    q, mu = model.generator(x), x[9:15]
    pairs = [(mu[i]*q[i][j], mu[j]*q[j][i]) for i, j in combinations(R, 2)]
    return sum((p-r)*model.num.log(p/r) for p, r in pairs)

def sup_norm(m):
    return max(sum(abs(m[i, j]) for j in range(m.cols)).b for i in range(m.rows))


def certify(show=False):
    mp.dps = 165
    iv.dps = 155
    model = Endpoint(mp, 100*mp.pi, mp.mpf('1e-21'))
    x = newton(model)
    center = iv.matrix([iv.mpf(mp.nstr(t, 148)) for t in x])
    approx = model.jacobian(x)**-1
    inverse = iv.matrix([[iv.mpf(mp.nstr(approx[i, j], 145)) for j in range(N)] for i in range(N)])
    k = 1-iv.mpf([0, 1])*iv.mpf('1e-90')
    data = Endpoint(iv, 100*iv.pi, iv.mpf('1e-21'), k)
    radius = iv.mpf('1e-55')
    box = [t+radius*iv.mpf([-1, 1]) for t in center]
    error = sup_norm(inverse*data.equations(center))
    bound = sup_norm(iv.eye(N)-inverse*data.jacobian(box))
    print("Center correction <=", float(error), "derivative norm <=", float(bound))
    if not (bound < iv.mpf('1e-38') and error < iv.mpf('1e-81')):
        raise ArithmeticError("Contraction not certified")
    q = data.generator(box)
    smallest = min(q[i][j].a for i in R for j in R if i != j)
    rate = entropy(data, box)
    print("Smallest rate >=", float(smallest), "entropy", float(rate.mid))
    print("a", float(data.a.mid), "frequency", float(data.b.mid))
    if not (smallest > iv.mpf('4e-33') and all(t > 0 for t in box[9:15])
            and 1 < box[21] < 3 and iv.mpf('68.02503') < rate < iv.mpf('68.02504')):
        raise ArithmeticError("Rate or positivity check failed")
    offset = iv.sqrt(2)/100
    gap = data.u/data.b*iv.exp(-data.a*offset)*abs(iv.sin(data.b*offset))
    print("Offset discrepancy log10", float(iv.log10(gap).mid))
    if not iv.mpf('1e-638') < gap < iv.mpf('1e-637'):
        raise ArithmeticError("Offset check failed")
    ray = data.u/data.b*iv.exp(-data.a/100)
    if not ray < iv.mpf('1e-457'):
        raise ArithmeticError("Uniform error beyond .01 failed")
    k0 = 1-iv.mpf('1e-100')
    floor = k0*iv.log((1+k0)/(1-k0))/2 + k0*iv.log((2+k0)/(2-k0))
    print("Exact seven-lag lower bound at delta=1e-100", float(floor.mid))
    if not floor > iv.mpf('116.57'):
        raise ArithmeticError("Entropy lower bound failed")
    if show:
        for row in model.generator(x):
            print(" ".join(mp.nstr(t, 50) for t in row))
        print("mu at k=1", [mp.nstr(t, 55) for t in x[9:15]])
    return data, box


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--rates", action="store_true", help="Print approximate rates and masses")
    certify(parser.parse_args().rates)
