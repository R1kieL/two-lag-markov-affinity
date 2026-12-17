"""Interval existence checks at four finite scales for resolution.tex.

High precision fitting proposes a center only. A sup-norm interval contraction
proves the existence of an exact generator near each center. The equations
use the physical masses and derivative moments of the full split chain.
"""
from itertools import combinations
from math import factorial

from mpmath import mp, iv

from resolution_fit import Lift, matrix_base, edges


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


class System:
    def __init__(self, lib, n, p):
        self.lib, self.n = lib, n
        self.t = t = lib.mpf(10)**(-p)
        self.fast_index, self.split, self.dest = (3, 0, 1) if n == 7 else (2, 3, 0)
        self.b, _, self.f, self.d = matrix_base(n, 1/lib.log(1/t), lib)
        self.signs = list(self.f)+[self.f[self.split]]
        self.jumps, self.group = edges(n)

    def generator(self, x):
        """Direct physical rates from the forward and backward copy biases."""
        n, a, t = self.n, self.split, self.t
        gamma = t/100
        b = [[self.b[i, j] for j in range(n-1)] for i in range(n-1)]
        for k, (i, j) in enumerate(self.jumps):
            b[i][j] += gamma*x[k]
        for i, j in self.group:
            change = x[6] if n == 7 else 1+9*((i, j) == (3, 1))
            b[i][j] += gamma*change
        z = -1 if n == 7 else x[5]
        if n == 6:
            b[2][3] += gamma*z
        bias = gamma*2*z/t
        q = [[self.lib.mpf(0)]*n for _ in range(n)]
        for i in range(n-1):
            for j in range(n-1):
                if i == j:
                    continue
                val = b[i][j]
                if i == a:
                    q[i][j] = val+(bias if j == self.dest else 0)
                    q[-1][j] = val-(bias if j == self.dest else 0)
                elif j == a:
                    extra = self.lib.mpf("0.5") if i == self.fast_index else 0
                    q[i][j] = (val+extra)/2
                    q[i][-1] = (val-extra)/2
                else:
                    q[i][j] = val
        switch = 1/t-sum(b[a][j] for j in range(n-1) if j != a)
        q[a][-1], q[-1][a] = (switch-bias)/2, (switch+bias)/2
        for j in range(n):
            q[j][j] = -sum(q[j])
        return q

    def equations(self, variables):
        x = list(variables)
        n, t, f = self.n, self.t, self.signs
        q = [[self.t*rate for rate in row] for row in self.generator(x)]
        mu, lam, scaled = x[n:2*n], x[2*n], x[2*n+1]
        amp = t**3*scaled
        mf = [p*sign for p, sign in zip(mu, f)]
        eq = [sum(mu)-1, sum(mf)]+[dot(mu, c) for c in list(zip(*q))[:-1]]
        if n == 6:
            v, eta = x[2*n+2:-1], x[-1]
            eq += [v[1]-1, dot(mf, v)]
            eq += [dot(row, v)-t*eta*vi for row, vi in zip(q, v)]
        w = f
        for j in range(1, 7 if n == 6 else 9):
            w = [dot(row, w) for row in q]
            cosine = (1, -1, 0, 2, -4, 4, 0, -8, 16)[j]*t**j
            eq.append(dot(mf, w)-(1-amp)*cosine-amp*lam**j)
        assert len(eq) == len(x)
        return self.lib.matrix(eq)

    def jacobian(self, x):
        # Centered 10-shift interpolation is exact through polynomial degree 10.
        size = len(x)
        J = self.lib.matrix(size)
        for i in range(size):
            col = self.lib.matrix(size, 1)
            for k in range(1, 6):
                plus, minus = list(x), list(x)
                plus[i] += k
                minus[i] -= k
                weight = (-1)**(k+1)*factorial(5)**2
                div = k*factorial(5-k)*factorial(5+k)
                col += (self.equations(plus)-self.equations(minus))*weight/div
            J[:, i] = col
        return J


def estimate(n, p):
    t = mp.mpf(10)**(-p)
    model = Lift(n, t)
    data = model.solve()
    _, mu, _, lam, amp = model.physical(data)
    values = list(data[:n])+list(mu)+[lam*t, amp/t**3]
    if n == 6:
        d, w, _ = model.macro(data)
        root = -2+model.gam*data[6]
        mat = d+t/(1+t*root)*model.c*w.T-root*model.eye+model.d*model.eye[1, :]
        v = mp.lu_solve(mat, model.d)
        delta = t*dot(w, v)/(1+t*root)
        out = list(v)+[v[model.x]-delta]
        out[model.x] += delta
        values += out+[root]
    return values


def norm_upper(m):
    return max(sum(abs(m[i, j]) for j in range(m.cols)).b for i in range(m.rows))


def certify(n, p):
    mp.dps, iv.dps = 14*p+110, 14*p+95
    model = System(mp, n, p)
    x = estimate(n, p)
    j = model.jacobian(x)
    x = list(mp.matrix(x)-mp.lu_solve(j, model.equations(x)))
    inv = model.jacobian(x)**-1

    def enclose(t):
        return iv.mpf(mp.nstr(t, 14*p+85))

    Y = iv.matrix([[enclose(v) for v in row] for row in inv.tolist()])
    center = [enclose(v) for v in x]
    radius = iv.mpf(10)**(-7*p-45)
    box = [v+radius*iv.mpf([-1, 1]) for v in center]
    problem = System(iv, n, p)
    error = norm_upper(Y*problem.equations(center))
    bound = norm_upper(iv.eye(len(x))-Y*problem.jacobian(box))
    print(f"{n} states, p={p}, correction {mp.nstr(mp.mpf(error), 4)}, Lipschitz bound {mp.nstr(mp.mpf(bound), 4)}")
    if not (bound < iv.mpf('1e-32') and error < radius*iv.mpf('1e-18')):
        raise ArithmeticError("Interval contraction failed")
    q = problem.generator(box)
    mu = box[n:2*n]
    if not (min(mu) > 0 and box[2*n] < iv.mpf("-.9") and 0 < box[2*n+1] < iv.mpf(".5")):
        raise ArithmeticError("Invalid signs, masses or fast mode")
    if n == 6 and not (-3 < box[-1] < -1):
        raise ArithmeticError("Invalid real mode")
    cost = iv.mpf(0)
    seen = {0}
    for _ in range(n):
        seen |= {j for i in seen for j in range(n) if q[i][j] > 0}
    if len(seen) != n:
        raise ArithmeticError("Irreducibility not proved")
    for i, j in combinations(range(n), 2):
        a, b = mu[i]*q[i][j], mu[j]*q[j][i]
        if a == 0 and b == 0:
            continue
        if not (a > 0 and b > 0):
            raise ArithmeticError("Uncertain edge pair")
        cost += (a-b)*iv.log(a/b)
    print("Entropy", iv.nstr(cost, 14), "absolute error <=", iv.nstr(2*box[2*n+1]*problem.t**3, 10))
    rows = {(6, 6): ("15.226486", ".16013393"), (7, 6): ("12.448239", ".00450001"),
            (6, 12): ("26.116607", ".15467904"), (7, 12): ("19.355996", ".00450000"),
            (6, 24): ("47.366699", ".15225269"), (7, 24): ("33.171507", ".00450000"),
            (6, 48): ("89.338031", ".15110571"), (7, 48): ("60.802528", ".00450000")}
    rate, coeff = rows[n, p]
    if not (abs(cost-iv.mpf(rate)) < iv.mpf("5e-7")
            and abs(box[2*n+1]-iv.mpf(coeff)) < iv.mpf("5e-9")):
        raise ArithmeticError("Table rounding failed")
    return cost, box[2*n+1]


if __name__ == "__main__":
    for power in (6, 12, 24, 48):
        for states in (6, 7):
            certify(states, power)
