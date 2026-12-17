"""A six-state cancellation hidden between two measurement scales.

All numerical existence and rounding checks use physical rates and interval
arithmetic. Only the proposed center uses an ordinary high-precision solve.
"""
from itertools import combinations

from mpmath import iv, mp

from resolution_certificate import dot, norm_upper


class DoubleSplit:
    # Copies of vertices 0 and 2 are vertices 4 and 5.
    signs = (1, 1, -1, -1, 1, -1)
    cos = (1, -1, 0, 2, -4, 4)

    def __init__(self, lib, power):
        self.lib = lib
        self.t = lib.mpf(10)**(-power)

    def physical(self, a):
        p, q, x, w, z0, z2 = a[:6]
        t, half = self.t, self.lib.mpf("0.5")
        h, y = t/50, t/1000
        shift = -9*t/1000
        b0, b2 = 2*z0, 8*z2
        f0, f2 = 1+t*p, 1+t*q
        f1, f3 = f0+t*z2, f2+t*z0
        k0, k2 = 1/t-f0-h, 4/t-f2-y
        rows = [
            [0, f0+b0, 0, h+shift, (k0-b0-shift)/2, 0],
            [t*x/2, 0, (f1+half)/2, 0, t*x/2, (f1-half)/2],
            [0, y, 0, f2+b2, 0, (k2-b2)/2],
            [(f3+half)/2, 0, t*w/2, 0, (f3-half)/2, t*w/2],
            [(k0+b0+shift)/2, f0-b0, 0, h-shift, 0, 0],
            [0, y, (k2+b2)/2, f2-b2, 0, 0],
        ]
        for i in range(6):
            rows[i][i] = -sum(rows[i])
        return rows

    def equations(self, values):
        a, t = list(values), self.t
        mu = a[6:12]
        fa, fb, real, c = a[12:]
        q = [[t*v for v in row] for row in self.physical(a)]
        cols = list(zip(*q))
        mf = [m*f for m, f in zip(mu, self.signs, strict=True)]
        eq = [sum(mu)-1, sum(mf)]+[dot(mu, col) for col in cols[:-1]]
        # Power sums on the centered space, then four correlation moments.
        power = q
        for j in range(1, 6):
            eq.append(sum(power[i][i] for i in range(6))
                      -fa**j-fb**j-t**j*(real**j+2*self.cos[j]))
            if j < 5:
                power = [[dot(row, col) for col in cols] for row in power]
        v = self.signs
        for j in range(1, 5):
            v = [dot(row, v) for row in q]
            eq.append(dot(mf, v)-t**j*self.cos[j]-c*t**3*(fb**j-fa**j))
        assert len(eq) == len(a) == 16
        return self.lib.matrix(eq)

    def jacobian(self, a):
        # Centered differentiation through degree six is exact here.
        J = self.lib.matrix(16)
        for i in range(16):
            col = self.lib.matrix(16, 1)
            for step, weight in ((1, 45), (2, -9), (3, 1)):
                plus, minus = list(a), list(a)
                plus[i] += step
                minus[i] -= step
                col += weight*(self.equations(plus)-self.equations(minus))
            J[:, i] = col/60
        return J

    def initial(self):
        params = [mp.mpf(k)/2000 for k in (21, 21, 40, 2, -4, -80)]
        q = mp.matrix(self.physical(params))
        mat = q.T
        mat[5, :] = mp.ones(1, 6)
        mu = mp.lu_solve(mat, [0, 0, 0, 0, 0, 1])
        roots = sorted(mp.re(v) for v in mp.eig(self.t*q, left=False, right=False))
        return mp.matrix(params+list(mu)+[roots[1], roots[0], roots[2]/self.t, mp.mpf(".0025")])


def center(power):
    model = DoubleSplit(mp, power)
    a = model.initial()
    for _ in range(10):
        step = mp.lu_solve(model.jacobian(a), model.equations(a))
        a -= step
        if mp.norm(step, mp.inf) < mp.mpf(10)**(-9*power-42):
            return a, model.jacobian(a)**-1
    raise ArithmeticError("Center failed to converge")


def certify(power):
    mp.dps, iv.dps = 17*power+115, 17*power+100
    a, inverse = center(power)

    def enclose(v):
        return iv.mpf(mp.nstr(v, 17*power+90))

    x = [enclose(v) for v in a]
    Y = iv.matrix([[enclose(v) for v in row] for row in inverse.tolist()])
    model = DoubleSplit(iv, power)
    radius = iv.mpf(10)**(-8*power-40)
    box = [v+radius*iv.mpf([-1, 1]) for v in x]
    err = norm_upper(Y*model.equations(x))
    lip = norm_upper(iv.eye(16)-Y*model.jacobian(box))
    if not (lip < iv.mpf("1e-20") and err < radius*iv.mpf("1e-18")):
        raise ArithmeticError("No contraction certificate")
    t, q, mu = model.t, model.physical(box), box[6:12]
    fa, fb, real, c = box[12:]
    if not (min(mu) > 0 and -5 < fb < -3 and -2 < fa < iv.mpf("-.99")
            and -3 < real < -1 and c > 0):
        raise ArithmeticError("Unverified masses or spectral separation")
    seen, cost = {0}, iv.mpf(0)
    for _ in range(6):
        seen |= {j for i in seen for j in range(6) if q[i][j] > 0}
    if len(seen) != 6:
        raise ArithmeticError("Irreducibility failed")
    for i, j in combinations(range(6), 2):
        u, v = mu[i]*q[i][j], mu[j]*q[j][i]
        if u == 0 and v == 0:
            continue
        if not (u > 0 and v > 0):
            raise ArithmeticError("Jump pair positivity failed")
        cost += (u-v)*iv.log(u/v)
    # Evaluate the early reading exactly. Bound the whole tail of the
    # signal by dropping the faster term, including for the grid check.
    early_ratio = c*(iv.exp(fa*t)-iv.exp(fb*t))/t
    hidden = c*(iv.exp(fa)-iv.exp(fb))
    late = -16*t*iv.log(t)
    tail_ratio = c*t**3*iv.exp(fa*late/t)/(late**8)
    grid_ratio = c*t**3*iv.exp(fa/(10000*t))/(t**4)
    if not (0 < early_ratio < iv.mpf(".00751") and grid_ratio < iv.mpf(".00751")
            and tail_ratio < 1 and hidden > iv.mpf(".00087")):
        raise ArithmeticError("Schedule or discrepancy check failed")
    expected = {6: "19.392706", 12: "33.208218", 24: "60.839239", 48: "116.101281"}
    if not abs(cost-iv.mpf(expected[power])) < iv.mpf("5e-7"):
        raise ArithmeticError("Entropy rounding failed")
    print(f"m={power}, Lipschitz {mp.nstr(mp.mpf(lip), 4)}, "
          f"entropy {iv.nstr(cost, 13)}, early {iv.nstr(early_ratio, 10)}, "
          f"hidden {iv.nstr(hidden, 10)}, late {iv.nstr(tail_ratio, 4)}")
    return cost, hidden


if __name__ == "__main__":
    for exponent in (6, 12, 24, 48):
        certify(exponent)
