"""Interval checks for the two five-state constructions in resolution.tex.

The proof uses only the physical generator, its trace moments, and the
first derivatives of the scalar correlation. Run with mpmath 1.3.0.
"""
from itertools import combinations

from mpmath import iv, mp

from resolution_certificate import dot, norm_upper


class Square:
    signs = (1, 1, -1, -1, 1)

    def __init__(self, lib, power, middle):
        self.lib, self.middle = lib, middle
        unit = lib.mpf(10)**(-power)
        self.eps = unit**12
        self.t = unit**4 if middle else unit**3/lib.sqrt(5)
        self.delta = lib.exp(2*lib.log(-self.eps*lib.log(self.eps))/3) if middle else lib.mpf(0)
        self.h = self.t/10 if middle else self.t**2
        self.x = self.delta/2 if middle else self.t**2
        self.re = (0, -1, 1-(1-self.delta)**2, 3*(1-self.delta)**2-1,
                   1-6*(1-self.delta)**2+(1-self.delta)**4)

    def generator(self, values):
        p, q, w, z = values[:4]
        y = values[4] if self.middle else self.x
        t, h, x = self.t, self.h, self.x
        bias = 2*z/t
        switch = 1/t-(1+p+h)
        change = self.lib.mpf('0.5')
        rates = [
            [0, 1+p+bias, 0, h, (switch-bias)/2],
            [x/2, 0, 1+p, 0, x/2],
            [0, y, 0, 1+q, 0],
            [(1+q+z+change)/2, 0, w, 0, (1+q+z-change)/2],
            [(switch+bias)/2, 1+p-bias, 0, h, 0],
        ]
        for i in range(5):
            rates[i][i] = -sum(rates[i])
        return rates

    def equations(self, values):
        a = list(values)
        mu, fast, real, amp = a[5:10], a[10], a[11], a[12]
        other = 0 if self.middle else a[4]
        t = self.t
        rows = [[t*rate for rate in row] for row in self.generator(a)]
        cols = list(zip(*rows))
        mf = [u*s for u, s in zip(mu, self.signs, strict=True)]
        out = [sum(mu)-1, sum(mf)]+[dot(mu, c) for c in cols[:-1]]
        # The four power sums determine the spectrum on centered functions.
        current = rows
        for j in range(1, 5):
            out.append(sum(current[i][i] for i in range(5))
                       -fast**j-t**j*(real**j+2*self.re[j]))
            if j < 4:
                current = [[dot(row, col) for col in cols] for row in current]
        # Normalization and three more derivatives determine all four residues.
        v = self.signs
        for j in range(1, 4):
            v = [dot(row, v) for row in rows]
            out.append(dot(mf, v)-amp*fast**j-t**j*(
                other*real**j+(1-amp-other)*self.re[j]))
        assert len(a) == len(out) == 13
        return self.lib.matrix(out)

    def jacobian(self, values):
        # Each equation has degree at most four in each coordinate.
        mat = self.lib.matrix(13)
        for i in range(13):
            col = self.lib.matrix(13, 1)
            for k, weight in ((1, 8), (2, -1)):
                plus, minus = list(values), list(values)
                plus[i] += k
                minus[i] -= k
                col += (self.equations(plus)-self.equations(minus))*weight
            mat[:, i] = col/12
        return mat

    def seed(self):
        h, x, y = self.h, self.x, self.x
        w = h+y-x
        z = 2*(self.delta-h-y)
        total = -(h+y)-z
        difference = -(h-x-y+w)/2
        p, q = (total+difference)/2, (total-difference)/2
        params = [p, q, w, z, y if self.middle else mp.mpf(0)]
        mat = mp.matrix(self.generator(params)).T
        mat[4, :] = mp.ones(1, 5)
        mu = mp.lu_solve(mat, [0, 0, 0, 0, 1])
        return params+list(mu)+[mp.mpf(-1), mp.mpf(-2), mp.mpf(0)]


def center(power, middle):
    model = Square(mp, power, middle)
    a = mp.matrix(model.seed())
    for _ in range(12):
        correction = mp.lu_solve(model.jacobian(a), model.equations(a))
        a -= correction
        if mp.norm(correction, mp.inf) < mp.mpf(10)**(-36*power-50):
            return a, model.jacobian(a)**-1
    raise ArithmeticError("Center did not converge")


def certify(power, middle):
    mp.dps, iv.dps = 55*power+110, 55*power+95
    a, inverse = center(power, middle)

    def enclose(x):
        return iv.mpf(mp.nstr(x, 55*power+85))

    Y = iv.matrix([[enclose(v) for v in row] for row in inverse.tolist()])
    x = [enclose(v) for v in a]
    radius = iv.mpf(10)**(-24*power-40)
    box = [v+iv.mpf([-1, 1])*radius for v in x]
    model = Square(iv, power, middle)
    lip = norm_upper(iv.eye(13)-Y*model.jacobian(box))
    residual = norm_upper(Y*model.equations(x))
    if not (lip < iv.mpf("1e-20") and residual < radius*iv.mpf("1e-18")):
        raise ArithmeticError("Interval contraction failed")
    # Check the generator, all physical masses and an error bound on the entire axis.
    q, mu = model.generator(box), box[5:10]
    if not (min(mu) > 0 and box[10]/model.t < -4 and -3 < box[11] < -1):
        raise ArithmeticError("Bad masses or poles")
    error = 2*(abs(box[12])+(0 if middle else abs(box[4])))/model.eps
    if not error < 1:
        raise ArithmeticError("Uniform error exceeds the budget")
    seen, cost = {0}, iv.mpf(0)
    for _ in range(5):
        seen |= {j for i in seen for j in range(5) if q[i][j] > 0}
    if len(seen) != 5:
        raise ArithmeticError("Irreducibility failed")
    for i, j in combinations(range(5), 2):
        forward, reverse = mu[i]*q[i][j], mu[j]*q[j][i]
        if forward == 0 and reverse == 0:
            continue
        if not (forward > 0 and reverse > 0):
            raise ArithmeticError("Unverified jump pair")
        cost += (forward-reverse)*iv.log(forward/reverse)
    table = {
        2: ("29.273162", "27.844799"), 4: ("56.904183", "55.244771"),
        8: ("112.166225", "110.275764"), 16: ("222.690310", "220.568800"),
    }
    if not (abs(cost-iv.mpf(table[power][int(middle)])) < iv.mpf("5e-7")
            and error < iv.mpf("0.401" if middle else "0.641")):
        raise ArithmeticError("Table entry or error bound failed")
    label = "middle" if middle else "endpoint"
    print(f"{label} p={power} contraction {mp.nstr(mp.mpf(lip), 3)} "
          f"cost {iv.nstr(cost, 13)} error/eps <= {iv.nstr(error, 9)}")
    return cost, error


if __name__ == "__main__":
    for exponent in (2, 4, 8, 16):
        for branch in (False, True):
            certify(exponent, branch)
