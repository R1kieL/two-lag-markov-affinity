"""Numerical realizations for the finite-resolution paper.

The two branches are defined analytically in Sections 15-20. This script
solves the equivalent resolvent conditions at high precision, then checks
the physical generator independently. Rounded rates are not certificates.
"""
from argparse import ArgumentParser
from itertools import combinations

from mpmath import mp


def matrix_base(n, v, lib=mp):
    """Base rate matrix, mass vector, sign and (for n=6) invisible vector."""
    if n == 7:
        b = lib.matrix([[-150, 150, 0, 0, 0, 0],
                        [30, -162, 96, 0, 18, 18],
                        [0, 6, -48, 0, 1, 41],
                        [80, 0, 0, -90, 10, 0],
                        [0, 0, 0, 135, -140, 5],
                        [0, 0, 0, 0, 70, -70]])/60
        return b, lib.matrix([2, 2, 4, 3, 2, 3])/16, lib.matrix([1, 1, 1, -1, -1, -1]), None
    if n != 6:
        raise ValueError("Choose six or seven states")
    m = 1-v/2
    b = lib.zeros(5)
    b[0, 1] = b[1, 2] = b[4, 0] = 1
    b[2, 3], b[3, 2] = m/(1-v), v**2/(4*(1-v)*m)
    b[3, 4], b[3, 0] = v/m, 1-v/(2*m)
    for j in range(5):
        b[j, j] = -sum(b[j, h] for h in range(5) if h != j)
    return (b, lib.matrix([1, 1, m, m, v])/4, lib.matrix([1, 1, -1, -1, -1]),
            lib.matrix([-1, 1, -1, 1-v/m, 1]))


def edges(n):
    if n == 7:
        return [(0, 1), (1, 0), (1, 2), (1, 4), (1, 5), (2, 1)], [
            (4, 1), (5, 1), (4, 2), (5, 2), (0, 3)]
    return [(0, 1), (2, 3), (3, 0), (1, 0), (2, 1)], [
        (0, 3), (0, 4), (4, 3), (1, 3), (3, 1)]


def seed(n, v):
    if n == 7:
        return [mp.mpf(a)/b for a, b in [(266499, 5080), (-163347, 25400), (-1006881, 31750),
                                         (-790609, 127000), (-755129, 127000),
                                         (-190959, 63500), (54, 635)]]
    z = v*v-4*v+2
    return [-(v-6)/(v-2),
            2*(11*v**5-69*v**4+159*v**3-198*v**2+138*v-40)/(v**2*(v-1)*z),
            -(53*v**5-344*v**4+830*v**3-1000*v**2+632*v-160)/(v**2*(v-2)*z),
            2*(9*v**3-40*v**2+54*v-24)/((v-2)*z),
            -2*v*(5*v**2-16*v+18)/((v-2)*z),
            -(11*v**3-66*v**2+102*v-60)/((v-2)*z)]


def entropy(q, mu):
    total = 0
    for i, j in combinations(range(q.rows), 2):
        p, r = mu[i]*q[i, j], mu[j]*q[j, i]
        if p or r:
            if p <= 0 or r <= 0:
                raise ArithmeticError(f"Missing or invalid reverse pair {i},{j}")
            total += (p-r)*mp.log(p/r)
    return total


def col(a, b):
    return (a.T*b)[0]


class Lift:
    def __init__(self, n, time):
        self.n, self.t, self.gam = n, time, time/100
        self.v = 1/mp.log(1/time)
        self.b, self.pi, self.f, self.d = matrix_base(n, self.v)
        self.i, self.x, self.y = (3, 0, 1) if n == 7 else (2, 3, 0)
        self.eye, self.one = mp.eye(n-1), mp.ones(n-1, 1)
        self.c = self.eye[:, self.i]/2
        self.sign = mp.diag(self.f)
        self.samples = [mp.mpf(j) for j in range(1, 7 if n == 7 else 5)]

    def macro(self, data):
        d = self.b.copy()
        free, forced = edges(self.n)

        def add(i, j, value):
            d[i, j] += self.gam*value
            d[i, i] -= self.gam*value

        for (i, j), value in zip(free, data):
            add(i, j, value)
        z = -1 if self.n == 7 else data[5]
        for i, j in forced:
            add(i, j, data[6] if self.n == 7 else (10 if (i, j) == (3, 1) else 1))
        if self.n == 6:
            add(2, 3, z)
        w = 2*self.gam*z/self.t*(self.eye[:, self.y]-self.eye[:, self.x])
        eff = d+self.t*self.c*w.T
        nu = mp.lu_solve(self.one*self.one.T-eff.T, self.one)
        return d, w, nu

    def equations(self, *data):
        d, w, nu = self.macro(data)
        t, gam, f, c, Id = self.t, self.gam, self.f, self.c, self.eye
        lam = -1/t+data[-1]
        X = (lam*Id-d)**-1
        C = ((col(self.sign*nu, X*c)+t*col(nu, c)*f[self.x])*col(w, X*f)
             / (1+col(w, X*X*c)))
        eq = [col(nu, f)/gam]
        for s in self.samples:
            z = mp.lu_solve(s*Id-d-t/(1+s*t)*c*w.T, f)
            value = col(self.sign*nu, z)+t*t*col(nu, c)*f[self.x]*col(w, z)/(1+s*t)
            eq.append((value-(1-C)*(s+1)/((s+1)**2+1)-C/(s-lam))/gam)
        if self.n == 6:
            root = -2+gam*data[6]
            mat = d+t/(1+t*root)*c*w.T-root*Id+self.d*Id[1, :]
            eig = mp.lu_solve(mat, self.d)
            eq.extend([(col(self.sign*nu, eig)+t*t*col(nu, c)*f[self.x]*col(w, eig)
                        / (1+t*root))/gam, (eig[1]-1)/gam])
        eq.append(data[-1]-col(w, X*c))
        return eq

    def solve(self):
        guess = seed(self.n, self.v)
        if self.n == 6:
            guess.append(mp.mpf(0))
        guess.append(mp.mpf(0))
        # Matrix indexing in mpmath does not wrap a negative integer index.
        sol = mp.findroot(self.equations, tuple(guess), tol=mp.eps**mp.mpf(".7"), maxsteps=14)
        return tuple(sol)

    def physical(self, data):
        d, w, nu = self.macro(data)
        n, x, t = self.n, self.x, self.t
        # Transform mean and half-difference coordinates into individual states.
        T = mp.eye(n)
        T[x, n-1] = T[n-1, x] = 1
        T[n-1, n-1] = -1
        block = mp.zeros(n)
        block[:n-1, :n-1], block[n-1, n-1] = d, -1/t
        block[:n-1, n-1], block[n-1, :n-1] = self.c, w.T
        inv = T**-1
        mu = inv.T*mp.matrix(list(nu)+[t*col(nu, self.c)])
        f = mp.matrix(list(self.f)+[self.f[x]])
        q = T*block*inv
        lam = -1/t+data[-1]
        amp = (col(mp.diag(mu)*f, q*f)+1)/(1+lam)
        return q, mu, f, lam, amp


def fit(n, power):
    case = Lift(n, mp.mpf(10)**(-power))
    data = case.solve()
    q, mu, f, lam, amp = case.physical(data)
    return q, mu, f, lam, amp, entropy(q, mu)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--power", type=int, default=12, help="Fast scale is 10^(-power)")
    parser.add_argument("--states", type=int, choices=(6, 7), default=6)
    parser.add_argument("--rates", action="store_true")
    args = parser.parse_args()
    if args.power < 6:
        parser.error("This asymptotic solver uses powers >= 6")
    with mp.workdps(85+5*args.power):
        q, mu, f, lam, amp, cost = fit(args.states, args.power)
        print("States", args.states, "scale", f"1e-{args.power}")
        print("Fast exponent", mp.nstr(lam, 20), "coefficient", mp.nstr(amp, 16))
        print("Twice absolute coefficient", mp.nstr(2*abs(amp), 16))
        print("Entropy rate", mp.nstr(cost, 16))
        if args.rates:
            print("Approximate masses", mp.nstr(mu.T, 32))
            print("Signs", mp.nstr(f.T, 2))
            print("Approximate row generator")
            print(mp.nstr(q, 32))


if __name__ == "__main__":
    main()
