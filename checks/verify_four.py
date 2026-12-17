"""Finite bounds and a physical diagnostic for the four-reading theorem.

The area comparisons use intervals. The generator checks use exact algebra.
The last two fits check the construction numerically via a matrix exponential.
"""
from mpmath import iv, mp
import sympy as sp

from verify_design import check_fit, modes, r, col


def area():
    iv.dps = 45
    D = iv.mpf
    lo, hi = D(".9304"), D(".9305")
    residual = iv.exp(-hi)*iv.cos(hi)-1+hi

    def integral(x):
        if x == 1:
            return lo-2+(lo+2)*iv.exp(-lo)
        z = iv.sqrt(x*(x-1))

        def part(rate):
            return (lo*rate-1+iv.exp(-lo*rate))/rate**2
        return x*(part(x-z)-part(x+z))/(2*z)

    assert integral(8) > residual
    for lower, upper, cutoff in [(1, 2, ".10"), (2, 3, ".10"), (3, 8, ".037")]:
        val = integral(lower)
        assert val < lo/2
        assert (residual-val)/(1-2*val/lo) < D(cutoff)
        decay = lower-iv.sqrt(lower*(lower-1))
        twice = 2*iv.sqrt(upper*(upper-1))
        bound = iv.exp(-hi*decay)*(1-iv.exp(-lo*twice))/twice
        assert bound > D(cutoff)
    assert iv.exp(-hi)*(1-hi**2/3) > D(".25")
    assert iv.exp(-iv.pi*iv.sqrt(3)) < D(".005")
    print("Single-reading area and kernel comparisons passed.")


def base(v, x, y, one, xi=0, factor=1, reverse=0, lift=0):
    m = one-v/2
    masses = [one, one+xi, m-xi, m, v]
    z = (one-y)*m**2/(one-v)-one
    q = [[0]*5 for _ in range(5)]
    for i, j, flow, back in [(0, 1, one, x), (1, 2, one, reverse),
                             (2, 3, one, z), (3, 0, one-v, reverse),
                             (3, 4, v, v*lift), (4, 0, v, v*reverse)]:
        q[i][j] = factor*(flow+back)/masses[i]
        q[j][i] = factor*back/masses[j]
    for i in range(5):
        q[i][i] = -sum(q[i])
    return masses, q


def algebra():
    s, v, x, y, xi, factor, reverse = sp.symbols("s v x y xi k d")
    mass, rates = base(v, x, y, sp.S.One, xi, factor, reverse)
    f, Q, pi = sp.Matrix([1, 1, -1, -1, -1]), sp.Matrix(rates), sp.Matrix(mass)/4
    assert (pi.T*Q).applyfunc(sp.factor) == sp.zeros(1, 5)
    assert sp.simplify((pi.T*f)[0]-xi/2) == 0
    Q0 = Q.subs({xi: 0, factor: 1, reverse: 0})
    A, B = s*sp.eye(2)-Q0[:2, :2], s*sp.eye(3)-Q0[2:, 2:]
    X, W, U = 1+x, 1-y, (1-y)/(1-v)
    a = 1+(2-v)*U
    assert sp.factor(A.det()-s**2-2*X*s-X) == 0
    assert sp.factor((A.adjugate()*Q0[:2, 2:]*sp.ones(3, 1))[0]-X) == 0
    assert sp.factor(B.det()-s**3-a*s**2-(2*U+W)*s-U) == 0
    assert sp.factor((B.adjugate()*Q0[2:, :2]*sp.ones(2, 1))[0]-W*s-U) == 0
    assert sp.factor(U-W*a+2-4*y-2*y*y-y*(U-1-3*y)) == 0
    assert sp.factor(U+2-a-y) == 0
    D = s**2+2*s+2
    P0 = (s+1)**2*(s**3+3*s**2+3*s+1)-(s+1)
    assert sp.factor(P0-s*(s+1)*(s+2)*D) == 0
    pi0 = pi.subs(xi, 0)
    second = (pi0.T*sp.diag(*f)*Q.subs({xi: 0, factor: 1})**2*f)[0]
    assert sp.factor(second.subs(reverse, 0)) == 0
    assert sp.factor(second.diff(reverse).subs(reverse, 0)).limit(v, 0) == 4
    assert sp.factor(pi0[3]*((Q0*f)[1]-(Q0*f)[0])+(1-v/2)/2) == 0
    # h = exp(-p E) E^{-q}, eta = eps/h^3. Check both cost comparisons.
    p, q = sp.Rational(5, 21), sp.Rational(1, 7)
    assert p == sp.Rational(1, 6)+(1-3*p)/4 and q == (1-3*q)/4
    assert p < 1-3*p < sp.Rational(1, 3) and 2*p > sp.Rational(1, 3)
    print("Physical family, first variations and entropy scales passed.")


def diagnostic(power):
    mp.dps = 100+2*power
    eps = mp.mpf(10)**(-power)
    E, tau = -mp.log(eps), mp.root(eps, 3)
    h = eps**(mp.mpf(5)/21)*E**(-mp.mpf(1)/7)
    v, n = 1/E, eps/h**3
    knots = [h, 2*h, 3*h, mp.mpf(".94")]
    theta, step, x = -mp.mpf(".25"), tau/2, n/(8*v)
    knots2 = knots[1:]

    def physical(params):
        xi, kappa, d, y = params
        _, rates = base(v, x, y, mp.mpf(1), xi, kappa, d, step)
        block = mp.zeros(6)
        block[:5, :5] = mp.matrix(rates)
        block[3, 5] = mp.mpf(".5")
        block[5, 0], block[5, 1], block[5, 5] = -theta, theta, -1/step
        T = mp.eye(6)
        T[5, 0] = T[0, 5] = 1
        T[5, 5] = -1
        q = T*block*T**-1
        one = mp.ones(6, 1)
        mu = mp.lu_solve(one*one.T-q.T, one)
        return q, mu, mp.matrix([1, 1, -1, -1, -1, 1])

    def equations(*params):
        q, mu, f = physical(params)
        poles = modes(q, mu, f)
        fast = min(poles, key=lambda pair: mp.re(pair[0]))
        poles.remove(fast)
        ans = [col(mu, f)]
        for t in knots2:
            slow = sum(c*mp.exp(l*t) for l, c in poles)
            ans.append(mp.re(slow-(1-fast[1])*r(t))/t)
        return ans

    sol = mp.findroot(equations, (0, 1, step/32, x), tol=mp.eps**mp.mpf(".55"))
    q, mu, f = physical(sol)
    assert all(q[i, j] >= 0 for i in range(6) for j in range(6) if i != j)
    assert sol[2] > 0 and sol[3] > x
    cost, error = check_fit(q, mu, f, knots, eps)
    expected = {36: "23.439475", 72: "43.273853"}
    assert abs(cost-mp.mpf(expected[power])) < mp.mpf("5e-7")
    assert error < mp.mpf(".026")*eps
    print(f"Four readings at eps=1e-{power}, entropy", mp.nstr(cost, 14),
          "max error / eps", mp.nstr(error/eps, 10))


if __name__ == "__main__":
    area()
    algebra()
    for exponent in (36, 72):
        diagnostic(exponent)
