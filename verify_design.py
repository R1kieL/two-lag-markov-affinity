"""Algebraic checks and numerical fits for Sections 70-80 of resolution.tex.

The exact checks are separate from the floating-point diagnostics. No
finite-precision optimizer is used to infer a universal entropy bound.
"""
from types import SimpleNamespace

from mpmath import mp
import sympy as sp

from resolution_fit import Lift, matrix_base, edges, entropy, col


def tangent():
    v, y = sp.symbols("v Y")
    B, pi, f, _ = matrix_base(6, v, SimpleNamespace(zeros=sp.zeros, matrix=sp.Matrix))
    I, one, F = sp.eye(5), sp.ones(5, 1), sp.diag(*f)
    green = (one*pi.T-B).inv(method="DM")

    def change(i, j):
        return I[:, i]*(I[j, :]-I[i, :])

    def column(V):
        dpi = pi.T*V*green
        vec, var = f, sp.zeros(5, 1)
        out = [(dpi*f)[0]]
        for _ in range(4):
            vec, var = B*vec, B*var+V*vec
            out.append((dpi*F*vec+pi.T*F*var)[0])
        return sp.Matrix(out).applyfunc(sp.factor)

    free, fixed = edges(6)
    basis = [change(*k) for k in free]+[change(2, 0)]
    offset = sum((change(*k) for k in fixed), sp.zeros(5))+9*change(3, 1)
    J = sp.Matrix.hstack(*[column(V) for V in basis])
    M = J[:, [0, 1, 2, 3, 5]]
    assert sp.factor(M.det(method="domain-ge")-v**3/(16*(v-2)*(v-1))) == 0
    sol = (-(M.inv(method="DM"))*(column(offset)+y*J[:, 4])).applyfunc(sp.factor)
    assert sp.factor(sol[3]+(v*v*y+10*v*v-4*v*y-48*v+4*y+48)/(2*(v-2))) == 0
    assert sp.factor(sol[4]-(v*v*y+10*v*v-6*v*y-54*v+8*y+60)/(2*(v-2))) == 0
    assert [sp.limit(q.subs(y, 1), v, 0) for q in sol[3:]] == [13, -17]
    assert all(sp.limit(v*v*q, v, 0).is_finite for q in sol[:3])
    print("Relaxed five-row system and limiting reverse rates passed.")


def stages(lib, xi, kappa, d, x, z):
    """Five-state model in units of one quarter of the stationary mass."""
    m = [1, 1+xi, lib(3)/4, lib(3)/4, lib(1)/2-xi]
    rev = (x, d, z, lib(1)/17, d)
    q = [[lib(0)]*5 for _ in m]
    for i, c in enumerate(rev):
        j = (i+1) % 5
        q[i][j] = (c+kappa)/m[i]
        q[j][i] = c/m[j]
    for i in range(5):
        q[i][i] = -sum(q[i])
    return m, q


def reference():
    R = sp.Rational
    xi, k, d, x, z = params = sp.symbols("xi kappa d x z")
    base = dict(zip(params, (0, 1, 0, 1, R(1, 16)), strict=True))
    masses, matrix = stages(R, *params)
    B, pi = sp.Matrix(matrix), sp.Matrix(masses)/4
    f = sp.Matrix([1, 1, -1, -1, -1])
    assert (pi.T*B).applyfunc(sp.factor) == sp.zeros(1, 5)
    B0, p0 = B.subs(base), pi.subs(base)
    F = sp.diag(*f)
    initial = [(p0.T*F*(B0**j)*f)[0]-sp.re(sp.expand((-1+sp.I)**j)) for j in range(6)]
    assert initial == [0, 0, 0, 0, 0, R(66, 17)]
    assert -sp.trace(B0[2:, 2:]) == R(171, 34)
    columns = []
    for param in params:
        V, dp = B.diff(param).subs(base), pi.diff(param).subs(base)
        row = [(dp.T*f)[0]]
        v, dv = f, sp.zeros(5, 1)
        for _ in range(4):
            v, dv = B0*v, V*v+B0*dv
            row.append((dp.T*F*v+p0.T*F*dv)[0])
        columns.append(sp.Matrix(row))
    jac = sp.Matrix.hstack(*columns)
    assert jac.det() == -R(512, 51)
    assert jac.diagonal() == sp.Matrix([[R(1, 2), -1, R(16, 3), 1, R(64, 17)]])
    assert p0[4]*((B0*f)[1]-(B0*f)[0]) == -R(1, 4)
    print("Four exact derivatives, 66/17 mismatch and early-fit coordinates passed.")


def modes(q, mu, f):
    eig, V = mp.eig(q)
    left, right = mu.T*mp.diag(f)*V, mp.lu_solve(V, f)
    return [(eig[j], left[0, j]*right[j]) for j in range(6)]


def r(y):
    return mp.exp(-y)*mp.cos(y)


def check_fit(q, mu, f, knots, tol):
    cost = entropy(q, mu)
    assert min(mu) > 0 and abs(sum(mu)-1) < tol
    assert abs(col(mu, f)) < tol
    assert mp.norm(q*mp.ones(6, 1), mp.inf) < tol
    assert mp.norm(mu.T*q, mp.inf) < tol
    errors = [abs(col(mp.diag(mu)*f, mp.expm(y*q)*f)-r(y)) for y in knots]
    assert max(errors) < tol
    return cost, max(errors)


def late(power):
    mp.dps = 95+5*power
    t = mp.mpf(10)**(-power)
    eps = t**3
    model = Lift(6, t)
    w, h = eps**mp.mpf(".25"), eps**mp.mpf(".22")
    knots = [w, h, 2*h, 3*h, mp.mpf("1.5")]

    def physical(params):
        return model.physical(tuple(params[:4])+(mp.mpf(1), params[4], 0))[:3]

    def equations(*params):
        q, mu, f = physical(params)
        poles = modes(q, mu, f)
        fast = min(poles, key=lambda pair: mp.re(pair[0]))
        poles.remove(fast)
        vals = [col(mu, f)/t]
        for y in knots[1:]:
            val = sum(c*mp.exp(l*y) for l, c in poles)
            vals.append(mp.re(val-(1-fast[1])*r(y))/t)
        return vals

    v = model.v
    guess = [-(v-6)/(v-2), -(11*v**4-71*v**3+130*v**2-116*v+80)/(2*v**2*(v-1)),
             (11*v**4-122*v**3+300*v**2-312*v+160)/(2*v**2*(v-2)),
             -(11*v**2-52*v+52)/(2*(v-2)), (11*v**2-60*v+68)/(2*(v-2))]
    sol = mp.findroot(equations, tuple(guess), tol=mp.eps**mp.mpf(".52"), maxsteps=10)
    q, mu, f = physical(tuple(sol))
    cost, error = check_fit(q, mu, f, knots, eps)
    expected = {12: "25.840535", 24: "46.906619"}
    assert abs(cost-mp.mpf(expected[power])) < mp.mpf("5e-7")
    assert error < mp.mpf(".17")*eps
    print(f"Four early and one late, t=1e-{power}, entropy", mp.nstr(cost, 14),
          "max error / eps", mp.nstr(error/eps, 9))


def early(power):
    mp.dps = 110+6*power
    h = mp.mpf(10)**(-power)
    knots = [i*h for i in range(1, 6)]
    ell = 4*mp.root(120*h**5, 3)

    def physical(params):
        xi, kappa, d, x, z, theta = params
        _, matrix = stages(mp.mpf, xi, kappa, d, x, z)
        B = mp.matrix(matrix)
        block = mp.zeros(6)
        block[:5, :5] = B
        block[4, 5] = mp.mpf(".5")
        block[5, 0], block[5, 1], block[5, 5] = -theta, theta, -1/ell
        T = mp.eye(6)
        T[5, 0] = T[0, 5] = 1
        T[5, 5] = -1
        q = T*block*T**-1
        one = mp.ones(6, 1)
        mu = mp.lu_solve(one*one.T-q.T, one)
        return q, mu, mp.matrix([1, 1, -1, -1, -1, 1])

    def equations(*params):
        q, mu, f = physical(params)
        eig = modes(q, mu, f)
        ans = [col(mu, f)]
        for y in knots:
            ans.append(mp.re(sum(c*mp.exp(l*y) for l, c in eig))-r(y))
        return mp.matrix(ans)

    # A direct Newton solve is more convenient than alternating the box map.
    # The leading fast coefficient is -theta/4 at the reference point.
    guess = (0, 1, 0, 1, mp.mpf(1)/16, -mp.mpf(4)*66/(17*120*4**3))
    for _ in range(10):
        error = equations(*guess)
        if mp.norm(error, mp.inf) < h**9:
            break
        step = mp.lu_solve(mp.jacobian(equations, guess), error)
        guess = tuple(mp.matrix(guess)-step)
    q, mu, f = physical(guess)
    cost, error = check_fit(q, mu, f, knots, h**8)
    assert guess[2] > 0
    assert abs(cost-mp.mpf("22.022360")) < mp.mpf("5e-7")
    print(f"Five early readings, step=1e-{power}, entropy", mp.nstr(cost, 14),
          "max error", mp.nstr(error, 5), "reverse flow parameter", mp.nstr(guess[2], 9))


if __name__ == "__main__":
    tangent()
    reference()
    early(9)
    for exponent in (12, 24):
        late(exponent)
