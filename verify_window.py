"""Checks for Sections 44-66 of resolution.tex.

Symbolic identities and numerical experiments are reported separately.
Use cancellation_certificate.py for interval proofs of the double split.
"""
from math import comb
from types import SimpleNamespace

import sympy as sp
from mpmath import iv, mp

from cancellation_certificate import DoubleSplit
from resolution_fit import Lift, col, edges, entropy, matrix_base, seed


def change(eye, i, j):
    return eye[:, i]*(eye[j, :]-eye[i, :])


def two_modes():
    # Obtain the macro correction by conjugating the physical chain, so that
    # the signs of the copy biases are checked independently of the fit.
    t, p, q, x, w, z0, z2 = sp.symbols("t p q X W z0 z2")
    params = [p, q, x, w, z0, z2]
    obj = DoubleSplit(SimpleNamespace(mpf=sp.Rational), 1)
    obj.t = t
    physical = sp.Matrix(obj.physical(params))
    copies = sp.eye(6)
    for i, j in ((0, 4), (2, 5)):
        copies[j, i] = copies[i, j] = 1
        copies[j, j] = -1
    block = (copies.inv()*physical*copies).applyfunc(sp.expand)
    assert block[4:, 4:] == sp.diag(-1/t, -4/t)
    I, f = sp.eye(4), sp.Matrix([1, 1, -1, -1])
    C, W = block[:4, 4:], block[4:, :4]
    assert C == sp.Matrix.hstack(I[:, 3], I[:, 1])/2
    rates = block[:4, :4]+C*sp.diag(t, t/4)*W
    B, V = rates.subs(t, 0), rates.diff(t).subs(t, 0)
    d, g = sp.Matrix([1, -1, 1, -1]), (B+I)*f
    F, pi = sp.diag(*f), sp.ones(4, 1)/4
    green = (sp.ones(4, 1)*pi.T-B).inv()
    dpi = pi.T*V*green
    # At the hidden root check the right projection directly using a
    # complementary inverse. The normalization term pairs to zero.
    inverse = (-2*I-B+d*d.T/4).inv()
    pairing = (dpi*F*d+pi.T*F*inverse*V*d)[0]
    rows = [(dpi*f)[0]]
    v, dv = f, sp.zeros(4, 1)
    for _ in range(3):
        v, dv = B*v, B*dv+V*v
        rows.append((dpi*F*v+pi.T*F*dv)[0])
    rows.append(pairing)
    leading = []
    for j, ratio in enumerate([1, sp.Rational(1, 4)]):
        ell = t*ratio
        out = (pi.T*(f[2*j]*I-F)*C[:, j])[0]*ratio
        inp = (W[j, :]*(-ell*I+ell**2*B)*f)[0].expand().coeff(t, 2)
        leading.append(sp.expand(out*inp))
    assert leading == [-z0-sp.Rational(9, 2000), -z2/16]
    rows.append(sum(leading))
    eq = sp.Matrix(rows)
    J = eq.jacobian(params)
    assert J.det() != 0
    sol = -J.inv()*eq.subs(dict.fromkeys(params, 0))
    assert sol == sp.Matrix([21, 21, 40, 2, -4, -80])/2000
    assert leading[1].subs(z2, sol[5]) == sp.Rational(1, 400)
    no_bias = eq.subs(dict.fromkeys(params, 0))
    no_bias[5] = 0
    assert (-J.inv()*no_bias)[3] < 0
    print("Two-copy blocks, both fast coefficients, right projection and six parameters passed.")


def one_mode():
    v = sp.Symbol("v")
    lib = SimpleNamespace(matrix=sp.Matrix, zeros=sp.zeros)
    B, pi, f, d = matrix_base(6, v, lib)
    I = sp.eye(5)
    free, fixed = edges(6)
    V = sum((change(I, *pair)*(10 if pair == (3, 1) else 1)
             for pair in fixed), sp.zeros(5))
    for pair, val in zip(free+[(2, 0)], seed(6, v), strict=True):
        V += val*change(I, *pair)
    F = sp.diag(*f)
    bord = (-2*I-B).row_join(d).col_join(I[1, :].row_join(sp.zeros(1)))
    # Solve for the left eigenvector at -2 and normalize against d.
    left = bord.inv(method="DM")[5, :5]
    assert sp.factor((left*d)[0]) == 1
    inverse = (-2*I-B+d*left).inv(method="DM")
    left_var = sp.factor((left*V*inverse*f)[0])
    assert sp.factor(left_var-V[1, 0]-V[2, 1]-V[2, 0]-B[3, 0]*V[1, 3]) == 0
    assert sp.limit(left_var, v, 0) == -2
    assert sp.factor((pi.T*F*d)[0]) == 0
    print("Single fast mode, nonvanishing left projection derivative passed.")


def grid_bounds():
    # Verify the uniform constants of Sections 59-61 with exact rationals
    # and directed intervals for the few elementary transcendental values.
    R = sp.Rational
    h = R(1, 10000)
    assert 1-h/2-h**2/1000 > R(".999")
    for j in range(4):
        a = (j+1)*(j+2)
        assert (a+(2*j+5)/R(1000))/R(".999") < R("1.01")*a
    assert (3*h+2/R(".999"))*R("1.01") < R("2.04")

    def principal(m, degree):
        weight = sum((j+1)*(j+2) for j in range(m))
        if degree == m:
            return R("1.01")*weight*h*h
        if degree == m-1:
            return R("2.04")*weight*h
        return comb(m, degree)

    for m in (2, 3, 4):
        for n in range(2, 7-m):
            assert sum(principal(m, j)*principal(n, 3-j) for j in range(4)) < 250*h
    assert 250*h/R(".83")**2 < R(".04")
    assert R("1.5")*(R("3.1")**2-2*R(".082")**2) > R("3.79")**2
    assert (1+R(".023")/R(".96"))**5-1 < R("5.5")*R(".023")
    assert R(".09")+sum((2/R(".96"))**j/j for j in range(1, 5)) < 13
    assert R("3.1")**2*(1-(R("5.5")*R(".023"))**2) > 9
    iv.dps = 50
    a = iv.mpf("3.79")
    assert iv.exp(-iv.mpf("3.1")/iv.sqrt(3)) < iv.mpf(".17")
    assert -2*iv.log(iv.mpf(".96")) < iv.mpf(".082")
    assert -iv.log(iv.mpf(".918")) < iv.mpf(".09")
    assert iv.exp(-a) < iv.mpf(".023")
    assert (a+13)*iv.mpf("5.5")*iv.exp(-a) < iv.mpf("2.1")
    print("Visit and alias bounds for h <= 1e-4 passed.")


def five_knots():
    """Check the exact differential space used for the five-reading obstruction."""
    v = sp.Symbol("v")
    B, pi, f, _ = matrix_base(7, v, SimpleNamespace(matrix=sp.Matrix, zeros=sp.zeros))
    I, F = sp.eye(6), sp.diag(*f)
    free, fixed = edges(7)
    directions = [change(I, *edge) for edge in free]
    directions.append(sum((change(I, *edge) for edge in fixed), sp.zeros(6)))
    green = (sp.ones(6, 1)*pi.T-B).inv()
    poly = sp.Poly((v*v+2*v+2)**2*(v+4)*(v*v+5*v+7), v)
    cols = []
    for V in directions:
        dpi = pi.T*V*green
        v0, dv = f, sp.zeros(6, 1)
        row = []
        for _ in range(19):
            row.append((dpi*F*v0+pi.T*F*dv)[0])
            v0, dv = B*v0, B*dv+V*v0
        # The differentiated system is realized by a 12-by-12 block
        # matrix. Twelve zeros for the annihilated sequence suffice.
        assert row[0] == 0
        for i in range(12):
            assert sum(poly.nth(j)*row[i+j] for j in range(8)) == 0
        cols.append(sp.Matrix([(dpi*f)[0]]+row[1:7]))
    J = sp.Matrix.hstack(*cols)
    assert J.det() == -sp.Rational(381, 7168)
    assert J[2, :] == sp.Matrix([[0]*6+[sp.Rational(127, 24)]])
    print("Five-knot differential space, curvature row and full moment rank passed.")


def single_grid(power):
    """Solve by eigendecomposition and verify by physical matrix exponentiation."""
    mp.dps = 75+5*power
    t = mp.mpf(10)**(-power)
    h = mp.mpf(".0001")
    obj = Lift(6, t)
    delta = mp.mpf("1e-8")
    target = [mp.exp(-i*h)*mp.cos(i*h) for i in range(1, 6)]

    def grid(*params):
        q, mu, f, _, _ = obj.physical(params+(0,))
        eig, V = mp.eig(q)
        left, right = mu.T*mp.diag(f)*V, mp.lu_solve(V, f)
        all_exp = [mp.exp(h*a) for a in eig]
        residue = [left[0, j]*right[j] for j in range(6)]
        vals = [0]+[mp.re(sum(residue[k]*all_exp[k]**j for k in range(6)))-y
                    for j, y in enumerate(target, 1)]
        return mp.matrix([col(mu, f)/t]+[sum((-1)**(i-j)*comb(i,j)*vals[j] for j in range(1, i+1))/(h**i*t)
                  for i in range(1, 6)])

    guess = obj.solve()[:6]
    for _ in range(7):
        y = grid(*guess)
        if mp.norm(y)<t**3*delta:
            break
        jac = mp.jacobian(grid, guess)
        step = mp.lu_solve(jac, y)
        guess = tuple(mp.matrix(guess)-step)
    params = guess
    q, mu, f, _, _ = obj.physical(params+(0,))
    cost = entropy(q, mu)
    mf = mp.diag(mu)*f

    def mismatch(y):
        return abs(col(mf, mp.expm(y*q)*f)-mp.exp(-y)*mp.cos(y))

    errs = [mismatch(j*h) for j in range(1, 7)]
    early = mismatch(t*t)/t**4
    print("Numerical check", power, "cost", mp.nstr(cost, 14), "grid", mp.nstr(max(errs[:5]), 5),
          "early", mp.nstr(early, 8), "sixth", mp.nstr(errs[5]/t**3, 10))
    assert min(mu) > 0 and abs(sum(mu)-1) < mp.mpf("1e-65")
    assert abs(col(mu, f)) < t**4*delta
    assert mp.norm(mu.T*q, mp.inf) < t**4*delta
    assert max(errs[:5]) < t**4*delta
    assert early < 1 and errs[5] > t**4
    assert mp.norm(q*mp.ones(6, 1), mp.inf) < t**4*delta


if __name__ == "__main__":
    two_modes()
    one_mode()
    grid_bounds()
    five_knots()
    single_grid(26)
