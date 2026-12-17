"""Algebraic and numerical audit of the finite-resolution paper.

Use Python 3.12 with mpmath and sympy. Exact identities and numerical
diagnostics are kept separate. The asymptotic arguments are in the text.
"""
from itertools import combinations
from random import Random

import sympy as sp
from mpmath import mp

from resolution_fit import col, edges, fit, matrix_base


class Sym:
    matrix = sp.Matrix
    zeros = staticmethod(sp.zeros)


def exact_system(n):
    v, s = sp.symbols("v s")
    m = n-1
    b, pi, f, d = matrix_base(n, v, Sym)
    one, eye = sp.ones(m, 1), sp.eye(m)
    F = sp.diag(*f)
    clean = lambda x: x.applyfunc(sp.factor)
    assert clean(pi.T*b) == sp.zeros(1, m)
    assert clean(b*one) == sp.zeros(m, 1)
    assert (pi.T*one)[0].expand() == 1 and (pi.T*f)[0].expand() == 0
    g = F*pi
    # Check the entire base correlation via the recurrence of the matrix.
    target = sp.re((-1+sp.I)**0)
    for j in range(m):
        assert sp.factor((g.T*b**j*f)[0]-target) == 0
        target = sp.re((-1+sp.I)**(j+1))
    poly = b.charpoly(s).as_expr()
    expected = s*(s*s+2*s+2)
    expected *= (s+2)*(s+1/(1-v)) if n == 6 else (s+4)*(s*s+5*s+7)
    assert sp.factor(poly-expected) == 0

    green = clean((one*pi.T-b).inv(method="DM"))
    if d is not None:
        assert clean((b+2*eye)*d) == sp.zeros(m, 1)
        assert sp.factor((g.T*d)[0]) == 0 and d[1] == 1
        bordered = (b+2*eye).row_join(d).col_join(eye[1, :].row_join(sp.zeros(1)))
        A = clean(-bordered.inv(method="DM")[:m, :m])

    def move(i, j):
        return eye[:, i]*(eye[j, :]-eye[i, :])

    def column(change):
        delta = clean(pi.T*change*green)
        current = f
        variation = sp.zeros(m, 1)
        eq = [(delta*f)[0]]
        for _ in range(4 if d is not None else 6):
            current, variation = b*current, b*variation+change*current
            eq.append((delta*F*current+g.T*variation)[0])
        if d is not None:
            eq.append((delta*F*d+g.T*A*change*d)[0])
        return clean(sp.Matrix(eq))

    free, other = edges(n)
    directions = [move(*pair) for pair in free]
    group = sum((move(*pair) for pair in other), sp.zeros(m))
    if n == 7:
        directions.append(group)
        fixed = move(3, 0)-move(3, 1)
        determinant = -sp.Rational(381, 7168)
        assert column(fixed)[2] == -sp.Rational(9, 20)
        assert column(group)[2] == sp.Rational(127, 24)
    else:
        directions.append(move(2, 0))
        fixed = group+9*move(3, 1)
        determinant = v**3*(v**2-4*v+2)/(32*(v-2)*(v-1)*(2*v-1))
    jac = sp.Matrix.hstack(*(column(x) for x in directions))
    assert sp.factor(jac.det(method="domain-ge")-determinant) == 0
    sol = clean(-jac.inv(method="DM")*column(fixed))
    assert clean(jac*sol+column(fixed)) == sp.zeros(n, 1)
    if n == 7:
        assert sol[-1] == sp.Rational(54, 635)
        coeff = pi[3]*(-sp.Rational(1, 50))*((b*f)[1]-(b*f)[0])
        assert coeff == sp.Rational(9, 2000)
    else:
        dv = (v-2)*(v**2-4*v+2)
        assert sp.factor(sol[3]-2*(9*v**3-40*v**2+54*v-24)/dv) == 0
        assert sp.factor(sol[4]+2*v*(5*v**2-16*v+18)/dv) == 0
        assert sp.factor(sol[5]+(11*v**3-66*v**2+102*v-60)/dv) == 0
        assert all(sp.limit(v**2*x, v, 0).is_finite for x in sol[:3])
        assert [sp.limit(x, v, 0) for x in (sol[3], sol[4]/v, sol[5])] == [12, 9, -15]
        coeff = (g.T*b*eye[:, 2])[0]/2*(-sol[5]/50)*(f[0]-f[3])
        assert sp.limit(coeff, v, 0) == sp.Rational(3, 20)
    print(f"{n} states, symbolic base, derivative system and cubic coefficient passed.")


def numerical(n, p):
    with mp.workdps(85+5*p):
        q, mu, f, lam, amp, cost = fit(n, p)
        one, t = mp.ones(n, 1), mp.mpf(10)**(-p)
        tol = mp.mpf("1e-40")*t**3
        assert min(mu) > 0 and abs(sum(mu)-1) < tol
        assert mp.norm(q*one) < tol and mp.norm(mu.T*q) < tol
        assert abs(col(mu, f)) < tol and all(abs(s) == 1 for s in f)
        assert lam < 0 and abs(lam+1/t) < t and abs(amp) < t**3/2
        flows = mp.diag(mu)*q
        assert all((flows[i, j] == flows[j, i] == 0 or min(flows[i, j], flows[j, i]) > 0)
                   for i, j in combinations(range(n), 2))
        sf = mp.diag(mu)*f
        for x in (t, 3*t, mp.sqrt(t), mp.mpf(".13"), 1, 3):
            value = col(sf, mp.expm(q*x)*f)
            desired = (1-amp)*mp.exp(-x)*mp.cos(x)+amp*mp.exp(lam*x)
            assert abs(value-desired) < tol
        for z in (mp.mpf(".43"), 13, 1/t):
            value = col(sf, mp.lu_solve(z*mp.eye(n)-q, f))
            desired = (1-amp)*(z+1)/((z+1)**2+1)+amp/(z-lam)
            assert abs(value-desired) < tol
        print(f"{n}   {p:2}   {float(amp/t**3):.8f}   {float(cost):.6f}")
        return float(amp/t**3), float(cost)


def erasure():
    """Test the occupation correction and bounded entropy comparison."""
    rng = Random(83046)
    with mp.workdps(70):
        for _ in range(40):
            q = mp.matrix(6)
            for i, j in combinations(range(6), 2):
                q[i, j] = mp.mpf(rng.randrange(1, 61))/9
                q[j, i] = mp.mpf(rng.randrange(1, 61))/9
            q[5, 0] += mp.mpf(10)**rng.randrange(2, 11)
            for i in range(6):
                q[i, i] = -sum(q[i, :])
            mu = mp.lu_solve(mp.ones(6)-q.T, mp.ones(6, 1))
            P = mp.diag(mu)*q
            a = -q[5, 5]
            f = mp.matrix([1, 1, -1, -1, -1, 1])
            p = P[:5, :5]+P[:5, 5]*P[5, :5]/(mu[5]*a)
            masses = mu[:5, :]+P[:5, 5]/a
            y = mp.lu_solve(2*mp.eye(6)-q, f)
            residual = (2*mp.diag(masses)-p)*y[:5, :]-mp.diag(masses)*f[:5, :]
            for i in range(5):
                assert abs(residual[i]-P[i, 5]/a*(f[5]-f[i]+2*(y[i]-y[5]))) < mp.mpf("1e-54")
            assert mp.norm(p*mp.ones(5, 1))+mp.norm(p.T*mp.ones(5, 1)) < mp.mpf("1e-54")
            assert abs(sum(masses)-1) < mp.mpf("1e-54")
            internal = sum((P[i, j]-P[j, i])*mp.log(P[i, j]/P[j, i])
                           for i, j in combinations(range(6), 2) if f[i] == f[j])
            cap = mp.log(a)
            truncated = 0
            for i in range(5):
                for j in range(5):
                    if i != j and f[i] == f[j]:
                        z = min(cap, max(0, mp.log(p[i, j]/p[j, i])))
                        truncated += p[i, j]*z-p[j, i]*mp.expm1(z)
            twice = sum(P[i, 5]*P[5, j] for i in (2, 3, 4) for j in (2, 3, 4))/(mu[5]*a)
            assert truncated <= internal+cap*twice+mp.mpf("1e-54")
    print("40 occupation and entropy reductions passed.")


def run():
    for n in (6, 7):
        exact_system(n)
    erasure()
    print("n    p     C/t^3        entropy")
    for p in (6, 12, 24, 48):
        for n in (6, 7):
            numerical(n, p)
    print("All finite-resolution checks passed.")


if __name__ == "__main__":
    run()
