"""Symbolic checks of the sharp lower bounds and the square lift.

Companion to Sections 24-42 and 53-54 of resolution.tex. All arithmetic is exact.
The limiting inequalities, sign arguments and compactness steps are analytic.
"""
import sympy as sp


def clean(matrix):
    return matrix.applyfunc(sp.factor)


def change(eye, i, j):
    return eye[:, i]*(eye[j, :]-eye[i, :])


def factorization():
    # Noncommuting first-order terms in Section 30, in coordinates with
    # the new mass matrix removed on the left. u,v,w stand for M^-1 U,V,W.
    b, u, v, w = sp.symbols("B u v w", commutative=False)
    s, a = sp.symbols("s a")
    signed = b+a*(-b*u-v*b+b*w*b)
    left = 1+a*(v-s*w)
    right = 1+a*(u-w*b)
    for diff in (left*(s-signed)*right-(s-b+a*(s*(u+v)-s*s*w)),
                 right-a*w*(s-signed)-(1+a*(u-s*w))):
        for order in (0, 1):
            assert sp.expand(diff).coeff(a, order) == 0
    print("Signed resolvent factors through first order")


def bypasses():
    for n, base, expected in [
        (4, {(0, 1), (1, 2), (2, 3), (3, 0)},
         [{(0, 2), (3, 1)}, {(1, 3), (2, 0)}]),
        (5, {(0, 1), (1, 2), (2, 3), (2, 4), (3, 2), (3, 4), (3, 0), (4, 0)},
         [{(0, 2), (3, 1), (4, 1)}, {(1, 3), (1, 4), (2, 0)}]),
    ]:
        for k in range(2):
            assert {(i, j) for i, l in base for m, j in base
                    if l == m and int(l >= 2) == k and i != j
                    and (i, j) not in base} == expected[k]
    print("Exceptional two-edge paths in both orientations")


def rare_exit():
    u, w, r, z, h, a = sp.symbols("u w r z xi a")
    s = u+w
    n, H = 1+u-r, 1+s
    j, k, l, b, c = sp.symbols("q23 q32 q34 q42 q43")
    killed = sp.Matrix([[1+u, -j, -r], [-k, 1+w, -l], [-b, -c, 1+z]])
    p = (a*sp.eye(3)+killed).det()
    formula = s*z**2+(w-z)*r*b+(u-z)*l*c+j*l*b+k*r*c
    assert sp.expand((z*sp.diff(p, a)-p).subs(a, -1)-formula) == 0

    I = sp.eye(5)
    f = sp.Matrix([1, 1, -1, -1, -1])
    F = sp.diag(*f)
    pi = sp.Matrix([1, 1, (1+w)/H, n/H, (s+r)/H])/4
    B2 = sp.zeros(5)
    B2[0, 1], B2[1, 2], B2[4, 0] = 1/(1+h), 1/(1-h), 1+z
    B2[2, 3], B2[2, 4] = n, r
    B2[3, 0], B2[3, 2] = (1-r*(1+z))/n, (u*w+s*z)/n
    B2[3, 4] = 1+w-B2[3, 0]-B2[3, 2]
    for i in range(5):
        B2[i, i] = -sum(B2[i, :])
    B = clean(B2.subs({h: 0, z: 0}))
    g = clean((B+I)*f)
    d = sp.Matrix([-1, 1, -1, 1-2*u/n, 1])
    assert clean(pi.T*B) == sp.zeros(1, 5)
    assert clean((B+I)*g+f) == sp.zeros(5, 1)
    assert clean((B+2*I)*d) == sp.zeros(5, 1)
    assert sp.factor((pi.T*F*d)[0]) == 0
    assert sp.factor(B.charpoly(a).as_expr()-a*(a+2)*(a+H)*((a+1)**2+1)) == 0
    fifth = sp.Matrix([-s, s**2, -s**3, (w*s**3-r)/n, 1])
    assert clean((B+H*I)*fifth) == sp.zeros(5, 1)
    assert sp.factor((pi.T*F*fifth)[0]+s*(1-s)/2) == 0

    masses = sp.Matrix([1+h, 1-h, (1+w)/(H-s*z), n/(H-s*z),
                        (s+r+(r-s)*z)/((1+z)*(H-s*z))])
    assert clean(masses.T*B2) == sp.zeros(1, 5)
    assert sp.factor(sum(masses)-4-2*s*z**2/((1+z)*(H-s*z))) == 0
    assert sp.factor((-2*I-B2).det(method="domain-ge")
                     -4*h*h*(1-z)*(1-s*(1+z))/(1-h*h)) == 0
    assert sp.factor(sp.diff(B.charpoly(a).as_expr(), a).subs(a, -2)-4*(1-s)) == 0
    Z = clean(((B2+I)**2+I)*f)
    assert clean(Z-sp.Matrix([-2*h*h/(1-h*h), 2*h*h/(1-h)**2, 0,
                              -2*z*z*(s-r)/n, -2*z*z])) == sp.zeros(5, 1)

    Y, P = sp.Matrix([1, 0, 1, u/n, 0]), sp.Matrix([1, 2, 1, u/n, 0])
    assert clean(B*Y+F*B*f+sp.ones(5, 1)) == sp.zeros(5, 1)
    assert clean(B*P+F*d) == sp.zeros(5, 1)
    system = (-2*I-B).T.col_join(d.T)
    psi = sp.Matrix(next(iter(sp.linsolve((system, (F*pi).col_join(sp.zeros(1, 1)))))))

    def linear(pair):
        V = change(I, *pair)
        var = V*g+(I+B)*V*f
        slope = (pi.T*V*Y+pi.T*F*V*f)[0]
        pairing = (pi.T*V*P+psi.T*V*d)[0]
        return clean(var.col_join(sp.Matrix([4*slope, 4*pairing])))

    columns = {(i, j): linear((i, j)) for i in range(5) for j in range(5) if i != j}
    columns["free"] = -d.col_join(sp.zeros(2, 1))
    columns["xi2"] = sp.Matrix([-2, 2, 0, 0, 0, 0, -2])
    columns["z2"] = sp.Matrix([0, 0, 0, -2*(s-r)/n, -2, 2*s/H, 0])
    basic = sp.Matrix.hstack(*(columns[pair] for pair in [(0, 1), (2, 4), (3, 2), "free"]))
    assert sp.factor(basic[:4, :].det()+8*(1-r)/n) == 0
    half = sp.Rational(1, 2)
    U = sp.Matrix([[0, 1, 0, 0],
                   [half, (1-r)/(2*H), -(1+w)/(2*H), -n/(2*H)],
                   [half, (r+2*s-3)/(2*(s-1)), (w-1)/(2*(s-1)), n/(2*(s-1))]])
    assert clean(U*basic[:4, :]-basic[4:, :]) == sp.zeros(3, 4)
    scale = sp.diag(-half, -half, -half/2)
    K = {key: clean(scale*(col[4:, :]-U*col[:4, :])) for key, col in columns.items()}
    for key in [(0, 1), (1, 2), (2, 3), (2, 4), (3, 0), (3, 2), (3, 4), (4, 0), "free"]:
        assert K[key] == sp.zeros(3, 1)
    for i, j, ratio in [
        ((1, 3), (1, 4), (1-r)/n), ((2, 0), (1, 4), 1), ((4, 3), (4, 2), u/n),
        ("z2", (4, 2), 1), ("xi2", (1, 0), 1),
    ]:
        assert clean(K[i]-ratio*K[j]) == sp.zeros(3, 1)
    # The two H' columns have the same limit but have distinct linear corrections.
    assert clean(K[0, 3]-K[0, 4]+sp.Matrix([0, u/n, u/n])) == sp.zeros(3, 1)
    keys = [(0, 2), (0, 3), (0, 4), (1, 0), (1, 4), (2, 1), (3, 1), (4, 1), (4, 2)]
    assert sp.Matrix.hstack(*(K[i] for i in keys)).subs({u: 0, w: 0, r: 0}) == sp.Matrix([
        [1, 1, 1, 1, 1, 1, 0, 1, 1],
        [1, 2, 2, 0, 1, 2, 1, 0, 0],
        [0, 1, 1, 1, 1, 0, 0, 0, 0],
    ])
    print("Rare exit, five slow eigenvalues, two quadratic defects and all elimination columns")


def square():
    p, q, h, x, y, w, z, delta, a = sp.symbols("p q H X Y W z delta a")
    f = sp.Matrix([1, 1, -1, -1])
    g = sp.Matrix([1, -1, -1, 1])
    F = sp.diag(*f)
    d, r = F*g, sp.Matrix([h, x, y, w])
    pi, I = sp.ones(4, 1)/4, sp.eye(4)
    B, V = sp.zeros(4), z*change(I, 3, 1)
    for i, rate in enumerate([p, p, q, q]):
        step = change(I, i, (i+1) % 4)
        B += step
        V += rate*step+r[i]*change(I, i, (i+3) % 4)
    G = (sp.ones(4, 1)*pi.T-B).inv()
    stationary = pi.T*V*G
    mean = (4*stationary*f)[0]
    assert sp.expand(mean+2*(p-q)+(g.T*r)[0]) == 0
    right = ((a-1)*I-B).inv()
    derivative = stationary*F*right*f+pi.T*F*right*V*right*f
    e, o = h+y, x+w
    A = (-2*(p+q)-3*e+o-2*z)/4
    B1, C = 2*A+2*e+z, o-e-A
    assert sp.factor(derivative[0]*(a*a+1)**2-A*a*a-B1*a-C) == 0
    left = (d.T*V*(g-f))[0]/8
    assert sp.expand(2*left-(g.T*r)[0]-z-mean/2) == 0
    rows = sp.Matrix([mean, A, B1-2*delta, C])
    for mid in (False, True):
        eqs = rows.col_join(sp.Matrix([left])) if mid else rows
        params = (p, q, w, z, y) if mid else (p, q, w, z)
        jac = eqs.jacobian(params)
        assert jac.det() != 0
        solution = dict(zip(params, -jac.inv()*eqs.subs(dict.fromkeys(params, 0)), strict=True))
        assert sp.expand((w-h-y+x).subs(solution)) == 0
        assert sp.expand((z-2*delta+2*(h+y)).subs(solution)) == 0
        assert sp.expand((left-delta+x+y).subs(solution)) == 0
        if mid:
            assert sp.expand(solution[y]-delta+x) == 0
    print("Four-state transform, hidden projection and both five-state lift Jacobians")


def square_defects():
    # Signed curvature and the two row tests in Sections 38-39. Include
    # all four skips, both mass defects and order-two forward perturbations.
    u, v, a = sp.symbols("u v a")
    f = sp.Matrix([1, 1, -1, -1])
    F, I = sp.diag(*f), sp.eye(4)
    h, x, y, w = reverse = sp.symbols("H X Y W")
    skip = sp.symbols("s0:4")
    forward = sp.symbols("p0:4")
    bias = [u, -u, v, -v]
    Q = sp.zeros(4)
    for i in range(4):
        Q += (1-a*bias[i]+a**2*forward[i])*change(I, i, (i+1) % 4)
        Q += a**2*(reverse[i]*change(I, i, (i-1) % 4)
                   + skip[i]*change(I, i, (i+2) % 4))
    Z = ((Q+I)**2+I)*f
    rows = sp.expand((Z[1]-Z[3])/2)
    assert sp.expand(rows.coeff(a, 2)-u*u-v*v-sum(reverse)-sum(skip)) == 0
    # Use sign-changing paths for curvature. Both crossing factors cannot
    # be order one on the same vertex so mass changes enter at higher order.
    cross = (Q-F*Q*F)/2
    curvature = sp.expand(sum(cross**2))
    assert sp.expand(curvature.coeff(a, 2)-2*(h+y)-sum(skip)) == 0
    print("Square row and curvature identities through second order")


def two_roots():
    # Eliminate the last vertex in the two ways used in Sections 53-54.
    z = sp.Symbol("z")
    G = sp.Matrix(3, 3, sp.symbols("g0:9"))
    M = G[:2, :2]+G[:2, 2]*G[2, :2]/(z-G[2, 2])
    assert sp.factor((z-G[2, 2])*(z*sp.eye(2)-M).det()-G.charpoly(z).as_expr()) == 0
    T = G.inv()
    U = G[:2, :2].det()
    for i, j in [(0, 1), (1, 0)]:
        assert sp.factor(-T[i, j]+T[i, 2]*T[2, j]/T[2, 2]-G[i, j]/U) == 0
    print("Schur factorization and both direct plus indirect rates")


if __name__ == "__main__":
    factorization()
    bypasses()
    rare_exit()
    square()
    square_defects()
    two_roots()
