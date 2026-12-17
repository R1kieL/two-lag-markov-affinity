"""Proof checks and numerical diagnostics for the moving-horizon theorems.

The contact derivatives are enclosed directly from a five-state generator.
Only the section marked diagnostics uses non-interval numerics.
"""
from math import factorial

import sympy as sp
from mpmath import iv, mp

from verify_design import check_fit, col, modes, r as target
from verify_four import base


def serial(x, r, one, xi=0, k=1, d=0):
    """Cyclic stationary flows on the five-state model of Section 111."""
    masses = [one, one+xi, 2*one/3, 2*one/3, 2*one/3-xi]
    Q = [[0]*5 for _ in range(5)]
    for i, back in enumerate([one+x, d, r, r, d]):
        j = (i+1) % 5
        Q[i][j] = (k+back)/masses[i]
        Q[j][i] = back/masses[j]
    for i in range(5):
        Q[i][i] = -sum(Q[i])
    return Q


def tilt():
    # Differentiate in a signed direction with the stationary law included.
    xi, k, d, x = sp.symbols("xi k d x")
    raw = sp.Matrix(serial(x, 0, sp.S.One, xi, k, d))
    origin = {xi: 0, k: 1, d: 0, x: 0}
    q = raw.subs(origin)
    pi = sp.Matrix([[sp.Rational(1, 4)]*2+[sp.Rational(1, 6)]*3])
    one, f = sp.ones(5, 1), sp.Matrix([1, 1, -1, -1, -1])

    def response(j):
        dp = -pi*j*(q+one*pi).inv()
        assert dp*one == sp.zeros(1, 1) and dp*q+pi*j == sp.zeros(1, 5)
        F = sp.diag(*f)
        val, diff = f, sp.zeros(5, 1)
        coeffs = [(dp*f)[0]]
        for _ in range(3):
            val, diff = q*val, q*diff+j*val
            coeffs.append((dp*F*val+pi*F*diff)[0])
        return sp.Matrix(coeffs), dp

    control = [raw.diff(p).subs(origin) for p in (xi, k, d, x)]
    signed = sp.zeros(5)
    signed[4, 0], signed[4, 1] = sp.S.Half, -sp.S.Half
    jac = sp.Matrix.hstack(*[response(j)[0] for j in control])
    adjust = -jac.inv()*response(signed)[0]
    j = signed+sum((v*mat for v, mat in zip(adjust, control)), sp.zeros(5))
    test, dp = response(j)
    assert test == sp.zeros(4, 1)
    assert adjust == sp.Matrix([-sp.S.One/12, -sp.S(11)/120, sp.S.One/15, -sp.S(11)/24])
    assert sum(abs(t) for t in dp) < 1
    return j, dp


def contact_checks():
    iv.dps = 48
    D = iv.mpf
    # Through three time derivatives the maximum row-sum tail of the enlarged system
    # is bounded by the following rational geometric majorant.
    N = 96
    assert 2*12**(N+3)*10**32 < factorial(N)
    tail = D(["-1e-32", "1e-32"])
    f = iv.matrix([1, 1, -1, -1, -1])
    weights = iv.matrix([[D(1)/4, D(1)/4, -D(1)/6, -D(1)/6, -D(1)/6]])

    j, dp = tilt()

    def interval(a):
        return D(int(a.p))/int(a.q)

    J = iv.matrix([[interval(val) for val in row] for row in j.tolist()])
    signed = iv.matrix([[interval(val)*f[i] for i, val in enumerate(dp)]])

    def enclose(box_t, box_x):
        t, x = D(box_t), D(box_x)
        Q = iv.matrix(serial(x, 0, D(1)))
        base = iv.matrix(serial(0, 0, D(1)))
        Qx = iv.matrix(serial(1, 0, D(1)))-base
        Qr = iv.matrix(serial(0, 1, D(1)))-base
        for i in range(5):
            row = sum(abs(Q[i, j]) for j in range(5))
            for mat in (Qx, Qr, Qx*2, J):
                assert row+sum(abs(mat[i, j]) for j in range(5)) < 12
        p, px, pr = f, iv.zeros(5, 1), iv.zeros(5, 1)
        pxx, pj = iv.zeros(5, 1), iv.zeros(5, 1)
        Y, X, R, XX, V = p, px, pr, pxx, pj
        for n in range(1, N+1):
            pxx = (Q*pxx+2*Qx*px)*t/n
            pj = (Q*pj+J*p)*t/n
            XX, V = XX+pxx, V+pj
            px = (Q*px+Qx*p)*t/n
            pr = (Q*pr+Qr*p)*t/n
            p = (Q*p)*t/n
            Y, X, R = Y+p, X+px, R+pr

        def read(vector):
            return (weights*vector)[0]+tail

        slope = read(Q*Y)+iv.exp(-t)*(iv.sin(t)+iv.cos(t))
        curvature = read(Q*Q*Y)-2*iv.exp(-t)*iv.sin(t)
        dx, dr = read(X), read(R)
        dt_x, dt_r = read(Q*X+Qx*Y), read(Q*R+Qr*Y)
        corrected = read(V)+(signed*Y)[0]+tail
        return slope, curvature, dx, dr, dt_r-dt_x*dr/dx, dt_x, read(XX), corrected

    first = enclose([".930474576040", ".930474576041"], 0)
    second = enclose([".4787224676324", ".4787224676325"], [".03983", ".03984"])
    assert all(first[i] > D(bound) for i, bound in [(0, ".004"), (2, ".023"), (3, ".046")])
    assert all(second[i] > D(bound) for i, bound in [(1, ".0025"), (2, ".007"), (4, ".016")])
    ratio = 5*first[2]/(32*first[0])
    assert D(".88925") < ratio < D(".88926")
    a, b = D(5)/32, -D(41)/320
    bend = b*first[2]+a*a*first[6]/2-a*ratio*first[5]+ratio**2*first[1]/2
    assert D(".11048") < bend/first[0] < D(".11050")
    assert D("-.00649") < first[7] < D("-.00646")
    reach = -3*a*first[7]/first[0]/((a/2)**(D(2)/3))
    assert D("4.0161") < reach < D("4.0163")
    print("Negative displacement covered by the split", iv.nstr(reach, 10))
    print("Bend coefficient", iv.nstr(bend/first[0], 10),
          "signed response", iv.nstr(first[7], 10))
    assert iv.exp(-D(".4788"))*(1-iv.exp(-2*iv.sqrt(6)*D(".4787")))/(2*iv.sqrt(6)) > D(".07")
    print("Single crossing derivatives and contact transversality passed.")
    print("Critical shortfall ratio", iv.nstr(ratio, 12))


def scales():
    # R=log(1/n) and U=log R are treated as independent formal variables.
    E, R, U, L = sp.symbols("E R U L")
    T = (E-R)/3
    rare = E/6+(R+U)/4
    qlog = (5*R+3*U)/8
    assert sp.expand(T/2+2*qlog/3-rare) == 0
    assert sp.expand(rare-E/6-2*qlog/5-U/10) == 0
    assert sp.expand(T-E/3+8*qlog/15-U/5) == 0
    balance = {R: (2*E-3*U)/7}
    assert sp.expand((T-rare).subs(balance)) == 0
    assert sp.expand(qlog.subs(balance)-5*E/28-3*U/28) == 0
    assert sp.expand(rare.subs(balance)-5*E/21-U/7) == 0
    assert sp.expand((T+R)/2-E/6-R/3) == 0
    # P=4A/3-log A is where the noise-limited rare cost meets E/6+A/3.
    assert sp.expand(rare.subs(R, 4*L/3-U)-E/6-L/3) == 0
    assert sp.expand(rare.subs(R, E/4)-11*E/48-U/4) == 0
    Y = (E-L)/4
    assert sp.expand(Y+L/2-E/4-L/4) == 0
    assert sp.expand(Y/2+2*L/3-E/8-13*L/24) == 0
    assert sp.Rational(5, 32)/6 == sp.Rational(5, 192)
    x = sp.symbols('x')
    B = sp.Matrix(serial(x, 0, sp.S.One))
    pi = sp.Matrix([[sp.Rational(1, 4)]*2+[sp.Rational(1, 6)]*3])
    f = sp.Matrix([1, 1, -1, -1, -1])
    derivs = [sp.expand((pi*sp.diag(*f)*B**j*f)[0]-sp.re((-1+sp.I)**j)) for j in (3, 4, 5)]
    assert derivs[0] == x and derivs[1] == -sp.Rational(5, 8)-8*x-2*x**2
    assert derivs[2].subs(x, 0) == sp.Rational(141, 16)
    assert 2*sp.Rational(5, 32)-derivs[2].subs(x, 0)/20 == -sp.Rational(41, 320)
    # Negative third divided differences on two grids differ by c
    # times the positive fourth divided difference.
    h, c, a, b = sp.symbols("h c a b")

    def dd(knots, data):
        if len(knots) == 1:
            return data[0]
        return (dd(knots[1:], data[1:])-dd(knots[:-1], data[:-1]))/(knots[-1]-knots[0])

    knots, data = [0, h, 2*h, 3*h, c], [1, a, a*a, a**3, b]
    m = (1-a)**3/(6*h**3)
    assert sp.factor(dd(knots[:-1], data[:-1])+m) == 0
    assert sp.factor(c*dd(knots, data)-m-dd(knots[1:], data[1:])) == 0
    print("All balance identities and the nonuniform multiplier passed.")


# Numerical diagnostics. Solve with the poles, then check the physical matrix
# exponential, including the fast mode, without reusing those poles.
def physical(rates, origin, theta, step, bias=None):
    block = mp.zeros(6)
    block[:5, :5] = mp.matrix(rates)
    block[origin, 5] = mp.mpf(".5") if bias is None else bias
    block[5, 0], block[5, 1], block[5, 5] = -theta, theta, -1/step
    transform = mp.eye(6)
    transform[5, 0] = transform[0, 5] = 1
    transform[5, 5] = -1
    q = transform*block*transform**-1
    one = mp.ones(6, 1)
    mu = mp.lu_solve(one*one.T-q.T, one)
    return q, mu, mp.matrix([1, 1, -1, -1, -1, 1])


def verify_fit(label, build, eq, guess, knots, tol):
    params = tuple(mp.matrix(guess))
    for _ in range(14):
        residual = eq(*params)
        if mp.norm(residual, mp.inf) < tol**2:
            break
        params = tuple(mp.matrix(params)-mp.lu_solve(mp.jacobian(eq, params), residual))
    q, mu, f = build(*params)
    assert all(q[i, j] >= 0 and (q[i, j] > 0) == (q[j, i] > 0)
               for i in range(6) for j in range(6) if i != j)
    cost, err = check_fit(q, mu, f, knots, tol)
    expected = {"four": "27.612899", "contact": "26.441649", "ratio": "21.885590",
                "rare": "26.018308", "shift": "55.869075", "negative": "55.577765"}
    assert abs(cost-mp.mpf(expected[label])) < mp.mpf("5e-7")
    assert err/tol < (mp.mpf(".016") if label == "rare" else mp.mpf("1e-50"))
    print(label, "cost", mp.nstr(cost, 14), "max error / eps", mp.nstr(err/tol, 9))
    return cost, err/tol


def serial_fit(label):
    D = mp.mpf
    eps = D("1e-48")
    star = D(".9304745760408918364705309")
    dagger = D(".478722467632485507835128")
    bias = None
    if label == "four":
        short = D("1e-4")
        h = mp.root(eps, 3)*short**(-D(8)/15)*(-mp.log(short))**(-D(1)/5)
        step = 4*h*mp.root(short, 3)
        late = [star-short]
        guess = [0, 1, step/64, short/20, -D(".003")]
    elif label == "contact":
        short = D("1e-5")
        h = mp.root(eps/short, 3)
        step = 4*h
        late = [dagger-short-h, dagger-short]
        guess = [0, 1, step/64, short/6, -D(".16"), D(".039835")]
    elif label == "ratio":
        c = 1/(-mp.log(eps))
        h = mp.root(eps/c, 4)
        step = 4*h*mp.root(c, 3)
        late = [c, star-c]
        guess = [0, 1, step/64, c/100, -D(".03"), 5*c/32]
    elif label in ("shift", "negative"):
        eps = D("1e-84")
        c = 1/(1000*mp.log(eps)**2)
        h = mp.root(eps/c, 4)
        step = 4*h*mp.root(c, 3)
        weights = mp.matrix([[D(1)/4, D(1)/4, -D(1)/6, -D(1)/6, -D(1)/6]])
        sign = mp.matrix([1, 1, -1, -1, -1])

        def ref(z, x):
            B = mp.matrix(serial(x, 0, D(1)))
            return (weights*mp.expm(z*B)*sign)[0]-target(z)

        xc = mp.findroot(lambda x: ref(c, x), 5*c/32)
        dc = mp.findroot(lambda t: ref(t, xc), star)
        root = mp.findroot(lambda t: ref(t, 0), star)
        ratio = 5*mp.diff(ref, (root, 0), (0, 1))/(32*mp.diff(ref, (root, 0), (1, 0)))
        late = [c, dc-6*ratio*h]
        guess = [0, 1, step/2000, step/1000, -D(15)/2048, xc+30*h/32]
        if label == "negative":
            bias, M = D("1.4995"), D(".4278")
            step = M*h*mp.root(c, 3)
            late[1] += 4*h*mp.root(c, 3)
            gamma = D(15)/(32*M**3)
            guess = [-gamma*step/12, 1-11*gamma*step/120, gamma*step/15,
                     step/500, -gamma/(2*bias), xc+30*h/32-11*gamma*step/24]
    else:
        raise ValueError(label)
    knots = [h, 2*h, 3*h]+late

    def build(xi, k, d, r, theta, *x):
        inc = x[0] if x else short/20
        rates = serial(inc, r, D(1), xi, k, d)
        return physical(rates, 4, theta, step, bias)

    def equations(*params):
        q, mu, f = build(*params)
        poles = modes(q, mu, f)
        return mp.matrix([col(mu, f)]+[
            mp.re(sum(weight*mp.exp(lam*y) for lam, weight in poles))-target(y)
            for y in knots])

    return verify_fit(label, build, equations, guess, knots, eps)


def rare_fit():
    D = mp.mpf
    eps, short = D("1e-48"), D("1e-5")
    h = mp.root(eps/short, 3)
    p = D("1e-6")
    v, step, x = 1/(-mp.log(p)), mp.root(eps, 3)/2, p*(-mp.log(p))/8
    d = D(".478722467632485507835128")-short
    knots = [h, 2*h, 3*h, d-eps/p, d]

    def build(xi, k, reverse, y):
        _, rates = base(v, x, y, D(1), xi, k, reverse, step+p*p)
        return physical(rates, 3, -D(".25"), step)

    def equations(*params):
        q, mu, f = build(*params)
        poles = modes(q, mu, f)
        fast = min(poles, key=lambda pair: mp.re(pair[0]))
        poles.remove(fast)
        return mp.matrix([col(mu, f)]+[
            mp.re(sum(weight*mp.exp(lam*y) for lam, weight in poles)-(1-fast[1])*target(y))
            for y in knots[1:4]])

    return verify_fit("rare", build, equations, [0, 1, step/32, x], knots, eps)


if __name__ == "__main__":
    contact_checks()
    scales()
    with mp.workdps(157):
        for label in ("four", "contact", "ratio"):
            serial_fit(label)
        rare_fit()
    with mp.workdps(260):
        serial_fit("shift")
        serial_fit("negative")
