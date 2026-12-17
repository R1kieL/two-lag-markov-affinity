"""Interval proof for a pair of late readings in resolution.tex.

The only numerical steps in the sign analysis are polynomial identities,
finite interval comparisons, and power series with uniform Cauchy tails.
"""
from math import factorial, prod

import sympy as sp
from mpmath import iv, mp

iv.dps = 45
D = iv.mpf
ZERO = D(0)
LO, HI = ".4787224676324", ".4787224676325"
LATE = D([".4787", ".4788"])
VSTAR = D([".03983", ".03984"])
N = 56
TAIL = D(["-1e-23", "1e-23"])


def make_coefficients():
    s, a, u, w, v = sp.symbols("s a U w v")
    x = 2-w+v
    PA, PB = s*s+2*x*s+x, s**3+a*s*s+(2*u+w)*s+u
    P = (s**4+(a+2*x)*s**3+(2*u+2*x*a+x+w)*s**2
         +(x*a+(4*x+1)*u+2*w*x)*s+4*x*u)
    A = u-w*a+2-4*(1-w)-2*(1-w)**2
    K = u+2-a
    L = a+2*w-2
    assert sp.expand(PA*PB-x*(u+w*s)-s*P) == 0
    first, second = x/PA, (u+w*s)/PB
    residual = 1/s-(1-first)*(1-second)/(s*s*(1-first*second))-(s+1)/(s*s+2*s+2)
    num = v*s*(s+2)+(A+(L-2)*v)*(s+2)+4*K*(x-1)
    assert sp.cancel(residual*(s*s+2*s+2)*P-num) == 0
    assert sp.expand(num-(x-1)*(s*s+a*s+2*u)
                     -((w-1)*s+K+2*(w-1))*(s+2*x)) == 0

    shifted = ((s*s+2*s+2)*P).subs({s: s-2, a: a+sp.Rational(9, 2),
                                    u: u+sp.Rational(27, 8)})
    poly = sp.Poly(shifted, s).all_coeffs()[1:]
    variables = [v, a, u, w]

    def terms(expr):
        result = []
        for powers, c in sp.Poly(expr, *variables).terms():
            assert int(c*8) == c*8
            ids = tuple(i for i, n in enumerate(powers) for _ in range(n))
            result.append((ids, D(int(c*8))/8))
        return result
    return [[terms(f) for f in poly]]+[[terms(f.diff(q)) for f in poly] for q in variables]


POLYS = make_coefficients()


def coefficients(box, rows):
    return [[sum((c*prod(box[i] for i in ids) for ids, c in poly), ZERO)
             for poly in line] for line in POLYS[:rows]]


def taylor(box, rows):
    jac = coefficients(box, rows)
    co = [[D(int(i == 0))] for i in range(rows)]
    for n in range(1, N+1):
        ids = range(min(n, 6))
        for i in range(rows):
            val = -sum(jac[0][j]*co[i][n-1-j] for j in ids)
            if i:
                val -= sum(jac[i][j]*co[0][n-1-j] for j in ids)
            co[i].append(val)
    return co


def enclose(box, time, gradient=True):
    """Return Xi and M, followed by their parameter derivatives."""
    factor = D(1)
    rows = 5 if gradient else 1
    co = taylor(box, rows)
    data = [[row[0]+TAIL, TAIL, TAIL, TAIL] for row in co]
    for n in range(1, N+1):
        factor = factor*time/(n+5)
        for i in range(rows):
            val = factor*co[i][n]
            for j in range(min(n+1, 4)):
                data[i][j] += val
                val *= n-j
    _, a, d, w = box
    f, f1, f2, f3 = data[0]
    if not f > 0:
        return None
    z, q, r = f1/f, f2/f, f3/f
    p, h, k = 5+z, -5+q-z*z, 10+r-3*q*z+2*z**3
    if not h < 0:
        return None
    l = k/h
    eta = D(28)/5
    xi = (2*p+l)/time+a-D("1.5")+2*w
    m = (p*(p+l)-h)/time**2-4*(d-a+D(".875"))-eta*xi
    result = [xi, m]
    for i, row in enumerate(data[1:]):
        dz, dq, dr = [(row[j]-row[0]*value)/f for j, value in enumerate((z, q, r), 1)]
        dh = dq-2*z*dz
        dk = dr-3*dq*z-3*q*dz+6*z*z*dz
        dl = (dk-dh*l)/h
        offset = (0, 1, 0, 2)[i]
        dx = (2*dz+dl)/time+offset
        dm = ((2*p+l-2*eta*time)*dz+(p-eta*time)*dl-dh)/time**2
        dm += (0, 4, -4, 0)[i]-eta*offset
        result.append((dx, dm))
    return result


def bisect(block, i):
    val = block[i]
    return [block[:i]+[D(pair)]+block[i+1:]
            for pair in ((val.a, val.mid), (val.mid, val.b))]


def certify_kernel():
    for wide in (True, False):
        box = [D([0, "1.6" if wide else ".16"]), D(["-.5", 1]),
               D(["-1.125", ".625"]), D([0, ".6"])]
        stack = [(box, 0)]
        count = 0
        while stack:
            block, level = stack.pop()
            count += 1
            result = enclose(block, LATE, not wide)
            if result is not None:
                if wide and result[0] > 11:
                    continue
                if (not wide and result[0] > 14 and abs(result[2][0]) < 3
                        and abs(result[2][1]) < 14 and all(abs(dx) < 6 for dx, _ in result[3:])
                        and all(abs(dm) < 9 for _, dm in result[3:5]) and result[5][1] < 9):
                    continue
            if level >= 16:
                raise ArithmeticError("Unresolved kernel box")
            axis = ((0, 1, 3, 2) if wide else (1, 3, 2, 0))[level % 4]
            stack.extend((child, level+1) for child in bisect(block, axis))
        print(f"Kernel bounds passed on {count} nodes, wide={wide}.")

    def serial(v, t):
        return enclose([v, ZERO, ZERO, ZERO], t, False)

    # Xi is positive and v Xi is increasing. The same enclosure works for
    # every time between the two endpoints.
    bound = D([LO, HI])
    assert VSTAR.a*serial(VSTAR.a, bound)[0] < D(".625")
    assert VSTAR.b*serial(VSTAR.b, bound)[0] > D(".625")
    for endpoint, side in [(LO, 1), (HI, -1)]:
        t = D(endpoint)
        value = VSTAR
        for _ in range(15):
            value = D(".625")/serial(value, t)[0]
        assert side*serial(value, t)[1] > 0
    print("Stationary contact strictly between", LO, "and", HI)

def serial_curve(r, v, time):
    """R, its v-derivative and its second time derivative via Horner."""
    a = 6*r
    d = D(27)/8*((1+r)**2-1)
    c, cv = taylor([v, a, d, ZERO], 2)
    k = d-a+D(".875")
    A = d-D(".625")
    # R = v(20 f + 10 t f' + t^2 f'') + [A+(a-1.5)v] t(5f+t f')
    #     + 4 K (1+v) t^2 f, with a and d measured from the serial point.
    g = [val*120/factorial(i+5) for i, val in enumerate(c)]+[ZERO]*2
    gv = [val*120/factorial(i+5) for i, val in enumerate(cv)]+[ZERO]*2
    value, deriv, second = ZERO, ZERO, ZERO
    for i in range(N+2, -1, -1):
        q = (i+5)*(i+4)
        co = (v*q*g[i]+(A+(a-D("1.5"))*v)*(i+4)*g[i-1]
              +4*k*(1+v)*g[i-2])
        diff = (v*q*gv[i]+(A+(a-D("1.5"))*v)*(i+4)*gv[i-1]+4*k*(1+v)*gv[i-2]
                +q*g[i]+(a-D("1.5"))*(i+4)*g[i-1]+4*k*g[i-2])
        value = value*time+co
        deriv = deriv*time+diff
        if i >= 2:
            second = second*time+i*(i-1)*co
    return value+TAIL, deriv+TAIL, second+TAIL


def serial_signs():
    stack = [([D([0, ".089"]), D(["-.12", ".12"]), D([0, ".48"])], 0)]
    count = 0
    while stack:
        box, level = stack.pop()
        count += 1
        r, v, t = box
        y, dv, d2 = serial_curve(r, v, t)
        if (dv > 0 and d2 > 0 and (v.a > D("-.12") or y < 0)
                and (v.b < D(".12") or y > 0)):
            continue
        if level > 15:
            raise ArithmeticError("Unresolved serial box", box, y, dv, d2)
        stack.extend((child, level+1) for child in bisect(box, (1, 2, 0)[level % 3]))
    print("Serial sign tests passed in", count, "nodes.")


def finite_bounds():
    # Uniform Cauchy disk for both the contact and the full serial family.
    box = [D(["-.12", "1.6"]), D(["-.5", 1]), D(["-1.125", ".63"]), D([0, ".6"])]
    for row in coefficients(box, 5):
        assert sum(abs(c)/D(12)**(i+1) for i, c in enumerate(row)) < D(".5")
    # The intercept and slope tests use at most four powers of n+6.
    # The ratio of the majorant terms beyond n=56 is below one half.
    assert 2*10**6*6**57*120*63**4*10**23 < factorial(62)
    assert D(27)/8*((1+D(".089"))**2-1) < D(".63")
    assert iv.sqrt(D(32)/27)-1 < D(".089")

    lo, hi = LATE.a, LATE.b
    R = iv.exp(-hi)*iv.cos(hi)-1+hi
    I1 = lo-2+(2+lo)*iv.exp(-lo)
    z = iv.sqrt(6)

    def integrated(a):
        return (iv.exp(-a*lo)-1+a*lo)/(a*a)

    I3 = 3*(integrated(3-z)-integrated(3+z))/(2*z)
    assert R < D(".0287") and I1 > D(".0144") and I3 > D(".029")
    assert (R-I1)/(1-2*I1/lo) < D(".0152")
    assert 2*iv.exp(-hi/2)-1 > iv.exp(-lo)*iv.cos(lo)
    assert iv.exp(-hi)*(iv.cos(hi)-iv.sin(hi)) > D(".26")
    assert iv.exp(-(2-iv.sqrt(2))*hi) > D(".75")
    assert 2*iv.sin(hi)/(iv.cos(hi)+iv.sin(lo)) < D(".7")
    rate = 9
    moment = (lo**2-4*lo/rate+D(6)/rate**2
              -iv.exp(-lo*rate)*(2*lo/rate+D(6)/rate**2))
    bound = D(80)/81*D(8)/9*iv.exp(-D(9)/16*hi/3)*moment/4
    assert bound > D(".017")
    assert D("6.5")*D(".48") < iv.pi
    assert 1/D(".48")-D("2.5")*iv.cot(D("1.2")) < D("1.2")
    assert D(".31")*(14-D(".04")*3) > 4+D(".04")*6
    assert 9+14*D(".31") < 14
    print("Cauchy tails, area restrictions and analytic constants passed.")


def matrix_diagnostic():
    """Check both critical times against the five physical states directly."""
    with mp.workdps(65):
        masses = [mp.mpf(1)]*2+[mp.mpf(2)/3]*3
        f = mp.matrix([1, 1, -1, -1, -1])
        weights = mp.diag(masses)/4

        def differences(t, v):
            Q = mp.zeros(5)
            for i, mass in enumerate(masses):
                back = 1+v if i == 0 else 0
                j = (i+1) % 5
                Q[i, j] = (1+back)/mass
                Q[j, i] = back/masses[j]
            for i in range(5):
                Q[i, i] = -sum(Q[i, j] for j in range(5))
            assert mp.norm(mp.matrix(masses).T*Q) < 100*mp.eps
            val = mp.expm(t*Q)*f
            return tuple((f.T*weights*Q**j*val)[0]-mp.re((-1+mp.j)**j*mp.exp((-1+mp.j)*t))
                         for j in range(3))

        root = mp.findroot(lambda u: differences(u, 0)[0], mp.mpf(".93"))
        t, v = mp.findroot(lambda a, b: differences(a, b)[:2], (mp.mpf(".48"), mp.mpf(".04")))
        assert mp.mpf(".930474576040") < root < mp.mpf(".930474576041")
        assert mp.mpf(LO) < t < mp.mpf(HI) and mp.mpf(".03983") < v < mp.mpf(".03984")
        assert abs(differences(root, 0)[0]) < mp.mpf("1e-52") and differences(root, 0)[1] > 0
        value, slope, curvature = differences(t, v)
        assert abs(value)+abs(slope) < mp.mpf("1e-52") and curvature > 0
        print("Direct matrix diagnostic, first zero", mp.nstr(root, 25),
              "contact", mp.nstr(t, 25), "v", mp.nstr(v, 25))


if __name__ == "__main__":
    finite_bounds()
    certify_kernel()
    serial_signs()
    matrix_diagnostic()
