"""Exact and interval checks for the five-reading displacement law.

No fitting code or input from the search program is imported. A witness
contains integer masses and flows in units of 10**(-160). Root guesses
are untrusted and independently enclosed before use.
"""
from math import factorial
from pathlib import Path
import json

import sympy as sp
from mpmath import iv


D = iv.mpf


def serial(x, r, one, xi=0, k=1, d=0):
    """Unsplit matrix, parametrized by stationary masses and cycle flows."""
    mass = [one, one+xi, 2*one/3, 2*one/3, 2*one/3-xi]
    B = [[0]*5 for _ in range(5)]
    for i, reverse in enumerate((one+x, d, r, r, d)):
        j = (i+1) % 5
        B[i][j], B[j][i] = (k+reverse)/mass[i], reverse/mass[j]
    for i in range(5):
        B[i][i] = -sum(B[i])
    return B


def algebra():
    """Check all four jet controls and the independent fast coordinate."""
    xi, k, d, x, r, y = sp.symbols("xi k d x r y")
    raw = sp.Matrix(serial(x, r, sp.S.One, xi, k, d))
    origin = {xi: 0, k: 1, d: 0, x: 0, r: 0}
    q = raw.subs(origin)
    pi = sp.Matrix([[sp.Rational(1, 4)]*2+[sp.Rational(1, 6)]*3])
    one, f = sp.ones(5, 1), sp.Matrix([1, 1, -1, -1, -1])
    assert pi*q == sp.zeros(1, 5) and pi*one == sp.ones(1, 1)
    F = sp.diag(*f)

    def response(j):
        dp = -pi*j*(q+one*pi).inv()
        assert dp*one == sp.zeros(1, 1) and dp*q+pi*j == sp.zeros(1, 5)
        val, diff = f, sp.zeros(5, 1)
        coeffs = [(dp*f)[0]]
        for _ in range(3):
            val, diff = q*val, q*diff+j*val
            coeffs.append((dp*F*val+pi*F*diff)[0])
        return sp.Matrix(coeffs), dp

    control = [raw.diff(p).subs(origin) for p in (xi, k, d, x)]
    jac = sp.Matrix.hstack(*[response(j)[0] for j in control])
    assert jac.diagonal() == sp.Matrix([[sp.S.Half, -1, 5, 1]])
    assert jac.det() == -sp.Rational(5, 2)
    assert response(raw.diff(r).subs(origin))[0] == sp.zeros(4, 1)

    z = sp.eye(5)
    incoming = sp.Rational(3, 2)*z[:, 4]
    w0 = z[0, :]-z[1, :]
    wy = y*(z[0, :]-z[3, :])
    first = (pi*(sp.eye(5)-F)*incoming)[0]
    second = (w0*q*f-wy*f)[0]
    assert (w0*f)[0] == 0 and first*second == 1-y
    # Check the half-sum/half-difference transform and the gate at zero.
    L = sp.symbols("L")
    aug = sp.zeros(6)
    aug[:5, :5] = raw + L*y*z[:, 0]*(z[3, :]-z[0, :])+L**2*z[:, 3]*(z[0, :]-z[3, :])
    aug[4, 5], aug[3, 5] = (1-L)*raw[4, 0], -L**2
    aug[5, :5] = w0+L*wy
    aug[5, 5] = -1/L
    transform = sp.eye(6)
    transform[0, 5] = transform[5, 0] = 1
    transform[5, 5] = -1
    full = (transform*aug*transform.inv()).applyfunc(sp.factor)
    assert (full*sp.ones(6, 1)).applyfunc(sp.cancel) == sp.zeros(6, 1)
    assert full[0, 3] == full[3, 0] == 0
    assert full[5, 3] == 2*L*y and full[3, 5] == L**2
    assert full[0, 4] == full[5, 4] == d
    assert sp.simplify(full[4, 5]-L*raw[4, 0]/2) == 0
    assert sp.simplify(full[0, 1]-raw[0, 1]) == -1
    assert sp.simplify(full[5, 1]-raw[0, 1]) == 1
    assert all(sp.limit(L*full[i, j], L, 0) == sp.S.Half for i, j in [(5, 0), (0, 5)])
    direction = incoming*w0-z[:, 0]*wy
    adjust = -jac.inv()*response(direction)[0]
    assert adjust == sp.Matrix([2*y/3-sp.S.One/4, -4*y/15-sp.S(11)/40,
                               (1-y)/5, -5*y/12-sp.S(11)/8])
    corrected = direction+sum((v*mat for v, mat in zip(adjust, control)), sp.zeros(5))
    test, dp = response(corrected)
    assert test == sp.zeros(4, 1)
    assert all(sp.diff(a, y, 2) == 0 for a in [*corrected, *dp])

    # The early quadratic interpolant of z**3 has leading coefficient sum(u_i).
    u, v, w, z = sp.symbols("u v w z")
    quadratic = sp.Poly(sp.expand(z**3-(z-u)*(z-v)*(z-w)), z)
    assert quadratic.degree() == 2 and quadratic.nth(2) == u+v+w
    assert quadratic.nth(0) == u*v*w
    print("Exact controls, signed response, fast amplitude and early interpolation passed.")
    return [(corrected.subs(y, i), dp.subs(y, i)) for i in (0, 1)]


def row_norm(M):
    return max(sum(abs(M[i, j]).b for j in range(M.cols)) for i in range(M.rows))


def interval_matrix(M):
    return iv.matrix([[D(int(a.p))/int(a.q) for a in row] for row in M.tolist()])


def visit(z, x, directions=()):
    """Enclose the reference, its time derivative and directional derivatives."""
    B = iv.matrix(serial(x, 0, D(1)))
    f = iv.matrix([1, 1, -1, -1, -1])
    weights = iv.matrix([[D(1)/4, D(1)/4, -D(1)/6, -D(1)/6, -D(1)/6]])
    assert abs(z) <= 1 and row_norm(B) < 12
    for J, dp in directions:
        assert row_norm(J)+row_norm(B) < 12 and row_norm(dp) <= 1
    nmax = 270
    assert 4*12**(nmax+2)*10**210 < factorial(nmax+1)
    tail = D(["-1e-210", "1e-210"])
    term, col = f, f
    tangent = [iv.zeros(5, 1) for _ in directions]
    derivatives = tangent.copy()
    for n in range(1, nmax+1):
        for i, (J, _) in enumerate(directions):
            tangent[i] = (B*tangent[i]+J*term)*z/n
            derivatives[i] = derivatives[i]+tangent[i]
        term = (B*term)*z/n
        col = col+term
    val = (weights*col)[0]-iv.exp(-z)*iv.cos(z)+tail
    dz = (weights*B*col)[0]+iv.exp(-z)*(iv.cos(z)+iv.sin(z))+tail
    data = []
    for g, (_, dp) in zip(derivatives, directions):
        data.append((weights*g)[0]+sum(dp[0, i]*f[i]*col[i] for i in range(5))+tail)
    return val, dz, data


def verify_reference(data, jets, c):
    # Check the root brackets rather than trusting the digit strings.
    star, xc, dc = [D(x)+D(["-1e-"+str(n), "1e-"+str(n)])
                    for x, n in zip(data["near_roots"], (138, 138, 125), strict=True)]
    assert D(".930474576040") < star and star < D(".930474576041")
    assert 0 < xc and xc < D("1e-7") and c < D("3e-8")
    assert D(".930474") < dc and dc < star
    # At the near time, F_x/c^3=1/6 plus a tail bounded by 2*12^4*c/4!.
    assert 2*12**4*c/factorial(4) < D(".001")
    base = iv.matrix(serial(0, 0, D(1)))
    dx = (iv.matrix(serial(1, 0, D(1)))-base, iv.zeros(1, 5))
    dr = (iv.matrix(serial(0, 1, D(1)))-base, iv.zeros(1, 5))
    assert row_norm(iv.matrix(serial(D([0, "1e-7"]), 0, D(1))))+row_norm(dx[0]) < 12
    for bracket, func in [(star, lambda z: visit(z, 0)[0]),
                          (xc, lambda x: visit(c, x)[0]),
                          (dc, lambda z: visit(z, xc)[0])]:
        assert func(bracket.a) < 0 and func(bracket.b) > 0
    # The far root branch crosses in the same direction throughout the box.
    assert visit(D([".930474", ".930475"]), D([0, "1e-7"]))[1] > 0
    jet_iv = [(interval_matrix(J), interval_matrix(dp)) for J, dp in jets]
    _, slope, (X, R, W0, W1) = visit(star, 0, [dx, dr, *jet_iv])
    assert D(".004") < slope and slope < D(".0042")
    assert D(".046") < R and R < D(".047")
    assert D("-.0195") < W0 and W0 < D("-.0193")
    assert D("-.0038") < W1 and W1 < D("-.0036")
    print("Late response at y=0 and y=1", iv.nstr(W0, 10), iv.nstr(W1, 10))
    return dc, 5*X/(32*slope)


def propagator(Q, time):
    """Interval Taylor expansion followed by interval squaring."""
    halvings = 88
    nmax = 72
    step = Q*(time/(2**halvings))
    assert row_norm(step) < D(1)/64
    assert 2*10**220 < 64**(nmax+1)*factorial(nmax+1)
    term = total = iv.eye(Q.rows)
    for n in range(1, nmax+1):
        term = (step*term)/n
        total = total+term
    error = D(["-1e-220", "1e-220"])
    for i in range(Q.rows):
        for j in range(Q.cols):
            total[i, j] += error
    for _ in range(halvings):
        total = total*total
    return total


def check_model(item, den, eps, c, dc, kappa, rounded, limit='1e-20'):
    mass, flow = item["mass"], item["flow"]
    indices = range(6)
    f = (1, 1, -1, -1, -1, 1)
    assert len(mass) == len(flow) == 6 and all(len(row) == 6 for row in flow)
    assert all(type(n) is int and n > 0 for n in mass) and sum(mass) == den
    assert sum(mass[i]*f[i] for i in indices) == 0
    assert all(flow[i][i] == 0 and sum(flow[i]) == sum(row[i] for row in flow)
               for i in indices)
    assert all(type(flow[i][j]) is int and flow[i][j] >= 0
               and (flow[i][j] > 0) == (flow[j][i] > 0)
               for i in indices for j in indices)
    assert all(flow[i][j] > 0 for i, j in [(5, 0), (0, 1), (1, 2), (2, 3), (3, 4)])
    Q = iv.matrix([[D(flow[i][j] if i != j else -sum(flow[i]))/mass[i]
                    for j in indices] for i in indices])
    cost = sum(D(flow[i][j]-flow[j][i])/den*iv.log(D(flow[i][j])/flow[j][i])
               for i in indices for j in range(i) if flow[i][j])
    assert abs(cost-D(rounded)) < D("5e-7")

    h = iv.sqrt(iv.sqrt(eps/c))
    t0 = h*iv.exp(iv.log(c)/3)
    early = [D(a)*h for a in item["shape"]]
    offset = item["offset"]
    short = iv.sqrt(h*t0) if offset == "geometric" else D(offset)*t0
    final = dc-kappa*sum(early)+short
    assert 0 < early[0] and early[0] < early[1] and early[1] < early[2]
    assert early[2] < c and c < final and final < D(".930474576040")
    errors = []
    for t in early+[c, final]:
        P = propagator(Q, t)
        value = sum((D(mass[i])/den)*f[i]*P[i, j]*f[j] for i in indices for j in indices)
        errors.append((abs(value-iv.exp(-t)*iv.cos(t))/eps).b)
    assert max(errors) < D(limit)
    print("Offset", offset, "entropy", iv.nstr(cost, 14),
          "upper error / eps", iv.nstr(max(errors), 6))
    return Q, mass, f


def extra(qmf, time, den):
    Q, mass, f = qmf
    P = propagator(Q, time)
    return sum((D(mass[i])/den)*f[i]*P[i, j]*f[j] for i in range(6) for j in range(6))


def main():
    if not __debug__:
        raise RuntimeError("The proof checks require assertions enabled.")
    iv.dps = 245
    path = Path(__file__).resolve().parent / "certificates" / "offsets.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["decimal_places"] == 160
    eps = D("1e-84")
    c = 1/(1000*iv.log(eps)**2)
    dc, kappa = verify_reference(data, algebra(), c)
    expected = [("5", "54.816866"), ("40", "56.204380"), ("geometric", "55.482071"),
                ("10", "55.343054")]
    for item, (offset, value) in zip(data["models"], expected, strict=True):
        assert item["offset"] == offset
        assert item["shape"] == ([".75", "1.5", "3.75"] if offset == "10" else ["1", "2", "3"])
        check_model(item, 10**160, eps, c, dc, kappa, value)
    cluster = []
    for item, rounded, limit in zip(data["cluster"], ["52.694400", "38.245009"],
                                    ["1e-20", ".00027"], strict=True):
        entry = dict(item, shape=["2.999999999", "3", "3.000000001"], offset="0")
        cluster.append(check_model(entry, 10**160, eps, c, dc, kappa, rounded, limit))
    h = iv.sqrt(iv.sqrt(eps/c))
    assert h < c < D(".4") < dc-9*kappa*h
    early, late = [extra(cluster[1], time, 10**160)-extra(cluster[0], time, 10**160)
                   for time in (h, D(".4"))]
    assert D("2.66e18") < early/eps < D("2.67e18")
    assert D(".00018910") < late < D(".00018911")
    print("Clustered fits, separation at h in error units", iv.nstr(early/eps, 10))
    print("Clustered fits, absolute separation at 0.4", iv.nstr(late, 10))


if __name__ == "__main__":
    main()
