"""Find balanced integer witnesses for the split with an extra physical edge.

Run with an explicit output path, for example:
    python -B offset_models.py --out tmp/offsets.json
The independent test of the saved models is verify_displacement.py.
"""
import argparse
import json
from pathlib import Path

from mpmath import mp

from verify_transition import serial
from verify_design import check_fit, col, modes, r as target


def model(ell, xi, k, d, x, r, y):
    # Block coordinates are average and half-difference on the two copies.
    B = mp.matrix(serial(x, r, mp.mpf(1), xi, k, d))
    B[0, 3] = ell*y
    B[0, 0] -= ell*y
    B[3, 0] = ell*ell
    B[3, 3] -= ell*ell
    block = mp.zeros(6)
    block[:5, :5] = B
    block[3, 5] = -ell*ell
    block[4, 5] = (1-ell)*B[4, 0]
    block[5, 0], block[5, 1], block[5, 3] = 1+ell*y, -1, -ell*y
    block[5, 5] = -1/ell
    T = mp.eye(6)
    T[5, 0] = T[0, 5] = 1
    T[5, 5] = -1
    q = T*block*T**-1
    one = mp.ones(6, 1)
    mu = mp.lu_solve(one*one.T-q.T, one)
    return q, mu, mp.matrix([1, 1, -1, -1, -1, 1])


def reference(c):
    D = mp.mpf
    weights = mp.matrix([[D(1)/4, D(1)/4, -D(1)/6, -D(1)/6, -D(1)/6]])
    sign = mp.matrix([1, 1, -1, -1, -1])

    def ref(z, x):
        B = mp.matrix(serial(x, 0, D(1)))
        return (weights*mp.expm(z*B)*sign)[0]-target(z)

    star = D(".9304745760408918364705309")
    xc = mp.findroot(lambda x: ref(c, x), 5*c/32)
    dc = mp.findroot(lambda t: ref(t, xc), star)
    root = mp.findroot(lambda t: ref(t, 0), star)
    ratio = 5*mp.diff(ref, (root, 0), (0, 1))/(32*mp.diff(ref, (root, 0), (1, 0)))
    return root, xc, dc, ratio


def fit(eps, c, ref, shape, kind, scale=2):
    D = mp.mpf
    A = D(5)/32
    h = mp.root(eps/c, 4)
    t0 = h*mp.root(c, 3)
    times = [D(a)*h for a in shape]
    deficit = mp.sqrt(t0*h) if kind == "geometric" else D(kind)*t0
    ell = scale*(t0+deficit)
    _, xc, dc, ratio = ref
    knots = times+[c, dc-ratio*sum(times)+deficit]

    def equations(*params):
        q, mu, f = model(ell, *params)
        poles = modes(q, mu, f)
        return mp.matrix([col(mu, f)]+[
            mp.re(sum(weight*mp.exp(lam*y) for lam, weight in poles))-target(y)
            for y in knots])

    y = 1-A*mp.fprod(times)*c/(6*ell**3)
    guess = [ell*(2*y/3-D(1)/4), 1-ell*(4*y/15+D(11)/40), ell*(1-y)/5,
             xc+A*sum(times)-ell*(5*y/12+D(11)/8),
             ell*(D(".4144826")-D(".33573602")*y-D(".088238")*deficit/ell), y]
    params = tuple(guess)
    for _ in range(10):
        res = equations(*params)
        if mp.norm(res, mp.inf) < eps**2:
            break
        params = tuple(mp.matrix(params)-mp.lu_solve(mp.jacobian(equations, params), res))
    q, mu, f = model(ell, *params)
    assert all(q[i, j] >= 0 and (q[i, j] > 0) == (q[j, i] > 0)
               for i in range(6) for j in range(6) if i != j)
    cost, err = check_fit(q, mu, f, knots, eps)
    print("cost", mp.nstr(cost, 16), "error/eps", mp.nstr(err/eps, 7))
    return integers(q, mu)


def integers(q, mu):
    """Round masses and off-tree flows, then solve tree balance in integers."""
    den = 10**160
    mass = [int(mp.nint(den*p)) for p in mu]
    mass[0] = den//2-mass[1]-mass[5]
    mass[4] = den//2-mass[2]-mass[3]
    flow = [[int(mp.nint(den*mu[i]*q[i, j])) if i != j else 0
             for j in range(6)] for i in range(6)]
    for i, j in [(5, 0), (0, 1), (1, 2), (2, 3), (3, 4)]:
        flow[i][j] += sum(row[i] for row in flow)-sum(flow[i])
    return {"mass": mass, "flow": flow}


def bounded_fit(eps, c, ref, gap, factor):
    """Fit four times and an auxiliary knot with the bounded six-state family."""
    h = mp.root(eps/c, 4)
    _, _, dc, ratio = ref
    knot = h/gap**2
    z = factor*h*h*c/gap**2
    early = [(3-gap)*h, 3*h, (3+gap)*h]
    times = early+[c, dc-ratio*sum(early)]
    f = mp.matrix([1, 1, 1, -1, -1, -1])
    start = mp.matrix([[-150, 150, 0, 0, 0, 0],
                       [30, -162, 96, 0, 18, 18],
                       [0, 6, -48, 0, 1, 41],
                       [80, 0, 0, -90, 10, 0],
                       [0, 0, 0, 135, -140, 5],
                       [0, 0, 0, 0, 70, -70]])/60
    controls = [(0, 1), (1, 0), (1, 2), (1, 4), (1, 5), (2, 1)]
    reverse = [(4, 1), (5, 1), (4, 2), (5, 2), (0, 3)]

    def build(*params):
        mat = start.copy()
        for (i, j), a in zip(controls+reverse, list(params)+[z]*5, strict=True):
            mat[i, j] += a
            mat[i, i] -= a
        one = mp.ones(6, 1)
        return mat, mp.lu_solve(one*one.T-mat.T, one)

    def equations(*params):
        q, mu = build(*params)
        poles = modes(q, mu, f)
        return mp.matrix([col(mu, f)]+[
            mp.re(sum(w*mp.exp(lam*y) for lam, w in poles))-target(y)
            for y in (times[0], times[2], c, knot, times[4])])

    params = (0,)*6
    for _ in range(15):
        res = equations(*params)
        if mp.norm(res, mp.inf) < eps**2:
            break
        params = tuple(mp.matrix(params)-mp.lu_solve(mp.jacobian(equations, params), res))
    q, mu = build(*params)

    assert all(q[i, j] >= 0 and (q[i, j] > 0) == (q[j, i] > 0)
               for i in range(6) for j in range(6) if i != j)
    cost, err = check_fit(q, mu, f, times, eps)
    print("bounded cost", mp.nstr(cost, 16), "error/eps", mp.nstr(err/eps, 7))
    order = [1, 2, 5, 4, 3, 0]
    return integers(mp.matrix([[q[i, j] for j in order] for i in order]),
                    mp.matrix([mu[i] for i in order]))


def generate():
    with mp.workdps(262):
        eps = mp.mpf("1e-84")
        c = 1/(1000*mp.log(eps)**2)
        ref = reference(c)
        data = {"decimal_places": 160, "near_roots": [mp.nstr(x, 149) for x in ref[:3]],
                "models": []}
        for shape, kind in [(("1", "2", "3"), "5"),
                            (("1", "2", "3"), "40"),
                            (("1", "2", "3"), "geometric"),
                            ((".75", "1.5", "3.75"), "10")]:
            print("Early multiples", shape, "shortfall", kind)
            data["models"].append({"shape": shape, "offset": kind,
                                   **fit(eps, c, ref, shape, kind)})
        clustered = ("2.999999999", "3", "3.000000001")
        print("Clustered comparison at the same five times")
        data["cluster"] = [
            fit(eps, c, ref, clustered, "0"),
            bounded_fit(eps, c, ref, mp.mpf("1e-9"), mp.mpf(".0002"))]
        return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    payload = generate()
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(payload, stream, indent=2)
        stream.write("\n")
