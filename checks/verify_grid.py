"""Independent algebra, sampling and interval checks for paper/grid.tex."""
from fractions import Fraction as F
from itertools import product
from random import Random

from mpmath import iv, mp

from grid_certificate import Endpoint, certify
from grid_precision import arithmetic_minimum, two_lag


def vec(n, x):
    return [F(x)]*n


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def mul(a, x):
    return [dot(row, x) for row in a]


def tr(a):
    return list(zip(*a))


def minus(a, b):
    return [x-y for x, y in zip(a, b, strict=True)]


def outer(a, b):
    return [[x*y for y in b] for x in a]


def shifted(a, s, update=None):
    return [[s*(i == j)-v+(update[i][j] if update else 0)
             for j, v in enumerate(row)] for i, row in enumerate(a)]


def inv(a):
    """Gauss-Jordan elimination over exact fractions."""
    n = len(a)
    rows = [list(row)+[F(i == j) for j in range(n)] for i, row in enumerate(a)]
    for j in range(n):
        i = next(i for i in range(j, n) if rows[i][j])
        rows[i], rows[j] = rows[j], rows[i]
        rows[j] = [x/rows[j][j] for x in rows[j]]
        for i in range(n):
            if i != j:
                rows[i] = minus(rows[i], [rows[i][j]*x for x in rows[j]])
    return [row[n:] for row in rows]


class Rational:
    mpf = F


def perturbation(b):
    """Read off the full six-state variations without a modal ansatz."""
    model = Endpoint(Rational, b, F(0))
    base = model.initial()
    q = model.generator(base)
    mu = base[9:15]
    one = vec(6, 1)
    f = [F(x) for x in [1, 1, -1, -1, 1, 1]]
    g = [F(x) for x in [1, -1, -1, 1, 1, 1]]
    d = [x*y for x, y in zip(f, g)]
    assert not any(mul(tr(q), mu)) and not any(mul(q, one))
    assert mul(q, f) == minus(g, f)
    assert mul(q, d) == [-2*x for x in d]
    mf = [x*y for x, y in zip(mu, f)]
    green = inv(shifted(q, 0, outer(one, mu)))
    z = [x/6 for x in d]
    u = inv(shifted(q, -2, outer(d, z)))
    ell = mul(tr(u), z)
    assert dot(ell, d) == 1 and dot(ell, f) == 0
    assert mul(tr(q), ell) == [-2*x for x in ell]
    a = model.a
    den = lambda s: (a+s)**2+b**2
    h = [[b*model.internal[i][j]+b*b*model.lap[i][j] for j in range(3)] for i in range(3)]
    resolvents = {s: inv(shifted(q, s)) for s in map(F, [1, 2, 3, 4, 5, 6])}
    chi = {s: mul(tr(inv(shifted(h, s+1))), minus(model.alpha, model.pi))
           for s in list(resolvents)+[F(-2)]}

    def check(p, r, t, w, db, dl, target=False):
        # Assemble each derivative directly, including nonuniform arrivals.
        dq = [[F(0) for _ in range(6)] for _ in range(6)]
        copies = [0, 4, 5]
        for i in range(6):
            j = 0 if i in copies else i
            for step, rate in [(1, p[j]+(w[copies.index(i)] if not j else 0)),
                               (-1, r[j]), (2, t[j])]:
                dest = (j+step) % 4
                if dest:
                    dq[i][dest] += rate
                else:
                    for dst, weight in zip(copies, model.alpha):
                        dq[i][dst] += rate*weight
                dq[i][i] -= rate
        for i, j in product(range(3), repeat=2):
            dq[copies[i]][copies[j]] += db*model.internal[i][j]+dl*model.lap[i][j]
        dm = mul(tr(green), mul(tr(dq), mu))
        mean = dot(dm, f)
        assert 4*mean == -dot(f[:4], p)-dot(g[:4], r)-2*(t[0]-t[2])
        R = dot(dm, g)+dot(mf, mul(u, mul(dq, d)))
        W = dot(ell, mul(dq, mul(u, f)))
        assert 2*(R+mean) == dot(f[:4], r)-dot(g[:4], t)-dot(chi[-2], w)
        assert 2*(W-mean) == dot(g[:4], r)+dot(g[:4], t)+dot(chi[-2], w)
        re, ro = r[0]+r[2], r[1]+r[3]
        A = (-sum(p)-3*re+ro-2*sum(t))/4
        B = 2*A+2*re+sum(t)
        C = ro-re-A
        for s, rs in resolvents.items():
            z = s+1
            y = mul(rs, f)
            derivative = dot(dm, [x*v for x, v in zip(f, y)])+dot(mf, mul(rs, mul(dq, y)))
            assert (z*z+1)**2*derivative == A*z*z+B*z+C+z*dot(chi[s], w)
            if target:
                assert derivative == -1/den(s)
        if target:
            assert mean == R == 0 and W == -1-1/den(-1)

    rng = Random(4196)
    for _ in range(6):
        p, r, t, raw = ([F(rng.randint(-7, 8), 11) for _ in range(n)] for n in [4, 4, 4, 3])
        w = minus(raw, vec(3, dot(model.pi, raw)))
        check(p, r, t, w, F(3), F(-2))

    # Solve the three matching equations of Section 7 and test in full space.
    small = model.q
    r = [small, small, 1+1/den(-1)+small, small]
    t = [small]*3+[2*a-2*(r[0]+r[2])-3*small]
    assert min(r+t) > 0
    total = 4-3*(r[0]+r[2])+r[1]+r[3]-2*sum(t)
    diff = -dot(g[:4], r)-2*(t[0]-t[2])
    p = vec(2, (total+diff)/4)+vec(2, (total-diff)/4)

    def desired(s):
        z = 1+s
        return (-(z*z+1)**2/den(s)+z*z-(2*a-2)*z+1/den(-1))/z

    w = mul(inv([model.pi, chi[1], chi[2]]), [0, desired(F(1)), desired(F(2))])
    check(p, r, t, w, F(0), F(0), target=True)


def check_precision():
    """Compare the accelerated answer with every candidate in a longer range."""
    rng = Random(119)
    for _ in range(90):
        x = F(rng.randint(1, 750), rng.randint(1, 320))
        digits = rng.randint(1, 72)
        fast, winners, count = arithmetic_minimum(x, digits)
        slow, observed, total = arithmetic_minimum(x, digits, exhaustive=True)
        assert count <= total and winners == observed and fast.a <= slow.b and slow.a <= fast.b
    small, winners, _ = arithmetic_minimum("1.414", 637)
    assert small == 500 and winners == [500]
    special, winners, _ = arithmetic_minimum("sqrt2", 637)
    assert 1467 < special < 1468 and winners == [1]
    for digits, floor in [(6, 2208918), (9, 3406704), (12, 4564869), (15, 5717072)]:
        step, bound = two_lag(digits)
        assert floor < 10**6*bound < floor+1
        assert 3*iv.mpf(10)**(-digits) in step**3
    for d in (1, 20, 100):
        t = iv.mpf(d)*iv.log(10)
        def value(m):
            x = t+iv.log(abs(iv.sin(m*iv.pi*iv.sqrt(2))))
            return m+(x+abs(x))/2

        direct = min(value(m) for m in range(1, 3*d+2))
        exact, _, _ = arithmetic_minimum("sqrt2", d)
        assert direct.a <= exact.b and exact.a <= direct.b


def check_constants():
    assert iv.exp(-iv.mpf(1)/4)*iv.sin(iv.mpf(9)/40) > iv.mpf(".173")
    assert iv.exp(-iv.mpf(1)/4)*iv.cos(iv.mpf(1)/4) > iv.mpf(".754")
    for w, ratio in [(600, iv.mpf('0.99')), (300, iv.mpf(10))]:
        c = ratio*w/iv.sqrt(3)
        upper = 1/c+iv.mpf(1)/w+(iv.mpf("2.02")*(2/ratio+1)+iv.mpf("2.05")/c)/w**2
        assert upper < iv.mpf(".0055") and 4*upper*iv.mpf("1.42") < iv.mpf(".032")
    assert 3*F(173, 1000)/4-F(246, 1000)**2/(4*F(173, 1000)) > F(4, 100)
    assert F(32, 1000) < F(4, 100)*F(968, 1000)


def matrix_check(box):
    """Resolve the minute discrepancy by exponentiating the full matrix.

    The interval certificate proves existence. High precision here is an
    independent numerical consistency test of the modal formulas.
    """
    with mp.workdps(720):
        k = 1-mp.mpf("1e-100")
        model = Endpoint(mp, 100*mp.pi, mp.mpf("1e-21"), k)
        x = mp.matrix([mp.mpf(t.mid) for t in box])
        for _ in range(5):
            x -= mp.lu_solve(model.jacobian(x), model.equations(x))
        assert all(value in bounds for value, bounds in zip(x, box))
        q = mp.matrix(model.generator(x))
        mu = mp.matrix(x[9:15])
        f = mp.matrix([1, 1, -1, -1, 1, 1])
        assert mp.norm(mu.T*q) < mp.mpf("1e-670")
        assert mp.norm(q*mp.ones(6, 1)) < mp.mpf("1e-670")
        assert abs((mu.T*f)[0]) < mp.mpf("1e-670")
        for j in (1, 2, 6, mp.sqrt(2)):
            t = mp.mpf(j)/100
            observed = (f.T*mp.diag(mu)*mp.expm(q*t)*f)[0]
            diff = observed-mp.exp(-t)*mp.cos(k*t)
            truth = -model.u/model.b*mp.exp(-model.a*t)*mp.sin(model.b*t)
            assert abs(diff-truth) < mp.mpf("1e-675")
            if not isinstance(j, int):
                print("Direct matrix discrepancy at the extra lag", mp.nstr(diff, 15))
                assert mp.mpf("1e-638") < abs(diff) < mp.mpf("1e-637")


def test():
    for b in [1, 3, 5, 17, 100, 314]:
        perturbation(F(b))
    print("Exact first variations, eigenprojections and positive direction passed.")
    iv.dps = 60
    check_constants()
    check_precision()
    print("Geometric constants and continued-fraction checks passed.")
    _, box = certify()
    matrix_check(box)
    print("All grid checks passed.")


if __name__ == "__main__":
    test()
