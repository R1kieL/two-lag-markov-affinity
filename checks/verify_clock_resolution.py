"""Reproduce 'How fine must a random clock be?' with assertions enabled.

The finite bounds use intervals. Rates and velocities in matrix_tests and
the illustrative figure are evaluated in double precision.
"""
from fractions import Fraction
from math import log, pi, sqrt
from random import Random
from pathlib import Path

from mpmath import iv
import numpy as np
from scipy.linalg import expm

from clock_nodes import pair, sample, sample_tick, tick_intervals

iv.dps = 140
one = iv.mpf(1)
sym = iv.mpf([-1, 1])
a = 1/(4*iv.log(4*one/3))
b = 4*a/3
r = 2+iv.sqrt(3)
m2, m3 = 4*a**2/3, 14*a**3/9
K = r*(r-1)*m2/2
lam = r*(r*r-1)*m3/12+(r+1)/2
M = 10**31
n = 2*M-1
h = one/10**36
eps = 2*h**3


def bounds(x, scale=1):
    return (float((x/scale).a), float((x/scale).b))


def phi(x):
    if x <= 1:
        return 0*one
    assert x > 1
    return (iv.log(x)-1+1/x)/2


def critical():
    root_moment = 8*iv.sqrt(a)*(1-iv.sqrt(3)/2)
    D = iv.pi/(144*r**2*root_moment**2)
    k_lo = a**2*D/108
    k_hi = (r+2)/(36*iv.pi**2)
    c1, c2 = (iv.sqrt(c/(2*lam)) for c in (k_lo, k_hi))
    print("Offset", bounds(iv.log(K/lam)/2), "lambda", bounds(lam))
    print("Critical scales", bounds(c1), bounds(c2))
    print("Paired sufficient coefficient", bounds(
        (7*(r+2)/(18*lam))**(2*one/5)))
    for d in (10000, 1000, 100, 25):
        print("nh = 1/%d" % d, bounds(phi((d*c1)**2)),
              bounds(phi((d*c2)**2)))
    assert 0 in 1-8*r*iv.sqrt(D/iv.pi)*root_moment-one/3
    assert 4*15/iv.pi**2+3*one/8 < 7
    assert (r+2)/(2*lam)*(7*one/9+100*one/72) < 1
    assert iv.mpf("0.00092076") < c1 < iv.mpf("0.00092077")
    assert iv.mpf("0.03530738") < c2 < iv.mpf("0.03530739")
    assert (7*(r+2)/(18*lam))**(2*one/5) < iv.mpf("0.653")
    assert iv.mpf("1.725928") < phi((10000*c1)**2) < iv.mpf("1.725929")
    assert iv.mpf("5.366681") < phi((10000*c2)**2) < iv.mpf("5.366682")
    return c1, c2


def fine_lower():
    # Assume sigma <= 42. Each entry encloses the continuous-band reading.
    limit = 42
    delta = 7*(a/(3*M))**2/iv.sqrt(M)
    e = []
    for q in (one, r):
        t = q*a/2
        var = 2*h+(1+t/2)*h*limit
        error = delta*8/a**2*(t*h*limit+4*var)
        e.append(error)
    # For any clock on [a,b] of mean 1 use the target through degree 3.
    # The third moment of the paired clock differs from m3 by <= 3*b^2*cell.
    def target(q):
        c = m3 + sym*3*b**2*(a/(3*M))
        z = 2*q*h*b
        return 1-q*h+c*(q*h)**3/3+sym*iv.exp(z)*z**4/24
    assert (1-target(one)+eps)/2 < h
    U = (1-target(one)+sym*(eps+e[0]))/2
    V = (1-target(r)+sym*(eps+e[1]))/2
    L = ((r*U-V)/2).b
    overlap = ((12-r)*L/r**2).b
    assert 0 < overlap < U.a**2
    z = iv.sqrt(1-overlap/U.a**2)
    price = U.a*z*iv.log((1+z)/(1-z))/h
    assert iv.mpf("40.773") < price < limit
    assert e[0] < iv.mpf("0.004541")*h**3 and e[1] < iv.mpf("0.007484")*h**3
    assert L < iv.mpf("6.477")*h**3
    print("Paired errors / h^3", *[bounds(x, h**3) for x in e])
    print("Paired L upper / h^3", bounds(L, h**3), "cost >=", bounds(price))
    return price


def coarse_upper():
    # A drift of 3n/a, displacement variance 2D per scaled time.
    D = one/3000
    v = 3*n/a
    sites = 2*n*n
    skew = v/(2*D*sites)
    assert 0 < skew < 1
    w = D*h/(2*v*v)
    assert 0 < w < 1
    fast = w*sites*v*iv.log((1+skew)/(1-skew))/h
    # A two-site shift. Total variation in L^1 under a one-site shift
    # is at most 6/n by monotonicity of interior masses and endpoint bounds.
    gap = 2*(2*r-7)-12*one/n - 4*iv.sqrt(2*D*b)*(iv.sqrt(r)+r)
    assert 0 < gap < 2
    # Solve for the slow quadratic exactly in terms of the unknown gap.
    # Y_1,Y_r refer to the actual rounded targets.
    def rem(q):
        z = 2*q*h*b
        return iv.exp(z)*z**4/24
    third = iv.mpf([a.a**3, b.b**3])
    second = iv.mpf([a.a**2, b.b**2])
    base = (r**3-r)*third*h**3/3 + sym*(rem(r)+r*rem(one))
    g = (base+w*iv.mpf([gap.a, 2]))/((1-w)*r*(r-1)*second*h*h)
    deficit = h-third*h**3/3+sym*rem(one)
    rate = g*second*h+(deficit-w*iv.mpf([0, 2]))/((1-w)*h)
    theta = one/1000
    beta = iv.sqrt(1-2*(1-theta)*g/rate**2)
    assert 0 < beta < 1
    cost = rate*beta*(iv.log((1+beta)/(1-beta))/2
                      +iv.log((1+theta)/(1-theta)))
    mu = [(1-theta)/4, theta/2, (1-theta)/4]*2
    f = [1, 1, 1, -1, -1, -1]
    Q = [[0*one for _ in f] for _ in f]
    J = rate*beta/4
    for i in range(6):
        j = (i+1) % 6
        z = theta if f[i] == f[j] else beta
        Q[i][j] = J*(1+z)/(2*z*mu[i])
        Q[j][i] = J*(1-z)/(2*z*mu[j])
    for i in range(6):
        Q[i][i] = -sum(Q[i])
    for i in range(6):
        assert 0 in sum(mu[j]*Q[j][i] for j in range(6))
    c = [sum(Q[i][j] for j in range(6) if f[i] != f[j]) for i in range(6)]
    rc = [sum(mu[j]*Q[j][i]/mu[i] for j in range(6) if f[i] != f[j])
          for i in range(6)]
    assert 0 in rate-2*sum(p*t for p, t in zip(mu, c))
    assert 0 in 2*g-4*sum(p*t*u for p, t, u in zip(mu, rc, c))
    d3 = 4*sum(mu[i]*f[i]*rc[i]*Q[i][j]*f[j]*c[j]
               for i in range(6) for j in range(6))
    norm = sum(abs(y) for row in Q for y in row)
    t = b*r*h
    err = abs(d3)*t**3/6+(norm*t)**4/24+h**3*t
    assert err < iv.mpf("1e-8")*h**3 < eps
    assert gap > iv.mpf("0.2985") and fast < iv.mpf("0.500001")
    upper = (1-w)*cost+fast
    print("Grid gap >=", bounds(gap), "g", bounds(g))
    print("Grid error / h^3", bounds(err, h**3), "fast cost", bounds(fast))
    print("Grid cost <=", bounds(upper))
    assert upper < iv.mpf("38.977")
    return upper.b


def nodes(m):
    x = [pair(m, j) for j in range(m)]
    assert sum(2*p for _, _, p in x) == 1
    return (np.array([float(z) for lo, hi, _ in x for z in (lo, hi)]),
            np.array([float(p) for _, _, p in x for _ in range(2)]))


def scripted(m, j, side):
    # Force one rejection exactly on the boundary, then accept just below it.
    i = m-1-j
    bound = 9*m*m
    trials = [(m, i), ((3*m+i)*(3*m+i+1), bound),
              (m, j), ((3*m+j)*(3*m+j+1), bound-1), (2, side)]

    def draw(size):
        assert trials and size == trials[0][0]
        return trials.pop(0)[1]

    val = sample(m, digits=135, rand=draw)
    assert not trials
    return val


def capped_draw(rng):
    # Only for deterministic replay in the test suite.
    calls = 0

    def draw(size):
        nonlocal calls
        calls += 1
        assert calls < 250
        return rng.randrange(size)

    return draw


def quadrature():
    # Independent interval validation of speeds, masses and conditional means.
    count = 0
    rng = Random(45239)
    for m in (1, 2, 3, 5, 16, 31, 64, 127, 256, M):
        js = range(m) if m < 1000 else (0, 1, m//3, m//2, m-1)
        for j in js:
            lo, hi, p = pair(m, j, 135)
            left, right = (a*(3*m+i)/(3*m) for i in (j, j+1))
            center = left*right*iv.log(right/left)/(right-left)
            s = (one*(2*j*j+1)/(4*m))
            s -= (2*j*j+1)//(4*m)
            w = (center-left)*abs(2*s-1)
            low, high = iv.mpf(str(lo)), iv.mpf(str(hi))
            assert left < low < center < high < right
            assert abs(low-center+w) < iv.mpf("1e-81")
            assert abs(high-center-w) < iv.mpf("1e-81")
            assert 0 in 2*one*p.numerator/p.denominator-4*a*(1/left-1/right)
            assert Fraction(9*m*m, (3*m+j)*(3*m+j+1)*m) == 2*p*Fraction(3, 4)
            for side, val in enumerate((low, high)):
                assert scripted(m, j, side) == (lo, hi)[side]
                steps = 97 if m != M else 10**36
                value = steps*(val-a)/(b-a)
                series = tick_intervals(m, j, side, steps)
                for _ in range(5 if m != M else 1):
                    start, stop = next(series)
                    assert start.numerator*one/start.denominator < value
                    assert value < stop.numerator*one/stop.denominator
            count += 1
        ticks = 97 if m != M else 10**36
        # Replay identical integer draws and compare to a separate interval evaluation.
        for _ in range(40):
            replay = Random()
            replay.setstate(rng.getstate())
            index = sample_tick(m, ticks, rand=capped_draw(rng))
            while True:
                j = replay.randrange(m)
                t = 3*m+j
                if replay.randrange(t*(t+1)) < 9*m*m:
                    break
            speed = iv.mpf(str(pair(m, j, 115)[replay.randrange(2)]))
            x = ticks*(speed-a)/(b-a)
            u, size = 0, 1
            for _ in range(6):
                u = (u << 16)+replay.randrange(1 << 16)
                size <<= 16
            assert index < x+one*u/size <= x+one*(u+1)/size < index+1
        if m == M:
            continue
        x, weights = nodes(m)
        seen = set(x)
        assert len(x) == 2*m and len(seen) == 2*m
        assert abs(weights @ x-1) < 1e-14
        assert all(float(sample(m, rand=rng.randrange)) in seen for _ in range(20))
    print('Cell calculations', count, 'paired tick replays', 400)


def phase_tests():
    # Characteristic-function samples are lower estimates of the supremum.
    # Evaluate the band transform by integration by parts.
    from scipy.special import sici
    start, stop = float(a.mid), float(b.mid)

    def continuous(omega):
        l, u = start*omega, stop*omega
        sl, cl = sici(l)
        su, cu = sici(u)
        x = np.exp(1j*l)/start-np.exp(1j*u)/stop + 1j*omega*(cu-cl+1j*(su-sl))
        return 4*start*x

    for m in (8, 16, 32, 64, 128, 256):
        t = np.unique(np.r_[np.geomspace(2, 65*m, 301), 6*pi*m/start])
        x, w = nodes(m)
        err = abs(np.exp(1j*t[:, None]*x) @ w-continuous(t))/t**2
        scale = (start/(3*m))**2/sqrt(m)
        assert 0 < max(err) < 7*scale
        assert np.max(abs(np.exp(1j*t[:, None]*x) @ w)) < 1
        # Check the twisted quadratic sums in the proof on all prefixes.
        j = np.arange(m, dtype=float)
        for k in range(1, 1+m):
            phase = pi*k*j*j/m
            sums = np.cumsum(np.exp(1j*(phase+t[:25, None]*j)), axis=1)
            assert abs(sums).max() < 15*sqrt(k*m)
        print("m =", m, "sampled Fourier error / scale", "%.6g" % (max(err)/scale))


def matrix_tests():
    # Verify the localized energy inequality without using the clock fit.
    rng = np.random.default_rng(7810531)
    tol = 2e-10
    count = 0
    for size in range(4, 12):
        for trial in range(8):
            mu = rng.uniform(.2, 1., size)
            cut = int(rng.integers(1, size))
            mu[:cut] /= 2*mu[:cut].sum()
            mu[cut:] /= 2*mu[cut:].sum()
            f = np.where(np.arange(size) < cut, 1., -1.)
            flows = rng.uniform(.1, 1., (size, size))
            flows = flows+flows.T
            for _ in range(size if trial else 0):
                cycle = rng.permutation(size)[:rng.integers(3, size+1)]
                flows[cycle, np.roll(cycle, -1)] += rng.uniform(.1, 10.)
            np.fill_diagonal(flows, 0)
            Q = flows/mu[:, None]
            np.fill_diagonal(Q, -Q.sum(axis=1))
            Q *= 10.**rng.uniform(-3, .7)/max(-np.diag(Q))
            assert np.linalg.norm(mu @ Q) < tol and abs(mu @ f) < tol
            Qstar = Q.T*mu/mu[:, None]
            for L, R in ((Q, Qstar), (Qstar, Q)):
                ell = (L*np.log(L/R)).sum(axis=1)
                s = mu @ ell
                for t in (.3, 1., 2.1):
                    block = np.zeros((size+1, size+1))
                    block[:size, :size], block[:size, size] = L, ell
                    mat = expm(t*block)
                    P, charge = mat[:size, :size], mat[:size, -1]
                    assert abs(mu @ charge-t*s) < tol
                    v = P @ f
                    d = L @ v
                    for mask in (v*f < np.median(v*f), np.arange(size) == cut,
                                 np.ones(size, dtype=bool)):
                        alpha = mu*(mask+.007)
                        at = alpha @ P
                        loss = alpha @ np.log(alpha/mu)-at @ np.log(at/mu)
                        entropy = alpha @ charge+loss
                        var = np.maximum(0., 1-v*v)
                        assert entropy > -tol
                        rhs = sqrt(alpha @ var)+sqrt(max(0., entropy)*max(var[mask])/2)
                        assert t*sqrt((alpha*mask) @ (d*d)) <= rhs+tol
                        count += 1
                    # Endpoint Fisher bound for either time direction.
                    for sign in (1., -1.):
                        alpha = mu*(1+sign*.97*f)/2
                        at = alpha @ P
                        rate = at @ L
                        entropy = (alpha @ np.log(alpha/mu)-at @ np.log(at/mu)
                                   + alpha @ charge)
                        assert 2*t*t*(rate @ (rate/at)) <= entropy+tol
    print("Localized matrix bounds in both directions", count)


def figure(c1, c2):
    """Render the two constructions and the analytic bounds on page four."""
    from matplotlib import get_data_path
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    from reportlab.pdfgen.canvas import Canvas
    font_dir = Path(get_data_path())/"fonts"/"ttf"
    for name, suffix in (("Book", ""), ("Book-Bold", "Bol"), ("Book-Italic", "Italic")):
        file = "STIXGeneral"+suffix+".ttf"
        pdfmetrics.registerFont(TTFont(name, str(font_dir/file)))
    path = Path(__file__).resolve().parents[1] / "figures" / "clock_mesh.pdf"
    path.parent.mkdir(exist_ok=True)
    c = Canvas(str(path), pagesize=(450, 405), invariant=1, pageCompression=1, initialFontName="Book")
    c.setTitle("Equal spacing and paired settings")
    c.setAuthor("")
    left, right = 43, 432
    width = right-left

    def label(x, y, s, size=10, font="Book", align="left"):
        c.setFont(font, size)
        {"left": c.drawString, "right": c.drawRightString,
         "mid": c.drawCentredString}[align](x, y, s)

    def rule(x, y, x2, y2, gray=0, weight=.5):
        c.setStrokeGray(gray)
        c.setLineWidth(weight)
        c.line(x, y, x2, y2)

    label(0, 390, "A", 12, "Book-Bold")
    label(20, 390, "The same number of settings", 13, "Book-Bold")
    xs, weights = nodes(12)
    for y, points, title in ((340, np.linspace(0, 1, 24), "23 equal cells"),
                             (283, (xs/float(a.mid)-1)*3, "12 cells with a pair in each")):
        label(left, y+24, title, 11)
        rule(left, y, right, y, .4)
        if y == 283:
            for i in range(13):
                x = left+i*width/12
                rule(x, y-8, x, y+18, .65)
        for z in points:
            x = left+z*width
            rule(x, y, x, y+13, 0, 1.1)
            c.circle(x, y+13, 1.45, fill=1, stroke=0)
    label(left, 261, "0.8690", align="mid")
    label(right, 261, "1.1587", align="mid")
    label((left+right)/2, 261, "Clock multiplier", font="Book-Italic", align="mid")
    rule(0, 243, 450, 243, .68)
    label(0, 220, "B", 12, "Book-Bold")
    label(20, 220, "Loss relative to the continuous band", 13, "Book-Bold")
    y0, height = 38, 145
    for j in range(0, 9, 2):
        y = y0+j*height/8
        rule(left, y, right, y, .83)
        label(left-8, y-3, str(j), align="right")
    for j, name in enumerate(("0.00001", "0.0001", "0.001", "0.01", "0.1")):
        x = left+j*width/4
        rule(x, y0-3, x, y0)
        label(x, y0-15, name, align="mid")
    rule(left, y0, right, y0)
    rule(left, y0, left, y0+height)
    label((left+right)/2, 4, "Grid size times first lag, nh", 11, "Book-Italic", "mid")
    label(left, 194, "Asymptotic loss in entropy rate", 10, "Book-Italic")
    for i, (d, title) in enumerate(((c1, "Lower bound"), (c2, "Upper bound"))):
        c.setDash([3, 2] if i else [])
        c.setLineWidth(1.15)
        c.setStrokeGray(0)
        p = c.beginPath()
        for j in range(601):
            x = j/600
            z = float(d.mid)/10**(4*x-5)
            y = (log(z)-.5+.5/z**2 if z > 1 else 0)
            fun = p.lineTo if j else p.moveTo
            fun(left+x*width, y0+y*height/8)
        c.drawPath(p)
        c.line(286, 147+18*i, 310, 147+18*i)
        label(318, 144+18*i, title, 10.5)
    c.showPage()
    c.save()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    c1, c2 = critical()
    assert fine_lower() > coarse_upper()
    quadrature()
    phase_tests()
    matrix_tests()
    figure(c1, c2)
    print("All clock resolution checks passed.")
