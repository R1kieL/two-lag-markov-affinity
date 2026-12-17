"""Scalar bounds for the weak-driving coefficient and a vector figure."""

from math import cos, exp, expm1, log, pi, sin, sqrt
from pathlib import Path


def coupling(a, b):
    """Divided difference of the exponential with Dirichlet weights."""
    delta = abs(a - b)
    if delta == 0:
        return a * exp(-a)
    return sqrt(a * b) * exp(-min(a, b)) * (-expm1(-delta)) / delta


def tilted_mean(x):
    """Mean on [0, 1] with density proportional to exp(-x u)."""
    if abs(x) < 0.01:
        return 0.5 - x / 12 + x**3 / 720 - x**5 / 30240
    return 1 / x - 1 / expm1(x)


def optimal_partner(a):
    """Unique maximizer of coupling(a, b) over positive b."""
    low, high = 0.5, 1.5
    for _ in range(55):
        mid = (low + high) / 2
        if 2 * mid * tilted_mean(mid - a) < 1:
            low = mid
        else:
            high = mid
    return (low + high) / 2


def loaded_efficiency(a, b):
    """Uniform edge conductances with two extra vertex masses."""
    k = sqrt(min(a, b) / max(a, b))
    if k == 1:
        return 1.0
    return 4 * sin(pi * (1 - k) / 2) / ((1 - k) * (1 + k) * sqrt(pi * (pi + sin(pi * k) / k)))


def smooth_efficiency(a, b, nodes=160):
    """Periodic midpoint approximation for the figure, on one quadrant."""
    inverse, direct, mixed = 0.0, 0.0, 0.0
    eta = (a - b) / (a + b)
    for i in range(nodes):
        x = cos(pi * (i + 0.5) / nodes)
        root = sqrt(1 + eta * x)
        direct += root
        inverse += 1 / root
        mixed += x / root
    return nodes**2 / (direct * sqrt((inverse - mixed) * (inverse + mixed)))


def candidate_bounds(a):
    """Each upper value uses an actual choice of the partner, with no optimality assumption."""
    partner = optimal_partner(a)
    best = coupling(a, partner)
    # The smooth construction at b = 1 is close to optimal around a = 1.
    gains = [coupling(a, a), best * loaded_efficiency(a, partner)]
    for b in (1.0, partner):
        gains.append(coupling(a, b) * smooth_efficiency(a, b))
    return 2 * pi / best, 2 * pi / max(gains), 2 * pi / coupling(a, a)


def draw_figure():
    from reportlab.lib.colors import HexColor
    from reportlab.pdfgen.canvas import Canvas

    path = Path(__file__).resolve().parents[1] / "figures" / "prefactor.pdf"
    path.parent.mkdir(exist_ok=True)
    canvas = Canvas(str(path), pagesize=(494, 196), invariant=1)
    canvas.setTitle("Bounds on the small-gap coefficient")
    ink, teal, rust, gray = "#161616", "#696969", "#777777", "#4e4e4e"
    x0, y0, width, height = 32, 33, 300, 149
    y_min, y_max = 15, 46

    def xy(r, value):
        return x0 + width * (r - 0.05) / 0.85, y0 + height * (value - y_min) / (y_max - y_min)

    def label(x, y, string, color=ink, size=9, align="left", bold=False):
        canvas.setFillColor(HexColor(color))
        canvas.setFont("Helvetica-Bold" if bold else "Helvetica", size)
        writer = {"left": canvas.drawString, "right": canvas.drawRightString,
                  "center": canvas.drawCentredString}[align]
        writer(x, y, string)

    def stroke(color, weight, dash=()):
        canvas.setStrokeColor(HexColor(color))
        canvas.setLineWidth(weight)
        canvas.setDash(dash)

    samples = [0.05 + 0.85 * i / 340 for i in range(341)]
    samples.append(exp(-1))
    samples.sort()
    values = [(r, candidate_bounds(-log(r))) for r in samples]
    for value in (20, 25, 30, 35, 40, 45):
        _, y = xy(0.05, value)
        stroke("#dddddd", 0.5)
        canvas.line(x0, y, x0 + width, y)
        label(x0 - 6, y - 3, str(value), gray, align="right")
    for r in (0.1, 0.3, 0.5, 0.7, 0.9):
        x, _ = xy(r, y_min)
        label(x, y0 - 12, f"{r:.1f}", gray, align="center")
    label(x0, 186, "Coefficient of the square-root gap", size=9.5, bold=True)
    label(x0 + width / 2, 5, "First-lag autocorrelation r", align="center")
    canvas.saveState()
    clip = canvas.beginPath()
    clip.rect(x0, y0, width, height)
    canvas.clipPath(clip, stroke=0)
    filled = canvas.beginPath()
    filled.moveTo(*xy(values[0][0], values[0][1][0]))
    for r, row in values:
        filled.lineTo(*xy(r, row[0]))
    for r, row in reversed(values):
        filled.lineTo(*xy(r, row[1]))
    filled.close()
    canvas.setFillColor(HexColor("#d5d5d5"))
    canvas.drawPath(filled, fill=1, stroke=0)
    styles = [(2, rust, (4, 2)), (1, teal, ()), (0, ink, ())]
    for index, color, dash in styles:
        stroke(color, 1.45, dash)
        line = canvas.beginPath()
        for i, (r, row) in enumerate(values):
            point = xy(r, row[index])
            if i == 0:
                line.moveTo(*point)
            else:
                line.lineTo(*point)
        canvas.drawPath(line, fill=0, stroke=1)
    canvas.restoreState()
    stroke(gray, 0.65)
    canvas.line(x0, y0, x0 + width, y0)
    canvas.line(x0, y0, x0, y0 + height)
    corner = xy(exp(-1), 2 * pi * exp(1))
    canvas.setFillColor(HexColor(ink))
    canvas.circle(*corner, 2.7, fill=1, stroke=0)
    label(corner[0] + 3, corner[1] + 13, "17.0795", size=8.5, bold=True)
    labels = ("Continuous-time floor", "Weighted-ring ceiling", "Homogeneous ring")
    for i, (index, color, dash) in enumerate(styles):
        y = 160 - i * 18
        stroke(color, 1.5, dash)
        canvas.line(350, y, 368, y)
        label(373, y - 3, labels[index], size=9.2)
    label(350, 91, "The bounds meet", bold=True, size=10)
    label(350, 76, "at r = 1/e. The optimum", size=9.2)
    label(350, 63, "there is exactly 2 pi e.", size=9.2)
    canvas.showPage()
    canvas.save()
    print(path)


if __name__ == "__main__":
    draw_figure()
