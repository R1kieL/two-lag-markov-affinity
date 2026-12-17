"""Vector plates for the binary clock and entropy prefactor papers."""

from math import atanh, cos, exp, expm1, pi, sin, sqrt
from pathlib import Path

def _ink(name):
    # Allow the verification script to use the scalar formulas without ReportLab.
    from reportlab.lib.colors import HexColor
    return HexColor(name)


INK, DARK, MID, RULE = "#171717", "#292929", "#656565", "#CACACA"


def label(c, x, y, text, color=INK, size=9, bold=False, center=False):
    c.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    c.setFillColor(_ink(color))
    (c.drawCentredString if center else c.drawString)(x, y, text)


def edge(c, p, q, color=RULE, width=0.8):
    c.setLineWidth(width)
    c.setStrokeColor(_ink(color))
    c.line(*p, *q)


def draw_rings(output):
    from reportlab.pdfgen.canvas import Canvas
    c = Canvas(str(output), pagesize=(480, 161), invariant=1)
    c.setTitle("Hidden states and the two sign classes")
    for col, n in enumerate((6, 7, 8)):
        x, y, radius = 81+158*col, 84, 43
        k = n//2
        label(c, x, 146, f"{n} states", size=10, bold=True, center=True)
        points = []
        for size, offset in ((k, 0), (n-k, pi)):
            for j in range(size):
                phi = (j+0.5)*pi/size+offset
                points.append((x-radius*cos(phi), y+radius*sin(phi)))
        for j in range(n):
            a, b = points[j], points[(j+1) % n]
            gate = j in (k-1, n-1)
            if gate:
                c.setDash((2, 2))
            edge(c, a, b, INK if gate else (DARK if j < k else MID), 1.25)
            c.setDash([])
        for j, (a, b) in enumerate(points):
            c.setFillColor(_ink(DARK if j < k else MID))
            c.circle(a, b, 6, fill=1, stroke=0)
            edge(c, (a-2.7, b), (a+2.7, b), "#FFFFFF", 1.3)
            if j < k:
                edge(c, (a, b-2.7), (a, b+2.7), "#FFFFFF", 1.3)
        label(c, x, y-3, f"{k} + {n-k}", center=True, bold=True)
        label(c, x, 15, ("15.75", "7.875", "64")[col]+"  leading constant",
              center=True, size=8.5)
        if col < 2:
            edge(c, (x+79, 8), (x+79, 154))
    c.showPage()
    c.save()


def response(a, b):
    s = abs(a-b)
    divided = exp(-min(a, b))*(-expm1(-s)/s if s else 1.)
    return a*b/(a+b)*divided**2


def optimum(a):
    left, right = 1e-10, 20.
    for _ in range(90):
        x, y = (2*left+right)/3, (left+2*right)/3
        if response(a, x) < response(a, y):
            left = x
        else:
            right = y
    return response(a, (left+right)/2)


def competitor(a):
    r, omega = exp(-a), 0.8
    phi = sqrt(omega**2-0.25**2)
    first = exp(-1.25)*(cos(phi)-0.25*sin(phi)/phi)
    second = exp(-2.5)*(cos(2*phi)-0.25*sin(2*phi)/phi)
    gain = 2*r*first-second-r*r
    sigma = omega*(atanh(omega/1.5)+atanh(omega))
    return sigma/gain if gain > 0 else float("inf")


def draw_slopes(output):
    from reportlab.pdfgen.canvas import Canvas
    c = Canvas(str(output), pagesize=(480, 174), invariant=1)
    c.setTitle("Entropy slopes of regular and rare-state families")
    label(c, 0, 162, "Entropy cost per unit gap", bold=True)

    def point(a, val):
        return 34+64*a, 30+val*0.93

    for val in (0, 30, 60, 90, 120):
        x, y = point(0, val)
        edge(c, (x, y), (354, y), RULE, 0.5)
        label(c, 15, y-3, str(val), size=8, center=True)
    for a in range(6):
        x, y = point(a, 0)
        edge(c, (x, y-3), (x, y), INK)
        label(c, x, 16, str(a), size=8, center=True)
    label(c, 194, 2, "Decay parameter a = -log r", center=True, size=9)
    for func, color in ((lambda a: 1/optimum(a), DARK), (competitor, MID)):
        c.setStrokeColor(_ink(color))
        c.setLineWidth(1.6)
        path = c.beginPath()
        first = True
        for i in range(1, 1001):
            a, val = i/200, func(i/200)
            if val > 130:
                continue
            (path.moveTo if first else path.lineTo)(*point(a, val))
            first = False
        c.drawPath(path)
        c.setFillColor(_ink(color))
        c.circle(*point(4, func(4)), 2.7, fill=1, stroke=0)
    label(c, 363, 143, "Four states", DARK, bold=True)
    label(c, 363, 132, "Nonconcentrating", DARK, size=8.3)
    label(c, 363, 122, "optimum", DARK, size=8.3)
    label(c, 363, 86, "Six states", MID, bold=True)
    label(c, 363, 75, "Rare square trial", MID, size=8.3)
    c.showPage()
    c.save()


if __name__ == "__main__":
    figures = Path(__file__).resolve().parents[1] / "figures"
    figures.mkdir(exist_ok=True)
    draw_rings(figures / "binary_clock.pdf")
    draw_slopes(figures / "entropy_prefactor.pdf")
    print("Rendered two plates. At a=4:", 1/optimum(4), competitor(4))
