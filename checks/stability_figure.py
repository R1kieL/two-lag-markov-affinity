"""Render two vector plates for the near-equality manuscript."""

from cmath import exp as cexp, sqrt as csqrt
from math import atan, cos, pi, sin, sqrt, tan
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas


INK, DARK, MID = "#171717", "#292929", "#686868"
RULE, PALE, LIGHT = "#BBBBBB", "#F1F1F1", "#DDDDDD"


def label(c, x, y, text, size=9, color=INK, bold=False, center=False):
    c.setFillColor(HexColor(color))
    c.setFont("Helvetica-Bold" if bold else "Helvetica", size)
    func = c.drawCentredString if center else c.drawString
    func(x, y, text)


def segment(c, a, b, color=INK, width=1):
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(width)
    c.line(*a, *b)


def node(c, point, sign):
    x, y = point
    c.setFillColor(HexColor(DARK if sign > 0 else MID))
    c.circle(x, y, 7, fill=1, stroke=0)
    segment(c, (x-3, y), (x+3, y), "#FFFFFF", 1.2)
    if sign > 0:
        segment(c, (x, y-3), (x, y+3), "#FFFFFF", 1.2)


def triangle(c, points, base):
    edge, fill = (DARK, PALE) if base > 0 else (MID, LIGHT)
    c.setFillColor(HexColor(fill))
    c.setStrokeColor(HexColor(edge))
    c.setLineWidth(1.05)
    path = c.beginPath()
    path.moveTo(*points[0])
    for p in points[1:]:
        path.lineTo(*p)
    path.close()
    c.drawPath(path, fill=1)


def triangles(c):
    label(c, 4, 136, "A    Triangles sharing one vertex", bold=True, size=10)
    label(c, 288, 136, "B    The same four complex values", bold=True, size=10)
    segment(c, (273, 6), (273, 145), RULE, 0.6)
    spine = [(13+i*40, 69) for i in range(7)]
    for i in range(6):
        sign = (-1)**i
        tip = (33+40*i, 69+34.64*sign)
        triangle(c, [spine[i], spine[i+1], tip], sign)
        node(c, tip, -sign)
    for i, point in enumerate(spine):
        node(c, point, (-1)**i)
    label(c, 134, 6, "Signs give the measured binary signal", center=True)
    center = (378, 74)
    radius = 27.5
    u, v = complex(1, 1/sqrt(3)), complex(-1, sqrt(3))

    def xy(z):
        return center[0]+radius*z.real, center[1]+radius*z.imag

    for sign in (1, -1):
        triangle(c, [xy(sign*u), xy(-sign*u), xy(sign*v)], sign)
        c.setFillColor(HexColor(INK))
        c.circle(*xy(sign*v/3), 2, fill=1, stroke=0)
    for sign in (1, -1):
        node(c, xy(sign*u), sign)
        node(c, xy(sign*v), -sign)
    label(c, 378-radius, 6, "x = -1", center=True)
    label(c, 378+radius, 6, "x = +1", center=True)
    label(c, 434, 71, "Centers", size=8.5)
    segment(c, (428, 74), (392, 74), RULE, .7)
    segment(c, (392, 74), (387.2, 60), INK, .6)
    segment(c, (392, 74), (368.8, 88), INK, .6)
    c.showPage()


def errors(speed):
    """Compute deviations independently in two-dimensional Fourier blocks."""
    n = 5
    k = 1/(3*tan(pi/n))
    out = atan(k)/k/(1-cos(2*pi/n))
    lag = rate = 0.
    for m in range(n):
        a = 2*pi*m/n
        lam = out*complex(1-cos(a), sin(a)/3)
        root = csqrt(speed**2+lam**2)
        slow = cexp(-speed-lam+root)
        fast = cexp(-speed-lam-root)
        for sign in (1, -1):
            val = (slow+fast)/2+(slow-fast)*(speed+sign*lam)/(2*root)
            lag += abs(val-cexp(-lam))**2
            rate += abs(lam)**2
    return sqrt(lag/(2*n)), sqrt(rate/(2*n))


def twins(c):
    label(c, 4, 136, "A    A fast leaf at every site", bold=True, size=10)
    label(c, 214, 136, "B    Error of the class dynamics", bold=True, size=10)
    segment(c, (194, 6), (194, 145), RULE, .6)

    def radial(i, radius):
        return 86+radius*sin(2*pi*i/5), 65+radius*cos(2*pi*i/5)

    for i in range(5):
        segment(c, radial(i, 32), radial(i+1, 32), DARK, 1.75)
        segment(c, radial(i, 32), radial(i, 57), INK, 1.)
    for i in range(5):
        for radius, fill in ((32, DARK), (57, MID)):
            c.setFillColor(HexColor(fill))
            c.circle(*radial(i, radius), 4.5, fill=1, stroke=0)
    label(c, 86, 65, "Ring", center=True, bold=True, color=DARK)
    label(c, 100, 118, "Leaf", color=MID, bold=True)
    label(c, 86, 1, "Both spoke rates equal M", center=True)
    segment(c, (211, 122), (471, 122), INK, .75)
    segment(c, (211, 100), (471, 100), RULE, .6)
    for x, title in [(244, "Speed M"), (337, "Unit lag"), (428, "Generator")]:
        label(c, x, 107, title, center=True, bold=True)
    for j, speed in enumerate((20, 200, 2000, 20000)):
        lag, rate = errors(speed)
        y = 84-j*20
        label(c, 244, y, f"{speed:,}", center=True)
        label(c, 337, y, f"{lag:.7f}", center=True, color=DARK, bold=True)
        label(c, 428, y, f"{rate:.6f}", center=True)
    segment(c, (211, 16), (471, 16), INK, .75)
    c.showPage()


if __name__ == "__main__":
    out = Path(__file__).resolve().parents[1] / "figures" / "stability.pdf"
    out.parent.mkdir(exist_ok=True)
    plot = Canvas(str(out), pagesize=(480, 150), invariant=1)
    plot.setTitle("Near the maximal gap: triangle chains and fast leaves")
    triangles(plot)
    twins(plot)
    plot.save()
    print(out)
