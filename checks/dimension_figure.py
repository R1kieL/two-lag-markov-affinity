"""Draw the dimension-gap example using stable two-by-two logarithms."""

from math import log, log10, pi, sqrt
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas


def costs(p):
    u, q = 0.75, 0.25
    weight = p / (u + 2 * p)
    y2 = 4 * p**2 + (weight * u**2 - 0.75 * p**2) / (1 - weight)
    determinant = y2 - 2 * p * q
    center = (q - 2 * p) / 2
    high = center + sqrt(center**2 - determinant)
    low = determinant / high
    slope = log(high / low) / (high - low)
    fast = -log(high) + slope * (high + 2 * p)
    slow = -log(high) + slope * (high - q)
    return (3 * pi / 4) / (-log(p / 2)), slope * sqrt(y2 / (fast * slow))


def draw():
    output = Path(__file__).resolve().parents[1] / "figures" / "dimension.pdf"
    output.parent.mkdir(exist_ok=True)
    canvas = Canvas(str(output), pagesize=(480, 158), invariant=1)
    canvas.setTitle("A gap between two and three dimensions")
    ink, green, orange = "#181818", "#151515", "#767676"

    def label(x, y, value, color=ink, size=9, bold=False, centered=False):
        canvas.setFillColor(HexColor(color))
        canvas.setFont("Helvetica-Bold" if bold else "Helvetica", size)
        writer = canvas.drawCentredString if centered else canvas.drawString
        writer(x, y, value)

    def point(exponent, cost):
        return 40 + 300 * (exponent - 3) / 9, 30 + 110 * (1 + log10(cost) / 5)

    label(2, 147, "Sector constant K", size=9, bold=True)
    canvas.setLineWidth(0.45)
    canvas.setStrokeColor(HexColor("#cccccc"))
    for decade in range(6):
        x, y = point(3, 10**(-decade))
        canvas.line(x, y, 340, y)
        label(1, y - 3, f"{10**(-decade):.{decade}f}", size=8)
    for power in (3, 6, 9, 12):
        x, _ = point(power, 1)
        label(x, 17, str(power), size=9, centered=True)
    label(190, 3, "Exponent n for p = 10 to the power -n", centered=True)
    x, _ = point(6, 1)
    canvas.setDash((2, 2))
    canvas.line(x, 30, x, 140)
    canvas.setDash([])
    for index, color in enumerate((orange, green)):
        line = canvas.beginPath()
        for i in range(181):
            power = 3 + i / 20
            xy = point(power, costs(10**(-power))[index])
            if i == 0:
                line.moveTo(*xy)
            else:
                line.lineTo(*xy)
        canvas.setStrokeColor(HexColor(color))
        canvas.setFillColor(HexColor(color))
        canvas.setLineWidth(1.6)
        canvas.drawPath(line)
        x, y = point(6, costs(1e-6)[index])
        canvas.circle(x, y, 2.4, fill=1, stroke=0)
    label(350, 126, "Two dimensions", orange, bold=True)
    label(350, 114, "Proved lower bound", orange)
    label(350, 89, "At n = 6 the costs", ink)
    label(350, 77, "differ by a factor", ink)
    label(350, 65, "of at least 16.5.", ink, bold=True)
    label(350, 42, "Three dimensions", green, bold=True)
    label(350, 30, "Explicit construction", green)
    canvas.showPage()
    canvas.save()
    print(output)


if __name__ == "__main__":
    draw()
