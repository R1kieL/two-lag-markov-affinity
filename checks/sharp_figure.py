"""Vector figure for the exact gap-only affinity cost on the five-site ring."""

from math import atan, atanh, cos, exp, pi, sin, tan
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas


def k_from_root_gap(root):
    if not 0 <= root < 1:
        raise ValueError("The square root of the gap must be in [0,1).")
    if not root:
        return 0.0
    low, high = 0.0, pi/2
    for _ in range(62):
        angle = (low + high)/2
        if sin(angle) * exp(-angle / tan(angle)) < root:
            low = angle
        else:
            high = angle
    return tan((low + high)/2)


def draw():
    output = Path(__file__).resolve().parents[1] / "figures" / "sharp_gap.pdf"
    output.parent.mkdir(exist_ok=True)
    canvas = Canvas(str(output), pagesize=(480, 171), invariant=1)
    canvas.setTitle("What one autocorrelation gap reveals on the five-state ring")
    ink, green, blue, grid = "#171717", "#222222", "#777777", "#d9d9d9"
    gold = "#444444"
    nu, alpha = sin(2*pi/5), 3*(1-cos(2*pi/5))
    peak = atan(nu / alpha)/nu

    def value(h, cap):
        k = k_from_root_gap(abs(sin(nu*h))*exp(-alpha*h))
        return 10*atanh(k*tan(pi/5)) if cap else 2*pi*k

    def label(x, y, text, color=ink, size=9, bold=False, centered=False):
        canvas.setFillColor(HexColor(color))
        canvas.setFont("Helvetica-Bold" if bold else "Helvetica", size)
        writer = canvas.drawCentredString if centered else canvas.drawString
        writer(x, y, text)

    def point(h, cost):
        return 24 + h*290, 27 + cost*34

    label(2, 158, "Lower bound on maximum cycle affinity", bold=True)
    canvas.setLineWidth(0.43)
    canvas.setStrokeColor(HexColor(grid))
    for i in range(4):
        x, y = point(0, i)
        canvas.line(x, y, 372, y)
        label(x-13, y-3, str(i))
    for j in range(7):
        x, y = point(j/5, 0)
        canvas.line(x, y-2, x, y)
        label(x, y-13, f"{j/5:g}", centered=True)
    label(198, 1, "Sampling lag h", centered=True)
    peak_x, peak_y = point(peak, value(peak, True))
    canvas.setDash((3, 2))
    canvas.setStrokeColor(HexColor(gold))
    canvas.line(24, peak_y, 372, peak_y)
    canvas.setStrokeColor(HexColor(ink))
    canvas.line(peak_x, 27, peak_x, peak_y)
    canvas.setDash([])
    label(380, peak_y-3, "True cost  5 log 2", color=gold, bold=True)
    label(peak_x+7, 43, "h = 0.452279...", size=8.5, bold=True)

    for cap, color in ((True, green), (False, blue)):
        curve = canvas.beginPath()
        for j in range(481):
            h = j/400
            xy = point(h, value(h, cap))
            if j:
                curve.lineTo(*xy)
            else:
                curve.moveTo(*xy)
        canvas.setLineWidth(1.85)
        canvas.setStrokeColor(HexColor(color))
        canvas.setFillColor(HexColor(color))
        canvas.drawPath(curve)
        x, y = point(peak, value(peak, cap))
        canvas.circle(x, y, 2.8, fill=1, stroke=0)
        x, y = point(1.2, value(1.2, cap))
        canvas.setLineWidth(0.7)
        canvas.line(x, y, 378, y)
        label(382, y-3, "Cap of five" if cap else "No cap", color=color, bold=True)

    canvas.showPage()
    canvas.save()
    print(output)


if __name__ == "__main__":
    draw()
