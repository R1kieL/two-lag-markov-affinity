"""Make two navigable reading copies from the archived v0.1 PDFs.

The source pages keep their original content streams and printed numbers.
Rebuild links explicitly so duplicate TeX destination names in different
manuscripts cannot send a reader into the wrong proof.
"""
import argparse
from io import BytesIO
from math import atan, cos, exp, pi, sin
from pathlib import Path
import re

from pypdf import PdfReader, PdfWriter
from pypdf.annotations import Link
from pypdf.generic import Fit, NullObject
from reportlab.pdfgen.canvas import Canvas


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output/pdf/readers"
TAG = "https://github.com/R1kieL/two-lag-markov-affinity/blob/v0.1/"
GAP = "output/pdf/sharp_gap.pdf"
RIGID = "followup/rigidity/output/pdf/rigidity.pdf"
RES = "output/pdf/resolution.pdf"
SAMPLE = (
    (1, "Model and units", "Which signal, which error tolerance and which hidden networks?"),
    (2, "The cost at each state budget", "Compare the full curve with specific finite samples."),
    (145, "One to six readings", "Choose a row by the number of readings and the time horizon."),
    (182, "Moving the horizon", "How far can the last reading fall short of a critical time?"),
    (201, "Finite witnesses", "Four feasible chains test a change in the early readings."),
    (211, "Same data, different costs", "Two six-state chains meet the same five error constraints."),
    (212, "Scope and references", "See what remains open, including finite trajectories."),
)
W, H = 595.28, 841.89
LEFT, RIGHT = 49, W - 49
ROMAN, ITALIC, SANS, BOLD = "Times-Roman", "Times-Italic", "Helvetica", "Helvetica-Bold"


def rule(c, y, left=LEFT, right=RIGHT, shade=0.72, thickness=0.48):
    c.setStrokeGray(shade)
    c.setLineWidth(thickness)
    c.line(left, y, right, y)


def line(c, x, y, s, font=ROMAN, size=12, grey=0.08, align="left", end=RIGHT):
    c.setFillGray(grey)
    c.setFont(font, size)
    width = c.stringWidth(s, font, size)
    x -= width * {"left": 0, "right": 1, "center": 0.5}[align]
    if x < LEFT - 0.1 or x + width > end + 0.1:
        raise ValueError(f"Text outside its column at y={y}: {s}")
    c.drawString(x, y, s)


def heading(c, kind, title, intro):
    line(c, LEFT, 794, "TWO   /   MARKOV NETWORKS", BOLD, 9)
    line(c, RIGHT, 794, kind, SANS, 9, .32, "right")
    rule(c, 783, shade=.13, thickness=.8)
    line(c, LEFT, 734, title, ROMAN, 32)
    for j, s in enumerate(intro):
        line(c, LEFT, 705 - 18*j, s, ROMAN, 14.5)


def footer(c):
    rule(c, 62, shade=.15)
    line(c, LEFT, 44, "Unsigned working papers developed with OpenAI Codex. Independent review is pending.", ITALIC, 10)
    line(c, RIGHT, 44, "R1kieL   /   CC BY 4.0", SANS, 8, .3, "right")


def sampling_plot(c):
    # The five-site ring in Section 9. Use the analytic maximizing lag.
    decay = 3 * (1 - cos(2 * pi / 5))
    frequency = sin(2 * pi / 5)
    h = atan(frequency / decay) / frequency
    rho = lambda t: exp(-decay * abs(t)) * cos(frequency * t)
    r, s = rho(h), rho(2*h)
    assert abs(r - .355914514519) < 1e-12 and abs(s - .100011049117) < 1e-12
    x = lambda t: 182 + 47*t
    y = lambda value: 528 + 104*value
    line(c, LEFT, 650, "AUTOCORRELATION", BOLD, 8.5)
    rule(c, y(0), LEFT, 318)
    for t, label in zip(range(-2, 3), ("-2h", "-h", "0", "h", "2h")):
        c.setStrokeGray(.72)
        c.setLineWidth(.5)
        c.line(x(t), y(0), x(t), y(rho(h*t)))
        line(c, x(t), 511, label, ITALIC, 10.5, .24, "center")
    path = c.beginPath()
    for k in range(-280, 281):
        t = k / 100
        (path.moveTo if k == -280 else path.lineTo)(x(t), y(rho(h*t)))
    c.setLineWidth(1.45)
    c.setStrokeGray(.07)
    c.drawPath(path)
    for t in range(-2, 3):
        c.setFillGray(.06)
        c.circle(x(t), y(rho(h*t)), 2.65, fill=1, stroke=0)
    line(c, x(1)+10, y(r)+4, f"{r:.3f}", SANS, 10, end=318)
    line(c, x(2)+7, y(s)+7, f"{s:.3f}", SANS, 10, end=318)
    line(c, 353, 650, "AFTER TWO LAGS", BOLD, 8.5)
    line(c, 353, 610, f"{r*r:.3f}", ROMAN, 28)
    line(c, 353, 592, "Lower limit at detailed balance", SANS, 10)
    rule(c, 577, 353, RIGHT)
    line(c, 353, 541, f"{s:.3f}", ROMAN, 28)
    line(c, 353, 523, "Actual correlation on the ring", SANS, 10)
    line(c, LEFT, 483, f"A cosine on a five-site ring with jump rates 2 and 1. The lag h is approximately {h:.6f}.", ITALIC, 11)


def core_cover(c):
    heading(c, "TWO PAPERS    /    READING GUIDE", "Can two lags reveal hidden driving?", [
        "A signal can look identical in reverse. Two values of its autocorrelation can",
        "still rule out equilibrium in the network behind it."])
    sampling_plot(c)
    line(c, LEFT, 456, "At detailed balance the second value must be at least the square of the first. Both values", ROMAN, 12.5)
    line(c, LEFT, 439, "here are positive and falling, yet the second falls short by about 0.02666.", ROMAN, 12.5)
    links = []
    for y, title, count, body, targets in [
        (413, "01    The sharp cost of the shortfall", "9 PAGES", [
            "For this example the infimum of the largest cycle affinity is about 2.883.",
            "If every simple cycle has at most five vertices, the minimum rises to about 3.466."],
         [("Start with the graph", "p. 9", 9), ("Main result", "p. 1", 1), ("Proof", "pp. 2-5", 2)]),
        (281, "02    Keeping the first correlation fixed", "28 PAGES", [
            "Fix the first correlation between zero and one and let the shortfall approach zero.",
            "Only at 1/e can networks of unrestricted size approach the leading operator bound."],
         [("Equality test", "p. 1", 10), ("Why it is strict", "p. 6", 15), ("Other cycle costs", "p. 24", 33)])]:
        rule(c, y, shade=.32)
        line(c, LEFT, y-28, title, ROMAN, 19.5)
        line(c, RIGHT, y-26, count, SANS, 9, .3, "right")
        for j, row in enumerate(body):
            line(c, LEFT, y-51-j*16, row, ROMAN, 12.5)
        for j, (label, mark, target) in enumerate(targets):
            a, b = LEFT+j*170, LEFT+j*170+157
            line(c, a, y-96, label, BOLD, 9.5, end=b-30)
            line(c, b, y-96, mark, SANS, 9.5, .23, "right")
            rule(c, y-103, a, b, .48)
            links.append(((a, y-105, b, y-82), target))
    line(c, LEFT, 156, "The link between the papers", ITALIC, 11.6)
    line(c, LEFT+149, 156, "The first paper's minimizing correlation tends to 1/e as the gap closes.", ROMAN, 11.1)
    line(c, LEFT, 131, "ASSUMPTIONS", BOLD, 8.5)
    line(c, LEFT, 112, "Stationary, finite, irreducible Markov jump dynamics with constant rates, even states under time", ROMAN, 11.5)
    line(c, LEFT, 97, "reversal and an instantaneous real readout. These are population correlations.", ROMAN, 11.5)
    line(c, LEFT, 76, "Select an underlined entry. Page references use each paper's own numbering.", ITALIC, 11)
    footer(c)
    return links


def resolution_cover(c):
    heading(c, "TECHNICAL REFERENCE    /    SELECTED PAGES", "Finite resolution in seven pages", [
        "How much dissipation can a binary clock hide within a fixed tolerance?",
        "The following pages locate the claims and examples in the 212-page study."])
    rule(c, 660, shade=.18)
    line(c, LEFT, 638, "HOW TO READ THE TABLES", BOLD, 9)
    line(c, LEFT, 613, "Each measurement specifies an interval for a population correlation. The unknown", ROMAN, 13)
    line(c, LEFT, 596, "network must meet every interval at once. A bound on the number of states caps", ROMAN, 13)
    line(c, LEFT, 579, "the entire network. From page 44 onward that cap is six.", ROMAN, 13)
    line(c, LEFT, 551, "ORIGINAL PAGE", BOLD, 8.3)
    line(c, 152, 551, "SELECT A QUESTION", BOLD, 8.3)
    links = []
    for index, (page, title, text) in enumerate(SAMPLE):
        y = 540 - index*51
        rule(c, y)
        line(c, LEFT, y-32, str(page), ROMAN, 23)
        line(c, 152, y-21, title, BOLD, 11)
        line(c, 152, y-38, text, ROMAN, 11.5)
        links.append(((LEFT, y-49, RIGHT, y-1), index+1))
    rule(c, 183, shade=.2)
    line(c, LEFT, 160, "SCOPE OF THIS EXTRACT", BOLD, 8.6)
    line(c, LEFT, 141, "These are unchanged selections from the working paper. The proofs span multiple sections", ROMAN, 12)
    line(c, LEFT, 125, "and have not had a complete independent audit. A feasible example alone cannot prove", ROMAN, 12)
    line(c, LEFT, 109, "optimality. Links to omitted theorems open their statements in the versioned TeX source.", ROMAN, 12)
    line(c, LEFT, 79, "Full paper and proofs   /   212 pages", BOLD, 10)
    rule(c, 74, LEFT, 230, .45)
    links.append(((LEFT, 72, 230, 94), TAG+RES))
    footer(c)
    return links


def page_one(draw):
    buf = BytesIO()
    canvas = Canvas(buf, pagesize=(W, H), invariant=1)
    links = draw(canvas)
    canvas.showPage()
    canvas.save()
    buf.seek(0)
    return PdfReader(buf), links


def theorem_lines():
    source = (ROOT/"paper/resolution.tex").read_text(encoding="utf8")
    # Find the statement itself, not the first occurrence of its label.
    rows = [i for i, line_text in enumerate(source.splitlines(), 1)
            if line_text.startswith(r"\begin{theorem}")]
    assert len(rows) == 19
    return {f"theorem.{i}": TAG+f"paper/resolution.tex#L{n}"
            for i, n in enumerate(rows, 1)}


def build(extract=False):
    """Make links point to page objects in the new file, never a duplicate name."""
    OUT.mkdir(parents=True, exist_ok=True)
    writer = PdfWriter()
    writer.page_mode = "/UseOutlines"
    dest = OUT / ("resolution-map.pdf" if extract else "two-lags.pdf")
    writer.add_metadata({"/Title": "Finite resolution | Selected pages" if extract else
                         "Two autocorrelation lags | Two working papers",
                         "/Subject": "Reading copy of the v0.1 papers. Retain original page numbers.",
                         "/Producer": "Two-lag reading guides"})
    cover, front_links = page_one(resolution_cover if extract else core_cover)
    writer.add_page(cover.pages[0])
    writer.add_outline_item("Reading guide", 0, bold=True)
    writer.set_page_label(0, 0, prefix="Guide")
    links = [(0, rect, to, Fit.fit()) for rect, to in front_links]
    sources = [(cover, 0)]
    if extract:
        fallback = theorem_lines()
        sections = [(RES, [n for n, _, _ in SAMPLE], "")]
    else:
        sections = [(GAP, list(range(1, 10)), "Gap "), (RIGID, list(range(1, 29)), "Limit ")]
    for pdf, pages, prefix in sections:
        doc = PdfReader(ROOT/pdf)
        offset = len(writer.pages)
        index = {n-1: offset+j for j, n in enumerate(pages)}
        if extract:
            assert len(doc.pages) == 212
            titles = [title for _, title, _ in SAMPLE]
            parent = None
        else:
            assert len(doc.pages) == len(pages)
            title = "01   The gap alone" if prefix == "Gap " else "02   The fixed-correlation limit"
            group_title = title
            if prefix == "Gap ":
                source = (ROOT/"paper/sharp_gap.tex").read_text(encoding="utf8")
                titles = re.findall(r"^\\head\{\d+\\quad\s+([^}]+)\}", source, re.M)
            else:
                assert all(doc.get_destination_page_number(d) == j for j,d in enumerate(doc.outline))
                titles = [d.title.split(" ",1)[1] for d in doc.outline]
            assert len(titles) == len(pages)
        for n, title in zip(pages, titles):
            page = doc.pages[n-1]
            num = index[n-1]
            writer.add_page(page, excluded_keys=("/Annots",))
            sources.append((doc, n-1))
            if prefix and num == offset:
                parent = writer.add_outline_item(group_title, offset, bold=True, is_open=False)
            writer.add_outline_item(f"{prefix}{n}   {title}", num, parent=parent)
            if extract:
                writer.set_page_label(num, num, style="/D", prefix="p. ", start=n)
            for obj in page.get("/Annots", []):
                a = obj.get_object()
                assert a["/Subtype"] == "/Link"
                action = a["/A"]
                rect = tuple(map(float, a["/Rect"]))
                if action["/S"] == "/URI":
                    links.append((num, rect, str(action["/URI"]), None))
                    continue
                assert action["/S"] == "/GoTo"
                label = str(action["/D"])
                d = doc.named_destinations[label]
                to = doc.get_destination_page_number(d)
                if to not in index:
                    assert extract and label in fallback
                    links.append((num, rect, fallback[label], None))
                    continue
                assert d.typ == "/XYZ"
                xyz = [None if v is None or isinstance(v, NullObject) else float(v)
                       for v in (d.left, d.top, d.zoom)]
                links.append((num, rect, index[to], Fit.xyz(*xyz)))
        if not extract:
            writer.set_page_label(offset, len(writer.pages)-1, style="/D", prefix=prefix)
    for src, rect, to, fit in links:
        link = (Link(rect=rect, target_page_index=to, fit=fit) if isinstance(to, int)
                else Link(rect=rect, url=to))
        writer.add_annotation(src, link)
    writer.write(dest)
    with PdfReader(dest) as result:
        assert len(result.pages) == len(sources) == (8 if extract else 38)
        ids = {p.indirect_reference.idnum: i for i, p in enumerate(result.pages)}
        actual = []
        for i, p in enumerate(result.pages):
            src, j = sources[i]
            # Compare decoded page content, including all original mathematics.
            assert p.get_contents().get_data() == src.pages[j].get_contents().get_data()
            for a in p.get("/Annots", []):
                annot = a.get_object()
                to = ids[annot["/Dest"][0].idnum] if "/Dest" in annot else str(annot["/A"]["/URI"])
                actual.append((i,to))
        assert actual == [(i,to) for i, _, to, _ in links]
        expected = ["Guide"] + [f"{code or 'p. '}{j}" for _, pp, code in sections for j in pp]
        assert result.page_labels == expected
        top = [result.get_destination_page_number(x) for x in result.outline if not isinstance(x, list)]
        assert top == (list(range(8)) if extract else [0, 1, 10])
        nested = [result.get_destination_page_number(x) for group in result.outline
                  if isinstance(group, list) for x in group]
        assert nested == ([] if extract else list(range(1, 38)))
        first = [to for i, to in actual if i == 0 and isinstance(to, int)]
        assert first == (list(range(1, 8)) if extract else [9, 1, 2, 10, 15, 33])
        print(f"{dest.name} verified {len(sources)-1} source pages and {len(links)} links.")
    for reader in {src for src, _ in sources}:
        reader.close()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--core", action="store_true", help="Build the two-paper reader only")
    opts = parser.parse_args()
    build()
    if not opts.core:
        build(extract=True)
