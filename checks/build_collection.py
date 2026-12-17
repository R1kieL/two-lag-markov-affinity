"""Build a navigable, vector monochrome edition from the individual papers.

Run in the repository root after compiling the standalone PDFs. The front
matter is typeset in a private build directory. The original figures and
papers stay untouched.
"""
from argparse import ArgumentParser
from math import cos, exp
import os
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

from pypdf import PdfReader, PdfWriter
from pypdf.annotations import Link
from pypdf.generic import (ContentStream, DecodedStreamObject, DictionaryObject,
                           Fit, FloatObject, NameObject, NullObject)
from reportlab.pdfgen.canvas import Canvas


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/"output"/"pdf"
BOOK = OUT/"collection.pdf"
PARTS = ("I   Precision, sampling and hidden states",
         "II   Observations and entropy production",
         "III   Inference of cycle affinity")
PAPERS = ("resolution", "grid", "clock", "hierarchy", "curve", "binary_clock",
          "entropy_prefactor", "moment", "sharp_gap", "stability", "finite_gap", "prefactor")


def motif(path):
    """The same damped cosine to the left and right of the origin."""
    c = Canvas(str(path), pagesize=(442, 160), invariant=1)
    c.setTitle("A symmetric autocorrelation")
    c.setStrokeGray(.54)
    c.setLineWidth(.43)
    c.line(3, 37, 439, 37)
    c.setDash((1, 2))
    for j in (-2, -1, 0, 1, 2):
        t = .75*abs(j)
        x = 221+45*j
        c.line(x, 37, x, 37+111*exp(-t)*cos(t))
    c.setDash([])
    line = c.beginPath()
    for j in range(-720, 721):
        t = abs(j)/200
        (line.moveTo if j == -720 else line.lineTo)(221+.3*j, 37+111*exp(-t)*cos(t))
    c.setLineWidth(1.25)
    c.setStrokeGray(.04)
    c.drawPath(line)
    c.setFillGray(.04)
    for j, label in enumerate(("-2h", "-h", "0", "h", "2h"), start=-2):
        t, x = abs(j)*.75, 221+45*j
        c.circle(x, 37+111*exp(-t)*cos(t), 2.6, stroke=0, fill=1)
        c.setFont("Times-Italic", 10.5)
        c.drawCentredString(x, 11, label)
    c.save()


def typeset(tec, temp):
    p = temp/"paper"
    p.mkdir()
    motif(p/"motif.pdf")
    src = (ROOT/"paper"/"reader.tex").read_text(encoding="utf8")
    (p/"reader.tex").write_text(src, encoding="utf8", newline="\n")
    env = dict(os.environ, SOURCE_DATE_EPOCH="1797379200")
    run([tec, "--keep-logs", "reader.tex"], cwd=p, env=env, check=True)
    log = (p/"reader.log").read_text(encoding="utf8", errors="replace")
    issues = [line for line in log.splitlines()
              if re.search(r"Overfull|LaTeX Warning|undefined references|^!", line)]
    if issues:
        raise RuntimeError(f"Check reader layout and references: {issues}")
    return p


def gray(rgb):
    """Require monochrome input before normalizing RGB to DeviceGray."""
    r, g, b = map(float, rgb)
    if max(r, g, b)-min(r, g, b) > .001:
        raise ValueError(f"Unexpected color {rgb} in a monochrome manuscript")
    return g


def recolor(stream):
    operations = []
    for args, op in stream.operations:
        if op in (b"rg", b"RG"):
            operations.append(([FloatObject(gray(args))], b"g" if op == b"rg" else b"G"))
        elif op in (b"CS", b"cs") and str(args[0]) == "/DeviceRGB":
            operations.append(([NameObject("/DeviceGray")], op))
        else:
            operations.append((args, op))
    stream.operations = operations
    return stream.get_data()


def forms(resources):
    if "/XObject" not in resources:
        return
    for ref in resources["/XObject"].values():
        form = ref.get_object()
        assert form["/Subtype"] == "/Form"
        yield form
        yield from forms(form.get("/Resources", {}))


def prepare(page, doc, folio):
    content = recolor(page.get_contents())
    resources = page["/Resources"]
    for form in forms(resources):
        form.set_data(recolor(ContentStream(form, doc)))
    if folio:
        resources["/Font"][NameObject("/ReaderFont")] = DictionaryObject({
            NameObject("/Type"): NameObject("/Font"),
            NameObject("/Subtype"): NameObject("/Type1"),
            NameObject("/BaseFont"): NameObject("/Times-Roman"),
        })
        content += ("\nq .24 g BT /ReaderFont 9 Tf 65 29 Td ("+folio+") Tj ET Q\n").encode("ascii")
    new = DecodedStreamObject()
    new.set_data(content)
    page[NameObject("/Contents")] = new.flate_encode()


def section_titles(item):
    src = (ROOT/"paper"/(item+".tex")).read_text(encoding="utf8")
    if item == "resolution":
        titles = re.findall(r"^\\(?:next|head)\{(\d+)\}\{([^}]+)\}", src, re.MULTILINE)
    else:
        titles = re.findall(r"^\\head\{([\d.]+)\\quad\s*([^}]+)\}", src, re.MULTILINE)
    return [(k+"   "+v).replace("$", "") for k, v in titles]


def number(value):
    return None if value is None or isinstance(value, NullObject) else float(value)


def targets(doc, offset):
    return {key: (offset+doc.get_destination_page_number(dest), Fit.xyz(
            left=number(dest.left), top=number(dest.top), zoom=number(dest.zoom)))
            for key, dest in doc.named_destinations.items()}


def add_link(writer, page, rect, pos=None, url=None):
    if pos is None:
        link = Link(rect=rect, url=url)
    else:
        link = Link(rect=rect, target_page_index=pos[0], fit=pos[1])
    writer.add_annotation(page, link)


def build(tec):
    (ROOT/"tmp").mkdir(exist_ok=True)
    writer = PdfWriter()
    writer.add_metadata({"/Title": "Autocorrelation and hidden dissipation",
                         "/Subject": "Inference in finite Markov networks. Collected papers.",
                         "/CreationDate": "D:20261216000000Z"})
    writer.page_mode = "/UseOutlines"
    locations, links, readers, outlines = {}, [], [], []
    with TemporaryDirectory(dir=ROOT/"tmp") as tmp:
        front = typeset(tec, Path(tmp))
        for index, name in enumerate(("reader",)+PAPERS):
            offset = len(writer.pages)
            locations[name] = offset
            source = front if name == "reader" else OUT
            doc = PdfReader(source/(name+".pdf"))
            readers.append(doc)
            local = targets(doc, offset)
            letter = chr(64+index)
            if index == 0:
                assert len(doc.pages) == 4
                for j, title in enumerate(("Title page", "Contents", "Reading guide", "The directed limit")):
                    outlines.append((title, j, 0))
            else:
                if (index-1) % 4 == 0:
                    outlines.append((PARTS[(index-1)//4], offset, 1))
                outlines.append((letter+"    "+doc.metadata.title, offset, 2))
                titles = section_titles(name)
                assert len(titles) == len(doc.pages)-(name == "finite_gap")
                for j, title in enumerate(titles):
                    outlines.append((title, offset+j, 3))
            for j, page in enumerate(doc.pages):
                current = offset+j
                folio = "" if index == 0 else f"{letter}    /    VOLUME   {current+1:03d}"
                prepare(page, doc, folio)
                writer.add_page(page, excluded_keys=("/Annots",))
                if folio:
                    links.append((current, (62, 24, 152, 39), (1, Fit.fit()), None))
                if "/Annots" not in page:
                    continue
                for ref in page["/Annots"]:
                    annot = ref.get_object()
                    assert annot["/Subtype"] == "/Link"
                    action = annot["/A"]
                    rect = tuple(float(x) for x in annot["/Rect"])
                    if action["/S"] == "/GoTo":
                        dest = local[str(action["/D"])]
                        assert offset <= dest[0] < offset+len(doc.pages)
                        links.append((current, rect, dest, None))
                    else:
                        assert action["/S"] == "/URI"
                        links.append((current, rect, None, str(action["/URI"])))
        for title, page, level in outlines:
            if level == 0:
                writer.add_outline_item(title, page)
            if level == 1:
                part = writer.add_outline_item(title, page, bold=True)
            if level == 2:
                article = writer.add_outline_item(title, page, parent=part, is_open=False)
            if level == 3:
                writer.add_outline_item(title, page, parent=article)
        resolved = []
        for source, rect, dest, url in links:
            if url and url.startswith("paper:"):
                _, item, j = url.split(":")
                dest = (locations[item]+int(j)-1, Fit.fit())
                url = None
            add_link(writer, source, rect, dest, url)
            resolved.append((source, rect, dest, url))
        # Check the typeset table of contents against the actual article starts.
        src = (ROOT/"paper"/"reader.tex").read_text(encoding="utf8")
        toc = re.findall(r"^\\entry\{.\}\{(\w+)\}\{[^}]+\}\{(\d+)\}", src, re.MULTILINE)
        assert [item for item, _ in toc] == list(PAPERS)
        assert all(locations[item]+1 == int(start) for item, start in toc)
        writer.write(BOOK)
        for doc in readers:
            doc.close()
    check(resolved, locations, outlines)


def check(links, locations, outlines):
    doc = PdfReader(BOOK)
    # Each manuscript has one section per page plus the finite-gap title page.
    assert len(doc.pages) == 4 + sum(len(section_titles(item)) + (item == "finite_gap")
                                     for item in PAPERS)
    page_ids = {p.indirect_reference.idnum: j for j, p in enumerate(doc.pages)}
    found, expected = [], []
    for source, _, dest, url in links:
        expected.append((source, dest[0] if dest else url))
    for j, p in enumerate(doc.pages):
        streams = [p.get_contents()]+[ContentStream(ob, doc) for ob in forms(p["/Resources"])]
        for st in streams:
            for args, op in st.operations:
                assert op not in (b"rg", b"RG", b"k", b"K", b"scn", b"SCN", b"SC", b"sc")
                if op in (b"CS", b"cs"):
                    assert args == ["/DeviceGray"]
        if "/Annots" in p:
            for ref in p["/Annots"]:
                ann = ref.get_object()
                if "/Dest" in ann:
                    target = page_ids[ann["/Dest"][0].idnum]
                else:
                    target = str(ann["/A"]["/URI"])
                    assert target.startswith(("http://", "https://"))
                found.append((j, target))
    assert found == expected
    starts = {target for source, target in found if source == 1}
    assert starts == {locations[name] for name in PAPERS}
    def outline_rows(items):
        for item in items:
            if isinstance(item, list):
                yield from outline_rows(item)
            else:
                yield item.title, doc.get_destination_page_number(item)
    assert list(outline_rows(doc.outline)) == [(title, page) for title, page, _ in outlines]
    print(f"Checked {len(outlines)} bookmarks.")
    print(f"Verified {len(doc.pages)} monochrome pages and {len(found)} link targets.")
    print("Article starts", locations)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--tectonic", default="tectonic", help="Executable name or absolute path")
    build(parser.parse_args().tectonic)
