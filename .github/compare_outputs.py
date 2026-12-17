"""Compare a clean build to the tracked papers and figures from the project root."""
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory
import sys

from PIL import Image
from pypdf import PdfReader


def compare_pdf(expected, new):
    def extract(pdf):
        return check_output(["pdftotext", "-layout", str(pdf), "-"])

    if extract(expected) != extract(new):
        raise ValueError(f"Different PDF text or layout for {expected}")
    with TemporaryDirectory() as directory:
        tmp = Path(directory)
        for prefix, pdf in [("a", expected), ("b", new)]:
            run(["pdftoppm", "-r", "96", "-png", str(pdf), str(tmp / prefix)], check=True)
        pages = sorted(tmp.glob("a-*.png"))
        if not pages or len(pages) != len(list(tmp.glob("b-*.png"))):
            raise ValueError(f"Page count changed for {expected}")
        for page in pages:
            compare_pixels(page, tmp / ("b" + page.name[1:]))


def compare_pixels(expected, new):
    with Image.open(expected) as a, Image.open(new) as b:
        if a.size != b.size or a.convert("RGBA").tobytes() != b.convert("RGBA").tobytes():
            raise ValueError(f"Different rendered pixels for {expected}")


def main():
    out = Path(sys.argv[1])
    papers = sorted(Path("output/pdf").glob("*.pdf")) + [
        Path("followup/ordered.pdf"), Path("followup/rigidity/output/pdf/rigidity.pdf")
    ]
    readers = sorted(Path("output/pdf/readers").glob("*.pdf"))
    figures = sorted(Path("figures").glob("*.pdf")) + [Path("figures/two_lags.png")]
    assert len(papers) == 22 and len(readers) == 2 and len(figures) == 10
    files = papers + readers + figures
    assert set(files) == {x.relative_to(out) for x in out.rglob("*") if x.suffix in {".png", ".pdf"}}
    identical, total, extra = 0, 0, 0
    for path in files:
        new = out / path
        if path in papers:
            with PdfReader(new) as reader:
                total += len(reader.pages)
        elif path in readers:
            with PdfReader(new) as reader:
                extra += len(reader.pages)
        if path.read_bytes() == new.read_bytes():
            identical += 1
            continue
        if path.suffix == ".pdf":
            print("Checking text and 96 dpi rendering for", path, flush=True)
            compare_pdf(path, new)
        else:
            print("Checking image pixels for", path, flush=True)
            compare_pixels(path, new)
    assert total == 1022 and extra == 46
    print(f"Matched 21 papers, one collection ({total} pages including repeats), "
          f"two reading copies ({extra} pages) and 10 figures.")
    print(f"Byte matches {identical}/{len(files)}. All remaining outputs matched by rendering.")


if __name__ == "__main__":
    main()
