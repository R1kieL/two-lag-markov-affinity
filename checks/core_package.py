"""Package only the two primary papers and their reproducibility materials."""
import argparse
from hashlib import sha256
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


ROOT = Path(__file__).resolve().parents[1]
FILES = (
    "LICENSE", "requirements.txt", "reproduce.py", "paper/sharp_gap.tex", "figures/sharp_gap.pdf",
    "checks/verify_sharp_gap.py", "checks/sharp_figure.py", "checks/readers.py",
    "output/pdf/sharp_gap.pdf", "output/pdf/readers/two-lags.pdf",
    "followup/rigidity/LICENSE", "followup/rigidity/README.md", "followup/rigidity/CITATION.bib",
    "followup/rigidity/check_rigidity.py", "followup/rigidity/product_cycles.py",
    "followup/rigidity/reproduce.py", "followup/rigidity/requirements.txt",
    "followup/rigidity/rigidity.tex", "followup/rigidity/output/pdf/rigidity.pdf",
)
GUIDE = r"""# Two autocorrelation lags and the cost of hidden driving

[Start with the graph and both papers](output/pdf/readers/two-lags.pdf)

A scalar signal can look the same in reverse. For the five-site ring on page 9 of the first paper,
the correlation falls from 0.356 to 0.100 when the lag doubles. Detailed balance would require
at least 0.127 at the second lag. What is the least driving compatible with this shortfall?

* [First paper, 9 pages](output/pdf/sharp_gap.pdf) · [TeX](paper/sharp_gap.tex).
  Read page 9 for the ring, page 1 for the sharp bound and pages 2–5 for the operator argument.
  Test whether the estimate still works for a nonnormal generator. The bound uses just the
  gap. For general data its value can increase when both correlations are fixed separately.
* [Second paper, 28 pages](followup/rigidity/output/pdf/rigidity.pdf) · [TeX](followup/rigidity/rigidity.tex).
  Fix the first correlation and let the shortfall vanish. With all simple cycles charged,
  the leading operator bound is approachable only at 1/e. The strict increment elsewhere
  remains to be evaluated. See the [review questions](followup/rigidity/README.md).
  Page 23 invokes an [earlier theorem](https://github.com/R1kieL/two-lag-markov-affinity/blob/v0.1/output/pdf/prefactor.pdf)
  only for the additional comparison across cycle caps.

Both papers use exact population correlations of a centered, unit-variance real state function
on a stationary irreducible finite Markov jump process with time-independent rates and
time-reversal-even states. The cost is the largest absolute simple-cycle affinity.
Neither the direction of the current nor a positive entropy rate follows from these values alone.

## Reproduce the checks

In this directory, in a fresh Python 3.12 virtual environment, run

~~~text
python -m pip install -r requirements.txt
python -m pip check
python -B reproduce.py --core
~~~

The [gap tests](checks/verify_sharp_gap.py) and [two follow-up tests](followup/rigidity/README.md#reproduction)
use synthetic data. They check arithmetic, finite examples and some proof steps.
The limiting arguments still require independent review.

To rebuild both papers, the figure and the reading copy, install Tectonic and run

~~~text
python -B reproduce.py --core --full --keep tmp/rebuilt
~~~

The destination must be new. Use `--tectonic PATH` to select an executable. Add `--identical` to
require byte equality. TeX packages, fonts and system libraries can affect binary output.
The reference build used Windows, Python 3.12.5 and Tectonic 0.17.0+20260731.
All required Python and TeX sources are included. The supplied PDFs serve as comparison files.
The driver defaults to the core subset in this package. Check the manifest with
`sha256sum -c SHA256SUMS` from the extracted folder.

## Cite the original working papers

Use the original printed page numbers. The [first](CITATION.bib) and
[second](followup/rigidity/CITATION.bib) title-first records point to the unmodified
[v0.1 papers](https://github.com/R1kieL/two-lag-markov-affinity/tree/v0.1).
These unsigned working papers were developed with OpenAI Codex and await independent review.
Papers, figures and documentation use CC BY 4.0 with attribution to R1kieL. Code uses MIT.
See the [license](LICENSE).
"""


def package(dest):
    if dest.suffix.lower() != ".zip":
        raise ValueError("Choose a new .zip file.")
    files = {name: (ROOT / name).read_bytes() for name in FILES}
    bib = (ROOT / "CITATION.bib").read_text(encoding="utf8").strip().split("\n\n")
    entry, = (e for e in bib if "file = {output/pdf/sharp_gap.pdf}" in e)
    files["CITATION.bib"] = (entry + "\n").encode("utf8")
    files["README.md"] = GUIDE.encode("utf8")
    files[".core-only"] = b"Use the core subset by default in this two-paper archive.\n"
    files["SHA256SUMS"] = "".join(f"{sha256(files[n]).hexdigest()}  {n}\n"
                                  for n in sorted(files)).encode("ascii")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with ZipFile(dest, "x") as out:
        for name in sorted(files):
            info = ZipInfo("two-lags/" + name)
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            out.writestr(info, files[name], compress_type=ZIP_DEFLATED, compresslevel=9)
    with ZipFile(dest) as archive:
        if {i.filename.removeprefix("two-lags/"): archive.read(i) for i in archive.infolist()} != files:
            raise RuntimeError("Archive readback failed.")
    print(f"Verified {len(files)} files in {dest}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="New ZIP file")
    package(parser.parse_args().destination)
