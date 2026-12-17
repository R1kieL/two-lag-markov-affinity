"""Run both checks from clean inputs. With --full, also rebuild and audit the PDF."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
PAPER = Path("output/pdf/rigidity.pdf")
CHECKS = ("check_rigidity.py", "product_cycles.py")
TITLE = "Equality in the two-lag response bound for Markov networks"


def inspect(pdf, tex):
    from pypdf import PdfReader

    with PdfReader(pdf) as doc:
        assert doc.metadata.title == TITLE
        assert not doc.metadata.author
        headings = re.findall(r"\\(?:head|next)\{(\d+)\}\{([^{}]+)\}", tex)
        assert len(headings) == len(doc.pages) == len(doc.outline) == 28
        names = doc.named_destinations
        internal = 0
        urls = set()
        for number, page in enumerate(doc.pages, 1):
            item = doc.outline[number-1]
            assert doc.get_destination_page_number(item) == number-1
            assert doc.get_destination_page_number(names[f"sec{number}"]) == number-1
            index, title = headings[number-1]
            assert int(index) == number and item.title == f"{number} {title}"
            text = page.extract_text().rstrip()
            assert text.endswith(str(number)) and len(text) > 1000
            for ref in page.get("/Annots", []):
                act = ref.get_object()["/A"]
                if act["/S"] == "/GoTo":
                    dest = names[str(act["/D"])]
                    assert 0 <= doc.get_destination_page_number(dest) < len(doc.pages)
                    internal += 1
                else:
                    assert act["/S"] == "/URI"
                    urls.add(str(act["/URI"]))
        assert urls == set(re.findall(r"\\href\{(https://[^}]+)\}", tex))
        print(f"Audited {len(headings)} sections, {internal} internal links and "
              f"{len(urls)} distinct external targets against the TeX source.")


def run(work, args):
    if any(work.iterdir()):
        raise RuntimeError("The build directory must be empty")
    for name in (*CHECKS, "rigidity.tex", "requirements.txt"):
        shutil.copyfile(HERE / name, work / name)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               MKL_NUM_THREADS="1", SOURCE_DATE_EPOCH="1797465600")
    for name in ("PYTHONPATH", "PYTHONOPTIMIZE"):
        env.pop(name, None)
    print(f"Python {sys.version.split()[0]}", flush=True)
    for name in CHECKS:
        print(f"Running {name}", flush=True)
        subprocess.run([sys.executable, "-I", "-B", name], cwd=work, check=True, env=env)
    if not args.full:
        return
    assert not any(work.rglob("*.pdf"))
    (work / PAPER.parent).mkdir(parents=True)
    subprocess.run([args.tectonic, "--version"], cwd=work, env=env, check=True)
    subprocess.run([args.tectonic, "--keep-logs", "--outdir", str(PAPER.parent),
                    "rigidity.tex"], cwd=work, env=env, check=True)
    log = (work / PAPER.with_suffix(".log")).read_text(encoding="utf8", errors="replace")
    warnings = [line for line in log.splitlines()
                if re.search(r"Overfull|LaTeX Warning|undefined references|Missing character|^!", line)]
    if warnings:
        raise RuntimeError("Build warnings\n" + "\n".join(warnings))
    inspect(work / PAPER, (work / "rigidity.tex").read_text(encoding="utf8"))
    new = (work / PAPER).read_bytes()
    print(f"Rebuilt SHA-256 {sha256(new).hexdigest()}")
    # Read the optional reference only after compilation and structural checks.
    reference = HERE / PAPER
    if reference.exists() and new == reference.read_bytes():
        print("Byte-for-byte match with the supplied PDF.")
    elif args.identical:
        raise RuntimeError("Reference PDF missing or byte comparison failed")
    else:
        print("Reference PDF absent or different. Inspect the build with --keep.")


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="Also build the standalone paper")
    parser.add_argument("--identical", action="store_true", help="Require an identical PDF with --full")
    parser.add_argument("--tectonic", default="tectonic", help="Tectonic executable")
    parser.add_argument("--keep", type=Path, help="Keep all new files in this new directory")
    args = parser.parse_args()
    if args.identical and not args.full:
        parser.error("--identical requires --full")
    if args.full:
        path = shutil.which(args.tectonic)
        if path is None:
            parser.error("Provide the Tectonic executable with --tectonic")
        args.tectonic = str(Path(path).resolve())
    if args.keep:
        work = args.keep.resolve()
        work.mkdir(parents=True, exist_ok=False)
        run(work, args)
    else:
        with TemporaryDirectory(prefix="rigidity-") as name:
            run(Path(name), args)


if __name__ == "__main__":
    main()
