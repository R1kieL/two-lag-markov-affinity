"""Recheck synthetic examples and rebuild papers from source in an empty directory."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
QUICK = ("verify_sharp_gap", "verify_finite_gap", "verify_caps", "verify_moment")
FULL = """
verify_handful verify_timing verify_separation verify_shared_clock verify_random_clock
verify_clock_resolution verify_sparse_clock verify_resolution resolution_certificate
verify_precision square_certificate verify_window cancellation_certificate verify_design
verify_anchor verify_horizon verify_contact verify_four verify_transition verify_displacement
verify_grid verify_clock verify_hierarchy verify_curve verify_binary_clock verify_frontier
verify_state_bound verify_triangle verify_entropy_prefactor entropy_figures verify_moment
verify_stability stability_figure verify_sharp_gap sharp_figure verify_finite_gap
dimension_figure verify_prefactor envelope network_checks verify_caps verify_audit verify
""".split() + ["verify --region", "check_region"]
EDITIONS = {
    "1797206400": "moment stability",
    "1797292800": "grid clock hierarchy curve binary_clock",
    "1797379200": ("handful timing separation shared_clock random_clock clock_resolution "
                   "sparse_clock resolution sharp_gap finite_gap prefactor entropy_prefactor"),
}
FIGURES = ("binary_clock clock_mesh dimension entropy_prefactor networks prefactor "
           "sharp_gap sparse_clock stability").split()


def prepare(work):
    for pattern in ("*.py", "paper/*.tex", "certificates/*.json", "requirements.txt"):
        for src in ROOT.glob(pattern):
            dst = work/src.relative_to(ROOT)
            dst.parent.mkdir(exist_ok=True)
            shutil.copyfile(src, dst)
    for folder in ("figures", "output/pdf", "tmp"):
        (work/folder).mkdir(parents=True)
    assert not list(work.rglob("*.pdf")) and not list(work.rglob("*.png"))


def check_manuscripts(work, papers):
    """Compare standalone PDF links to TeX destinations and citation metadata."""
    from pypdf import PdfReader

    bib = ROOT/"CITATION.bib"
    metadata = {}
    if bib.is_file():
        items = re.findall(r"title = \{\{([^{}]+)\}\}.*?file = \{([^{}]+)\}",
                           bib.read_text(encoding="utf8"), re.S)
        metadata = {Path(path): title for title, path in items}
        assert len(items) == len(metadata) == len(papers)+1
    pages = internal = external = 0
    seen = set()
    for name in [*papers, "collection"]:
        rel = Path("output", "pdf", name+".pdf")
        doc = PdfReader(work/rel)
        if metadata:
            assert metadata[rel] == doc.metadata.title
        if name == "collection":
            doc.close()  # The builder checks the contents of the combined volume.
            continue
        tex = (work/f"paper/{name}.tex").read_text(encoding="utf8")
        expected = set(re.findall(r"\\href\{(https?://[^}]+)\}", tex))
        actual = set()
        named = doc.named_destinations
        for page in doc.pages:
            pages += 1
            for ref in page.get("/Annots", []):
                action = ref.get_object()["/A"]
                if action["/S"] == "/GoTo":
                    target = doc.get_destination_page_number(named[str(action["/D"])])
                    assert 0 <= target < len(doc.pages)
                    internal += 1
                else:
                    assert action["/S"] == "/URI"
                    actual.add(str(action["/URI"]))
                    external += 1
        assert expected == actual, (name, expected ^ actual)
        seen.update(actual)
        doc.close()
    print(f"Checked {pages} standalone pages, {internal} internal links and "
          f"{external} external links to {len(seen)} distinct URLs against the sources.")


def run(work, args):
    prepare(work)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               MKL_NUM_THREADS="1", MPLCONFIGDIR=str(work/"tmp"/"mpl"),
               PYTHONUTF8="1", PYTHONHASHSEED="0")
    for key in ("SOURCE_DATE_EPOCH", "PYTHONOPTIMIZE", "PYTHONPATH"):
        env.pop(key, None)
    py = [sys.executable, "-B"]
    checks = FULL if args.full else QUICK
    for index, entry in enumerate(checks, 1):
        name, *flags = entry.split()
        print(f"[{index}/{len(checks)}] {entry}", flush=True)
        subprocess.run([*py, name+".py", *flags], cwd=work, env=env, check=True)
    print(f"Passed {len(checks)} Python runs.", flush=True)
    if not args.full:
        return

    papers = {s: t for t, names in EDITIONS.items() for s in names.split()}
    assert {p.stem for p in (work/"paper").glob("*.tex")} == {*papers, "reader"}
    assert set(p.stem for p in work.glob("verify*.py")) <= set(checks)
    for stem, epoch in papers.items():
        print(f"Building {stem}", flush=True)
        subprocess.run([args.tectonic, "--keep-logs", "--outdir", "output/pdf",
                        f"paper/{stem}.tex"], cwd=work, check=True,
                       env=dict(env, SOURCE_DATE_EPOCH=epoch))
        log = (work/f"output/pdf/{stem}.log").read_text(encoding="utf8", errors="replace")
        warnings = [line for line in log.splitlines()
                    if re.search(r"Overfull|LaTeX Warning|undefined references|^!", line)]
        if warnings:
            raise RuntimeError(f"Check {stem} layout and references: {warnings}")
    subprocess.run([*py, "build_collection.py", "--tectonic", args.tectonic],
                   cwd=work, env=env, check=True)
    check_manuscripts(work, papers)
    paths = ([Path("figures", s+".pdf") for s in FIGURES] + [Path("two_lags.png")] +
             [Path("output/pdf", s+".pdf") for s in (*papers, "collection")])
    diff = []
    for rel in paths:
        digest = sha256((work/rel).read_bytes()).hexdigest()
        if not (ROOT/rel).is_file() or sha256((ROOT/rel).read_bytes()).hexdigest() != digest:
            diff.append(str(rel))
            print(f"Missing or different reference file: {rel}  rebuilt sha256 {digest}")
    print(f"Rebuilt {len(papers)} papers, one collection and {len(FIGURES)+1} figures. "
          f"Byte matches: {len(paths)-len(diff)}/{len(paths)}.")
    if diff and args.identical:
        raise SystemExit("Byte comparison failed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="Run the full suite and compile all PDFs")
    parser.add_argument("--tectonic", default="tectonic", help="Tectonic executable")
    parser.add_argument("--identical", action="store_true", help="Fail on any byte mismatch (full only)")
    parser.add_argument("--keep", type=Path, help="Retain rebuild at a new path for inspection")
    args = parser.parse_args()
    if args.identical and not args.full:
        parser.error("--identical requires --full")
    if args.full:
        exe = shutil.which(args.tectonic)
        if exe is None:
            parser.error("Tectonic missing. Provide its location with --tectonic.")
        args.tectonic = str(Path(exe).resolve())
    if args.keep:
        args.keep.mkdir(parents=True)
        run(args.keep.resolve(), args)
    else:
        with TemporaryDirectory(prefix="two-lag-") as folder:
            run(Path(folder), args)
