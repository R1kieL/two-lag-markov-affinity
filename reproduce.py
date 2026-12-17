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


def prepare(work, core, full):
    patterns = (["checks/verify_sharp_gap.py", "checks/sharp_figure.py", "paper/sharp_gap.tex",
                 "checks/readers.py"] if core else
                ["checks/*.py", "paper/*.tex", "checks/certificates/*.json"])
    if full and not core:
        patterns += ["followup/ordered.tex", "followup/check_ordered.py"]
    for pattern in [*patterns, "requirements.txt"]:
        for src in ROOT.glob(pattern):
            dst = work/src.relative_to(ROOT)
            dst.parent.mkdir(parents=True, exist_ok=True)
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
    prepare(work, args.core, args.full)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               MKL_NUM_THREADS="1", MPLCONFIGDIR=str(work/"tmp"/"mpl"),
               PYTHONUTF8="1", PYTHONHASHSEED="0")
    for key in ("SOURCE_DATE_EPOCH", "PYTHONOPTIMIZE", "PYTHONPATH"):
        env.pop(key, None)
    py = [sys.executable, "-B"]
    if args.core:
        checks = ["verify_sharp_gap"] + (["sharp_figure"] if args.full else [])
    else:
        checks = FULL if args.full else QUICK
    for index, entry in enumerate(checks, 1):
        name, *flags = entry.split()
        print(f"[{index}/{len(checks)}] {entry}", flush=True)
        subprocess.run([*py, f"checks/{name}.py", *flags], cwd=work, env=env, check=True)
    print(f"Passed {len(checks)} Python runs.", flush=True)

    # Reuse the standalone driver's own clean build. No compiled file is an input.
    follow = Path("followup/rigidity")
    if args.core or args.full:
        options = ["--full", "--tectonic", args.tectonic] if args.full else []
        subprocess.run([*py, str(ROOT/follow/"reproduce.py"), *options,
                        "--keep", str(work/follow)], cwd=work, env=env, check=True)
    if not args.full:
        return

    def compile_tex(src, out, epoch):
        subprocess.run([args.tectonic, "--untrusted", "--keep-logs", "--outdir", out, src],
                       cwd=work, check=True, env=dict(env, SOURCE_DATE_EPOCH=epoch))
        log = (work/out/(Path(src).stem+".log")).read_text(encoding="utf8", errors="replace")
        warnings = [line for line in log.splitlines()
                    if re.search(r"Overfull|LaTeX Warning|Missing character|undefined references|^!", line)]
        if warnings:
            raise RuntimeError(f"Check {src} layout and references: {warnings}")

    papers = {s: t for t, names in EDITIONS.items() for s in names.split()}
    if args.core:
        papers = {"sharp_gap": papers["sharp_gap"]}
    else:
        assert {p.stem for p in (work/"paper").glob("*.tex")} == {*papers, "reader"}
        assert {p.stem for p in (work/"checks").glob("verify*.py")} <= set(checks)
    for stem, epoch in papers.items():
        print(f"Building {stem}", flush=True)
        compile_tex(f"paper/{stem}.tex", "output/pdf", epoch)

    paths = [Path("output/pdf", s+".pdf") for s in papers]
    paths += [follow/"output/pdf/rigidity.pdf", Path("output/pdf/readers/two-lags.pdf")]
    if args.core:
        paths.append(Path("figures/sharp_gap.pdf"))
    else:
        subprocess.run([*py, "checks/build_collection.py", "--tectonic", args.tectonic],
                       cwd=work, env=env, check=True)
        check_manuscripts(work, papers)
        subprocess.run([*py, "followup/check_ordered.py"], cwd=work, env=env, check=True)
        compile_tex("followup/ordered.tex", "followup", "1797379200")
        paths += [Path("figures", s+".pdf") for s in FIGURES]
        paths += [Path("figures/two_lags.png"), Path("output/pdf/collection.pdf"),
                  Path("followup/ordered.pdf"), Path("output/pdf/readers/resolution-map.pdf")]

    flags = ["--core"] if args.core else []
    subprocess.run([*py, "checks/readers.py", *flags], cwd=work, env=env, check=True)
    diff = []
    for rel in paths:
        digest = sha256((work/rel).read_bytes()).hexdigest()
        if not (ROOT/rel).is_file() or sha256((ROOT/rel).read_bytes()).hexdigest() != digest:
            diff.append(str(rel))
            print(f"Missing or different reference file: {rel}  rebuilt sha256 {digest}")
    print(f"Rebuilt {'two core papers and their reader' if args.core else 'all papers, readers and figures'}. "
          f"Byte matches: {len(paths)-len(diff)}/{len(paths)}.")
    if diff and args.identical:
        raise SystemExit("Byte comparison failed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--core", action="store_true", help="Only the two core papers and their tests")
    parser.add_argument("--full", action="store_true", help="Run the full suite and compile all PDFs")
    parser.add_argument("--tectonic", default="tectonic", help="Tectonic executable")
    parser.add_argument("--identical", action="store_true", help="Fail on any byte mismatch (full only)")
    parser.add_argument("--keep", type=Path, help="Retain rebuild at a new path for inspection")
    args = parser.parse_args()
    if (ROOT / ".core-only").is_file():
        args.core = True
        print("Using the two-paper archive.", flush=True)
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
