"""Offline checks of local links, the paper index and the resolution proof map."""
from collections import Counter
from pathlib import Path
import os
import re
from urllib.parse import unquote, urlsplit

from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[1]
INDEX = ROOT / "guide/README.md"
MAP = ROOT / "guide/resolution.md"
EQUALITY = ROOT / "followup/rigidity"


def read(path):
    return path.read_text(encoding="utf8")


def target(base, path):
    # Resolve '..' lexically first so wrong case is caught on Windows too.
    dest = Path(os.path.abspath(base / path))
    assert dest.is_relative_to(ROOT) and dest.exists(), (base, path)
    base_dir = ROOT
    for part in dest.relative_to(ROOT).parts:
        assert part in {child.name for child in base_dir.iterdir()}, dest
        base_dir = base_dir / part
    return dest


def check_docs():
    paths = [ROOT / "README.md", ROOT / "checks/README.md", ROOT / "followup/README.md",
             EQUALITY / "README.md", *sorted((ROOT / "guide").glob("*.md"))]
    index = Counter()
    links = commands = 0
    for path in paths:
        text = read(path)
        for url in re.findall(r"\]\(([^\s)]+)\)", text):
            u = urlsplit(url)
            if u.scheme or u.netloc:
                continue
            dest = target(path.parent, unquote(u.path)) if u.path else path
            if u.fragment:
                headers = re.findall(r"^#+\s+(.+)$", read(dest), re.M)
                slugs = {re.sub(r"[^\w -]", "", h.lower()).replace(" ", "-") for h in headers}
                assert unquote(u.fragment) in slugs, (path, url)
            links += 1
            if path == INDEX and dest.suffix in {".pdf", ".tex"}:
                index[dest] += 1
        cwd = EQUALITY if path.parent == EQUALITY else ROOT
        for script in re.findall(r"\bpython (?:-B )?([\w./-]+\.py)\b", text):
            assert target(cwd, script).is_file()
            commands += 1
    print(f"Checked {links} local links and {commands} command paths in {len(paths)} guides.")
    return index


def check_index(index):
    papers = sorted((ROOT / "output/pdf").glob("*.pdf")) + [
        ROOT / "followup/ordered.pdf", EQUALITY / "output/pdf/rigidity.pdf"]
    sources = [p for p in (ROOT / "paper").glob("*.tex") if p.name != "reader.tex"]
    sources.extend([ROOT / "followup/ordered.tex", EQUALITY / "rigidity.tex"])
    readers = sorted((ROOT / "output/pdf/readers").glob("*.pdf"))
    assert len(papers) == 22 and len(sources) == 21 and len(readers) == 2
    expect = Counter(papers + sources + readers)
    assert index == expect, (index - expect, expect - index)
    cited = Counter()
    for folder in (ROOT, ROOT / "followup", EQUALITY):
        for name in re.findall(r"file = \{([^{}]+)\}", read(folder / "CITATION.bib")):
            cited[target(folder, name)] += 1
    assert cited == Counter(papers)
    print("The index links once to each of 21 papers and sources, the collection and both readers.")


def check_map():
    text = read(MAP)
    rows = re.findall(r"^\| [IV]+ \| (\d+)–(\d+) \| [^|]+ \| ([^|]+) \|$", text, re.M)
    assert len(rows) == 6
    tex = read(ROOT / "paper/resolution.tex")
    sections = re.split(r"\\(?:head|next)\{(\d+)\}\{[^}\n]+\}", tex)
    pages = dict(zip(map(int, sections[1::2]), sections[2::2]))
    assert list(pages) == list(range(1, 213))
    labels = {}
    statements = []
    for page, source in pages.items():
        for label in re.findall(r"\\label\{([^}]+)\}", source):
            assert label not in labels
            labels[label] = page
        statements.extend([page] * source.count(r"\begin{theorem}"))
    claimed, counts = {}, []
    end = 0
    for a, b, entries in rows:
        start = int(a)
        assert start == end + 1
        end = int(b)
        refs = [label for p in range(start, end+1)
                for label in re.findall(r"\\(?:eq)?ref\{([^}]+)\}", pages[p])]
        counts.append(sum(labels[label] < start for label in refs))
        for entry in entries.split(", "):
            match = re.fullmatch(r"(\d+)(?:–(\d+))? on p\. (\d+)", entry)
            assert match, entry
            first, last, p = match.groups()
            assert start <= int(p) <= end
            for n in range(int(first), int(last or first)+1):
                assert n not in claimed
                claimed[n] = int(p)
    assert counts == [0, 32, 6, 50, 23, 19]
    assert f"{sum(counts)} explicit references" in text
    assert list(claimed) == list(range(1, 20))
    with PdfReader(ROOT / "output/pdf/resolution.pdf") as doc:
        nd = doc.named_destinations
        assert len(doc.pages) == end == 212
        actual = [1 + doc.get_destination_page_number(nd[f"theorem.{n}"]) for n in claimed]
        assert actual == statements == list(claimed.values())
    print(f"Matched 19 statement pages across guide, TeX and PDF. Backward references by part {counts}.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep Python assertions enabled.")
    check_index(check_docs())
    check_map()
