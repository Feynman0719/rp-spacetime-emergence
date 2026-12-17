#!/usr/bin/env python3
"""Check the internal release documentation without opening reference trees."""
from collections import Counter
import csv
from pathlib import Path
import re
import sys

from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[1]
PAPER = "Technical-VI-B"
SHORT = "K-VI-B"
DOCS = ["README.md", "SUMMARY_KO.md", "ASSUMPTIONS.md", "PROOF_INDEX.md", "lean/PROOF_MAP.md"]
PAGES = {name + ".pdf": n for name, n in ((PAPER, 112), (SHORT, 16))}
HANGUL = re.compile(r"[\u1100-\u11ff\u3130-\u318f\uac00-\ud7af]")


def require(ok, why):
    if not ok:
        raise SystemExit("FAIL  " + why)


def read(path):
    return (ROOT/path).read_text(encoding="utf-8")


def unique(items, kind):
    dup = [k for k, n in Counter(items).items() if n > 1]
    require(not dup, f"duplicate {kind} {dup}")
    return set(items)


def source_link(doc, raw):
    path, marker, target = raw.partition("#")
    require(not path.startswith(("/", "~")) and "://" not in path, raw)
    dest = (ROOT/doc).parent/path
    loc = dest.resolve()
    require(loc.is_relative_to(ROOT) and loc.exists() and not dest.is_symlink(), f"{doc} -> {raw}")
    rel = loc.relative_to(ROOT)
    require(not set(rel.parts).intersection({".scratch", ".lake", "__pycache__"}), raw)
    if not marker:
        return
    if target.startswith("L"):
        require(target[1:].isdigit(), raw)
        n = int(target[1:])
        lines = read(rel).splitlines()
        require(0 < n <= len(lines) and bool(lines[n-1].strip()), raw)
        if loc.suffix == ".lean":
            require(lines[n-1].startswith(("lemma ", "theorem ")), "declaration position "+raw)
        if loc.suffix == ".tex":
            require(lines[n-1].startswith("\\begin{"), "statement position "+raw)
    else:
        require(target.startswith("page=") and target[5:].isdigit()
                and 0 < int(target[5:]) <= PAGES.get(str(rel), 0), raw)


def markdown():
    urls = set()
    links = tables = 0
    for doc in DOCS:
        s = read(doc)
        require(s.startswith("# ") and s.endswith("\n"), doc)
        require(bool(HANGUL.search(s)) == (doc == "SUMMARY_KO.md"), "language in "+doc)
        fence = display = False
        width = None
        for line, row in enumerate(s.splitlines(), 1):
            tag = f"{doc} line {line}"
            require("\ufffd" not in row, tag)
            if row.startswith("```"):
                fence = not fence
                continue
            if fence:
                continue
            if row == "$$":
                display = not display
            require(row.count("$")%2 == 0 and row.count("`")%2 == 0, "markup "+tag)
            if row.startswith("|"):
                require(row.endswith("|"), "table end "+tag)
                if width is None:
                    width = row.count("|")
                    tables += 1
                require(width == row.count("|"), "table width "+tag)
            else:
                width = None
            for raw in re.findall(r"\]\(([^)]+)\)", row):
                if raw.startswith("https://"):
                    require(raw.startswith("https://arxiv.org/pdf/"), "unexpected source "+raw)
                    urls.add(raw)
                else:
                    source_link(doc, raw)
                    links += 1
        require(not fence and not display, "unclosed block "+doc)
    print("Markdown", len(DOCS), "files,", tables, "tables,", links, "local links,", len(urls), "versioned sources")
    return urls


def tex(urls):
    inputs = []
    for f in (PAPER+".tex", SHORT+".tex", "letters.sty"):
        inputs += re.findall(r"\\input\{([^}]+)\}", read(f))
    names = unique(inputs, "TeX input")
    require(names == {str(f.relative_to(ROOT)) for f in (ROOT/"src").glob("*.tex")}, "source inventory")
    paper = "\n".join(read(f) for f in inputs)
    labels = unique(re.findall(r"\\label\{([^}]+)\}", paper), "TeX label")
    refs = re.findall(r"\\(?:eq|s|p|t|l|sec)?ref\{([^}]+)\}", paper)
    require(not set(refs)-labels, "unknown reference "+repr(set(refs)-labels))
    bib = unique(re.findall(r"\\bibitem(?:\[.*?\])?\{([^}]+)\}", paper), "bibliography item")
    cited = {k.strip() for cite in re.findall(r"\\cite(?:\[.*?\])?\{([^}]+)\}", paper)
             for k in cite.split(",")}
    require(cited == bib, "citation key difference "+repr(bib^cited))
    articles = set(re.findall(r"\\Arx\{([^}]+)\}", paper))
    others = set(re.findall(r"\\Arx\{([^}]+)\}", read(SHORT+".tex")))
    require(others <= articles and len(articles) == 9, "paper references")
    require(all(re.search(r"v[1-9][0-9]*$", url) for url in urls), "missing source version")
    pinned = {re.sub(r"v\d+$", "", url.removeprefix("https://arxiv.org/pdf/")) for url in urls}
    require(pinned == articles and len(urls) == len(articles), "source version mismatch")
    series = set(re.findall(r"\{(data/[A-Za-z0-9_]+\.csv)\}", read("src/plots.tex")))
    require(len(series) == 6 and all((ROOT/x).is_file() for x in series), "plot tables")
    for doc, count in PAGES.items():
        require(len(PdfReader(ROOT/doc, strict=True).pages) == count, doc)
    print("LaTeX", len(names), "inputs,", len(labels), "labels,", len(refs),
          "references,", len(bib), "citation keys,", len(series), "plot tables")


def release_text():
    count = 0
    # Text inventory inside this release only. The SHA-256 script separately checks for additions.
    for folder in ("", "src", "data", "audit", "qa", "lean", "lean/LetterVI"):
        for f in (ROOT/folder).iterdir():
            if f.name in {"MANIFEST.sha256", ".DS_Store", "reproduction.log", "comparison.log", "end.json"}:
                continue
            if not f.is_file() or f.suffix == ".pdf":
                continue
            require(not f.is_symlink(), str(f))
            s = f.read_text(encoding="utf-8")
            require(s and "\ufffd" not in s and "\0" not in s, "text encoding "+str(f))
            require((f.name == "SUMMARY_KO.md") == bool(HANGUL.search(s)), "language in "+str(f))
            count += 1
    print("UTF-8 text files in the core inventory", count)


def data():
    rows = 0
    files = sorted((ROOT/"data").glob("*.csv"))
    for f in files:
        with f.open(encoding="utf-8", newline="") as stream:
            header, *body = csv.reader(stream)
        require(len(header) == len(set(header)) and all(header) and body, f.name)
        require(all(len(row) == len(header) for row in body), "row shape "+f.name)
        require(not any(v.lower() in {"nan", "+inf", "-inf", "inf"} for row in body for v in row),
                "nonfinite value in "+f.name)
        rows += len(body)
    require((len(files), rows) == (69, 1378), "CSV inventory")
    print("Inventory", len(files), "CSV files,", rows, "data rows")
    body = read("lean/AxiomAudit.log")
    audit = read("lean/AxiomAudit.lean")
    require(audit.count("#print axioms ") == 324 and "PASS  324 theorems in 38 modules" in body, "Lean inventory")
    require("PASS  69 groups, 1378 data rows" in read("verification.log"), "experiment inventory")


def main():
    require(len(sys.argv) == 1, "no arguments expected")
    tex(markdown())
    data()
    release_text()
    print("PASS  Release documentation and internal targets agree. Web access is not part of this check.")


if __name__ == "__main__":
    main()
