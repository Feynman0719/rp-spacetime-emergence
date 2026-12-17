#!/usr/bin/env python3
"""Check all local documentation links, proof anchors and inventories offline."""
from collections import Counter
from pathlib import Path
import re

from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[1]


def check(ok, message):
    if not ok:
        raise SystemExit("FAIL  "+message)


def main():
    pages = {f:PdfReader(f,strict=True) for f in ROOT.glob("*.pdf")}
    paper = pages[ROOT/"Technical-VI.pdf"]
    aux = (ROOT/".scratch/tex/Technical-VI.aux").read_text()
    statements = re.findall(r"\\newlabel\{([^}]+)\}\{\{([\d.]+)\}\{(\d+)\}.*?\{(theorem\.[\d.]+)\}",aux)
    counts = Counter()
    for key,num,page,link in statements:
        dest = paper.get_destination_page_number(paper.named_destinations[link])+1
        check(dest==int(page) and link=="theorem."+num, "incorrect page for "+key)
    readme = (ROOT/"README.md").read_text()
    for f,pdf in pages.items():
        check(f"{len(pdf.pages)} pages]({f.name})" in readme,"page total in README")
    check(f"{len(statements)} statements" in readme,"statement total in README")
    for p in [*sorted(ROOT.glob("*.md")),ROOT/"lean/PROOF_MAP.md",ROOT/"audit/report.md"]:
        body = p.read_text()
        columns = 0
        for line in body.splitlines():
            if line.startswith("|"):
                nr = len(re.split(r"(?<!\\)\|",line))
                check(not columns or columns==nr, "table alignment in "+p.name)
                columns = nr
            else:
                columns = 0
        for raw in re.findall(r"\]\(([^()\n]+)\)",body):
            if raw.startswith("https://"):
                counts["outside"] += 1
                continue
            path, _, frag = raw.partition("#")
            target = (p.parent/path).resolve()
            check(target.is_relative_to(ROOT),"nonlocal file link "+raw)
            check(target.exists(),"missing target "+raw)
            counts["inside"] += 1
            if frag:
                if frag.startswith("page="):
                    i=int(frag[5:])
                    check(target in pages and 1<=i<=len(pages[target].pages),"PDF page "+raw)
                    counts["page"] += 1
                elif frag.startswith("L"):
                    i=int(frag[1:])
                    check(1<=i<=len(target.read_text().splitlines()),"source line "+raw)
                    counts["line"] += 1
                else:
                    raise SystemExit("Unexpected anchor "+raw)
    print("Local Markdown links",counts["inside"],"including PDF pages",counts["page"],
          "and source positions",counts["line"])
    print("External Markdown links",counts["outside"],"not requested during offline replay")
    print("Matching TeX page assignments and PDF destinations",len(statements))
    formal=(ROOT/"lean/PROOF_MAP.md").read_text()
    lean_files=sorted((ROOT/"lean/LocalVI").glob("*.lean"))
    total=0
    for f in lean_files:
        n = len(re.findall(r"^(?:theorem|lemma)\s+",f.read_text(),re.M))
        check(f"](LocalVI/{f.name}) | {n} |" in formal,"Lean file count "+f.name)
        total += n
    check(f"**{total}** | **{len(lean_files)} modules**" in formal,"Lean total")
    check(f"{total} named theorems in {len(lean_files)} modules" in readme,"Lean count in README")
    tests=(ROOT/"verification.log").read_text()
    groups=[int(g) for g in re.findall(r"^\[(\d+)\]",tests,re.M)]
    check(groups==list(range(1,len(groups)+1)),"verification group sequence")
    check(f"{len(groups)} groups" in readme,"group count in README")
    tables=sorted((ROOT/"data").glob("*.csv"))
    check(f"{len(tables)} tables" in readme,"table count in README")
    names={n:int(i) for n,i in re.findall(r"^  ([a-z_]+\.csv)\s+(\d+) rows matched",tests,re.M)}
    check({f.name:len(f.read_text().splitlines())-1 for f in tables}==names,"table set and row counts")
    print("Lean map",total,"theorems in",len(lean_files),"modules")
    print("Verification coverage",len(groups),"groups,",len(tables),"tables,",sum(names.values()),"data rows")
    print("PASS  Internal release documentation checks completed.")


if __name__=="__main__":
    main()
