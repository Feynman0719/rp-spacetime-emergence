#!/usr/bin/env python3
"""Render the two release PDFs and check physical and logical page structure."""
from pathlib import Path
from hashlib import sha256
import argparse
import re
import subprocess
import sys

import PIL
from PIL import Image, ImageChops
import pypdf
from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/".scratch/render"
RESOLUTION = 110


def require(flag, message):
    if not flag:
        raise SystemExit("FAIL  "+message)


def digest(f):
    return sha256(f.read_bytes()).hexdigest()


def heading_count(items):
    return sum(heading_count(v) if isinstance(v, list) else 1 for v in items)


def document(name, pages, targets, render):
    file = ROOT/(name+".pdf")
    print(name+".pdf", digest(file), flush=True)
    reader = PdfReader(file, strict=True)
    require(len(reader.pages) == pages, "unexpected page count")
    require(reader.metadata.title and reader.metadata.author, "missing metadata")
    dests = reader.named_destinations
    require(all(0 <= reader.get_destination_page_number(x) < pages for x in dests.values()),
            "unresolvable named destination")
    require(len([key for key in dests if key.startswith("theorem.")]) == targets,
            "statement targets")
    # Validate actual printed statement headings as well as named destinations.
    printed = {}
    links = set()
    goto = 0
    fonts = set()
    for i, pg in enumerate(reader.pages, 1):
        text = pg.extract_text()
        if targets:
            pattern = r"(?:Proposition|Theorem|Lemma|Corollary|Example|Definition|Counterexample|Externalinput)(\d+\.\d+)\("
            for number in re.findall(pattern,re.sub(r"\s","",text)):
                require(number not in printed,"repeated heading "+number)
                printed[number] = i
        require(len(text) > 650, f"unexpectedly sparse page {i}")
        require(text.strip().endswith(str(i)), f"page number {i}")
        require("??" not in text and "\ufffd" not in text, f"unresolved reference on page {i}")
        require(not re.search(r"[\uac00-\ud7af]", text), "non-English release page")
        require(abs(float(pg.mediabox.width)-595.276) < .1 and
                abs(float(pg.mediabox.height)-841.89) < .1, "page size")
        for ref in pg.get("/Annots", []):
            annot = ref.get_object()
            if annot.get("/Subtype") != "/Link":
                continue
            act = annot["/A"]
            if act["/S"] == "/GoTo":
                require(act["/D"] in dests, "invalid destination")
                goto += 1
            else:
                require(act["/S"] == "/URI", "unexpected PDF action")
                links.add(str(act["/URI"]))
        for ref in pg["/Resources"]["/Font"].get_object().values():
            font = ref.get_object()
            desc = font["/FontDescriptor"]
            require(any(k in desc for k in ("/FontFile", "/FontFile2", "/FontFile3")),
                    "font not embedded")
            fonts.add(str(font["/BaseFont"]))
    if targets:
        require(len(printed)==targets, "printed statement count")
        mismatches=[]
        for number,i in printed.items():
            dest=dests["theorem."+number]
            pg=reader.get_destination_page_number(dest)+1
            if pg!=i:
                mismatches.append((number,pg,i))
        require(not mismatches,"heading destinations "+repr(mismatches))
        print("  All printed statement headings match their destinations.")
    source = (ROOT/("src/references.tex" if name=="Technical-VI-B" else name+".tex")).read_text()
    expected_links = {"https://arxiv.org/abs/"+key for key in re.findall(r"\\Arx\{([^}]+)\}", source)}
    require(links == expected_links and len(links)>0, "reference URLs")
    print(f"  {pages} A4 pages, {heading_count(reader.outline)} bookmarks, {len(fonts)} embedded fonts")
    print(f"  {targets} statement targets, {goto} internal links, {len(links)} distinct source URLs")
    if render:
        render_pages(file, pages)


def render_pages(file, n):
    base = OUT/file.stem
    base.mkdir(parents=True, exist_ok=True)
    subprocess.run(["pdftoppm", "-png", "-r", str(RESOLUTION), str(file), str(base/"p")],
                   check=True)
    small_w, small_h = 420, 594
    columns, rows, gutter = 3, 3, 12
    cells = columns*rows
    margins = []
    for i in range(n):
        png = base/("p-"+str(i+1).zfill(len(str(n)))+".png")
        with Image.open(png) as im:
            gray = im.convert("L")
            ink = ImageChops.invert(gray).point(lambda c: 255 if c>35 else 0)
            box = ink.getbbox()
            require(box is not None, str(png))
            left, top, right, bottom = box
            edge = [left, top, im.width-right, im.height-bottom]
            margins.append(edge)
            require(min(edge) >= RESOLUTION*.24, f"ink is too close to an edge at page {i+1}")
            require(min(edge[0],edge[2]) >= RESOLUTION*.78, f"side margin at page {i+1}")
            if i%cells == 0:
                sheet = Image.new("RGB", ((small_w+gutter)*columns+gutter,
                                           (small_h+gutter)*min(rows, (n-i+columns-1)//columns)+gutter),
                                  "#d0d8df")
            row, col = divmod(i%cells, columns)
            sheet.paste(im.convert("RGB").resize((small_w, small_h), Image.Resampling.LANCZOS),
                        ((small_w+gutter)*col+gutter, (small_h+gutter)*row+gutter))
            if i%cells == cells-1 or i+1 == n:
                sheet.save(base/f"sheet-{i//cells+1}.jpg", quality=93, subsampling=0)
    print(f"  Rendered all {n} pages at {RESOLUTION} dpi. Minimum clear edges in mm (left, top, right, bottom)")
    print(" ", " ".join(f"{min(row)*25.4/RESOLUTION:.2f}" for row in zip(*margins)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-render", action="store_true", help="check PDF structure only")
    opts = parser.parse_args()
    print("Part VI B | PDF and render checks")
    print("Python", sys.version.split()[0], "pypdf", pypdf.__version__, "Pillow", PIL.__version__)
    if not opts.no_render:
        pp = subprocess.run(["pdftoppm", "-v"], capture_output=True, text=True, check=True)
        print((pp.stdout+pp.stderr).splitlines()[0])
    document("Technical-VI-B", 112, 121, not opts.no_render)
    document("K-VI-B", 16, 0, not opts.no_render)
    print("PASS  PDF checks completed. The program does not assess mathematical correctness.")


if __name__ == "__main__":
    main()
