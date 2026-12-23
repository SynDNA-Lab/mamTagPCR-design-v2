#!/usr/bin/env python3
"""Regenerate static/downloads/template_list.pdf from static/data/templates.json.

    make template-list          # == python tools/make_template_list.py

templates.json is the single source of the template-cassette list: the "Template cassettes" tab reads
it and so does this script, so the web table and the PDF cannot drift apart. (The PDF used to be a
separately typeset LaTeX file with no source in the repository; its second page had the column group
labels shifted one column to the left and spelled one tag differently from the site.)

Layout: A4, two pages with the same table -- Addgene on page 1, plasmids.eu on page 2 -- with the
group labels ("bp", the registry) centred over their three columns, and the citation of the
publication that describes the cassettes (the "citation" entry of templates.json) under the table. Tags link to their reference, plasmid
names to the registry entry. Needs reportlab (pip install -e ".[docs]"); output is reproducible.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from xml.sax.saxutils import escape

from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfgen import canvas
from reportlab.platypus import Paragraph

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "static" / "data" / "templates.json"
OUT = ROOT / "static" / "downloads" / "template_list.pdf"

SELECTIONS = ("markerless", "zeocin", "puromycin")
HEADINGS = ("Markerless", "Zeocin", "Puromycin")
REGISTRIES = (("addgene", "Addgene", "addgene_url"), ("plasmids_eu", "plasmids.eu", "plasmids_eu_url"))

WIDTH = 468.0
PAGE_W, PAGE_H = A4
LEFT = (PAGE_W - WIDTH) / 2  # table centred on the page
COLS = [105.0] + [52.0] * 3 + [69.0] * 3  # tag | bp x3 | registry x3
assert abs(sum(COLS) - WIDTH) < 1e-6
X = [LEFT + sum(COLS[:i]) for i in range(len(COLS) + 1)]  # column edges
BLUE = (0.0, 0.0, 1.0)
FONT, BOLD, SIZE, ROW = "Times-Roman", "Times-Bold", 10, 12.5


def group_spans() -> list[tuple[int, int]]:
    """(first, last) column index of the two header groups: bp, and the registry."""
    return [(1, 3), (4, 6)]


def initials_name(full: str) -> str:
    """'Julia D. Knopf' -> 'Knopf JD' (surname first, initials without dots)."""
    *given, surname = full.split()
    return f"{surname} {''.join(g.strip('.')[0] for g in given)}"


def citation_markup(c: dict) -> str:
    authors = ", ".join(initials_name(a) for a in c["authors"])
    return (f"<b>Please cite:</b> {escape(authors)}. {escape(c['title'])}. <i>{escape(c['journal'])}</i> "
            f"{escape(c['volume'])}({escape(c['issue'])}): {escape(c['article'])} ({c['year']}). "
            f"<a href=\"{escape(c['url'])}\" color=\"blue\">doi:{escape(c['doi'])}</a>")


def draw_citation(c: canvas.Canvas, data: dict, y: float) -> None:
    style = ParagraphStyle("cite", fontName=FONT, fontSize=9, leading=11.5)
    para = Paragraph(citation_markup(data["citation"]), style)
    _, h = para.wrap(WIDTH, 200)
    para.drawOn(c, LEFT, y - h)


def draw_page(c: canvas.Canvas, data: dict, reg: tuple[str, str, str], page_no: int) -> None:
    key, label, url_key = reg
    page_w, page_h = A4
    y = page_h - 72
    if page_no == 1:
        c.setFont(BOLD, 14)
        c.drawString(LEFT, y - 14, "List of template cassettes")
        y -= 44
    else:
        y -= 14
    rule = lambda yy, w: (c.setLineWidth(w), c.line(LEFT, yy, LEFT + WIDTH, yy))

    rule(y, 0.9)  # top rule
    y -= 12.5
    c.setFont(FONT, SIZE)
    for (first, last), text in zip(group_spans(), ("bp", label)):  # group labels, centred over their columns
        mid = (X[first] + X[last + 1]) / 2
        c.drawCentredString(mid, y - 3.5, text)
        c.setLineWidth(0.4)
        c.line(X[first] + 2, y - 7, X[last + 1] - 2, y - 7)  # thin rule under each group
    y -= 13
    for i, head in enumerate(("Tag, reference",) + HEADINGS + HEADINGS):  # column headings
        if i == 0:
            c.drawString(X[0], y - 6.5, head)
        elif i <= 3:
            c.drawRightString(X[i + 1] - 4, y - 6.5, head)
        else:
            c.drawString(X[i] + 6, y - 6.5, head)
    y -= 13
    rule(y, 0.4)  # mid rule
    y -= 2

    for t in data["templates"]:
        y -= ROW
        base = y + 3.2
        c.setFillColorRGB(*BLUE)
        c.drawString(X[0], base, t["tag"])
        c.linkURL(t["reference"], (X[0], y, X[0] + c.stringWidth(t["tag"], FONT, SIZE), y + ROW - 1), relative=0)
        c.setFillColorRGB(0, 0, 0)
        for j, sel in enumerate(SELECTIONS):
            c.drawRightString(X[j + 2] - 4, base, str(t["size_bp"][sel]))
        for j, sel in enumerate(SELECTIONS):
            entry = t[key][sel]
            x = X[4 + j] + 6
            c.setFillColorRGB(*BLUE)
            c.drawString(x, base, entry["name"])
            href = data[url_key].replace("{id}", entry["id"])
            c.linkURL(href, (x, y, x + c.stringWidth(entry["name"], FONT, SIZE), y + ROW - 1), relative=0)
            c.setFillColorRGB(0, 0, 0)
    y -= 2.5
    rule(y, 0.9)  # bottom rule
    draw_citation(c, data, y - 14)
    c.setFont(FONT, SIZE)
    c.drawCentredString(page_w / 2, 54, str(page_no))


def build(src: Path = SRC, out: Path = OUT) -> Path:
    data = json.loads(src.read_text())
    out.parent.mkdir(parents=True, exist_ok=True)
    c = canvas.Canvas(str(out), pagesize=A4, invariant=1, pageCompression=1)
    c.setTitle("List of template cassettes")
    c.setSubject("pMaCTag template cassettes for mammalian PCR tagging")
    c.setCreator("tools/make_template_list.py from static/data/templates.json")
    for n, reg in enumerate(REGISTRIES, 1):
        draw_page(c, data, reg, n)
        c.showPage()
    c.save()
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--src", type=Path, default=SRC)
    ap.add_argument("--out", type=Path, default=OUT)
    a = ap.parse_args()
    print(f"wrote {build(a.src, a.out)}")


if __name__ == "__main__":
    main()
