"""
paper/ledger_pdf.py

paper/LEDGER.md as a PDF (paper/LEDGER.pdf) for reading and printing. The PDF is drawn from the Markdown that
paper/ledger.py writes, so it says exactly what LEDGER.md says; nothing is computed here.

    python -m paper.ledger_pdf                 # from StochasticEntrySim/: paper/LEDGER.md -> paper/LEDGER.pdf
    (python -m paper.ledger runs it after writing LEDGER.md)

Landscape US Letter (the ledger's tables are wide), a table of contents, PDF bookmarks down to each entry, and
"page n of N" with the snapshot time on every page. Fonts: Arial (or DejaVu Sans), which carry the symbols the
ledger uses (×, −, ≤, ≥, ρ, σ, →, ±, °); the built-in PDF fonts do not. After writing, the PDF is checked: every
character has a glyph, no two words overlap, no word crosses a table's cell border, no word leaves the margins.
"""

from __future__ import annotations

import bisect
import html
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

SIM_DIR = Path(__file__).resolve().parents[1]

from reportlab.lib import colors
from reportlab.lib.pagesizes import landscape, letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import inch
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.pdfmetrics import registerFontFamily, stringWidth
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import BaseDocTemplate, Frame, PageBreak, PageTemplate, Paragraph, Spacer, Table, TableStyle
from reportlab.platypus.tableofcontents import TableOfContents

LEDGER_MD = SIM_DIR / "paper" / "LEDGER.md"
LEDGER_PDF = SIM_DIR / "paper" / "LEDGER.pdf"
PAGE = landscape(letter)
MARGIN = 0.5 * inch
FONT_DIRS = (Path(r"C:\Windows\Fonts"), Path("/usr/share/fonts/truetype/dejavu"), Path("/usr/share/fonts/TTF"),
             Path("/Library/Fonts"), Path("/System/Library/Fonts/Supplemental"))
FONT_SETS = (("arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf", ("consola.ttf", "cour.ttf")),
             ("DejaVuSans.ttf", "DejaVuSans-Bold.ttf", "DejaVuSans-Oblique.ttf", "DejaVuSans-BoldOblique.ttf",
              ("DejaVuSansMono.ttf",)),
             ("Arial.ttf", "Arial Bold.ttf", "Arial Italic.ttf", "Arial Bold Italic.ttf", ("Courier New.ttf",)))
GRID, HEAD_BG, MUTED = colors.HexColor("#9aa0a6"), colors.HexColor("#e8eaed"), colors.HexColor("#5f6368")
ROW_SPLIT = re.compile(r"(?<!\\)\|")


# ============================================================================
# Fonts and styles
# ============================================================================
def register_fonts() -> Dict[str, str]:
    """A TrueType family with the ledger's symbols, registered with reportlab: {regular, bold, mono}."""
    for reg, bold, ital, boldital, monos in FONT_SETS:
        for d in FONT_DIRS:
            paths = [d / f for f in (reg, bold, ital, boldital)]
            if not all(p.exists() for p in paths):
                continue
            names = ("LedgerSans", "LedgerSans-Bold", "LedgerSans-Italic", "LedgerSans-BoldItalic")
            for n, p in zip(names, paths):
                pdfmetrics.registerFont(TTFont(n, str(p)))
            registerFontFamily(names[0], normal=names[0], bold=names[1], italic=names[2], boldItalic=names[3])
            mono = next((dd / m for m in monos for dd in FONT_DIRS if (dd / m).exists()), None)
            if mono is not None:
                pdfmetrics.registerFont(TTFont("LedgerMono", str(mono)))
            return {"regular": names[0], "bold": names[1], "mono": "LedgerMono" if mono is not None else "Courier"}
    raise RuntimeError("no TrueType font with the ledger's symbols found (Arial or DejaVu Sans)")


def missing_glyphs(text: str, font: str) -> str:
    face = pdfmetrics.getFont(font).face
    return "".join(sorted({c for c in text if ord(c) > 31 and ord(c) not in face.charToGlyph}))


def styles(f: Dict[str, str]) -> Dict[str, ParagraphStyle]:
    base = dict(fontName=f["regular"], fontSize=8.5, leading=11, splitLongWords=1, spaceAfter=3)
    return {
        "title": ParagraphStyle("title", **{**base, "fontName": f["bold"], "fontSize": 17, "leading": 21,
                                            "spaceAfter": 6}),
        "h0": ParagraphStyle("h0", **{**base, "fontName": f["bold"], "fontSize": 13.5, "leading": 17,
                                      "spaceBefore": 10, "spaceAfter": 5, "keepWithNext": 1}),
        "h1": ParagraphStyle("h1", **{**base, "fontName": f["bold"], "fontSize": 11, "leading": 14,
                                      "spaceBefore": 8, "spaceAfter": 4, "keepWithNext": 1}),
        "h2": ParagraphStyle("h2", **{**base, "fontName": f["bold"], "fontSize": 10, "leading": 13,
                                      "spaceBefore": 8, "spaceAfter": 3, "keepWithNext": 1}),
        "body": ParagraphStyle("body", **base),
        "entry": ParagraphStyle("entry", **{**base, "fontName": f["bold"], "fontSize": 9, "leading": 11.5,
                                            "spaceBefore": 7, "spaceAfter": 2, "keepWithNext": 1}),
        "keep": ParagraphStyle("keep", **{**base, "keepWithNext": 1}),
        "li": ParagraphStyle("li", **{**base, "leftIndent": 11, "bulletIndent": 2, "spaceAfter": 1.5,
                                      "bulletFontName": f["regular"], "bulletFontSize": 8.5}),
        "td": ParagraphStyle("td", **{**base, "fontSize": 7, "leading": 8.6, "spaceAfter": 0}),
        "th": ParagraphStyle("th", **{**base, "fontName": f["bold"], "fontSize": 7, "leading": 8.6, "spaceAfter": 0}),
        "toc0": ParagraphStyle("toc0", **{**base, "fontName": f["bold"], "fontSize": 9.5, "leading": 13}),
        "toc1": ParagraphStyle("toc1", **{**base, "leftIndent": 14, "fontSize": 8.5, "leading": 11}),
        "toc2": ParagraphStyle("toc2", **{**base, "leftIndent": 28, "fontSize": 8, "leading": 10}),
    }


# ============================================================================
# The Markdown LEDGER.md is written in: headings, paragraphs, bullets, pipe tables, **bold**, `code`
# ============================================================================
def split_row(line: str) -> List[str]:
    s = line.strip()
    s = s[1:] if s.startswith("|") else s
    s = s[:-1] if s.endswith("|") and not s.endswith("\\|") else s
    return [c.strip().replace("\\|", "|") for c in ROW_SPLIT.split(s)]


def blocks(md: str) -> List[tuple]:
    """('h', level, text), ('p', text), ('li', text) or ('table', rows), in order."""
    lines, out, para, i = md.splitlines(), [], [], 0

    def flush():
        if para:
            out.append(("p", " ".join(para)))
            para.clear()

    while i < len(lines):
        s = lines[i]
        m = re.match(r"^(#{1,6}) (.*)$", s)
        if not s.strip():
            flush()
            i += 1
        elif m:
            flush()
            out.append(("h", len(m.group(1)), m.group(2).strip()))
            i += 1
        elif s.startswith("|"):
            flush()
            rows = []
            while i < len(lines) and lines[i].startswith("|"):
                rows.append(split_row(lines[i]))
                i += 1
            if len(rows) >= 2 and all(re.fullmatch(r":?-{3,}:?", c) for c in rows[1]):
                rows = [rows[0]] + rows[2:]
            out.append(("table", rows))
        elif s.startswith("- "):
            flush()
            out.append(("li", s[2:].strip()))
            i += 1
        else:
            para.append(s.strip())
            i += 1
    flush()
    return out


def plain(s: str) -> str:
    return html.unescape(s).replace("**", "").replace("`", "")


def inline(s: str, mono: str) -> str:
    """Markdown inline text as reportlab paragraph markup."""
    s = html.unescape(s)                                        # LEDGER.md writes a tag-like '<' as &lt;
    s = s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    s = re.sub(r"`([^`]+)`", lambda m: f'<font face="{mono}">{m.group(1)}</font>', s)
    return re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", s)


def col_widths(rows: List[List[str]], avail: float, f: Dict[str, str], size: float, pad: float) -> List[float]:
    """Natural widths if the table fits; otherwise every column gets its longest word and the rest of the width
    goes to the columns with the most text."""
    n = len(rows[0])
    nat, low = [0.0] * n, [0.0] * n
    for i, r in enumerate(rows):
        font = f["bold"] if i == 0 else f["regular"]
        for j, c in enumerate(r):
            t = plain(c)
            nat[j] = max(nat[j], stringWidth(t, font, size) + 2 * pad + 1)
            low[j] = max(low[j], max((stringWidth(w, font, size) for w in t.split()), default=0) + 2 * pad + 1)
    if sum(nat) <= avail:
        return nat
    low = [min(x, 0.3 * avail) for x in low]
    if sum(low) >= avail:
        return [avail * x / sum(low) for x in low]
    want = [max(0.0, a - b) for a, b in zip(nat, low)]
    extra = avail - sum(low)
    return [b + extra * w / sum(want) for b, w in zip(low, want)]


def make_table(rows: List[List[str]], st: Dict[str, ParagraphStyle], f: Dict[str, str], avail: float) -> Table:
    n = max(len(r) for r in rows)
    rows = [r + [""] * (n - len(r)) for r in rows]
    pad = 2.5
    data = [[Paragraph(inline(c, f["mono"]), st["th"] if i == 0 else st["td"]) for c in r] for i, r in enumerate(rows)]
    t = Table(data, colWidths=col_widths(rows, avail, f, st["td"].fontSize, pad), repeatRows=1, hAlign="LEFT")
    t.setStyle(TableStyle([("GRID", (0, 0), (-1, -1), 0.3, GRID), ("BACKGROUND", (0, 0), (-1, 0), HEAD_BG),
                           ("VALIGN", (0, 0), (-1, -1), "TOP"),
                           ("LEFTPADDING", (0, 0), (-1, -1), pad), ("RIGHTPADDING", (0, 0), (-1, -1), pad),
                           ("TOPPADDING", (0, 0), (-1, -1), 1.5), ("BOTTOMPADDING", (0, 0), (-1, -1), 2)]))
    return t


# ============================================================================
# The document
# ============================================================================
class LedgerDoc(BaseDocTemplate):
    """Bookmarks for every heading and entry; the table of contents for sections, subsections and studies; a
    footer with 'page n of N', N from the previous layout pass (multiBuild stops when a pass changes nothing, so
    the last pass's N is its own)."""

    def __init__(self, path: Path, footer_left: str, footer_font: str, **kw):
        super().__init__(str(path), pagesize=PAGE, leftMargin=MARGIN, rightMargin=MARGIN, topMargin=MARGIN,
                         bottomMargin=MARGIN + 8, **kw)
        frame = Frame(self.leftMargin, self.bottomMargin, self.width, self.height, id="body",
                      leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0)
        self.addPageTemplates([PageTemplate(id="page", frames=[frame], onPage=self._footer)])
        self.footer_left, self.footer_font = footer_left, footer_font
        self._seq, self._pages_prev, self._pages_now = 0, None, 0

    def beforeDocument(self):
        self._seq = 0                                           # the same keys on every pass, so the TOC settles
        self._pages_prev, self._pages_now = (self._pages_now or None), 0

    def _footer(self, canv, doc):
        self._pages_now = max(self._pages_now, doc.page)
        canv.saveState()
        canv.setFont(self.footer_font, 7)
        canv.setFillColor(MUTED)
        canv.drawString(MARGIN, MARGIN * 0.55, self.footer_left)
        canv.drawRightString(PAGE[0] - MARGIN, MARGIN * 0.55,
                             f"page {doc.page}" + (f" of {self._pages_prev}" if self._pages_prev else ""))
        canv.restoreState()

    def afterFlowable(self, flowable):
        lvl = getattr(flowable, "outline_level", None)
        if lvl is None:
            return
        self._seq += 1
        key, text = f"o{self._seq}", flowable.getPlainText()
        self.canv.bookmarkPage(key)
        self.canv.addOutlineEntry(text, key, level=lvl, closed=lvl >= 2)
        if lvl <= 2:
            self.notify("TOCEntry", (lvl, text, self.page, key))


def story(md: str, st: Dict[str, ParagraphStyle], f: Dict[str, str], avail: float) -> list:
    S, toc_done, in_entries = [], False, False
    for b in blocks(md):
        if b[0] == "h":
            level, text = b[1], b[2]
            if level == 1:
                S.append(Paragraph(inline(text, f["mono"]), st["title"]))
                continue
            if not toc_done:                                    # contents before the first section
                toc = TableOfContents(levelStyles=[st["toc0"], st["toc1"], st["toc2"]], dotsMinLevel=0)
                S += [Spacer(1, 4), Paragraph("Contents", st["h1"]), toc, PageBreak()]
                toc_done = True
            p = Paragraph(inline(text, f["mono"]), st[f"h{min(level - 2, 2)}"])
            p.outline_level = min(level - 2, 2)
            in_entries = level == 4                             # '####' opens a study's entries (section 3.4)
            S.append(p)
        elif b[0] == "p":
            text = b[1]
            whole_bold = re.fullmatch(r"\*\*([^*]+(?:\*(?!\*)[^*]*)*)\*\*", text)
            if whole_bold and in_entries:
                p = Paragraph(inline(text, f["mono"]), st["entry"])
                p.outline_level = 3
            else:
                p = Paragraph(inline(text, f["mono"]), st["keep"] if text.startswith("Verdict **") else st["body"])
            S.append(p)
        elif b[0] == "li":
            S.append(Paragraph(inline(b[1], f["mono"]), st["li"], bulletText="•"))
        else:
            S += [make_table(b[1], st, f, avail), Spacer(1, 6)]
    return S


# ============================================================================
# Checks on the written PDF
# ============================================================================
def check(pdf: Path) -> dict:
    """Overlapping words, words crossing a vertical table border, words outside the side margins (PyMuPDF)."""
    import fitz
    doc = fitz.open(str(pdf))
    overlaps, crossing, outside, n_words = [], [], [], 0
    for pno, page in enumerate(doc, 1):
        W = page.rect.width
        words = page.get_text("words")
        n_words += len(words)
        for w in words:
            if w[0] < MARGIN - 1.5 or w[2] > W - MARGIN + 1.5:
                outside.append((pno, w[4]))
        ws = sorted(words, key=lambda w: w[0])
        for i, a in enumerate(ws):
            for b in ws[i + 1:]:
                if b[0] >= a[2] - 0.5:
                    break
                ix, iy = min(a[2], b[2]) - max(a[0], b[0]), min(a[3], b[3]) - max(a[1], b[1])
                if ix > 0.8 and iy > 1.0:
                    overlaps.append((pno, a[4], b[4]))
        vx: Dict[float, List[Tuple[float, float]]] = {}
        for d in page.get_drawings():
            for it in d["items"]:
                if it[0] == "l" and abs(it[1].x - it[2].x) < 0.2:
                    vx.setdefault(round(it[1].x, 1), []).append((min(it[1].y, it[2].y), max(it[1].y, it[2].y)))
        xs = sorted(vx)
        for w in words:
            cy = (w[1] + w[3]) / 2
            for x in xs[bisect.bisect_right(xs, w[0] + 0.6):bisect.bisect_left(xs, w[2] - 0.6)]:
                if any(y0 - 0.5 <= cy <= y1 + 0.5 for y0, y1 in vx[x]):
                    crossing.append((pno, w[4]))
                    break
    return {"pages": len(doc), "words": n_words, "overlaps": overlaps, "crossing": crossing, "outside": outside}


def build(md_path: Path = LEDGER_MD, pdf_path: Path = LEDGER_PDF) -> dict:
    """Write the PDF and check it. Returns {pages, words, overlaps, crossing, outside, missing_glyphs, ok}."""
    md = Path(md_path).read_text(encoding="utf-8")
    f = register_fonts()
    miss = missing_glyphs(plain(md), f["regular"])
    st = styles(f)
    m = re.search(r"Snapshot \*\*(.+?)\*\*", md)
    snap = m.group(1) if m else "snapshot unknown"
    doc = LedgerDoc(Path(pdf_path), f"SpaceJEPA results ledger · snapshot {snap} · drawn from paper/LEDGER.md",
                    f["regular"], title="SpaceJEPA results ledger", subject=f"Snapshot {snap}",
                    creator="paper/ledger_pdf.py (reportlab)", author="")
    doc.multiBuild(story(md, st, f, doc.width))
    rep = check(Path(pdf_path))
    rep["bookmarks_ok"] = bookmarks_ok(Path(pdf_path))
    rep["missing_glyphs"] = miss
    rep["ok"] = not (rep["overlaps"] or rep["crossing"] or rep["outside"] or miss) and rep["bookmarks_ok"][0]
    return rep


def bookmarks_ok(pdf: Path) -> Tuple[bool, str]:
    """Every bookmark lands on a page that shows its text, and the footer's N is the page count."""
    import fitz
    doc = fitz.open(str(pdf))
    toc = doc.get_toc()
    bad = [t for _, t, p in toc if not (1 <= p <= len(doc) and doc[p - 1].search_for(t[:40]))]
    n_ok = all(doc[i].search_for(f"page {i + 1} of {len(doc)}") for i in range(len(doc)))
    return (not bad and n_ok and bool(toc),
            f"{len(toc) - len(bad)} of {len(toc)} bookmarks on their heading's page; footer count "
            + ("right" if n_ok else "WRONG"))


def summary(rep: dict) -> str:
    return (f"{rep['pages']} pages, {rep['words']:,} words; {len(rep['overlaps'])} overlapping word pairs, "
            f"{len(rep['crossing'])} words crossing a cell border, {len(rep['outside'])} outside the margins, "
            f"missing glyphs: {rep['missing_glyphs'] or 'none'}; {rep['bookmarks_ok'][1]}")


def main(argv=None) -> int:
    a = list(sys.argv[1:] if argv is None else argv)
    md, pdf = (Path(a[0]) if a else LEDGER_MD), (Path(a[1]) if len(a) > 1 else LEDGER_PDF)
    rep = build(md, pdf)
    print(f"[ledger_pdf] wrote {pdf}: {summary(rep)}")
    for k in ("overlaps", "crossing", "outside"):
        for x in rep[k][:10]:
            print(f"  {k}: page {x[0]}: {x[1:]}")
    return 0 if rep["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
