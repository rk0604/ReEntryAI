"""
paper/explainer.py

A short plain-language guide to the SpaceJEPA study, v1 to v5, as a PDF (paper/EXPLAINER.pdf). It covers the capsule
problem, what every controller ("arm") is made of, the test suites, every study and its findings, and how to read
the numbers.

Every result number in it is read from the registry (paper/ledger/numbers.csv) by its ledger ID, and carries a small
key coloured by its status. The last page lists each key with its ID. Tables give their cells' ID pattern in the
caption instead. Design facts (suite sizes, planner settings, limits) come from the study plans and code, cited at
the commits that produced the data. Literature citations were checked against Crossref, arXiv, NTRS and MIT DSpace
on 2026-11-26.

Run from StochasticEntrySim/ after a refresh (python -m paper.refresh):

    python -m paper.explainer

The build fails if an ID is missing from the registry, so no number can come from anywhere else. It also fails
unless the result has 3 to 5 pages, every placeholder was filled and every character has a glyph in the fonts.
"""

from __future__ import annotations

import html
import json
import math
import re
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Sequence, Set

import pandas as pd
from reportlab.graphics.shapes import Drawing, Line, Polygon, Rect, String
from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import inch
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.pdfmetrics import registerFontFamily
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas as rl_canvas
from reportlab.platypus import (BaseDocTemplate, CondPageBreak, Frame, KeepTogether, PageTemplate, Paragraph, Spacer,
                                Table, TableStyle)

PAPER = Path(__file__).resolve().parent
NUMBERS = PAPER / "ledger" / "numbers.csv"
SNAP = PAPER / "ledger" / "snapshot.json"
OUT = PAPER / "EXPLAINER.pdf"

# --------------------------------------------------------------------------------------------------------------------
# Fonts
# --------------------------------------------------------------------------------------------------------------------

FONT_DIRS = (Path(r"C:\Windows\Fonts"), Path("/usr/share/fonts/truetype/dejavu"), Path("/usr/share/fonts/TTF"),
             Path("/Library/Fonts"), Path("/System/Library/Fonts/Supplemental"))
FONT_SETS = (("calibri.ttf", "calibrib.ttf", "calibrii.ttf", "calibriz.ttf"),
             ("arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"),
             ("DejaVuSans.ttf", "DejaVuSans-Bold.ttf", "DejaVuSans-Oblique.ttf", "DejaVuSans-BoldOblique.ttf"))
MONO_FILES = ("consola.ttf", "DejaVuSansMono.ttf", "cour.ttf")
SANS, MONO = "XSans", "XMono"


def load_fonts() -> None:
    for names in FONT_SETS:
        for d in FONT_DIRS:
            paths = [d / n for n in names]
            if all(p.exists() for p in paths):
                for tag, p in zip((SANS, SANS + "-B", SANS + "-I", SANS + "-BI"), paths):
                    pdfmetrics.registerFont(TTFont(tag, str(p)))
                registerFontFamily(SANS, normal=SANS, bold=SANS + "-B", italic=SANS + "-I", boldItalic=SANS + "-BI")
                break
        else:
            continue
        break
    else:
        raise SystemExit("no usable TrueType font (Calibri, Arial or DejaVu Sans)")
    for n in MONO_FILES:
        for d in FONT_DIRS:
            if (d / n).exists():
                pdfmetrics.registerFont(TTFont(MONO, str(d / n)))
                return
    raise SystemExit("no usable monospace TrueType font (Consolas, DejaVu Sans Mono or Courier New)")


# --------------------------------------------------------------------------------------------------------------------
# Colours and styles
# --------------------------------------------------------------------------------------------------------------------

INK, MUTED, RULE = colors.HexColor("#1f2933"), colors.HexColor("#52606d"), colors.HexColor("#cbd2d9")
ACCENT, SOFT = colors.HexColor("#1d4e89"), colors.HexColor("#eef3f9")
STATUS_COLOR = {"final": "#15803d", "official": "#0f766e", "provisional": "#c2410c", "pending": "#7c3aed"}
MODEL_FILL, MODEL_LINE = colors.HexColor("#e6eef8"), colors.HexColor("#2b5c9e")
SIM_FILL, SIM_LINE = colors.HexColor("#eef1f4"), colors.HexColor("#52606d")
PLAN_FILL, PLAN_LINE = colors.HexColor("#fbeee3"), colors.HexColor("#b4561d")

BODY = 8.5


def styles() -> Dict[str, ParagraphStyle]:
    base = dict(fontName=SANS, fontSize=BODY, leading=BODY * 1.24, textColor=INK, spaceAfter=2.4)
    return {
        "title": ParagraphStyle("title", **{**base, "fontName": SANS + "-B", "fontSize": 17.5, "leading": 20.5,
                                            "textColor": ACCENT, "spaceAfter": 1.5}),
        "subtitle": ParagraphStyle("subtitle", **{**base, "fontSize": 9.8, "leading": 12.2, "textColor": MUTED,
                                                  "spaceAfter": 3.5}),
        "meta": ParagraphStyle("meta", **{**base, "fontSize": 7.3, "leading": 9.2, "textColor": MUTED,
                                          "spaceAfter": 5}),
        "h1": ParagraphStyle("h1", **{**base, "fontName": SANS + "-B", "fontSize": 11.4, "leading": 13.6,
                                      "textColor": ACCENT, "spaceBefore": 5.5, "spaceAfter": 2.2,
                                      "keepWithNext": 1}),
        "h2": ParagraphStyle("h2", **{**base, "fontName": SANS + "-B", "fontSize": 9.3, "leading": 11.4,
                                      "textColor": INK, "spaceBefore": 3.2, "spaceAfter": 1.4, "keepWithNext": 1}),
        # a heading followed by a long table: a CondPageBreak keeps it with the table's first rows instead, so the
        # table can start on the same page and break across pages
        "h1t": ParagraphStyle("h1t", **{**base, "fontName": SANS + "-B", "fontSize": 11.4, "leading": 13.6,
                                       "textColor": ACCENT, "spaceBefore": 5.5, "spaceAfter": 2.2}),
        "h2t": ParagraphStyle("h2t", **{**base, "fontName": SANS + "-B", "fontSize": 9.3, "leading": 11.4,
                                       "textColor": INK, "spaceBefore": 3.2, "spaceAfter": 1.4}),
        "body": ParagraphStyle("body", **base),
        "bullet": ParagraphStyle("bullet", **{**base, "leftIndent": 9, "bulletIndent": 1, "spaceAfter": 1.5}),
        "box": ParagraphStyle("box", **{**base, "fontSize": 8.8, "leading": 11.1, "spaceAfter": 1.7}),
        "boxhead": ParagraphStyle("boxhead", **{**base, "fontName": SANS + "-B", "fontSize": 9.4, "leading": 11.5,
                                                "textColor": ACCENT, "spaceAfter": 2}),
        "caption": ParagraphStyle("caption", **{**base, "fontSize": 7.4, "leading": 9.1, "textColor": MUTED,
                                                "spaceBefore": 2, "spaceAfter": 4.5}),
        "cell": ParagraphStyle("cell", **{**base, "fontSize": 7.2, "leading": 8.7, "spaceAfter": 0}),
        "cellb": ParagraphStyle("cellb", **{**base, "fontName": SANS + "-B", "fontSize": 7.2, "leading": 8.7,
                                            "spaceAfter": 0}),
        "head": ParagraphStyle("head", **{**base, "fontName": SANS + "-B", "fontSize": 7.2, "leading": 8.7,
                                          "textColor": colors.white, "spaceAfter": 0}),
        "num": ParagraphStyle("num", **{**base, "fontSize": 7.2, "leading": 8.7, "spaceAfter": 0, "alignment": 2}),
        "ref": ParagraphStyle("ref", **{**base, "fontSize": 6.7, "leading": 8.0, "leftIndent": 8,
                                        "firstLineIndent": -8, "spaceAfter": 0}),
        "src": ParagraphStyle("src", **{**base, "fontSize": 6.2, "leading": 7.3, "spaceAfter": 0}),
    }


# --------------------------------------------------------------------------------------------------------------------
# The registry: every result number comes from here
# --------------------------------------------------------------------------------------------------------------------

MINUS = "\u2212"


def _num(x) -> float:
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def _signed(x: float, nd: int) -> str:
    return f"{x:+.{nd}f}".replace("-", MINUS)


def _plain(x: float, nd: int) -> str:
    return f"{x:.{nd}f}".replace("-", MINUS)


def _str(x) -> str:
    s = str(x)
    return "" if s in ("", "nan", "None") else s


class Registry:
    """Reads paper/ledger/numbers.csv; hands out numbered keys in reading order."""

    def __init__(self) -> None:
        if not NUMBERS.exists():
            raise SystemExit("no registry: run python -m paper.refresh first")
        self.by = pd.read_csv(NUMBERS, low_memory=False).set_index("id")
        self.keys: Dict[str, int] = {}
        self.table_ids: List[str] = []
        self.units: Dict[str, Set[str]] = {}

    def row(self, rid: str) -> pd.Series:
        if rid not in self.by.index:
            raise SystemExit(f"explainer: {rid!r} is not in the registry; add it to the ledger first")
        return self.by.loc[rid]

    def key(self, rid: str) -> int:
        if rid not in self.keys:
            self.keys[rid] = len(self.keys) + 1
        return self.keys[rid]

    def value(self, rid: str, spec: str) -> str:
        r = self.row(rid)
        v, lo, hi = _num(r["value"]), _num(r["ci_lo"]), _num(r["ci_hi"])
        has_ci = math.isfinite(lo) and math.isfinite(hi)
        self.units.setdefault(spec, set()).add(_str(r["unit"]) or "-")

        def ci(nd: int) -> str:
            return f" [{_signed(lo, nd)}, {_signed(hi, nd)}]" if has_ci else ""

        text = _str(r["display"]) or _str(r["value"])
        verdict = _str(r["verdict"]) or text
        numeric = {"pct", "pp", "ppci", "log", "logci", "ratio", "km", "g", "ms", "n3", "rhoci"}
        if spec in numeric and not math.isfinite(v):
            raise SystemExit(f"explainer: {rid} has no numeric value ({text!r}) for format {spec!r}")
        out = {
            "pct": lambda: _plain(v, 1) + "%",
            "pp": lambda: _signed(v, 1) + " pp",
            "ppci": lambda: _signed(v, 1) + " pp" + ci(1),
            "log": lambda: _signed(v, 2),
            "logci": lambda: _signed(v, 2) + ci(2),
            "ratio": lambda: "\u00d7" + f"{math.exp(v):.2f}",
            "km": lambda: _plain(v, 2) + " km",
            "g": lambda: _plain(v, 2) + " g",
            "ms": lambda: f"{v:.0f} ms",
            "n3": lambda: _plain(v, 3),
            "rhoci": lambda: _signed(v, 2) + ci(2),
            "text": lambda: text,
            "verdict": lambda: verdict,
        }
        if spec not in out:
            raise SystemExit(f"explainer: unknown number format {spec!r} for {rid}")
        return html.escape(out[spec]())

    def render(self, rid: str, spec: str) -> str:
        s = self.value(rid, spec)
        col = STATUS_COLOR.get(str(self.row(rid)["status"]), "#333333")
        return f'{s}<super><font color="{col}" size="5.5">{self.key(rid)}</font></super>'

    def cell(self, rid: str, spec: str) -> str:
        """A table cell: the value without a key (the caption gives the ID pattern)."""
        self.table_ids.append(rid)
        return self.value(rid, spec)


REG: Registry
ST: Dict[str, ParagraphStyle]
TEXTS: List[str] = []
PLACEHOLDER = re.compile(r"\{\{([^|{}]+)\|([a-z0-9]+)\}\}")


def md(s: str, mono_size: float = 7.8) -> str:
    """Inline markup: {{id|format}} numbers, `arm` names in monospace, **bold**."""
    s = PLACEHOLDER.sub(lambda m: REG.render(m.group(1).strip(), m.group(2)), s)
    if "{{" in s or "}}" in s:
        raise SystemExit(f"explainer: unfilled placeholder in: {s[:120]!r}")
    s = re.sub(r"`([^`]+)`", lambda m: f'<font name="{MONO}" size="{mono_size}" color="#1f3b57">{m.group(1)}</font>', s)
    s = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", s)
    return s


def P(text: str, style: str = "body", **kw) -> Paragraph:
    t = md(text, **kw)
    TEXTS.append(t)
    return Paragraph(t, ST[style])


def B(text: str) -> Paragraph:
    t = md(text)
    TEXTS.append(t)
    return Paragraph(t, ST["bullet"], bulletText="\u2022")


def C(text: str, style: str = "cell") -> Paragraph:
    t = md(text, mono_size=6.8)
    TEXTS.append(t)
    return Paragraph(t, ST[style])


def mono(s: str) -> str:
    return f"<font name='{MONO}'>{s}</font>"


# --------------------------------------------------------------------------------------------------------------------
# Figure 1: how a learned arm flies
# --------------------------------------------------------------------------------------------------------------------

def _arrow(d: Drawing, pts: Sequence[float], color=INK, width: float = 1.0) -> None:
    for i in range(0, len(pts) - 2, 2):
        d.add(Line(pts[i], pts[i + 1], pts[i + 2], pts[i + 3], strokeColor=color, strokeWidth=width))
    x0, y0, x1, y1 = pts[-4:]
    ang = math.atan2(y1 - y0, x1 - x0)
    L, W = 5.2, 2.6
    bx, by = x1 - L * math.cos(ang), y1 - L * math.sin(ang)
    d.add(Polygon([x1, y1, bx + W * math.sin(ang), by - W * math.cos(ang), bx - W * math.sin(ang),
                   by + W * math.cos(ang)], fillColor=color, strokeColor=color, strokeWidth=0.4))


def _box(d: Drawing, x: float, y: float, w: float, h: float, title: str, lines: Sequence[str], fill, line,
         size: float = 6.8) -> None:
    d.add(Rect(x, y, w, h, rx=4, ry=4, fillColor=fill, strokeColor=line, strokeWidth=0.9))
    top = y + h - 11
    d.add(String(x + w / 2, top, title, fontName=SANS + "-B", fontSize=8.0, fillColor=line, textAnchor="middle"))
    TEXTS.append(title)
    for i, t in enumerate(lines):
        d.add(String(x + w / 2, top - 10.5 - i * 8.5, t, fontName=SANS, fontSize=size, fillColor=INK,
                     textAnchor="middle"))
        TEXTS.append(t)


def _label(d: Drawing, x: float, y: float, t: str, size: float = 6.6, anchor: str = "middle", color=MUTED,
           font: str = SANS + "-I") -> None:
    d.add(String(x, y, t, fontName=font, fontSize=size, fillColor=color, textAnchor=anchor))
    TEXTS.append(t)


def figure_loop(width: float) -> Drawing:
    d = Drawing(width, 150)
    side = 86                                  # simulator and planner boxes
    px = width - side
    gx0, gx1 = 134, width - 134                # the dashed learned-model box
    by, bh = 44, 70
    _box(d, 0, by, side, bh, "Simulator", ["the capsule in the", "true air, with its", "true aerodynamics",
                                           "(what really", "happens)"], SIM_FILL, SIM_LINE)
    _box(d, px, by, side, bh, "MPPI planner", ["tries 256 bank", "plans, scores each:", "miss + g over limit",
                                               "+ bank changes;", "blends the best"], PLAN_FILL, PLAN_LINE)
    d.add(Rect(gx0, 58, gx1 - gx0, 90, rx=6, ry=6, fillColor=None, strokeColor=MODEL_LINE, strokeWidth=0.9,
               strokeDashArray=[3, 2]))
    _label(d, gx0 + 7, 138, "learned world model (JEPA): the part the arms swap", anchor="start", color=MODEL_LINE,
           size=6.9)
    n, gap = 3, 12
    bw = (gx1 - gx0 - 16 - (n - 1) * gap) / n
    xs = [gx0 + 8 + i * (bw + gap) for i in range(n)]
    my, mh = 66, 64
    _box(d, xs[0], my, bw, mh, "Encoder", ["reads the last 120 s", "(h, V, angles, bank,", "measured drag, lift)",
                                           "\u2192 a 64-number latent"], MODEL_FILL, MODEL_LINE, size=6.5)
    _box(d, xs[1], my, bw, mh, "Predictor", ["imagines the future", "latents, 5 s at a", "time, for one",
                                             "bank plan"], MODEL_FILL, MODEL_LINE, size=6.5)
    _box(d, xs[2], my, bw, mh, "Physics prober", ["3 corrections to a", "crude physics model", "\u2192 exact equations",
                                                  "\u2192 a real trajectory"], MODEL_FILL, MODEL_LINE, size=6.5)
    ya = my + mh / 2
    for i in range(n - 1):
        _arrow(d, [xs[i] + bw + 1, ya, xs[i + 1] - 1, ya], color=MODEL_LINE)
    _arrow(d, [side + 1, ya, xs[0] - 1, ya])
    _label(d, (side + gx0) / 2, ya + 4, "flight data")
    _arrow(d, [xs[2] + bw + 1, ya, px - 1, ya])
    _label(d, (gx1 + px) / 2, ya + 11, "predicted")
    _label(d, (gx1 + px) / 2, ya + 4, "path, peak g")
    mid = xs[1] + bw / 2
    _arrow(d, [px + 12, by, px + 12, 32, mid, 32, mid, my - 1], color=PLAN_LINE)
    _label(d, (mid + px) / 2 + 6, 35, "256 candidate bank plans", color=PLAN_LINE)
    _arrow(d, [px + side / 2, by - 1, px + side / 2, 14, side / 2, 14, side / 2, by - 1], color=PLAN_LINE, width=1.2)
    _label(d, width / 2, 4, "every 5 s: fly the first 5 s of the blended plan (a bank command), then plan again",
           color=PLAN_LINE, size=6.9, font=SANS + "-B")
    return d


# --------------------------------------------------------------------------------------------------------------------
# Tables
# --------------------------------------------------------------------------------------------------------------------

def table(rows: List[List], widths: Sequence[float], head_rows: int = 1, extra: Sequence = ()) -> Table:
    t = Table(rows, colWidths=widths, repeatRows=head_rows)
    cmds = [("VALIGN", (0, 0), (-1, -1), "TOP"), ("LEFTPADDING", (0, 0), (-1, -1), 3.2),
            ("RIGHTPADDING", (0, 0), (-1, -1), 3.2), ("TOPPADDING", (0, 0), (-1, -1), 1.8),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 2.2), ("BACKGROUND", (0, 0), (-1, head_rows - 1), ACCENT),
            ("LINEBELOW", (0, head_rows - 1), (-1, -1), 0.35, RULE)]
    for i in range(head_rows, len(rows)):
        if (i - head_rows) % 2:
            cmds.append(("BACKGROUND", (0, i), (-1, i), colors.HexColor("#f6f8fa")))
    t.setStyle(TableStyle(cmds + list(extra)))
    return t


def boxed(flowables: List, width: float) -> Table:
    t = Table([[flowables]], colWidths=[width])
    t.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, -1), SOFT), ("BOX", (0, 0), (-1, -1), 0.8, ACCENT),
                           ("LEFTPADDING", (0, 0), (-1, -1), 7), ("RIGHTPADDING", (0, 0), (-1, -1), 7),
                           ("TOPPADDING", (0, 0), (-1, -1), 4.5), ("BOTTOMPADDING", (0, 0), (-1, -1), 3.5)]))
    return t


def two_columns(items: List[str], style: str, w: float) -> Table:
    """Items in two columns (left column first), one table row per pair so the block can break across pages."""
    half = (len(items) + 1) // 2
    left, right = items[:half], items[half:]
    TEXTS.extend(items)
    rows = [[Paragraph(left[i], ST[style]), Paragraph(right[i], ST[style]) if i < len(right) else ""]
            for i in range(half)]
    t = Table(rows, colWidths=[w / 2, w / 2])
    t.setStyle(TableStyle([("VALIGN", (0, 0), (-1, -1), "TOP"), ("LEFTPADDING", (0, 0), (-1, -1), 0),
                           ("RIGHTPADDING", (0, 0), (0, -1), 9), ("RIGHTPADDING", (1, 0), (1, -1), 0),
                           ("TOPPADDING", (0, 0), (-1, -1), 0), ("BOTTOMPADDING", (0, 0), (-1, -1), 1.1)]))
    return t


# --------------------------------------------------------------------------------------------------------------------
# The document
# --------------------------------------------------------------------------------------------------------------------

REFERENCES = [
    "Assran, M., Duval, Q., Misra, I., Bojanowski, P., Vincent, P., Rabbat, M., LeCun, Y., and Ballas, N. (2023). "
    "Self-supervised learning from images with a joint-embedding predictive architecture. <i>IEEE/CVF Conference on "
    "Computer Vision and Pattern Recognition (CVPR)</i>.",
    "Bairstow, S. H. (2006). <i>Reentry Guidance with Extended Range Capability for Low L/D Spacecraft</i>. S.M. "
    "thesis, Massachusetts Institute of Technology. hdl:1721.1/35295.",
    "Balestriero, R., and LeCun, Y. (2025). LeJEPA: provable and scalable self-supervised learning without the "
    "heuristics. arXiv:2511.08544.",
    "Bibb, K. L., Brauckmann, G. J., Walker, E. L., and Robinson, P. E. (2011). Development of the Orion crew module "
    "static aerodynamic database, Part I: Hypersonic. AIAA 2011-3506, doi:10.2514/6.2011-3506. Part II: "
    "Subsonic/Supersonic (Bibb, Walker, Brauckmann, Robinson), AIAA 2011-3507, doi:10.2514/6.2011-3507.",
    "Brunner, C. W., and Lu, P. (2008). Skip entry trajectory planning and guidance. <i>Journal of Guidance, "
    "Control, and Dynamics</i> 31(5), 1210\u20131219. doi:10.2514/1.35055.",
    "Clopper, C. J., and Pearson, E. S. (1934). The use of confidence or fiducial limits illustrated in the case of "
    "the binomial. <i>Biometrika</i> 26(4), 404\u2013413.",
    "Efron, B. (1979). Bootstrap methods: another look at the jackknife. <i>Annals of Statistics</i> 7(1), 1\u201326.",
    "Holm, S. (1979). A simple sequentially rejective multiple test procedure. <i>Scandinavian Journal of "
    "Statistics</i> 6(2), 65\u201370.",
    "Johannink, T., Bahl, S., Nair, A., Luo, J., Kumar, A., Loskyll, M., Aparicio Ojea, J., Solowjow, E., and "
    "Levine, S. (2019). Residual reinforcement learning for robot control. <i>IEEE ICRA</i>, 6023\u20136029. "
    "doi:10.1109/ICRA.2019.8794127.",
    "LeCun, Y. (2022). A path towards autonomous machine intelligence. OpenReview preprint.",
    "Liu, Z., Lei, G., Xian, Y., Ren, L., Li, S., and Zhang, D. (2026). A deep reinforcement learning-based reentry "
    "guidance framework with no fly zone constraints. <i>Advances in Space Research</i> 77(1), 1031\u20131049. "
    "doi:10.1016/j.asr.2025.09.074.",
    "Lu, P. (2014). Entry guidance: a unified method. <i>Journal of Guidance, Control, and Dynamics</i> 37(3), "
    "713\u2013728. doi:10.2514/1.62605.",
    "McNamara, L. W., and Braun, R. D. (2014). Definition of the design trajectory and entry flight corridor for the "
    "NASA Orion Exploration Mission 1 entry trajectory using an integrated approach and optimization. AAS 14-094 "
    "(NTRS 20140004224).",
    "NASA-STD-3000, <i>Man-Systems Integration Standards</i>: the crew g-duration limits, as tabulated in Bairstow "
    "(2006), App. D.",
    "Putnam, Z. R., Neave, M. D., and Barton, G. H. (2010). PredGuid entry guidance for Orion return from low Earth "
    "orbit. <i>IEEE Aerospace Conference</i>, Big Sky, MT.",
    "Rao, P., Zhang, W., Balestriero, R., LeCun, Y., and Loianno, G. (2026). SkyJEPA: learning long-horizon world "
    "models for zero-shot sim-to-real control of quadrotors. arXiv:2606.23444.",
    "Rea, J., McNamara, L., and Kane, M. (2024). Orion Artemis I entry performance. AAS 24-174 (NTRS 20240000024).",
    "Ross, S., Gordon, G. J., and Bagnell, J. A. (2011). A reduction of imitation learning and structured prediction "
    "to no-regret online learning. <i>AISTATS</i>, PMLR 15, 627\u2013635.",
    "Schuirmann, D. J. (1987). A comparison of the two one-sided tests procedure and the power approach for assessing "
    "the equivalence of average bioavailability. <i>J. Pharmacokinetics and Biopharmaceutics</i> 15(6), 657\u2013680.",
    "Schulman, J., Wolski, F., Dhariwal, P., Radford, A., and Klimov, O. (2017). Proximal policy optimization "
    "algorithms. arXiv:1707.06347.",
    "Silver, T., Allen, K., Tenenbaum, J., and Kaelbling, L. (2018). Residual policy learning. arXiv:1812.06298.",
    "Williams, G., Aldrich, A., and Theodorou, E. A. (2017). Model predictive path integral control: from theory to "
    "parallel computation. <i>Journal of Guidance, Control, and Dynamics</i> 40(2), 344\u2013357. "
    "doi:10.2514/1.G001921.",
]

STUDY_SOURCES = [
    f"[S1] v1: {mono('StochasticEntrySim/jepa/PLAN.md')} \u00a71\u201310 on {mono('origin/jepa-variant')}; results "
    "printed in its executed notebook (in git; v1 has no Drive folder).",
    f"[S2] v2: the same {mono('PLAN.md')}, \u00a711, on {mono('origin/jepa-v2')}; Drive {mono('ReEntryAI_jepa_v2')}.",
    f"[S3] v3: {mono('jepa/v3_plan.md')} at {mono('f0094aa6ca')}; Drive {mono('ReEntryAI_jepa_v3')}.",
    f"[S4] v4: {mono('jepa/v4_plan.md')} at {mono('25658086fa')}; Drive {mono('ReEntryAI_jepa_v4')}.",
    f"[S5] v5: {mono('jepa/v5_plan.md')} at {mono('f4503a7224')}; Drive {mono('ReEntryAI_jepa_v5')}.",
    f"[S6] v5 \u201cIs JEPA needed?\u201d notebook: {mono('jepa/plan_jepa_needed_v5.md')} at {mono('f41340e8c4')}.",
    f"[S7] v5 RL notebook 2: {mono('jepa/plan_rl_v5.md')} at {mono('c7a8a12b0e')}; Drive {mono('ReEntryAI_rl_v5')}.",
    f"[S8] ORB-1 target-0 diagnostic (drafted, not run): {mono('jepa/plan_orb1_diag.md')} on "
    f"{mono('claude/strange-borg-dd1b94')}.",
    f"[S9] Artemis I check: {mono('jepa/flight_reconstruction_check.md')} at {mono('b88b17e')} (in git, not in the "
    "ledger).",
    f"[S10] Simulator and controllers at {mono('f4503a7224')}: {mono('rl_env.py')}, {mono('constants.py')}, "
    f"{mono('control.py')} ({mono('SimpleBankGuidance')}), {mono('jepa/guidance_fnpeg.py')}, "
    f"{mono('jepa/guidance_predguid.py')}, {mono('jepa/mppi.py')}.",
]


def build_story(width: float, snap: dict, commit: str) -> List:
    w = width
    s: List = []
    s.append(P("SpaceJEPA, explained simply", "title"))
    s.append(P("The whole project in plain words: the problem, what every controller (\u201carm\u201d) is made of, "
               "every test suite, and every study from v1 to v5.", "subtitle"))
    word = {k: f'<font color="{c}"><b>{k}</b></font>' for k, c in STATUS_COLOR.items()}
    s.append(P(
        f"Every result number is read from the study ledger (snapshot {html.escape(snap['snapshot_local'])}, commit "
        f"{mono(commit)}) and carries a small key, listed on the last page with its ledger ID; table captions give "
        f"their cells\u2019 ID pattern. The key\u2019s colour is the number\u2019s status. {word['official']}: the "
        "study\u2019s own output (its Drive files, or v1\u2019s executed notebook). "
        f"{word['provisional']}: recomputed by the ledger from the latest flights, because the study has not yet "
        "re-run its own analysis on them; that covers v5\u2019s flight results, which may still move. "
        f"{word['pending']}: not flown or trained yet. Literature is cited as (Author year), study documents as "
        "[S1]\u2013[S10] (last page).", "meta"))

    five = [
        P("The project in five sentences", "boxhead"),
        P("**1.** A capsule like NASA\u2019s Orion comes back from orbit at about 7.6 km/s, brakes in the atmosphere, "
          "and has to open its first parachute (the **drogue**, at 7.6 km altitude) close to a chosen target.", "box"),
        P("**2.** It has no wings and no engine to push it toward the target: small thrusters can only **roll** it, "
          "which points its small lift force (about 0.3 of its drag) left, right or up. Choosing that roll, the "
          "**bank angle**, every few seconds is called **entry guidance**.", "box"),
        P("**3.** Classical guidance predicts the landing point with a hand-written physics model and corrects the "
          "bank. SpaceJEPA instead **learns a model of the flight** from 6,000 simulated flights (a JEPA \u201cworld "
          "model\u201d), and a sampling planner, **MPPI**, tries 256 bank plans inside that model every 5 s and flies "
          "the best blend.", "box"),
        P("**4.** Each version asked a harder question. Does it fly at all (v1)? Can its weaknesses be fixed (v2)? Is "
          "it reliably better than our own classical controller (v3)? Why (v4)? Is it better than the best "
          "<i>published</i> methods, and is the JEPA part needed (v5)?", "box"),
        P("**5.** So far (v5, provisional): on the main test it ties the best published law, FNPEG, but misses by "
          "more. When the capsule\u2019s true aerodynamics differ from what every controller assumes (AS1), it beats "
          "both published laws by a wide margin, though so does MPPI with plain physics and FNPEG\u2019s estimates. It "
          "loses on the Orion-style scenario (ORB-1), almost all of it on the shortest target. On \u201cis JEPA "
          "needed\u201d the answer is mixed: removing the JEPA training from its own network hurts, but a plain GRU "
          "network does about as well.", "box"),
    ]
    s.append(boxed(five, w))
    s.append(Spacer(1, 2))

    # ---- 1. one flight
    s.append(P("1. One flight, in plain words", "h1"))
    for t in [
        "**Simulator.** The project\u2019s own 3-DOF simulator of an Orion-class capsule: 8,500 kg, lift about 0.3 of "
        "its drag (L/D \u2248 0.3), a roll actuator limited to 20\u00b0/s, a non-rotating Earth, one standard density "
        "profile, and perfect navigation (every controller knows the exact position and speed) [S5, S10]. Every "
        "controller flies through the same simulator.",
        "**Flight.** One simulated entry, from the entry interface (the top of the atmosphere, about 120 km up) down "
        "to drogue deploy at 7.6 km. The **miss** is the distance from the target when the capsule passes 7.6 km. "
        "**Success@5km** means it reached the drogue and missed by less than 5 km (v1 and v2 used 25 km; ORB-1\u2019s "
        "Orion requirement uses 10 km). **Peak g** is the largest aerodynamic load of the flight; from v3 on, learned "
        "arms carry a soft 4.5 g limit, and FNPEG and PredGuid have 4.5 g limiters of their own.",
        "**Case, atmosphere, condition.** A case is a starting state: altitude, speed, angle, heading, and where the "
        "target lies. An atmosphere (or \u201ctruth\u201d) says how the real air and vehicle differ from the nominal "
        "model the controllers know, for example \u201cdensity and L/D \u00d70.88\u201d. A condition is one case in one "
        "atmosphere. A **suite** is a frozen set of conditions (\u00a73). An **arm** is one controller set-up flown on "
        "a suite, such as `fnpeg`, or `v2single` at 4.5 g (\u00a72).",
        "**Seed and pairing.** A seed is one of 5 independent training runs of a learned model; it also fixes the "
        "planner\u2019s random numbers. Arms are **paired**: they fly the same conditions with the same random "
        "numbers, so a difference between two arms comes from the controllers, not from luck.",
    ]:
        s.append(B(t))
    s.append(Spacer(1, 2))
    s.append(KeepTogether([figure_loop(w), P(
        "**Figure 1. How a learned arm flies** (sizes are v2\u2019s). Swap the dashed box for a physics model and you "
        "get `mppi_nominal`, `mppi_truth`, `mppi_prior` or `mppi_filtered`. Swap it for a network trained without the "
        "JEPA losses and you get the E3 arms. Replace the planner and the model with a guidance law and you get "
        "`classical`, `fnpeg` or `predguid`.", "caption")]))

    # ---- 2. what every arm is made of
    s.append(P("2. What every arm is made of: a planner plus a model", "h1"))
    s.append(P("The planner chooses the bank; the model predicts where the capsule will go. Table 1 sorts every arm "
               "by those two choices."))
    s.append(P("2.1 The learned model (a \u201cworld model\u201d)", "h2"))
    for t in [
        "**Its job:** from the last 120 s of the flight (altitude, speed, angles, bank, and the <i>measured</i> drag "
        "and lift), predict how the flight goes on for any sequence of future bank commands.",
        "**JEPA** (Joint-Embedding Predictive Architecture; LeCun 2022; Assran et al. 2023). An **encoder** squeezes "
        "the recent history into a short list of numbers, the **latent** (64 in v2). A **predictor** learns to "
        "predict the <i>future latents</i>, not the raw future. To do that, the latent has to hold what matters, such "
        "as \u201cthe air here is denser than the model expects\u201d. A regulariser, **SIGReg** (Balestriero and "
        "LeCun 2025), keeps the latents spread out so they cannot collapse to a constant.",
        "**Physics prober** (from SkyJEPA, which did this for quadrotors; Rao et al. 2026). A small network reads each "
        "predicted latent and outputs three corrections to a deliberately crude physics model: a drag scale, a lift "
        "scale and a bank offset. The corrected forces go through the exact equations of motion, so the model always "
        "outputs a physical trajectory (position, altitude, speed, g) that the planner can score [S1 \u00a73.4].",
        "**The JEPA models by name.** **v1**: small (about 33k parameters; convolutional encoder, GRU predictor; "
        "35 s of memory) [S1]. **v2**: large (about 2.45M parameters per model; transformers; measured drag and lift "
        "as inputs; 120 s of memory), trained as a 5-model ensemble [S2]. `v2single`: one member of v2 flown alone; "
        "v3 showed the ensemble adds nothing, so v5\u2019s JEPA arm is `v2single`. `R0`: v2\u2019s recipe retrained "
        "as one model in v4, the reference for v4\u2019s ablations and v5\u2019s E3 [S4].",
        "**The non-JEPA models** (v5 E3: same size, data, inputs and planner as `R0`) [S5 \u00a74.3]. `r0_nojepa` is "
        "`R0`\u2019s exact network trained only to predict the trajectory (no latent prediction, no SIGReg). "
        "`gru_direct` and `mlp_direct` are black-box networks (a GRU, an MLP) that predict the next 5 s of the state "
        "directly, with no physics prober. `gru_pi` is that GRU feeding v2\u2019s physics prober.",
        "**Training data:** 6,000 simulated flights over a wide envelope (100\u2013140 km up, 6.8\u20138.6 km/s, any "
        "heading, density and lift \u00d70.7\u20131.3), shared by every learned model from v3 on [S2; S3 \u00a72.1].",
    ]:
        s.append(B(t))
    s.append(P("2.2 The planner: MPPI", "h2"))
    s.append(P(
        "MPPI (Model Predictive Path Integral control; Williams et al. 2017) does this every 5 s. (1) Draw 256 random, "
        "smooth bank plans around the previous plan. (2) Fly each one through the model toward the drogue altitude. "
        "(3) Score each one: the predicted miss, plus penalties for g above the limit, for bank changes and for "
        "diving too steeply, and a huge penalty for never reaching the drogue. (4) Average the plans, giving "
        "low-cost plans exponentially more weight. (5) Fly the first 5 s, then repeat [S1 \u00a73.6; S3 \u00a74.2]. "
        "MPPI does not care which model it uses. With the learned model it is v1, v2 or `R0`. With a physics model it "
        "is `mppi_nominal` (nominal physics), `mppi_truth` (the flight\u2019s true physics: a \u201cperfect "
        "model\u201d ceiling) or `mppi_prior` (v2\u2019s crude physics without its learned corrections) [S4 \u00a74.1], "
        "or `mppi_filtered`: nominal physics corrected at every decision by FNPEG\u2019s drag and lift estimates. "
        "That is explicit online estimation, the direct rival to learning from history [S5 \u00a74.2]."))
    s.append(P("2.3 Classical guidance laws (no learning)", "h2"))
    for t in [
        "`classical`: the project\u2019s own predictor-corrector. It tries a handful of constant bank angles in a "
        "nominal physics model and picks the best. It never estimates the true air, and its own code says it is not "
        "a full reproduction of Lu\u2019s method [S10].",
        "`fnpeg` = **FNPEG**, Fully Numerical Predictor-corrector Entry Guidance (Lu 2014). The bank magnitude is a "
        "straight line in energy. Every second, Newton steps adjust its starting value until the predicted range "
        "error is zero. A heading deadband decides when to reverse the bank, predictive load relief holds the g "
        "limit, and fading-memory filters measure how far the real drag and lift are from the model (Brunner and Lu "
        "2008). It is the strongest baseline. (\u201cpnfeg\u201d = FNPEG.)",
        "`predguid` = **PredGuid**, the Apollo-derived guidance developed for Orion (Bairstow 2006; Putnam et al. "
        "2010). It runs through phases (initial roll, \u2026, final phase), with a reference trajectory and gains "
        "designed before flight and a density estimator.",
        "**Variants:** `fnpeg_180` and `predguid_180` may roll past 90\u00b0 (lift down); `fnpeg_oracle` knows the "
        "true air; `fnpeg_norelief` has the load relief switched off (all v5, exploratory). v4\u2019s "
        "`classical_oracle` is `classical` told the true density and mass. In v5 both published laws were tuned on "
        "DEV48 only (36 configurations each) and checked against their papers first [S5 \u00a74.0, \u00a74.5].",
    ]:
        s.append(B(t))
    s.append(P("2.4 Reinforcement learning (RL): a policy that maps state to bank, learned by trial and error", "h2"))
    for t in [
        "**Legacy (June 2026):** PPO from scratch (Schulman et al. 2017), cloning a classical controller, and "
        "clone-then-PPO. All failed, which is why the project switched to a learned model plus a planner [S1 \u00a71; "
        "S5 \u00a71.1].",
        "**RL notebook 1 (v5):** `dagger_fnpeg` (imitate FNPEG with DAgger; Ross et al. 2011) and `bcppo_fnpeg` "
        "(clone FNPEG, then PPO) failed their competence gates and were dropped.",
        "**RL notebook 2 (v5)** [S7]: `resid_fnpeg` is residual RL (Johannink et al. 2019; Silver et al. 2018): FNPEG "
        "flies, and RL may only nudge its bank magnitude by a bounded amount, so at the start it is exactly FNPEG. "
        "`liu_track` makes RL track a reference velocity profile built as in Liu et al. (2026), with the reversal "
        "sign taken from FNPEG\u2019s deadband (\u201clui\u201d = Liu). `ppo_hist` is PPO from scratch that sees its "
        "last 24 decisions.",
    ]:
        s.append(B(t))

    cw = [0.16 * w, 0.14 * w, 0.13 * w, 0.17 * w, 0.21 * w, 0.19 * w]
    head = [C(t, "head") for t in ("Planner \u2193  /  model \u2192", "Nominal physics", "True physics (oracle)",
                                   "Physics + online estimates", "Learned model: JEPA", "Learned model: not JEPA")]
    rows = [head,
            [C("Constant-bank search (ours)", "cellb"), C("`classical`"), C("`classical_oracle` (v4)"), C(""), C(""),
             C("")],
            [C("Lu\u2019s numerical predictor-corrector", "cellb"), C(""), C("`fnpeg_oracle` (v5)"),
             C("`fnpeg`, `fnpeg_180`, `fnpeg_norelief` (v5)"), C(""), C("")],
            [C("Apollo-style phases (PredGuid)", "cellb"), C(""), C(""), C("`predguid`, `predguid_180` (v5)"), C(""),
             C("")],
            [C("MPPI: 256 plans every 5 s", "cellb"), C("`mppi_nominal`; `mppi_prior` (crude; v4)"),
             C("`mppi_truth` (v4, v5)"), C("`mppi_filtered` (v5)"),
             C("v1, v2 (5-model ensemble), `v2single`, `R0`; v4\u2019s 13 one-change variants (A*, B*)"),
             C("Predictive (v1); `r0_nojepa`, `gru_direct`, `mlp_direct`, `gru_pi` (v5 E3)")],
            [C("No planner: a learned policy (RL)", "cellb"),
             C("legacy PPO and cloning (June 2026); `dagger_fnpeg`, `bcppo_fnpeg`, `ppo_hist`, `liu_track` (all "
               "stopped at their gates); `resid_fnpeg` rides on FNPEG and corrects its bank"), "", "", "", ""]]
    s.append(KeepTogether([table(rows, cw, extra=[("SPAN", (1, 5), (-1, 5))]), P(
        "**Table 1. Every arm, by planner and model.** Load settings appear as suffixes: `@4.5g` (the soft limit, the "
        "default from v3), `@8g` (v1\u2013v2\u2019s original), `@matched` (each condition\u2019s limit set to "
        "`classical`\u2019s own peak g; v4) and `@fnpeg_matched` (set to FNPEG\u2019s; v5).", "caption")]))

    # ---- 3. suites
    s.append(CondPageBreak(0.9 * inch))
    s.append(P("3. The test suites (the \u201cexams\u201d)", "h1t"))
    cw = [0.095 * w, 0.585 * w, 0.075 * w, 0.245 * w]
    rows = [[C(t, "head") for t in ("Suite", "What it is", "Size", "What it is for")],
            [C("Bridge 16", "cellb"),
             C("The first 16 cases of a frozen 1,000-case set with small dispersions in one corridor. v1 flew them in "
               "nominal and thin air; v2 in the four A256 atmospheres."), C("32 / 64"),
             C("The first quiz (v1, v2); kept inside A256 as a bridge.")],
            [C("A256", "cellb"),
             C("64 entry cases (the 16 above plus 48 spread widely by a Sobol design, each built backward from the "
               "fixed target at 15\u00b0N 15\u00b0E so it can be reached in every atmosphere) \u00d7 4 atmospheres: "
               "nominal; thin (density and L/D \u00d70.88); dense (\u00d71.12); far off (density \u00d70.78, L/D "
               "\u00d70.80). The errors stay constant for the whole flight."), C("256"),
             C("**The main exam** (v3\u2013v5). Every arm flies it, so all results pair.")],
            [C("DEV48", "cellb"), C("12 different cases \u00d7 the same 4 atmospheres."), C("48"),
             C("The practice exam: every baseline is tuned here and only here; never reported as a result.")],
            [C("ORB-1", "cellb"),
             C("An Orion-class return from low Earth orbit: Lu\u2019s entry state (121.9 km, 7,623.5 m/s), flight-path "
               "angle \u22121.40\u00b0, and Bairstow\u2019s Monte Carlo errors (entry angle and heading \u00b10.10\u00b0, "
               "speed \u00b115 m/s, mass \u00b15%, density \u00b130%, drag and lift \u00b15%, all 3\u03c3). Three targets "
               "at 25, 50 and 75% of the reachable range (target 0, the shortest, is about 2,550 km [S8]). 3,000 "
               "cases in 3 blocks of 1,000; block 1 is flown, blocks 2\u20133 are switched off (Tier 2)."),
             C("1,000"),
             C("**The realistic exam** (v5): NASA\u2019s EM-1 rule, land within 10 km in 99.865% of cases with 90% "
               "confidence, about 1 miss in 3,000 allowed (McNamara and Braun 2014); crew g-duration limits "
               "(NASA-STD-3000).")],
            [C("DS1", "cellb"),
             C("A256\u2019s 64 cases \u00d7 4 density profiles whose error <i>changes with altitude</i>: dense above "
               "70 km and thin below 40 km, the reverse, and two random \u201cGRAM-like\u201d profiles (one also with "
               "L/D \u00d70.92)."), C("256"),
             C("**The changing-air exam**: every estimator (FNPEG\u2019s filters, `mppi_filtered`, the learned "
               "model\u2019s training) assumes a constant error.")],
            [C("AS1", "cellb"),
             C("A256\u2019s 64 cases in nominal air \u00d7 2 true vehicles that use the <i>published</i> Orion "
               "aerodynamics (Bibb et al. 2011). Below about 6 km/s these give less lift than the simulator\u2019s "
               "capsule (L/D \u00d70.93 at Mach 25, falling to \u00d70.70 at Mach 8); one vehicle also uses the "
               "published drag. No controller is told. 60 of 64 targets stay reachable."), C("128"),
             C("**The wrong-vehicle exam**: what happens when the model of the vehicle itself is wrong.")],
            [C("HELD256", "cellb"), C("The first 256 cases of that frozen 1,000-case set."), C("256"),
             C("Only to re-check the June 2026 RL policies on their own test set.")],
            [C("Artemis I", "cellb"),
             C("Not a suite: the bank angles Orion actually flew on Artemis I (Rea et al. 2024), replayed open loop in "
               "our simulator [S9]."), C("1"), C("Is the simulator realistic?")]]
    s.append(table(rows, cw))
    s.append(P(
        "**Table 2. The test suites** [S1; S3 \u00a71; S5 \u00a73]. Size is the number of conditions one arm flies; a "
        "learned arm flies each condition once per seed (on A256, 5 \u00d7 256 = 1,280 flights).", "caption"))

    # ---- 4. the studies
    s.append(P("4. The five studies, v1 to v5", "h1"))
    s.append(P("v1: does a JEPA world model fly at all? (October 2026) [S1]", "h2"))
    s.append(P(
        "**Built:** the small JEPA model, its prober and MPPI, trained on 320 simulated flights. It was compared with "
        "`classical` and with \u201cPredictive\u201d, a model with the same encoders trained only to predict the next "
        "step (the SkyJEPA paper\u2019s baseline), on the 16 bridge cases in nominal and thin air, with one seed; "
        "success meant within 25 km. **Found:** in nominal air the JEPA arm landed "
        "{{v1.printed.nominal.jepa.success|pct}} (median miss {{v1.printed.nominal.jepa.miss_med_km|km}}), "
        "`classical` {{v1.printed.nominal.classical.success|pct}} ({{v1.printed.nominal.classical.miss_med_km|km}}) "
        "and Predictive {{v1.printed.nominal.pred.success|pct}} ({{v1.printed.nominal.pred.miss_med_km|km}}). In thin "
        "air: JEPA {{v1.printed.mismatch.jepa.success|pct}}, `classical` {{v1.printed.mismatch.classical.success|pct}}, "
        "Predictive {{v1.printed.mismatch.pred.success|pct}}. But the JEPA arm pulled "
        "{{v1.printed.nominal.jepa.peak_g_mean|g}} on average against {{v1.printed.nominal.classical.peak_g_mean|g}}: "
        "it was buying accuracy with load. **Led to:** v2, and the rule that later comparisons must match load."))
    s.append(P("v2: fix v1\u2019s weaknesses [S2]", "h2"))
    s.append(P(
        "**Built:** the large transformer model; measured drag and lift as inputs, so the model can \u201csee\u201d "
        "the true air; 120 s of memory; training horizons up to 96 steps (8 minutes); a 5-model ensemble with a "
        "disagreement penalty; the 6,000-flight training set. It flew the 16 cases in four atmospheres. **Found:** "
        "success {{v2.closed_loop_summary.nominal.v2.success|pct}} in nominal air and "
        "{{v2.closed_loop_summary.out_of_range.v2.success|pct}} in the far-off air, against `classical`\u2019s "
        "{{v2.closed_loop_summary.nominal.classical.success|pct}} and "
        "{{v2.closed_loop_summary.out_of_range.classical.success|pct}}. Its open-loop predictions beat v1 retrained on "
        "the same data (v2-2 {{v2.v2-2|verdict}}) and the classical controller\u2019s physics model (v2-3 "
        "{{v2.v2-3|verdict}}). But load was still unfair ({{v2.closed_loop_summary.nominal.v2.peak_g_mean|g}} against "
        "{{v2.closed_loop_summary.nominal.classical.peak_g_mean|g}}), the test was still 16 cases and one seed, and "
        "\u201crobust in closed loop\u201d was {{v2.v2-5|verdict}} (v2-5). **Led to:** a proper study."))
    s.append(P("v3: is it reliably better? (the first full study) [S3]", "h2"))
    s.append(P(
        "**Built:** A256; 5 training seeds per model; v1 retrained with a fair budget on the same data; every learned "
        "arm held to 4.5 g; success@5km; criteria C1\u2013C7 fixed before any flight. **Found (Table 3):** v2 beat v1 "
        "by {{v3.C1|ppci}} (C1 {{v3.C1|verdict}}) and `classical` by {{v3.C2|ppci}} (C2 {{v3.C2|verdict}}). It reached "
        "\u2265 90% within 5 km, was no worse on heating and was stable across seeds (C4 {{v3.C4|verdict}}, C5 "
        "{{v3.C5|verdict}}, C6 {{v3.C6|verdict}}). Two criteria failed: the comparison was not load-matched, because "
        "v2 still pulled more g than `classical` (C3 {{v3.C3|verdict}}), and the 5-model ensemble added nothing over "
        "one member ({{v3.C7|ppci}}; C7 {{v3.C7|verdict}}). **Led to:** from here on the JEPA arm is a single model "
        "(`v2single`, later `R0`), and v4 asks <i>why</i> it wins."))
    atm = (("nominal", "nominal"), ("thin", "mismatch"), ("dense", "mismatch_high"), ("far off", "out_of_range"))
    cw3 = [0.13 * w] + [0.0975 * w] * 4
    rows = [[C("v3, success@5km", "head")] + [C(a, "head") for a, _ in atm]]
    for arm, lab in (("classical", "`classical`"), ("v1", "v1"), ("v2", "v2 (ensemble)")):
        rows.append([C(lab, "cellb")] + [C(REG.cell(f"v3.T01.{arm}.{k}.success5", "pct"), "num") for _, k in atm])
    t3 = table(rows, cw3)
    st3 = sorted({str(REG.row(f"v3.T01.{arm}.{k}.success5")["status"]) for arm in ("classical", "v1", "v2")
                  for _, k in atm})
    note3 = P(f"**Table 3. v3\u2019s main result** (learned arms: mean over 5 seeds; {', '.join(st3)}). Cell IDs: "
              f"{mono('v3.T01.&lt;arm&gt;.&lt;atmosphere&gt;.success5')}, with the atmospheres named "
              f"{mono('nominal')}, {mono('mismatch')} (thin), {mono('mismatch_high')} (dense) and "
              f"{mono('out_of_range')} (far off). `classical` collapses whenever the air is not what it assumes; v2 "
              "stays above 90% in every atmosphere.", "caption")
    side = Table([[t3, note3]], colWidths=[sum(cw3) + 6, w - sum(cw3) - 6])
    side.setStyle(TableStyle([("VALIGN", (0, 0), (-1, -1), "TOP"), ("LEFTPADDING", (0, 0), (-1, -1), 0),
                              ("RIGHTPADDING", (0, 0), (0, 0), 6), ("RIGHTPADDING", (1, 0), (1, 0), 0),
                              ("TOPPADDING", (0, 0), (-1, -1), 0)]))
    s.append(side)
    s.append(Spacer(1, 3))
    s.append(P("v4: why is v2 better? [S4]", "h2"))
    s.append(P(
        "**Built** (no new methods) [S4 \u00a74]: (E1) a planner-by-model grid: MPPI given the nominal model, the true "
        "model or v2\u2019s crude physics alone, and `classical` told the true density and mass; (E2) v2 at lower g "
        "limits (4.0 and 3.5 g) and at each condition\u2019s classical peak g; (E3) `R0` plus 13 variants that each "
        "change one thing (A1\u2013A8, with A1b, A7a, A7b, take one v2 change out of `R0`; B1\u2013B3 add one to v1); "
        "(E4) why case 10 fails. About 27,700 flights and 70 trainings."))
    for t in [
        "**The model is the advantage, not the planner.** MPPI with the nominal model is a little worse than "
        "`classical` ({{v4.P1|ppci}}; P1, an estimate). Swapping in the learned model adds {{v4.P2|ppci}} (P2 "
        "{{v4.P2|verdict}}); its learned corrections add {{v4.P5|ppci}} over its own crude physics (P5 "
        "{{v4.P5|verdict}}); and v2 comes within \u00b15 pp of a perfect model in every atmosphere (P3 "
        "{{v4.P3|verdict}}). `classical` told the true density and mass does not improve ({{v4.P4|ppci}}; P4 "
        "{{v4.P4|verdict}}), but that is only a lower bound, because its predictor keeps the nominal L/D.",
        "**It still wins at equal load.** At each condition\u2019s classical peak g, v2 lands "
        "{{v4.T07.v2_ensemble_@matched.v2.matched.success5|pct}} at "
        "{{v4.T07.v2_ensemble_@matched.v2.matched.peak_g_mean|g}} against `classical`\u2019s "
        "{{v4.T07.classical.classical.own.success5|pct}} at {{v4.T07.classical.classical.own.peak_g_mean|g}} (L2 "
        "{{v4.L2|ppci}}, {{v4.L2|verdict}}).",
        "**What made v2 good** (paired log miss against `R0`; above 0 means larger misses without that change): long "
        "training horizons (A4 {{v4.A4_train_T24|logci}}: misses {{v4.A4_train_T24|ratio}}) and size (at v1\u2019s "
        "size, A7b {{v4.A7b_size_33k|logci}}, {{v4.A7b_size_33k|ratio}}; at 250k parameters, A7a "
        "{{v4.A7a_size_250k|logci}}); a smaller latent hurt a little (A6 {{v4.A6_latent_32|logci}}). Removing the "
        "measured drag and lift inputs pointed the same way but did not pass (A1b {{v4.A1b_no_measured_aero|logci}}, "
        "{{v4.A1b_no_measured_aero|verdict}}). Five changes showed no clear effect: memory length (A2 "
        "{{v4.A2_memory_35s|log}}), v1\u2019s inputs (A1 {{v4.A1_inputs_v1|log}}), a prober blind to h and V (A3 "
        "{{v4.A3_blind_prober|log}}), v1\u2019s SIGReg (A5 {{v4.A5_sigreg_pooled|log}}) and v1\u2019s action input "
        "(A8 {{v4.A8_actions_v1|log}}), none met. No single v2 change made v1 good (B1 "
        "{{v4.B1_v1_plus_inputs|verdict}}, B2 {{v4.B2_v1_plus_state_prober|verdict}}, B3 "
        "{{v4.B3_v1_plus_memory_120s|verdict}}).",
        "**Better prediction, better flying:** across 15 models, open-loop error ranks closed-loop misses with "
        "Spearman \u03c1 = {{v4.M|rhoci}} (M, an estimate). Retraining reproduced v3 (`R0` matches `v2single`: "
        "{{v4.R0-check|verdict}}).",
    ]:
        s.append(B(t))

    s.append(P("v5: strong baselines and a standard benchmark (running; every flight number provisional) "
               "[S5\u2013S7]", "h2"))
    s.append(P(
        "**Why:** a review found the method strong but the benchmarking weak: the classical baseline was our own and "
        "never estimated the air; no published law and no learned model without JEPA had been compared; the RL "
        "baselines were strawmen; and the test cases were our own [S5 \u00a71.1]. v5 is benchmarking only (v2 is not "
        "changed). It adds FNPEG, PredGuid and `mppi_filtered` (E1, E2), non-JEPA models under the same MPPI (E3), "
        "proper RL (E4), and the ORB-1, DS1 and AS1 suites. Its questions: **RQ1** does v2 beat the published laws, "
        "and does learning beat explicit estimation? **RQ2** is the JEPA objective needed? **RQ3** how close does RL "
        "get? **RQ4** who meets an Orion-style requirement on ORB-1? **RQ5** what does a decision cost? First, the "
        "published laws were checked against their papers (gates V1\u2013V4) and found competent (G6 "
        "{{v5.G6|verdict}})."))

    arms5 = (("classical", "`classical`"), ("fnpeg", "`fnpeg` (FNPEG)"), ("predguid", "`predguid` (PredGuid)"),
             ("mppi_filtered", "`mppi_filtered`"), ("v2single", "`v2single` (JEPA)"), ("R0", "`R0` (JEPA)"),
             ("r0_nojepa", "`r0_nojepa`"), ("gru_direct", "`gru_direct`"))
    orb = {"classical", "fnpeg", "predguid", "mppi_filtered", "v2single"}
    cw5 = [0.2 * w, 0.13 * w, 0.14 * w, 0.17 * w, 0.17 * w, 0.19 * w]
    rows = [[C(t, "head") for t in ("v5 arm", "A256 success", "A256 median miss", "DS1 success", "AS1 success",
                                    "ORB-1 success (block 1)")]]
    first = len(REG.table_ids)
    for arm, lab in arms5:
        rows.append([C(lab, "cellb"), C(REG.cell(f"v5.T13b.{arm}.A256_success5", "pct"), "num"),
                     C(REG.cell(f"v5.T13b.{arm}.A256_median_miss_km", "km"), "num"),
                     C(REG.cell(f"v5.T13b.{arm}.DS1_success5", "pct"), "num"),
                     C(REG.cell(f"v5.T14b.{arm}.AS1_success5", "pct"), "num"),
                     C(REG.cell(f"v5.T08.ORB1.{arm}.all.success_5km", "pct") if arm in orb else "\u2014", "num")])
    st5 = sorted({str(REG.row(i)["status"]) for i in REG.table_ids[first:]})
    s.append(KeepTogether([table(rows, cw5), P(
        f"**Table 4. v5 success@5km by suite** (all {' and '.join(st5)}). Cell IDs: "
        f"{mono('v5.T13b.&lt;arm&gt;.A256_success5')}, {mono('.A256_median_miss_km')}, {mono('.DS1_success5')}; "
        f"{mono('v5.T14b.&lt;arm&gt;.AS1_success5')}; {mono('v5.T08.ORB1.&lt;arm&gt;.all.success_5km')}. `R0`, "
        "`r0_nojepa` and `gru_direct` have not flown ORB-1.", "caption")]))
    for t in [
        "**RQ1, the main exam (A256).** Does v2 beat FNPEG? No, it ties: {{v5.G1|ppci}} (G1 {{v5.G1|verdict}}), and "
        "also at FNPEG\u2019s own load ({{v5.G4|ppci}}; G4 {{v5.G4|verdict}}); FNPEG\u2019s misses are smaller (Table "
        "4). v2 does beat PredGuid, by {{v5.G2|ppci}} (G2 {{v5.G2|verdict}}). Learning against explicit estimation "
        "under the same planner is a near-tie ({{v5.G5|ppci}}; G5 {{v5.G5|verdict}}).",
        "**AS1, the wrong vehicle.** Both published laws collapse (Table 4). The learned model holds up much better: "
        "v2 beats FNPEG by {{v5.A1|ppci}} (A1 {{v5.A1|verdict}}) and PredGuid by {{v5.A2|ppci}} (A2 "
        "{{v5.A2|verdict}}). But `mppi_filtered` lands more often still: v2 against it is {{v5.A3|ppci}}, an estimate "
        "whose interval includes 0.",
        "**DS1, the changing air.** Every arm except `classical` stays above 96% (Table 4); v2 against FNPEG is "
        "{{v5.D1|ppci}} (D1 {{v5.D1|verdict}}).",
        "**ORB-1, the Orion scenario.** No arm meets the EM-1 requirement (Q1: a 90% lower bound on the chance of "
        "missing by \u2264 10 km of at least 0.99865). The bounds are FNPEG {{v5.Q1-fnpeg|n3}}, `classical` "
        "{{v5.Q1-classical|n3}}, PredGuid {{v5.Q1-predguid|n3}}, `v2single` {{v5.Q1-v2single|n3}} and "
        "`mppi_filtered` {{v5.Q1-mppi_filtered|n3}}. v2 loses to FNPEG by {{v5.Q3a|ppci}} and to PredGuid by "
        "{{v5.Q3b|ppci}} (Q3a {{v5.Q3a|verdict}}, Q3b {{v5.Q3b|verdict}}). Almost all of the gap is target 0, the "
        "shortest ({{v5.T08b.Q3a.target_0|ppci}}; targets 1 and 2: {{v5.T08b.Q3a.target_1|pp}} and "
        "{{v5.T08b.Q3a.target_2|pp}}). FNPEG\u2019s target-0 landings exceed the load limit: counting a success only "
        "if peak g also stays \u2264 4.6 g, v2 against FNPEG is {{v5.T08b.Q3a.load_ok|ppci}}. A diagnostic, drafted "
        "but not run, asks why both MPPI arms miss target 0; their misses there are almost all sideways (crossrange), "
        "not in range [S8].",
        "**RQ2, is JEPA needed (E3)?** `R0`\u2019s own network trained without the JEPA losses (`r0_nojepa`) misses "
        "more on A256 ({{v5.J-r0_nojepa|logci}}, misses {{v5.J-r0_nojepa|ratio}}; J-each {{v5.J-r0_nojepa|verdict}}), "
        "and by the preregistered rule that settles \u201cthe JEPA objective is needed\u201d "
        "({{v5.T15.jepa_needed|verdict}}) [S6]. But a plain black-box GRU (`gru_direct`) does about as well as `R0` "
        "on A256 ({{v5.J-gru_direct|logci}}; {{v5.J-gru_direct|verdict}}). On AS1 both non-JEPA models land "
        "<i>more</i> often than `R0` (`R0` minus arm: {{v5.T16.AS1.r0_nojepa.success5|ppci}} and "
        "{{v5.T16.AS1.gru_direct.success5|ppci}}); on DS1 `gru_direct` misses more ({{v5.T16.DS1.gru_direct.log_miss|logci}}, "
        "`R0` minus arm). These AS1/DS1 rows are exploratory. `mlp_direct` diverged at its chosen learning rate on "
        "every seed and is being retrained at the fallback rate (seed 0 {{v5.T10b.mlp_direct.seed0.state|text}}, seed "
        "1 {{v5.T10b.mlp_direct.seed1.state|text}}); `gru_pi` is still training "
        "({{v5.T10b.gru_pi.seed0.state|text}}). So the last rule, \u201ceven the physics prober is not needed\u201d "
        "(`mlp_direct`, `gru_direct` and `gru_pi` all as good as `R0`), is {{v5.T15.decoder_not_needed|verdict}}. "
        "\u201cA learned model is needed\u201d is {{v5.T15.learned_needed|verdict}}, because v2 beats FNPEG on AS1.",
        "**RQ3, RL.** `resid_fnpeg` passed its pilot gate ({{rl5.gate.RP.resid_fnpeg.success_5km_fixed|n3}} against "
        "FNPEG\u2019s {{rl5.gate.RP.resid_fnpeg.fnpeg_success_5km_fixed|n3}} in the fast training simulator); its "
        "test-suite comparison with FNPEG is still \u201c{{rl5.R-resid_fnpeg|text}}\u201d. `liu_track` "
        "({{rl5.gate.RP.liu_track.success_5km_fixed|n3}} against a bar of {{rl5.gate.RP.liu_track.bar|n3}}) and "
        "`ppo_hist` ({{rl5.gate.RP.ppo_hist.success_5km_fixed|n3}}) failed their pilot gates, as DAgger and "
        "clone-then-PPO failed theirs ({{rl5.gate.RV1_RV2.dagger_fnpeg|text}}, "
        "{{rl5.gate.RV1_RV2.bcppo_fnpeg|text}}). The best June 2026 policy lands "
        "{{v5.T01.A256.rl_legacy_bc_orion_entry_v1.all.success_5km|pct}} of A256.",
        "**RQ5, cost.** Median planning time per decision: FNPEG {{v5.T01.A256.fnpeg.all.plan_ms_median|ms}}, "
        "PredGuid {{v5.T01.A256.predguid.all.plan_ms_median|ms}}, `mppi_filtered` "
        "{{v5.T01.A256.mppi_filtered.all.plan_ms_median|ms}} (A256), `v2single` "
        "{{v5.T01.ORB1.v2single.all.plan_ms_median|ms}} (ORB-1).",
        "**Artemis I check** [S9] (from the check note, not in the ledger). Replayed in our simulator, the last leg "
        "of Artemis I ends about 6 km short in downrange and 16 s late, but about 48 km from the real drogue point, "
        "mostly sideways; its peak load comes out about 8.5% low. With the published L/D most of the first "
        "pulse\u2019s altitude error disappears. A full replay of the skip entry is too chaotic to be a test.",
    ]:
        s.append(B(t))

    # ---- 5. how to read
    s.append(P("5. How to read the numbers", "h1"))
    for t in [
        "**pp** = percentage points: 90% against 85% is +5 pp. **Log miss** = ln(miss in km). A paired log-miss "
        "difference of +0.10 means the first arm\u2019s misses are e<super>0.10</super> \u2248 1.11 times the "
        "second\u2019s on the same conditions (shown as \u00d71.11). It is used where success@5km cannot separate arms "
        "that nearly always land.",
        "**[a, b]** is a 95% interval from a bootstrap (Efron 1979) that resamples training seeds, then cases; if it "
        "excludes 0, the difference is unlikely to be luck. Every criterion and estimate (v2-*, C1\u2013C7, "
        "P1\u2013P6, L1\u2013L3, M, G1\u2013G6, J-*, Q1\u2013Q3, D1\u2013D4, A1\u2013A4) was written down before its "
        "flights. \u201cMet\u201d needs the interval to exclude 0, a Holm-corrected p below 0.05 (Holm 1979) and, "
        "where there are seeds, the effect in at least 4 of 5; v2 said \u201csupported\u201d and "
        "\u201ccontradicted\u201d. \u201cEquivalent\u201d uses two one-sided tests (Schuirmann 1987); ORB-1\u2019s "
        "requirement uses a Clopper\u2013Pearson bound (Clopper and Pearson 1934). \u201cEstimate\u201d rows have no "
        "pass or fail.",
    ]:
        s.append(B(t))

    # ---- 6. names
    s.append(P("6. Names that mean two things (a common source of confusion)", "h1"))
    for t in [
        "**A1\u2013A8** are v4\u2019s model variants (A3 = a prober blind to h and V); **A1\u2013A4** are v5\u2019s "
        "AS1 comparisons (A3 = v2 against `mppi_filtered`). **D1** is a DS1 criterion and also decision D1 (compute "
        "tiers) in the v5 plan.",
        "**E1\u2013E4** differ by study: in v4, E1 is planner versus model and E3 the ablations; in v5, E1 is the "
        "published laws, E2 `mppi_filtered` and load, E3 the non-JEPA models, E4 RL. **Q1\u2013Q3** are ORB-1 "
        "criteria; **Q-A, Q-B, Q-C** are the three simpler alternatives of the \u201cIs JEPA needed?\u201d notebook "
        "(a published law; MPPI with estimation; a learned model without JEPA) [S6].",
        "**v2** is the 5-model ensemble, `v2single` one of its members, `R0` v2\u2019s recipe retrained as one model; "
        "criteria that say \u201cv2\u201d in v5 use `v2single`. **Predictive** (v1\u2019s one-step model) is not "
        "**PredGuid** (the Apollo-derived law), and `classical` (ours) is not **FNPEG** (Lu\u2019s), though both are "
        "predictor-correctors.",
        "In tables, `mismatch` = thin (\u00d70.88), `mismatch_high` = dense (\u00d71.12), `out_of_range` = far off. "
        "Table numbers restart in each study (v4\u2019s T07 is not v5\u2019s T07). Read the sign: J-each is arm minus "
        "`R0`, but T16 (the AS1/DS1 estimates) is `R0` minus arm.",
    ]:
        s.append(B(t))

    # ---- end matter
    s.append(P("References", "h1"))
    s.append(two_columns(REFERENCES, "ref", w))
    s.append(P("Study sources", "h2"))
    s.append(two_columns(STUDY_SOURCES, "ref", w))
    s.extend(number_sources(w, commit))
    return s


def number_sources(w: float, commit: str) -> List:
    items = sorted(REG.keys.items(), key=lambda kv: kv[1])
    ncol = 3
    per = math.ceil(len(items) / ncol)
    letter_of = {"final": "f", "official": "o", "provisional": "p", "pending": "\u2013"}
    cells: List[List] = []
    for i in range(per):
        row: List = []
        for c in range(ncol):
            j = c * per + i
            if j < len(items):
                rid, k = items[j]
                stt = str(REG.row(rid)["status"])
                col = STATUS_COLOR.get(stt, "#333333")
                row += [Paragraph(f'<font color="{col}"><b>{k}</b></font>', ST["src"]),
                        Paragraph(f'<font name="{MONO}" size="5.15">{html.escape(rid)}</font>', ST["src"]),
                        Paragraph(f'<font color="{col}">{letter_of.get(stt, "?")}</font>', ST["src"])]
                TEXTS.append(rid)
            else:
                row += ["", "", ""]
        cells.append(row)
    gw = w / ncol
    t = Table(cells, colWidths=[9.5, gw - 16.5, 7] * ncol)
    t.setStyle(TableStyle([("VALIGN", (0, 0), (-1, -1), "TOP"), ("LEFTPADDING", (0, 0), (-1, -1), 1),
                           ("RIGHTPADDING", (0, 0), (-1, -1), 1), ("TOPPADDING", (0, 0), (-1, -1), 0.2),
                           ("BOTTOMPADDING", (0, 0), (-1, -1), 0.2)]))
    head = P(f"Key, ledger ID and status (o official, p provisional, \u2013 pending). Look any ID up with "
             f"{mono('python -m paper.query &lt;ID&gt;')} on branch {mono('claude/source-of-truth-50f2e9')} (snapshot "
             f"commit {mono(commit)}): it prints the Drive file, row filter, computation and code commit. A value "
             "shown as \u00d7n is e<super>value</super> of the same ID.", "caption")
    return [CondPageBreak(0.9 * inch), P("Number sources", "h2t"), head, t]


# --------------------------------------------------------------------------------------------------------------------
# Page furniture, build and checks
# --------------------------------------------------------------------------------------------------------------------

class NumberedCanvas(rl_canvas.Canvas):
    footer_left = ""

    def __init__(self, *a, **kw):
        super().__init__(*a, **kw)
        self._pages: List[dict] = []

    def showPage(self):
        self._pages.append(dict(self.__dict__))
        self._startPage()

    def save(self):
        n = len(self._pages)
        for st in self._pages:
            self.__dict__.update(st)
            self.setFont(SANS, 6.8)
            self.setFillColor(MUTED)
            self.drawString(0.55 * inch, 0.33 * inch, self.footer_left)
            self.drawRightString(letter[0] - 0.55 * inch, 0.33 * inch, f"page {self._pageNumber} of {n}")
            super().showPage()
        super().save()


def git_commit_of(path: Path) -> str:
    try:
        out = subprocess.run(["git", "log", "-1", "--format=%h", "--", str(path)], cwd=str(PAPER), check=True,
                             capture_output=True, text=True).stdout.strip()
        return out or "uncommitted"
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def missing_glyphs() -> Dict[str, List[str]]:
    chars: Set[str] = set()
    for t in TEXTS:
        chars.update(html.unescape(re.sub(r"<[^>]+>", "", t)))
    chars -= {"\n", "\t"}
    miss = {}
    for n in (SANS, SANS + "-B", SANS + "-I", MONO):
        cmap = pdfmetrics.getFont(n).face.charToGlyph
        m = sorted(ch for ch in chars if ord(ch) not in cmap and (n != MONO or ch.isascii()))
        if m:
            miss[n] = m
    return miss


def main(argv=None) -> int:
    global REG, ST
    sys.stdout.reconfigure(encoding="utf-8")
    load_fonts()
    ST = styles()
    REG = Registry()
    snap = json.loads(SNAP.read_text(encoding="utf-8"))
    commit = git_commit_of(SNAP)
    margin_x, margin_top, margin_bottom = 0.55 * inch, 0.5 * inch, 0.55 * inch
    width = letter[0] - 2 * margin_x
    doc = BaseDocTemplate(str(OUT), pagesize=letter, leftMargin=margin_x, rightMargin=margin_x, topMargin=margin_top,
                          bottomMargin=margin_bottom, title="SpaceJEPA, explained simply",
                          subject="A plain-language guide to the SpaceJEPA study, v1 to v5",
                          author="SpaceJEPA ledger (paper/explainer.py)", creator="paper/explainer.py")
    frame = Frame(margin_x, margin_bottom, width, letter[1] - margin_top - margin_bottom, leftPadding=0,
                  rightPadding=0, topPadding=0, bottomPadding=0)
    doc.addPageTemplates([PageTemplate(id="page", frames=[frame])])
    story = build_story(width, snap, commit)
    NumberedCanvas.footer_left = (f"SpaceJEPA, explained simply \u00b7 numbers from the ledger snapshot of "
                                  f"{snap['snapshot_utc']} (commit {commit}) \u00b7 regenerate: python -m "
                                  "paper.explainer")
    doc.build(story, canvasmaker=NumberedCanvas)
    from pypdf import PdfReader
    pages = len(PdfReader(str(OUT)).pages)
    miss = missing_glyphs()
    by_status: Dict[str, int] = {}
    for rid in list(REG.keys) + REG.table_ids:
        k = str(REG.row(rid)["status"])
        by_status[k] = by_status.get(k, 0) + 1
    print(f"[explainer] wrote {OUT.relative_to(PAPER.parent)}: {pages} pages; {len(REG.keys)} keyed numbers and "
          f"{len(REG.table_ids)} table cells from the registry "
          f"({', '.join(f'{k} {v}' for k, v in sorted(by_status.items()))}); snapshot {snap['snapshot_utc']}, "
          f"commit {commit}; missing glyphs: {miss or 'none'}")
    print("[explainer] units by format: " + "; ".join(f"{k}: {', '.join(sorted(v))}"
                                                      for k, v in sorted(REG.units.items())))
    ok = 3 <= pages <= 5 and not miss
    if not ok:
        print("[explainer] FAILED: needs 3 to 5 pages and no missing glyphs")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
