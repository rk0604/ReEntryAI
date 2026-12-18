"""
Build ReEntryAI_JEPA_v6_paper_figures.ipynb: the v6 study's paper figures (NeurIPS, ICML and ICWM sizes), drawn from
the tables the local analysis notebook (ReEntryAI_JEPA_v6_analysis_local.ipynb) wrote. Edit this builder, never the
.ipynb:

    python jepa/build_notebook_v6_figures.py          (from StochasticEntrySim/)

It reads CSVs only (default paper/v6_analysis/full/) and writes PDFs, PNGs and one LaTeX table to a local folder
(default paper/v6_figures/<venue>/). No Drive writes, no simulator, no GPU: it opens on a CPU runtime, and if it is ever
opened in Colab it releases that runtime itself (CLAUDE.md). The drawing code is jepa/figures_v6.py, which also runs
from the command line.
"""
import os
import sys

import nbformat as nbf

HERE = os.path.dirname(os.path.abspath(__file__))
SIM = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from build_notebooks_v3 import AUTO_DISCONNECT_CODE, DONE, DONE_MD  # noqa: E402

NAME = "ReEntryAI_JEPA_v6_paper_figures.ipynb"
_V3_LINE = "AUTO_DISCONNECT = IN_COLAB      # set to False to keep the runtime (e.g. to explore results by hand)"
assert _V3_LINE in AUTO_DISCONNECT_CODE, "build_notebooks_v3.AUTO_DISCONNECT_CODE changed: update this builder"
AUTO_DISCONNECT_LOCAL = AUTO_DISCONNECT_CODE.replace(
    _V3_LINE, "AUTO_DISCONNECT = AUTO_DISCONNECT   # set in the Settings cell (section 0)")
DONE_MD_LOCAL = DONE_MD.replace("Everything this notebook made is already on Drive.",
                                "Every figure this notebook made is already in FIG_DIR (nothing is written to Drive)."
                                ).replace("in the setup cell", "in the Settings cell")
assert DONE_MD_LOCAL != DONE_MD, "build_notebooks_v3.DONE_MD changed: update this builder"

INTRO = """
# ReEntryJEPA v6 · Paper figures (local, free)

Draws the v6 results as paper figures: Times-matched serif type at 7-8 pt, vector PDFs with TrueType fonts (conference
checkers reject Type 3), thin marks, 95% intervals, the arm colours of the ICWM draft. Every figure is drawn at the
venue's text width, so it goes into LaTeX at 100% scale:

```latex
\\includegraphics[width=\\linewidth]{fig_v6_horizon.pdf}
```

**Input:** the CSVs the local analysis notebook (`ReEntryAI_JEPA_v6_analysis_local.ipynb`) wrote, by default
`paper/v6_analysis/full/`. Run that notebook first; this one only reads its tables.
**Output:** `paper/v6_figures/<venue>/`: one PDF and one 300-dpi PNG per figure, and `tab_v6_headline.tex`.

Runs on the laptop in VS Code or Jupyter, started in `StochasticEntrySim/`. No GPU, no Drive writes. **Run all**; it
takes under a minute. The drawing code is `jepa/figures_v6.py` (also `python -m jepa.figures_v6 --venue icml`).

| Figure | What it shows |
|---|---|
| `fig_v6_objective` | Part A: no-JEPA, staged and staged − no-JEPA against R0 on A256, AS1 and DS1, with the gap closed |
| `fig_v6_horizon` | Part D: the edge per learned horizon L, the dilution-corrected test (ρ, σ, κ), each model's gain over physics |
| `fig_v6_glimit` | Part B: difference from R0 at 3.5, 4.5 and 8 g; landing rate; flights over the limit |
| `fig_v6_heating` | Part C1: paired heat-rate and heat-load differences under the true air |
| `fig_v6_openloop` | Mechanism: open-loop drift per lookahead, and open-loop error against closed-loop miss |
| `fig_v6_footprint` | Open-loop footprint error against time to go |
| `fig_v6_miss_cdf` | The miss distributions behind the means, A256 and AS1 |

**If opened in Colab, the notebook disconnects itself** when the last cell finishes or a cell fails (it needs no
runtime); `AUTO_DISCONNECT = False` in the Settings cell turns that off.
"""

SETTINGS = r"""
import os, sys
IN_COLAB = "google.colab" in sys.modules
AUTO_DISCONNECT = IN_COLAB      # only matters in Colab: release the runtime when done or when a cell fails
VENUE = "icwm"                  # "icwm" (6.5 in), "neurips" (5.5 in) or "icml" (6.75 in full width)
ALL_VENUES = True               # also write every figure at the other two venues' widths (section 9)
FORMATS = ("pdf", "png")        # PDF for LaTeX, PNG (300 dpi) for slides and previews
RESULTS_DIR = os.environ.get("JEPA_V6_ANALYSIS_OUT") or ""   # "": the repo's paper/v6_analysis/full/
FIG_DIR = os.environ.get("JEPA_V6_FIGURES_OUT") or ""        # "": the repo's paper/v6_figures/
"""

SETUP_HEAD = r"""
from pathlib import Path
if IN_COLAB and (RESULTS_DIR.startswith("/content/drive") or FIG_DIR.startswith("/content/drive")):
    from google.colab import drive
    drive.mount("/content/drive")

def find_repo(start=Path.cwd()):
    # The StochasticEntrySim folder: this notebook's folder or a parent holding it.
    for p in [start, *start.parents]:
        if (p / "jepa" / "figures_v6.py").exists():
            return p
        if (p / "StochasticEntrySim" / "jepa" / "figures_v6.py").exists():
            return p / "StochasticEntrySim"
    raise FileNotFoundError("open this notebook from the StochasticEntrySim folder")

REPO = find_repo()
os.chdir(REPO)
sys.path.insert(0, str(REPO))
RESULTS_DIR = Path(RESULTS_DIR or REPO / "paper" / "v6_analysis" / "full")
FIG_DIR = Path(FIG_DIR or REPO / "paper" / "v6_figures")
"""

SETUP_TAIL = r"""
import matplotlib.pyplot as plt
import pandas as pd
from IPython.display import display, Markdown, Image
from jepa import figures_v6 as FV

FV.style()
R = FV.Results(RESULTS_DIR)
OUT = FIG_DIR / VENUE
print(f"results {RESULTS_DIR}; figures {OUT}; venue {VENUE} ({FV.width(VENUE):g} in text width)")

def show_and_save(name, fig):
    paths = FV.save(fig, OUT, name, FORMATS)
    plt.show()
    plt.close(fig)
    print("saved:", ", ".join(str(p) for p in paths))
"""

PULL = r"""
inv = R.inventory()
display(inv)
missing = inv[~inv.found]
if len(missing):
    print("Missing tables (the figures that need them are skipped):", ", ".join(missing.file))
    print("Run ReEntryAI_JEPA_v6_analysis_local.ipynb first, or point RESULTS_DIR at its output folder.")
assert inv.found.any(), f"no analysis tables in {RESULTS_DIR}"

# The headline numbers the figures show, straight from the CSVs (95% CIs, clustered bootstrap).
def num(key, cmp, nd=3):
    r = R.row(key, cmp) if R.has(key) else None
    return "pending" if r is None else FV.fmt_ci(r["diff"], r["ci_lo"], r["ci_hi"], nd)

head = pd.DataFrame([
    ("A", "edge on A256: no-JEPA − R0 (log miss)", num("partA", "A256: r0_nojepa - R0 (the edge)")),
    ("A", "gap closed by staged, A256", num("partA", "A256: gap closed by r0_staged = (r0_nojepa - r0_staged) / (r0_nojepa - R0)", 2)),
    ("A", "gap closed by staged, AS1 landing", num("partA", "AS1 landing: gap closed by r0_staged = (r0_nojepa - r0_staged) / (r0_nojepa - R0)", 2)),
    ("B", "edge at 3.5 g", num("partB", "Δ(3.5 g): r0_nojepa - R0")),
    ("B", "edge at 8 g", num("partB", "Δ(8 g): r0_nojepa - R0")),
    ("D", "edge at L = 6 (30 s)", num("partD", "Δ(L=6): r0_nojepa - R0")),
    ("D", "edge at full horizon", num("partD", "Δ(L=full): r0_nojepa - R0")),
], columns=["part", "quantity", "estimate [95% CI]"])
display(head)
"""


def fig_cell(fn: str, name: str, extra: str = "") -> str:
    return (f'if all(R.has(k) for k in {FIG_NEEDS[fn]!r}):\n'
            f'    show_and_save("{name}", FV.{fn}(R, VENUE{extra}))\n'
            f'else:\n'
            f'    print("skipped: needs", {FIG_NEEDS[fn]!r})')


FIG_NEEDS = {
    "fig_objective": ["partA"],
    "fig_horizon": ["partD", "partD_kappa", "partD_gain"],
    "fig_glimit": ["partB", "partB_cons"],
    "fig_heating": ["partC1"],
    "fig_openloop": ["mech"],
    "fig_footprint": ["footprint"],
    "fig_miss_cdf": ["records"],
}

ALL = r"""
if ALL_VENUES:
    for v in FV.VENUES:
        t = FV.make_all(RESULTS_DIR, FIG_DIR, v, FORMATS)
        print(f"{v} ({FV.width(v):g} in):", ", ".join(t.figure[t.status == "saved"]),
              "| skipped:", ", ".join(t.figure[t.status != "saved"]) or "none")
    FV.style()
"""

TABLE = r"""
if R.has("partA") and R.has("partB") and R.has("partD") and R.has("partD_kappa") and R.has("partC1"):
    tex = FV.table_headline(R)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "tab_v6_headline.tex").write_text(tex + "\n", encoding="utf-8")
    print(tex)
    print("\nsaved:", OUT / "tab_v6_headline.tex", "(needs \\usepackage{booktabs})")

# Font check: every PDF should embed TrueType (Type0/CID or TrueType), never Type3.
try:
    fonts = {p.name: FV.check_fonts(p) for p in sorted(OUT.glob("*.pdf"))}
    display(pd.DataFrame([{"figure": k, "fonts": ", ".join(v), "Type 3": any("Type3" in f for f in v)}
                          for k, v in fonts.items()]))
except ImportError:
    print("PyMuPDF (fitz) not installed: font check skipped (pip install pymupdf)")
"""

CELLS = [
    ("md", INTRO),
    ("md", "## 0. Settings\n\nNothing needs editing. Pick `VENUE` for the paper you are writing; `ALL_VENUES` also writes "
           "the other two sizes. `AUTO_DISCONNECT = False` keeps a Colab runtime (it only matters in Colab)."),
    ("code", SETTINGS),
    ("md", "## 1. Setup\n\nFinds the repository, sets the paper style (`jepa/figures_v6.style`) and opens the results "
           "folder."),
    ("code", SETUP_HEAD + AUTO_DISCONNECT_LOCAL + SETUP_TAIL),
    ("md", "## 2. Pull the results\n\nWhich analysis tables are there, and the headline numbers the figures show."),
    ("code", PULL),
    ("md", "## 3. Figure: objective or recipe (part A)\n\nEach row is a paired difference with its 95% interval. If "
           "`staged − R0` sits with `no-JEPA − R0` (and `staged − no-JEPA` at 0), copying R0's two-stage recipe "
           "recovers none of R0's edge: the edge comes from the JEPA objective (with its stage-1 training). The box "
           "gives the share of the gap closed. Note the sign: on log miss, positive means the second arm is better; "
           "on the AS1 landing rate, positive means the first arm is better."),
    ("code", fig_cell("fig_objective", "fig_v6_objective")),
    ("md", "## 4. Figure: the horizon test (part D)\n\n(a) The JEPA edge Δ(L) when the learned model predicts only the "
           "first L steps of each plan and physics the rest; the band is Δ(full)'s interval. (b) ρ is the share of the "
           "edge already present at L, σ the share of the learned models' general gain over physics; κ = ρ − σ > 0 "
           "means the edge arrives early (short-range). (c) Each model's gain over physics-only MPPI. `staged` at "
           "L = 48 was never flown (phase 7 stopped when credits ran out)."),
    ("code", fig_cell("fig_horizon", "fig_v6_horizon")),
    ("md", "## 5. Figure: the g-limit sweep (part B)\n\n(a) Each arm minus R0 at each deceleration limit (above 0: R0 "
           "better). (b) The share landing within 5 km. (c) The share of flights over the limit by more than 0.1 g: "
           "FNPEG ignores the 3.5 g limit, so its misses are not comparable there."),
    ("code", fig_cell("fig_glimit", "fig_v6_glimit")),
    ("md", "## 6. Figure: heating under the true air (part C1)\n\nPaired geometric-mean ratios, as % difference, with "
           "95% intervals; the shaded band is ±0.5%."),
    ("code", fig_cell("fig_heating", "fig_v6_heating")),
    ("md", "## 7. Figure: open loop against closed loop (mechanism)\n\n(a) Each world model's median open-loop state "
           "error at 30 s, 2 min and 4 min (dots: seeds; line: mean). (b-d) Open-loop error against the hybrid's "
           "closed-loop log miss at the same lookahead, one point per model and seed, with Spearman's r. Descriptive: "
           "20 points, no causal test."),
    ("code", fig_cell("fig_openloop", "fig_v6_openloop")),
    ("md", "## 8. Figures: footprint error and the miss distributions\n\nThe open-loop footprint error against time to "
           "go (one column wide), then the empirical CDF of the landing miss at 4.5 g, A256 and AS1 (the dashed line "
           "is the 5 km success radius)."),
    ("code", fig_cell("fig_footprint", "fig_v6_footprint") + "\n" + fig_cell("fig_miss_cdf", "fig_v6_miss_cdf")),
    ("md", "## 9. Every venue's size\n\nThe same figures at NeurIPS (5.5 in), ICML (6.75 in full width) and ICWM (6.5 in) "
           "widths, each in its own folder, so a switch of venue needs no redrawing by hand."),
    ("code", ALL),
    ("md", "## 10. X versions\n\nThree single-panel figures for social posts, 1600 x 900 px (16:9), with type large "
           "enough to read on a phone: the horizon test, open-loop drift, and objective or recipe. Written to "
           "`FIG_DIR/x/`."),
    ("code", "display(FV.make_x(RESULTS_DIR, FIG_DIR))\nfor p in sorted((FIG_DIR / 'x').glob('*.png')):\n"
             "    display(Image(filename=str(p), width=640))"),
    ("md", "## 11. Headline table and font check\n\nA booktabs LaTeX table of the four decisions, with the numbers read "
           "from the CSVs (the readings are the 2026-12-05 verdicts), and a check that no PDF embeds Type 3 fonts."),
    ("code", TABLE),
    ("md", DONE_MD_LOCAL),
    ("code", DONE),
]


def build() -> str:
    nb = nbf.v4.new_notebook()
    nb["cells"] = [nbf.v4.new_markdown_cell(t.strip("\n")) if k == "md" else nbf.v4.new_code_cell(t.strip("\n"))
                   for k, t in CELLS]
    for i, c in enumerate(nb["cells"]):
        c["id"] = f"v6f-cell-{i:02d}"
    nb["metadata"] = {"kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
                      "language_info": {"name": "python"}, "colab": {"provenance": []}}   # no accelerator: CPU
    path = os.path.join(SIM, NAME)
    nbf.validate(nb)
    nbf.write(nb, path)
    print(f"wrote {path} ({len(CELLS)} cells)")
    return path


if __name__ == "__main__":
    build()
