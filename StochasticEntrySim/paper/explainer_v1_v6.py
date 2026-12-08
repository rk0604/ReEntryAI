"""
paper/explainer_v1_v6.py

ReEntryJEPA (SpaceJEPA) v1-v6 read against the paper's abstract, as a PDF (paper/EXPLAINER_V1_V6.pdf). It extends
paper/explainer_v1_v5.py, whose study sections it reuses unchanged, with:

* section 0: the abstract of "When Do World Models Need a JEPA Objective?", sentence by sentence. Each claim gets a
  verdict (supports / supports, qualified / qualifies / contradicts) and its evidence: the ledger ID and status of
  every number, the notebook cell that produced it (linked to that notebook version on GitHub and in Colab), and the
  Drive file it was read from, with its Colab path;
* per study, a box naming the abstract claims it supports or qualifies;
* v6 (section 8): the GPU notebook's phases, gates and flights on Drive, and the study's own analysis notebook run
  unchanged by the ledger on those flights. These numbers are provisional because v6's analysis never wrote to Drive;
* figures traced back: the studies' own figures, read from Drive with their captions.json caption and data source,
  the cell that wrote them, file size, time and SHA-256; and v6 figures drawn here from registry values only, each
  with the IDs it plots in paper/explainer_v1_v6_figures/<name>.csv.

Sources, and nothing else: the notebooks in git (origin/<study branch>, the same as GitHub), the ledger snapshot
(paper/ledger/*.csv and provisional/v6/), Google Drive read only (study folders only), and
paper/NOTEBOOK_CHECKS.csv.

Run from StochasticEntrySim/ after python -m paper.refresh and python -m paper.notebook_checks:

    python -m paper.explainer_v1_v6

The build fails if:
* a ledger ID is missing or a notebook heading cannot be found at the cited commit;
* a placeholder is left unfilled or a glyph is missing;
* a cited Drive file is missing;
* a framing box introduces a number that section 0 does not key;
* the text uses a phrase the paper avoids.
"""

from __future__ import annotations

import hashlib
import html
import json
import math
import re
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import pandas as pd
from reportlab.lib.pagesizes import letter
from reportlab.lib.units import inch
from reportlab.platypus import (BaseDocTemplate, CondPageBreak, Frame, Image, KeepTogether, PageBreak, PageTemplate,
                                Spacer)

from paper import explainer as X
from paper import explainer_v1_v5 as E5

PAPER, REPO, DRIVE = E5.PAPER, E5.REPO, E5.DRIVE
LEDGER_DIR = PAPER / "ledger"
OUT = PAPER / "EXPLAINER_V1_V6.pdf"
FIGDIR = PAPER / "explainer_v1_v6_figures"
COLAB_NB = "https://colab.research.google.com/github/rk0604/ReEntryAI/blob"
COLAB_DRIVE = "/content/drive/MyDrive"
TITLE = "When Do World Models Need a JEPA Objective?"
SUBTITLE = "Evidence from Long-Horizon Atmospheric Entry"
BANNED = E5.BANNED

E5.NB_PATHS.update({"v6": ("space-jepa6", "StochasticEntrySim/ReEntryAI_JEPA_v6_objective_or_recipe.ipynb"),
                    "v6a": ("space-jepa6", "StochasticEntrySim/ReEntryAI_JEPA_v6_analysis_local.ipynb")})
# v6: the branch head (saved from Colab on 2026-12-01 03:44); its Setup cell pins the code at 3e68df8515, the commit
# every GPU session after the first stop ran (00_study/RUN_SUMMARY.txt). v6a: the commit whose code the ledger ran
# (the notebook file is unchanged since 2374a76).
E5.DEFAULT_COMMIT.update({"v6": "6267842a2e", "v6a": "872394c2bf"})

# The paper's abstract, verbatim (title and author line above it; the image it came from also shows the author's
# e-mail, which this document does not reproduce).
ABSTRACT = (
    "An Orion-class capsule returning from orbit has no wings or main engine, so it steers toward its parachute "
    "target only by rolling its lift vector while keeping peak loads within safe limits. We ask whether a JEPA world "
    "model with trajectory planning is needed for long horizon, state based physical control under unmodeled "
    "dynamics, and which design choices drive control quality. Across six studies on an Orion class simulator, we "
    "compare a physics informed JEPA model against classical guidance laws, explicit online estimation under the same "
    "planner, and four neural dynamics models trained without a JEPA objective, and a two-stage staging control. "
    "Controlled ablations show that closed loop accuracy comes from the learned model rather than the planner or "
    "ensembling, with long training horizons and model size driving the gains and bringing one model within 5 "
    "percentage points of a true physics ceiling. Against tuned classical laws, the JEPA model matches the strongest "
    "classical law on landing rate across atmospheric errors and beats it by 37.5 percentage points under unmodeled "
    "vehicle aerodynamics, falling behind only on the shortest orbital return target where classical guidance exceeds "
    "the g load limit to land. Removing the JEPA objective from the same transformer increases miss distance by 18 "
    "percent. A staging control confirms that both this precision gain and the steeper drop in landing rate under "
    "vehicle mismatch come from the objective rather than encoder freezing, with no change in capsule heating. "
    "Moreover, this edge appears within the first 30 seconds of prediction rather than growing over long horizons. "
    "Even so, a plain recurrent network matches the JEPA reference model on standard tests, lands more often under "
    "vehicle mismatch, and plans five times faster on a GPU. These results show when world models beat classical "
    "guidance, when the JEPA objective helps, and when simpler models or online filters suffice.")

VERDICT = {"supports": "#15803d", "supports, qualified": "#0f766e", "qualifies": "#b45309", "contradicts": "#b91c1c",
           "setting": "#52606d", "not in the abstract": "#52606d"}

# the two v6 notebooks' sections: GPU phases by phase id, analysis sections by their code cell
V6_PHASE = {"S": "Setup (phase S)", "1": "Phase 1: gates", "2": "Phase 2: train", "3": "Phase 3: fly",
            "4": "Phase 4: g-limit sweep", "5": "Phase 5: horizon sweep", "6": "Phase 6: g-limit sweep",
            "7": "Phase 7: horizon sweep", "8": "Phase 8: open loop", "end": "End of the GPU work"}
V6A_CELL = {7: "The flights", 9: "Power check", 11: "Part A: objective or recipe", 13: "Part B: the g-limit sweep",
            15: "Part C1: heating", 17: "Part D: the horizon levels", 19: "Part D mechanism", 21: "Summary"}

esc, angle, tbl, head_row, H1, H2, H2T = E5.esc, E5.angle, E5.tbl, E5.head_row, E5.H1, E5.H2, E5.H2T


# --------------------------------------------------------------------------------------------------------------------
# Markup: [[id|format]] in this file becomes the registry placeholder {{id|format}} (no brace escaping in f-strings)
# --------------------------------------------------------------------------------------------------------------------

_BR = re.compile(r"\[\[([^|\[\]]+)\|([a-z0-9]+)\]\]")


def conv(t: str) -> str:
    return _BR.sub(lambda m: "{{" + m.group(1) + "|" + m.group(2) + "}}", t)


def P(t: str, style: str = "body"):
    return E5.P(conv(t), style)


def B(t: str):
    return E5.B(conv(t))


def C(t: str, style: str = "cell"):
    return E5.C(conv(t), style)


def cap(t: str):
    return E5.cap(conv(t))


def cellv(rid: str, spec: str, seeds_too: bool = False):
    s = X.REG.cell(rid, spec)
    if seeds_too:
        sd = seeds(rid)
        s += f" ({sd})" if sd else ""
    return C(s, "num")


def vtag(v: str) -> str:
    return f'<font color="{VERDICT[v]}"><b>{v}</b></font>'


# --------------------------------------------------------------------------------------------------------------------
# Citations: notebooks with a Colab link, Drive files with their Colab path, and the cell that wrote each source file
# --------------------------------------------------------------------------------------------------------------------

_nbc0 = E5.nbc


def nbc(key: str, text: Optional[str] = None, commit: Optional[str] = None, span: int = 2, cell: Optional[int] = None,
        head_too: bool = True) -> str:
    """E5's citation (file @ commit, cells, linked to GitHub) plus a link that opens the same version in Colab."""
    s = _nbc0(key, text, commit, span, cell, head_too)
    fc = E5.full_commit(commit or E5.DEFAULT_COMMIT[key])
    colab = f"{COLAB_NB}/{fc}/{E5.NB_PATHS[key][1]}"
    return s.replace("</u></a> @", f'</u></a> [<a href="{colab}" color="#1d4e89"><u>Colab</u></a>] @', 1)


E5.nbc = nbc        # the v1-v5 sections call E5.nbc at build time, so they get the Colab link too

MISSING_DRIVE: List[str] = []


def dexists(rel: str) -> bool:
    return (DRIVE / rel).exists()


def dpath(rel: str, check: bool = True) -> str:
    """A Drive file or folder (relative to My Drive) and its path in Colab after drive.mount."""
    if check and "<" not in rel and not dexists(rel.rstrip("/")):
        MISSING_DRIVE.append(rel)
    return f"`{esc(rel)}` (Colab `{COLAB_DRIVE}/{esc(rel)}`)"


def at_v6(phase: str) -> str:
    return nbc("v6", V6_PHASE[phase], head_too=False)


def at_v6a(code_cell: int) -> str:
    s = nbc("v6a", V6A_CELL[code_cell], head_too=False)
    if f"cells {code_cell - 1}–{code_cell}" not in s:
        raise SystemExit(f"explainer_v1_v6: the analysis notebook's section {V6A_CELL[code_cell]!r} is not cells "
                         f"{code_cell - 1}-{code_cell}")
    return s


def writer(src: str, note: str = "", label: str = "") -> str:
    """The notebook cell (heading and code) that wrote a ledger source file."""
    s = src.strip()
    m = re.search(r"ReEntryAI_jepa_v5/(?:02_models|00_study/logs/E3_)/?(\w+?)(?:/|\.log)", s)
    if s.startswith("paper/ledger/provisional/v6/"):
        c = re.search(r"cell (\d+)", note)
        return (at_v6a(int(c.group(1))) if c else nbc("v6a", cell=None)) + ", run by the ledger (§8.3)"
    if s.startswith("paper/ledger/provisional/v5/"):
        return "the ledger itself, from the flights on Drive (`paper/ledger_numbers.py`)"
    if s.startswith("git origin/jepa-variant"):
        return nbc("v1", cell=22, span=1, head_too=False)
    if s.startswith("ReEntryAI_jepa_v2/full/lambda_sweep"):
        return nbc("v2", "SIGReg weight sweep", head_too=False)
    if s.startswith("ReEntryAI_jepa_v2/full/footprint") or "build_notebook_v2" in s:
        return nbc("v2", "Decision criteria", span=1, head_too=False)
    if s.startswith("ReEntryAI_jepa_v2/"):
        return nbc("v2", "Closed loop on the frozen", head_too=False)
    if re.match(r"ReEntryAI_jepa_v3/05_analysis/tables/T(09|10)_", s):
        return nbc("v3_3", "Open loop, per model", head_too=False)
    if s.startswith("ReEntryAI_jepa_v3/"):
        return nbc("v3_3", "Closed loop: tables", head_too=False)
    if s.startswith("ReEntryAI_jepa_v4/01_checks"):
        return nbc("v4", "E0: reproducibility", head_too=False)
    if s.startswith("ReEntryAI_jepa_v4/"):
        return nbc("v4", "8. Analysis", head_too=False)
    if s.startswith("ReEntryAI_jepa_v5/01_checks/compute_per_decision"):
        return nbc("v5n", "Compute per decision")
    if m and m.group(1) == "mlp_direct" and ("failed.json" in s or "lr_pilot" in s or "lr_choice" in s):
        return nbc("v5", "E3 training", commit="417409f")
    if m and m.group(1) in ("r0_nojepa", "gru_direct", "mlp_direct", "gru_pi"):
        return nbc("v5n", f"E3 `{m.group(1)}`")
    if s.startswith("ReEntryAI_jepa_v5/"):
        return nbc("v5n", "Analysis (CPU runtime)")
    if s.startswith("ReEntryAI_rl_v5/"):
        return nbc("rl5", "Analysis (CPU)", head_too=False)
    if s.startswith("ReEntryAI_v5_gpu_cost/"):
        return nbc("gpu", cell=None)
    if s.startswith("ReEntryAI_v5_rl_cost/"):
        return nbc("rlc", cell=None)
    if s.startswith("ReEntryAI_jepa_v6/01_checks") or s.startswith("ReEntryAI_jepa_v6/00_study/stopped"):
        return at_v6("1")
    if s.startswith("ReEntryAI_jepa_v6/02_models"):
        return at_v6("2")
    if s.startswith("ReEntryAI_jepa_v6/04_flights"):
        ph = re.match(r"phase (\d)", label)
        return at_v6(ph.group(1)) if ph else "the GPU notebook's phases 3–7 (cells 12–21)"
    if s.startswith("ReEntryAI_jepa_v6/03_open_loop"):
        return at_v6("8")
    return ""


def src_cell(src: str, filt: str = "") -> str:
    """The source file as a Drive path with its Colab path (or a git path), and the row filter."""
    s = X._str(src)
    head, _, rest = s.partition(";")
    main = head.split(" (")[0].strip()
    extra = head[len(main):].strip()
    if main.startswith("ReEntryAI"):
        out = f"`{esc(main)}`<br/>Colab `{COLAB_DRIVE}/{esc(main)}`"
    elif main.startswith("paper/"):
        out = f"git (this branch): `StochasticEntrySim/{esc(main)}`"
    else:
        out = esc(main)
    if extra:
        out += " " + esc(extra)
    if rest.strip():
        out += "; " + esc(rest.strip())
    if X._str(filt):
        out += f" — {esc(filt)}"
    return out


def seeds(rid: str) -> str:
    m = re.search(r"seeds[^0-9/]{0,45}(\d+)/(\d+)", X._str(X.REG.row(rid)["note"]))
    return f"{m.group(1)}/{m.group(2)}" if m else ""


# --------------------------------------------------------------------------------------------------------------------
# Registry formats added here
# --------------------------------------------------------------------------------------------------------------------

class Reg6(E5.Reg):
    EXTRA = {"l2", "l3", "l3ci", "pp2", "pp2ci", "r5", "r5ci", "p5", "frac1", "ratioci", "ofn", "mult", "n4", "s0",
             "seeds"}

    def value(self, rid: str, spec: str) -> str:
        if spec not in self.EXTRA:
            return super().value(rid, spec)
        r = self.row(rid)
        if spec == "seeds":                 # the seed count the registry note gives ("seeds holding 5/5")
            k = seeds(rid)
            if not k:
                raise SystemExit(f"explainer_v1_v6: {rid} has no seed count in its note")
            return html.escape(k)
        v, lo, hi, n = X._num(r["value"]), X._num(r["ci_lo"]), X._num(r["ci_hi"]), X._num(r["n"])
        if not math.isfinite(v):
            raise SystemExit(f"explainer_v1_v6: {rid} has no numeric value for {spec}")
        self.units.setdefault(spec, set()).add(X._str(r["unit"]) or "-")
        has = math.isfinite(lo) and math.isfinite(hi)

        def ci(nd: int) -> str:
            return f" [{X._signed(lo, nd)}, {X._signed(hi, nd)}]" if has else ""

        out = {
            "l2": lambda: X._signed(v, 2),
            "l3": lambda: X._signed(v, 3),
            "l3ci": lambda: X._signed(v, 3) + ci(3),
            "pp2": lambda: X._signed(v, 2) + " pp",
            "pp2ci": lambda: X._signed(v, 2) + " pp" + ci(2),
            "r5": lambda: f"{v:.5f}",
            "r5ci": lambda: f"{v:.5f}" + (f" [{lo:.5f}, {hi:.5f}]" if has else ""),
            "p5": lambda: f"{v:.5f}",
            "frac1": lambda: X._plain(100 * v, 1) + "%",
            "ratioci": lambda: f"×{math.exp(v):.2f}" + (f" [×{math.exp(lo):.2f}, ×{math.exp(hi):.2f}]"
                                                           if has else ""),
            "ofn": lambda: f"{v:,.0f} of {n:,.0f}",
            "mult": lambda: f"×{v:g}",
            "n4": lambda: f"{v:.4f}",
            "s0": lambda: f"{v:,.0f} s",
        }
        return html.escape(out[spec]())


# --------------------------------------------------------------------------------------------------------------------
# Ledger, with v6's inventory and the provisional layer's meta.json
# --------------------------------------------------------------------------------------------------------------------

class Ledger6:
    def __init__(self):
        d = LEDGER_DIR
        self.ent = pd.read_csv(d / "entries.csv").set_index("id")
        self.inv = pd.read_csv(d / "inventory_summary.csv")
        self.early = pd.read_csv(d / "inventory_early.csv")
        self.snap = json.loads((d / "snapshot.json").read_text(encoding="utf-8"))
        self.checks = pd.read_csv(E5.CHECKS, dtype=str, keep_default_na=False)
        self.inv6 = pd.read_csv(d / "inventory_v6.csv", keep_default_na=False)
        self.meta6 = json.loads((d / "provisional" / "v6" / "meta.json").read_text(encoding="utf-8"))


LG: Ledger6


def inv6(arm: str, load: Optional[str] = None, suite: str = "A256") -> str:
    s = LG.inv6[(LG.inv6.arm == arm) & (LG.inv6.suite == suite)]
    if load is not None:
        s = s[s.load == load]
    if not len(s):
        return "-"
    return f"{int(s.results.astype(int).sum()):,} of {int(s.expected.astype(int).sum()):,}"


def inv6_phase(ph: str) -> str:
    s = LG.inv6[LG.inv6.phase.astype(str) == ph]
    return f"{int(s.results.astype(int).sum()):,} of {int(s.expected.astype(int).sum()):,}"


# --------------------------------------------------------------------------------------------------------------------
# Per-section number sources, now with the writing cell and the Colab path
# --------------------------------------------------------------------------------------------------------------------

SOURCE_LABEL = {"v1": "section 3 (v1)", "4": "section 4 (the wide data and v2)", "5": "section 5 (v3)",
                "6": "section 6 (v4)", "7": "section 7 (v5)", "8 (v6)": "section 8 (v6)"}


class Section6(E5.Section):
    def sources(self, w: float, label: str) -> List:
        label = SOURCE_LABEL.get(label, label)
        keyed = [(rid, k) for rid, k in X.REG.keys.items() if k > self.k0]
        tids = list(dict.fromkeys(X.REG.table_ids[self.t0:]))
        if not keyed and not tids:
            return []
        rows = [head_row(["Key", "Ledger ID", "Status", "File (My Drive path and its Colab path, or git) — row filter",
                          "Written by (notebook @ commit, cells)"])]
        for rid, k in sorted(keyed, key=lambda kv: kv[1]):
            r = X.REG.row(rid)
            col = X.STATUS_COLOR.get(str(r["status"]), "#333333")
            rows.append([C(f'<font color="{col}"><b>{k}</b></font>', "src"), C(f"`{esc(rid)}`", "src"),
                         C(f'<font color="{col}">{esc(r["status"])}</font>', "src"),
                         C(src_cell(r["source_file"], r["source_filter"]), "src"),
                         C(writer(str(r["source_file"]), X._str(r["note"]), X._str(r["label"])), "src")])
        groups: Dict[Tuple[str, str], List[str]] = {}
        for rid in tids:
            r = X.REG.row(rid)
            groups.setdefault((str(r["source_file"]), str(r["status"])), []).append(rid)
        for (src, stt), ids in groups.items():
            pats = sorted({re.sub(r"\.(n|success\w*|miss_\w+|peak_g\w*|rcs\w*|reversals|plan_ms\w*|wall_s|score_km|"
                                  r"eff_rank|heat\w*|fp_med\w*@\d+s|val_\w+|std_med|flights|mean_\w+|median_\w+|p95_\w+|"
                                  r"frac_\w+|nocross_share|blind_\w+|decisions|params|train_s|wm_hash_identical|"
                                  r"config_equal_R0|R0_\w+|r0_nojepa_\w+|fallback_run|data_stats_equal_R0|"
                                  r"closed_loop_mean_log_miss|median_state_km|median_err_km)$", ".<metric>", i)
                     for i in ids})
            pats = sorted({re.sub(r"\.seed\d\.", ".seed<k>.", p) for p in pats})
            col = X.STATUS_COLOR.get(stt, "#333333")
            shown = ", ".join(f"`{esc(p)}`" for p in pats[:6]) + (f" (+{len(pats) - 6} more patterns)"
                                                                 if len(pats) > 6 else "")
            r0 = X.REG.row(ids[0])
            rows.append([C("table", "src"), C(f"{shown} ({len(ids)} cell{'' if len(ids) == 1 else 's'})", "src"),
                         C(f'<font color="{col}">{esc(stt)}</font>', "src"), C(src_cell(src), "src"),
                         C(writer(src, X._str(r0["note"]), X._str(r0["label"])), "src")])
        t = tbl(rows, [0.045 * w, 0.25 * w, 0.065 * w, 0.40 * w, 0.24 * w])
        return [CondPageBreak(1.2 * inch), P(f"Where the numbers in {label} come from", "h2t"), t,
                cap("Every number above is read from the ledger registry (`paper/ledger/numbers.csv`) by this ID. Drive "
                    "paths are relative to My Drive; in Colab, after `drive.mount('/content/drive')`, the same file is "
                    f"`{COLAB_DRIVE}/<path>`. 'Written by' is the notebook section (heading cell and the code cell "
                    "that runs it) that wrote the file, at the commit that ran it; its links open that version on "
                    "GitHub and in Colab. `python -m paper.query <ID>` prints the full record (computation, code "
                    "commit, file time).")]


E5.Section = Section6     # the v1-v5 sections build their source lists with this class


# --------------------------------------------------------------------------------------------------------------------
# Figures: the studies' own (read from Drive) and v6's (drawn here from registry values)
# --------------------------------------------------------------------------------------------------------------------

FIGS: List[dict] = []
FIGNO: Dict[str, int] = {}
FIG_ORDER = ["v3:F12_paired_differences", "v3:F13_load_and_heating", "v4:F11_gap_decomposition",
             "v4:F13_ablation_forest", "v4:F14_size_curve", "v5:F01_success_by_arm", "v5:F02_success_vs_load",
             "v5:F03_rq2_forest", "v5:F04_open_vs_closed_loop", "v5:F07_orb1_miss_cdf", "v5:F08_g_duration",
             "v6:partA_objective_or_recipe", "v6:partB_g_limit_sweep", "v6:partC1_heating", "v6:partD_horizon"]
for _i, _k in enumerate(FIG_ORDER, 1):
    FIGNO[_k] = _i


def fig(key: str) -> str:
    return f"Figure {FIGNO[key]}"


FOLDER = {"v3": "ReEntryAI_jepa_v3", "v4": "ReEntryAI_jepa_v4", "v5": "ReEntryAI_jepa_v5"}
FIG_WRITER = {"v3": ("v3_3", "Closed loop: tables"), "v4": ("v4", "8. Analysis"), "v5": ("v5n", "Analysis (CPU runtime)")}
FIG_IDS = {
    "v3:F12_paired_differences": "`v3.T03.*` (60 cells, T03_paired_differences.csv); the criteria it shows are "
                                 "`v3.C1`–`v3.C7`",
    "v3:F13_load_and_heating": "per arm and atmosphere `v3.T01.<arm>.<atmosphere>.peak_g_mean`, `.peak_qdot_MWm2_mean`, "
                               "`.heat_load_MJm2_mean` (T01_metrics_primary.csv); criterion `v3.C5`",
    "v4:F11_gap_decomposition": "`v4.T06.<load>.<metric>.<atmosphere>.<part>` (330 cells, T06_gap_decomposition.csv); "
                                "criteria `v4.P1`, `v4.P2`, `v4.P3`",
    "v4:F13_ablation_forest": "`v4.T08.*` (308 cells, T08_ablations.csv); one ID per variant, e.g. "
                              "`v4.A4_train_T24`, `v4.A7a_size_250k`",
    "v4:F14_size_curve": "`v4.A7a_size_250k`, `v4.A7b_size_33k` (T08) and `v4.T10.<variant>.ttg<s>` (T10)",
    "v5:F01_success_by_arm": "`v5.T01.A256.<arm>.<atmosphere>.success_5km` (T01_metrics_by_arm.csv)",
    "v5:F02_success_vs_load": "`v5.T01.A256.<arm>.all.success_5km` and `.peak_g_mean` (T01); criteria `v5.G1`, `v5.G4`",
    "v5:F03_rq2_forest": "`v5.T06.J-<arm>.log_miss.<atmosphere>` (T06_rq2_vs_r0.csv); criteria `v5.J-<arm>`",
    "v5:F04_open_vs_closed_loop": "`v5.T06b.*` (T06b_open_loop.csv) and `v5.J-mech`",
    "v5:F07_orb1_miss_cdf": "`v5.T08.ORB1.<arm>.<group>.*` (T08_rq4_orb1.csv); criteria `v5.Q3a`, `v5.Q3b`",
    "v5:F08_g_duration": "the ORB-1 telemetry cache (not in the registry); related: "
                         "`v5.T08.ORB1.<arm>.all.peak_g_max`, `.g_compliant_frac`",
}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


_CAPTIONS: Dict[str, dict] = {}


def captions(study: str) -> dict:
    if study not in _CAPTIONS:
        with open(DRIVE / FOLDER[study] / "05_analysis" / "captions.json", encoding="utf-8") as f:
            _CAPTIONS[study] = json.load(f)
    return _CAPTIONS[study]


def image(path: Path, w: float, max_h: float = 4.3 * inch) -> Image:
    from PIL import Image as PILImage
    with PILImage.open(path) as im:
        iw, ih = im.size
    h = w * ih / iw
    if h > max_h:
        w, h = max_h * iw / ih, max_h
    return Image(str(path), width=w, height=h)


def drive_figure(key: str, w: float, why: str, width_frac: float = 0.82) -> List:
    """One of the studies' own figures, read from Drive, with everything needed to trace it."""
    study, name = key.split(":")
    rel = f"{FOLDER[study]}/05_analysis/figures/{name}.png"
    p = DRIVE / rel
    if not p.exists():
        MISSING_DRIVE.append(rel)
        return [P(f"(missing on Drive: `{rel}`)")]
    c = captions(study).get(name)
    c = c if isinstance(c, dict) else {"caption": str(c or "")}
    st = p.stat()
    sha = sha256_file(p)
    wk, wt = FIG_WRITER[study]
    who = nbc(wk, wt, head_too=False)
    data = X._str(c.get("data"))
    FIGS.append({"no": FIGNO[key], "key": key, "kind": "the study's own (Drive)", "file": rel, "colab": f"{COLAB_DRIVE}/{rel}",
                 "bytes": st.st_size, "mtime": time.strftime("%Y-%m-%d %H:%M", time.localtime(st.st_mtime)),
                 "sha256": sha, "writer": who, "data": data, "ids": FIG_IDS.get(key, "")})
    body = [image(p, w * width_frac),
            cap(f"**{fig(key)}** ({study}'s own figure, embedded unchanged from Drive). **The study's caption** "
                f"(`{FOLDER[study]}/05_analysis/captions.json`, key `{name}`): “{esc(c.get('caption', ''))}” "
                f"**Data:** {esc(data)}. **Drive:** {dpath(rel)}; {st.st_size:,} bytes, modified "
                f"{FIGS[-1]['mtime']} (local time), SHA-256 `{sha[:16]}…` (full hash in the figure appendix). "
                f"**Written by** {who}. **Ledger IDs of the plotted values:** {FIG_IDS.get(key, '')}. "
                f"**Why it is here:** {why}")]
    return [KeepTogether(body)]


# matplotlib forest plots for v6: one measure per panel, a point and its 95% CI per labelled row, a dashed reference
# line; a filled blue point when the CI excludes the reference, a hollow grey one when it covers it
BLUE, GREY, INK, MUTED, GRID = "#257de0", "#8a8a8a", "#191919", "#666666", "#e6e6e6"


def _mpl():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": ["Calibri", "DejaVu Sans"], "font.size": 8, "axes.edgecolor": MUTED,
                         "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": INK, "axes.titlecolor": INK,
                         "svg.fonttype": "none"})
    return plt


def vals(rid: str) -> Tuple[float, float, float]:
    r = X.REG.row(rid)
    X.REG.table_ids.append(rid)
    return X._num(r["value"]), X._num(r["ci_lo"]), X._num(r["ci_hi"])


def forest(ax, rows: List[Tuple[str, str]], ref: float, xlabel: str, title: str, scale: float = 1.0,
           refs_extra: Sequence[float] = ()) -> List[dict]:
    """rows: (label, registry id). Returns the plotted values for the figure's CSV."""
    out = []
    n = len(rows)
    for i, (lab, rid) in enumerate(rows):
        y = n - 1 - i
        v, lo, hi = vals(rid)
        st = str(X.REG.row(rid)["status"])
        out.append({"panel": title, "row": lab, "id": rid, "value": v, "ci_lo": lo, "ci_hi": hi, "status": st,
                    "source_file": X.REG.row(rid)["source_file"]})
        if not math.isfinite(v):
            ax.text(ref, y, "  pending: not flown (phase 7)", va="center", ha="left", color=MUTED, fontsize=7)
            continue
        v, lo, hi = v * scale, lo * scale, hi * scale
        excl = math.isfinite(lo) and (lo > ref * scale or hi < ref * scale)
        col = BLUE if excl else GREY
        if math.isfinite(lo):
            ax.plot([lo, hi], [y, y], color=col, lw=2, solid_capstyle="round", zorder=2)
        ax.plot([v], [y], "o", ms=6.5, mfc=col if excl else "white", mec=col, mew=1.6, zorder=3)
    ax.axvline(ref * scale, color=MUTED, ls="--", lw=1, zorder=1)
    for r in refs_extra:
        ax.axvline(r * scale, color=MUTED, ls=":", lw=1, zorder=1)
    ax.set_yticks(range(n))
    ax.set_yticklabels([r[0] for r in rows][::-1], fontsize=7.6)
    ax.set_ylim(-0.7, n - 0.3)
    ax.set_xlabel(xlabel, fontsize=7.8)
    ax.set_title(title, fontsize=8.6, loc="left", color=INK)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", labelsize=7.2)
    return out


def legend(ax, ref_name: str) -> None:
    from matplotlib.lines import Line2D
    h = [Line2D([0], [0], marker="o", color=BLUE, mfc=BLUE, lw=2, ms=6, label=f"95% CI excludes {ref_name}"),
         Line2D([0], [0], marker="o", color=GREY, mfc="white", mew=1.6, lw=2, ms=6, label=f"95% CI covers {ref_name}")]
    ax.legend(handles=h, loc="lower right", fontsize=6.8, frameon=False)


def save_fig(f, key: str, rows: List[dict], w: float, caption: str, height_in: float) -> List:
    FIGDIR.mkdir(parents=True, exist_ok=True)
    name = key.split(":")[1]
    png, csvp = FIGDIR / f"{name}.png", FIGDIR / f"{name}.csv"
    f.savefig(png, dpi=200, bbox_inches="tight", facecolor="white", metadata={"Software": None})
    import matplotlib.pyplot as plt
    plt.close(f)
    pd.DataFrame(rows).to_csv(csvp, index=False)
    rel_png = png.relative_to(PAPER.parent).as_posix()
    rel_csv = csvp.relative_to(PAPER.parent).as_posix()
    FIGS.append({"no": FIGNO[key], "key": key, "kind": "drawn here from the registry", "file": f"StochasticEntrySim/{rel_png}",
                 "colab": "", "bytes": png.stat().st_size, "mtime": time.strftime("%Y-%m-%d %H:%M"),
                 "sha256": sha256_file(png), "writer": "`paper/explainer_v1_v6.py` (this document's builder)",
                 "data": f"StochasticEntrySim/{rel_csv}", "ids": f"{len(rows)} IDs, listed in the CSV"})
    body = [image(png, w, max_h=height_in * inch),
            cap(f"**{fig(key)}** (drawn for this document from ledger values; v6 wrote no figures). {caption} Each "
                "row is a point estimate with its 95% bootstrap interval (the study's: seeds, then cases); filled "
                "blue when the interval excludes the dashed reference line, hollow grey when it covers it. "
                f"**Plotted values:** git `StochasticEntrySim/{rel_csv}` (one row per point: ledger ID, value, "
                f"interval, status, source file); the image is `StochasticEntrySim/{rel_png}`.")]
    return [KeepTogether(body)]


def v6_fig_part_a(w: float) -> List:
    plt = _mpl()
    f, axs = plt.subplots(1, 3, figsize=(10.2, 2.5), gridspec_kw={"width_ratios": [1.15, 1.15, 1]})
    rows = []
    rows += forest(axs[0], [("r0_nojepa − R0 (the edge)", "v5x.staged.A256.log_miss.edge"),
                            ("r0_staged − R0", "v5x.staged.A256.log_miss.staged_vs_R0"),
                            ("r0_staged − r0_nojepa", "v5x.staged.A256.log_miss.staged_vs_nojepa")],
                   0, "paired difference in mean log miss (above 0: the first arm misses more)",
                   "A256 precision (log miss)")
    rows += forest(axs[1], [("r0_nojepa − R0 (the edge)", "v5x.staged.AS1.success5.edge"),
                            ("r0_staged − R0", "v5x.staged.AS1.success5.staged_vs_R0"),
                            ("r0_staged − r0_nojepa", "v5x.staged.AS1.success5.staged_vs_nojepa")],
                   0, "paired difference in success@5km, pp (above 0: the first arm lands more)",
                   "AS1 landing rate (success@5km)")
    rows += forest(axs[2], [("A256, log miss", "v5x.staged.A256.log_miss.gap_closed"),
                            ("AS1, success@5km", "v5x.staged.AS1.success5.gap_closed")],
                   0, "share of the r0_nojepa → R0 gap closed by r0_staged", "Gap closed (0 = like r0_nojepa, "
                   "1 = like R0)", refs_extra=(0.5, 1.0))
    legend(axs[0], "0")
    f.tight_layout(w_pad=2.2)
    return save_fig(f, "v6:partA_objective_or_recipe", rows, w,
                    "Part A, objective or recipe: `r0_staged` is `r0_nojepa`'s world model frozen with a fresh prober "
                    "trained by R0's stage-2 recipe. Left and middle: the three paired differences per suite. Right: "
                    "the share of the gap that `r0_staged` closes; the dotted lines at 0.5 and 1 are the decision "
                    "split (plan_v6 §8.3: below 0.5 with 4 of 5 seeds reads 'like r0_nojepa') and R0's side. IDs "
                    "`v5x.staged.<suite>.<metric>.<edge|staged_vs_R0|staged_vs_nojepa|gap_closed>` (provisional).", 2.9)


def v6_fig_part_b(w: float) -> List:
    plt = _mpl()
    arms = ["r0_nojepa", "r0_staged", "gru_pi", "gru_direct", "mlp_direct"]
    f, axs = plt.subplots(1, 2, figsize=(10.2, 4.0), gridspec_kw={"width_ratios": [1.5, 1]})
    rows = []
    rows += forest(axs[0], [(f"{a} at {g}", f"v6.gsweep.delta.{a}.{g}") for a in arms for g in ("3.5g", "4.5g", "8g")],
                   0, "Δ(g) = arm − R0 in mean log miss at the same limit (above 0: R0 misses less)",
                   "Δ(g) per arm and g limit")
    rows += forest(axs[1], [(a, f"v6.gsweep.interaction.{a}") for a in arms], 0,
                   "Δ(3.5 g) − Δ(8 g), log miss", "The interaction (primary: r0_nojepa)")
    legend(axs[1], "0")
    f.tight_layout(w_pad=2.2)
    return save_fig(f, "v6:partB_g_limit_sweep", rows, w,
                    "Part B, the g-limit sweep: every learned arm flown again on A256 at 3.5 g and 8 g, each job its "
                    "4.5 g job with only the limit changed. The primary test is r0_nojepa's interaction; the other "
                    "arms are secondary. IDs `v6.gsweep.delta.<arm>.<g>` and `v6.gsweep.interaction.<arm>` "
                    "(provisional).", 4.4)


HEAT_ROWS = [("4.5g", "A256", "r0_staged_over_R0"), ("4.5g", "A256", "r0_staged_over_r0_nojepa"),
             ("4.5g", "AS1", "r0_staged_over_R0"), ("4.5g", "DS1", "r0_staged_over_R0"),
             ("3.5g", "A256", "r0_nojepa_over_R0"), ("8g", "A256", "r0_nojepa_over_R0")]
HEAT_METRIC = {"peak_qdot_true": "peak heat rate", "heat_load_true": "heat load"}


def heat_id(g: str, suite: str, comp: str, metric: str, kind: str = "median_ratio") -> str:
    return f"v6.heat.{g}.{suite}.{comp}.{metric}.{kind}"


NUM_WORD = {0: "None", 1: "One", 2: "Two", 3: "Three", 4: "Four", 5: "Five", 6: "Six", 7: "Seven", 8: "Eight",
            9: "Nine", 10: "Ten", 11: "Eleven", 12: "All twelve"}


def heat_words() -> dict:
    """Claim 10's heating wording, computed from C1's median paired ratios in the registry (none is typed)."""
    ids = [heat_id(g, suite, comp, metric) for g, suite, comp in HEAT_ROWS for metric in HEAT_METRIC]
    v = {i: tuple(X._num(X.REG.by.loc[i, k]) for k in ("value", "ci_lo", "ci_hi")) for i in ids}
    if not all(math.isfinite(x) for t in v.values() for x in t):
        raise SystemExit("explainer_v1_v6: a C1 median ratio or its interval is missing")
    far = max(ids, key=lambda i: abs(v[i][0] - 1))
    excl = [i for i in ids if v[i][1] > 1 or v[i][2] < 1]
    by = max((v[i][1] - 1 if v[i][1] > 1 else 1 - v[i][2]) for i in excl) if excl else 0.0
    g, suite, comp = next((g, su, c) for g, su, c in HEAT_ROWS for m in HEAT_METRIC if heat_id(g, su, c, m) == far)
    metric = far.split(".")[-2]
    return {"ids": ids, "n": len(ids), "far": far,
            "far_label": f"{suite} at {g}, {HEAT_METRIC[metric]}, {comp.replace('_over_', ' / ')}",
            "far_pct": f"{math.ceil(abs(v[far][0] - 1) * 1e4) / 100:.2f}%",      # rounded up to 0.01%
            "excl": excl, "n_excl_word": NUM_WORD[len(excl)],
            "excl_pct": f"{math.ceil(by * 1e3) / 10:.1f}%"}                      # rounded up to 0.1%


def v6_fig_c1(w: float) -> List:
    plt = _mpl()
    f, axs = plt.subplots(1, 2, figsize=(10.2, 2.9))
    rows = []
    for ax, metric in zip(axs, ("peak_qdot_true", "heat_load_true")):
        rr = [(f"{suite} {g}: {comp.replace('_over_', ' / ')}", heat_id(g, suite, comp, metric))
              for g, suite, comp in HEAT_ROWS]
        rows += forest(ax, rr, 1.0, "median paired ratio (1 = the same heating)", f"Heating under the true air: "
                       f"{HEAT_METRIC[metric]}")
    legend(axs[1], "1")
    f.tight_layout(w_pad=2.2)
    ids = heat_words()["ids"]
    lo = min(X._num(X.REG.by.loc[i, "ci_lo"]) for i in ids)
    hi = max(X._num(X.REG.by.loc[i, "ci_hi"]) for i in ids)
    return save_fig(f, "v6:partC1_heating", rows, w,
                    "Part C1, heating recomputed under each flight's true density with the simulator's own heating "
                    "correlations: median paired ratio of the first arm to the second, per suite and limit. Mind the "
                    f"scale: every interval lies between {lo:.5f} and {hi:.5f}, that is within "
                    f"{100 * (lo - 1):+.2f}% and {100 * (hi - 1):+.2f}% of the same heating. IDs "
                    "`v6.heat.<g>.<suite>.<arm>_over_<reference>.<metric>.median_ratio` (provisional).", 3.2)


def v6_fig_part_d(w: float) -> List:
    plt = _mpl()
    f, axs = plt.subplots(1, 3, figsize=(10.2, 3.6), gridspec_kw={"width_ratios": [1, 1.25, 1]})
    rows = []
    rows += forest(axs[0], [(f"L = {L}" if L != "full" else "full horizon", f"v6.horizon.delta.{'L' + L if L != 'full' else 'full'}")
                            for L in ("6", "24", "48", "full")], 0,
                   "Δ(L) = r0_nojepa − R0, mean log miss", "The edge at each horizon level")
    arms = ["R0", "r0_nojepa", "gru_direct", "r0_staged"]
    rows += forest(axs[1], [(f"{a}, L = {L}", f"v6.horizon.gain.{a}.{'L' + L if L != 'full' else 'full'}")
                            for a in arms for L in ("6", "24", "48", "full")], 0,
                   "gain over mppi_filtered (physics only), log miss; above 0: the model helps",
                   "Each model's gain over physics alone")
    rows += forest(axs[2], [(f"κ({L})", f"v6.horizon.kappa.L{L}") for L in ("6", "24", "48")], 0,
                   "κ(L) = ρ(L) − σ(L)", "κ(L): above 0 = front-loaded (decides)")
    legend(axs[2], "0")
    f.tight_layout(w_pad=2.0)
    return save_fig(f, "v6:partD_horizon", rows, w,
                    "Part D, the horizon test: each plan predicts the first L steps of 5 s with the learned model, then "
                    "`mppi_filtered`'s physics to the drogue crossing (L = 6, 24, 48 = 30 s, 2 min, 4 min; 'full' is "
                    "the stored all-learned flight). Left: the JEPA edge Δ(L). Middle: each model's gain over "
                    "physics alone. Right: κ(L), the dilution-corrected contrast that decides (plan_v6 §8.5). IDs "
                    "`v6.horizon.delta.*`, `v6.horizon.gain.<arm>.*`, `v6.horizon.kappa.*` (provisional; r0_staged "
                    "at L = 48 is pending).", 4.0)


# --------------------------------------------------------------------------------------------------------------------
# Front matter
# --------------------------------------------------------------------------------------------------------------------

def front(w: float, commit: str) -> List:
    ch = LG.checks
    n_same, n_na, n_diff = (int((ch.result == r).sum()) for r in ("same", "n/a", "DIFFERS"))
    m6 = LG.meta6
    s = [P("ReEntryJEPA v1–v6 against the abstract: every experiment, its notebook cells, its Drive files", "title"),
         P(f"The abstract of “{TITLE} {SUBTITLE}”, claim by claim, with the evidence for and against each "
           "claim; then every study (v1–v6): what each experiment asked, what each arm did according to the cells "
           "that define and run it, what came out, and where every number and figure comes from (the notebook "
           "version and cells on GitHub and in Colab, the file on Google Drive with its Colab path, and the ledger ID).",
           "subtitle"),
         P(f"Built by `paper/explainer_v1_v6.py` on branch `claude/source-of-truth-50f2e9`. Numbers: ledger snapshot "
           f"{esc(LG.snap['snapshot_utc'])} (commit `{commit}`). Notebooks: github.com/rk0604/ReEntryAI, read with "
           "`git show <commit>:<path>` (the local study branches equal GitHub's). Drive: the study folders of My Drive, "
           f"read only. Checks: `paper/NOTEBOOK_CHECKS.csv`, {len(ch)} checks, {n_same} the same, {n_diff} different, "
           f"{n_na} informational. v1–v5's sections are those of `EXPLAINER_V1_V5.pdf`, with a framing box and "
           "the studies' figures added.", "meta")]
    box = [P("How to read the citations", "boxhead"),
           B("**Notebook:** `file [Colab] @ commit, cells a–b` is the markdown heading cell a and the code cell b "
             "that runs it, numbered from 1 in that version of the notebook. The file name opens that version on "
             "GitHub, **Colab** opens the same version in Colab. The commit is the one whose session produced the "
             "data. Where the branch head numbers the same section differently, its cell is given too."),
           B(f"**Drive:** paths are relative to My Drive. In Colab, after `drive.mount('/content/drive')`, a path P is "
             f"`{COLAB_DRIVE}/P`; every file this document cites is listed with both. `04_flights/results/` holds one "
             "JSON per flight (and `telemetry/` its 1 Hz record); `02_models/<arm>/seed_<k>/` a trained model; "
             "`05_analysis/tables/` the study's own analysis; `05_analysis/captions.json` what each table and figure "
             "shows and which file its data comes from."),
           B("**Numbers:** a small coloured key after a number points to the source table at the end of its section "
             "(ledger ID, status, Drive file with its Colab path, row filter, and the cell that wrote the file). "
             "Keys are numbered once for the whole document: a number used again in a later section keeps its key "
             "and is listed in the source table of the section where it first appears (most often section 0's). "
             "Tables give their ID patterns in that list instead. Status: <font color='#15803d'>final</font> (v5's own "
             "finished tables), <font color='#0f766e'>official</font> (the study's own Drive output; v1 from git), "
             "<font color='#c2410c'>provisional</font> (the ledger computed it, for v6 by running the study's own "
             "analysis notebook), <font color='#7c3aed'>pending</font> (not flown or not computed)."),
           B("**Verdicts** (section 0): " + ", ".join(vtag(v) for v in ("supports", "supports, qualified", "qualifies",
                                                                       "contradicts")) +
             ". 'Qualified' means the evidence holds but is narrower than the sentence; 'qualifies' means the sentence "
             "says more than the evidence (for example 'matches' where only an interval that includes 0 was shown)."),
           B("**Signs and words:** log miss = ln(miss in km); a mean paired difference d is a geometric-mean miss "
             "ratio e<super>d</super>. success@5km = the capsule reaches drogue deploy (7.6 km) within 5 km of the "
             "target. 'Paired' = the same entry case, atmosphere, training seed and planner noise stream. This document "
             "says 'JEPA training' for the latent-prediction loss plus SIGReg the JEPA arms train with. The "
             "abstract's own word for it, 'objective', is kept only inside verbatim quotes of the abstract and of "
             "v5's T15.")]
    s += [X.boxed(box, w), Spacer(1, 5)]
    box2 = [P("Is v6 in here, and is it done?", "boxhead"),
            B("**Yes, v6 is in here.** Section 8 covers v6. Section 0 checks every abstract claim that rests on v6 "
              "(claims 10 and 11, and the g-limit sweep the abstract leaves out) against the v6 numbers."),
            B("**v6 is finished except for one secondary arm.** Drive holds [[v6.flights.results|ofn]] planned flight "
              "results. Phase 7 lacks `r0_staged` at L = 48 ([[v6.flights.A256.r0_staged@L48.4.5g|ofn]]): "
              "`00_study/RUN_SUMMARY.txt` lists phases 1–6 and 8 as done and 7 as todo. No abstract claim rests "
              "on phase 7: part D decides on R0 and `r0_nojepa`."),
            B("**v6's analysis never wrote to Drive**: `ReEntryAI_jepa_v6/05_analysis/` is empty. The v6 numbers here "
              f"come from the study's own analysis notebook, unchanged at `{esc(str(m6.get('analysis_commit', ''))[:7])}`, "
              "run by the ledger on the flights on Drive (status provisional, §8.3). That run's tables equal, "
              "cell for cell, an earlier run of the same notebook on 2026-12-05 in the v6 worktree on this machine "
              "(§8.3).")]
    s += [X.boxed(box2, w), Spacer(1, 6)]
    return s


# --------------------------------------------------------------------------------------------------------------------
# Section 0: the abstract, claim by claim
# --------------------------------------------------------------------------------------------------------------------

def where_v5(*tables: str) -> str:
    return "; ".join(dpath(f"ReEntryAI_jepa_v5/05_analysis/tables/{t}.csv") for t in tables)


def where_v4(*tables: str) -> str:
    return "; ".join(dpath(f"ReEntryAI_jepa_v4/05_analysis/tables/{t}.csv") for t in tables)


def where_v3(*tables: str) -> str:
    return "; ".join(dpath(f"ReEntryAI_jepa_v3/05_analysis/tables/{t}.csv") for t in tables)


def prov6(*tables: str) -> str:
    return "; ".join(f"`paper/ledger/provisional/v6/{t}.csv`" for t in tables)


def claims() -> List[dict]:
    """The abstract's claims with their evidence. Every quote is a verbatim piece of ABSTRACT (checked at build)."""
    A5, A4, A3 = (nbc("v5n", "Analysis (CPU runtime)"), nbc("v4", "8. Analysis", head_too=False),
                  nbc("v3_3", "Closed loop: tables", head_too=False))
    HW = heat_words()
    return [
        dict(n=0, short="the vehicle and the task", verdict="setting", studies="all",
             quote="An Orion-class capsule returning from orbit has no wings or main engine, so it steers toward its "
                   "parachute target only by rolling its lift vector while keeping peak loads within safe limits.",
             why="This sentence describes the task. No study tests it; the simulator and the suites define it.",
             ev=["Every study flies one 3DOF capsule simulator with one control: the bank angle, which rolls the lift "
                 "vector. A flight ends at drogue deploy (7.6 km altitude), and success@5km means within 5 km of the "
                 "target there. The load limit is a soft cost in the learned arms' planner: 8 g in v1–v2, 4.5 g "
                 "from v3 on.",
                 "'Orion-class' is v5's ORB-1 suite: dispersed LEO returns entering at 121.92 km, 7,623.5 m/s and "
                 "−1.40°, with three target ranges (`v5_plan.md` §3 at `f4503a7`). On ORB-1 block 1, the "
                 "highest peak load of any v2single flight is [[v5.T08.ORB1.v2single.all.peak_g_max|g]] and of any "
                 "FNPEG flight [[v5.T08.ORB1.fnpeg.all.peak_g_max|g]]."],
             where=[f"ORB-1's g figures: {fig('v5:F08_g_duration')}; {where_v5('T08_rq4_orb1')}, written by {A5}."],
             qual=[]),
        dict(n=1, short="the questions", verdict="setting", studies="v4, v5, v6",
             quote="We ask whether a JEPA world model with trajectory planning is needed for long horizon, state based "
                   "physical control under unmodeled dynamics, and which design choices drive control quality.",
             why="The questions match v5's pre-registered RQ1 and RQ2 (answered in T15), v4's RQ1 and RQ3, and v6's "
                 "part D. 'Long horizon' describes the task: v6 tested whether the JEPA edge depends on it (claim 11).",
             ev=["v5's pre-registered answer (T15, quoted verbatim in §7.6): a learned model is needed where the "
                 "model is wrong ([[v5.T15.learned_needed|text]], via A1 on AS1), and with the architecture held fixed "
                 "JEPA training is needed ([[v5.T15.jepa_needed|text]], via J-r0_nojepa).",
                 "'Long horizon': a flight lasts about 500–580 s from entry interface, and every plan runs to the "
                 "drogue crossing (`plan_v6.md` §4d at `872394c`). 'Unmodeled dynamics': A256's four atmospheres "
                 "(density ×0.88, ×1.12, and ×0.78 with L/D ×0.80), DS1's altitude-varying density and "
                 "AS1's published Orion aerodynamics. No controller's model is told about any of them."],
             where=[f"T15: {where_v5('T15_is_jepa_needed')}, written by {A5}; v4's questions: §6."],
             qual=[]),
        dict(n=2, short="six studies and the arms compared", verdict="supports", studies="v1–v6",
             quote="Across six studies on an Orion class simulator, we compare a physics informed JEPA model against "
                   "classical guidance laws, explicit online estimation under the same planner, and four neural "
                   "dynamics models trained without a JEPA objective, and a two-stage staging control.",
             why="Six studies (v1–v6) flew these arms. 'The JEPA model' means different trainings in different "
                 "comparisons, and the abstract does not say which.",
             ev=["Classical guidance: the simulator's predictor-corrector `classical` (v1–v5) and two published "
                 "laws tuned on DEV48, FNPEG (Lu 2014) and PredGuid (Bairstow 2006) (v5 E1). Explicit online "
                 "estimation: `mppi_filtered`, the same MPPI planning through the classical physics model with FNPEG's "
                 "filtered density and lift scales (v5 E2).",
                 "Four no-JEPA dynamics models (v5 E3), each sized to R0's [[v5.T09.r0_nojepa.cuda.params|int]] "
                 "parameters: `r0_nojepa` (R0's architecture), `gru_direct` ([[v5.T09.gru_direct.cuda.params|int]]), "
                 "`mlp_direct` ([[v5.T09.mlp_direct.cuda.params|int]]) and `gru_pi` "
                 "([[v5.T09.gru_pi.cuda.params|int]]). The staging control `r0_staged` (v6 part A) has "
                 "[[v5x.staged.train.seed0.params|int]] parameters per seed; its A256 flights: "
                 "[[v6.flights.A256.r0_staged.4.5g|ofn]]."],
             where=["The arms' definitions and cells: §7.2, §7.5 (v5) and §8.1 (v6)."],
             qual=["'The physics informed JEPA model' is `v2single` (v3's v2, member 0, "
                   "[[v5.T09.v2single.cuda.params|int]] parameters) in every comparison with classical laws and "
                   "estimation (claims 6–8). It is R0 (v4's single-member retraining) in the no-JEPA and staging "
                   "comparisons (claims 9–13). Both are the same family, trained separately."]),
        dict(n=3, short="the learned model, not the planner or ensembling", verdict="supports", studies="v3, v4",
             quote="Controlled ablations show that closed loop accuracy comes from the learned model rather than the "
                   "planner or ensembling,",
             why="With the planner held fixed, v2's learned model adds about 60 pp of success@5km over nominal physics, "
                 "and 71 pp over its own physics prior. The five-member ensemble adds nothing measurable.",
             ev=["Planner against model (v4 RQ1, A256 at 4.5 g, success@5km): P2, v2 − MPPI on nominal physics, "
                 "is [[v4.P2|pp2ci]] (met, seeds holding [[v4.P2|seeds]]). P5, v2 − MPPI on v2's own physics prior, is "
                 "[[v4.P5|pp2ci]] (met). P1, MPPI on nominal physics − the classical controller, is "
                 "[[v4.P1|pp2ci]] (an estimate): the planner alone does not help, pooled.",
                 "Ensembling: v3's C7 (ensemble − its single member, success@5km) is [[v3.C7|pp2ci]], not met. "
                 "v4's re-score on log miss is [[v4.T13.log_miss.all.diff|l3]] (interval "
                 "[[v4.T13.log_miss.all.ci_lo|l3]] to [[v4.T13.log_miss.all.ci_hi|l3]])."],
             where=[f"{where_v4('T05_criteria', 'T04_rq1_paired_differences', 'T13_ensemble_rescore')}, written by "
                    f"{A4}; v3: {where_v3('T05_criteria')}, written by {A3}. {fig('v4:F11_gap_decomposition')}, "
                    f"{fig('v3:F12_paired_differences')}."],
             qual=["P1 depends on the atmosphere. In nominal air MPPI on nominal physics is "
                   "[[v4.T04.P1.success5.nominal|pp2ci]] ahead of the classical controller, and in thin air "
                   "[[v4.T04.P1.success5.mismatch|pp2ci]]; in dense air it is [[v4.T04.P1.success5.mismatch_high|pp2ci]]. "
                   "'Rather than the planner' holds pooled and when the model is wrong; in nominal air the planner "
                   "carries the gain (v4 T06).",
                   "'Closed loop accuracy' here is the landing rate at 4.5 g on A256, with v2 being v3's five-member "
                   "ensemble."]),
        dict(n=4, short="long training horizons and model size", verdict="supports, qualified", studies="v4",
             quote="with long training horizons and model size driving the gains",
             why="v4's ablations find both necessary. They also find the 64-dim latent necessary, and no single change "
                 "sufficient.",
             ev=["Each is R0 with one change, minus R0, in mean log miss on A256. R0 trained at v1's horizons "
                 "(A4_train_T24): [[v4.A4_train_T24|l3ci]], met. Smaller models: about 250k parameters "
                 "[[v4.A7a_size_250k|l3ci]], about 33k [[v4.A7b_size_33k|l3ci]], both met; the size curve is met "
                 "(entry `size`)."],
             where=[f"{where_v4('T08_ablations', 'T05_criteria')}, written by {A4}; the variants' "
                    "`02_models/<variant>/seed_<k>/variant.json` on Drive. "
                    f"{fig('v4:F13_ablation_forest')}, {fig('v4:F14_size_curve')}."],
             qual=["A 32-dim latent (A6_latent_32) is also necessary: [[v4.A6_latent_32|l3ci]], met. Removing the "
                   "measured-aero inputs (A1b) raises the miss by [[v4.A1b_no_measured_aero|l3ci]] but holds in only "
                   "[[v4.A1b_no_measured_aero|seeds]] seeds (not met). No single change added to v1 is sufficient (B1–B3). So horizons and size "
                   "are two of the three changes v4 found necessary."]),
        dict(n=5, short="within 5 pp of a true-physics ceiling", verdict="supports, qualified", studies="v4",
             quote="and bringing one model within 5 percentage points of a true physics ceiling.",
             why="P3 is met: MPPI on the true physics minus v2 stays within ±5 pp (90% CI) in every atmosphere.",
             ev=["P3, mppi_truth − v2 in success@5km: nominal [[v4.T04.P3.success5.nominal|pp2ci]], thin "
                 "[[v4.T04.P3.success5.mismatch|pp2ci]], dense [[v4.T04.P3.success5.mismatch_high|pp2ci]], out of "
                 "range [[v4.T04.P3.success5.out_of_range|pp2ci]] (95% intervals; the criterion reads 90%); pooled "
                 "[[v4.T04.P3.success5.all|pp2ci]]."],
             where=[f"{where_v4('T04_rq1_paired_differences', 'T06_gap_decomposition')}, written by {A4}. "
                    f"{fig('v4:F11_gap_decomposition')}."],
             qual=["'One model' is v2, v3's five-member ensemble, at 4.5 g on A256.",
                   "The 'true physics ceiling' is the classical controller's own physics model given each flight's true "
                   "parameters, under the same MPPI. On mean log miss v2 misses less than it (ceiling − v2 "
                   "[[v4.T06.4.5g.log_miss.all.ceiling_truth_minus_v2|l3]], T06), so it is a ceiling on landing rate, "
                   "not on precision."]),
        dict(n=6, short="matches the strongest classical law on landing rate", verdict="qualifies", studies="v5",
             quote="Against tuned classical laws, the JEPA model matches the strongest classical law on landing rate "
                   "across atmospheric errors",
             why="v5 shows no detectable difference in landing rate between v2single and FNPEG; it does not show that "
                 "they match. FNPEG also lands about three times closer.",
             ev=["G1, v2single − FNPEG in success@5km on A256 at 4.5 g: [[v5.G1|pp2ci]], not met. By atmosphere: "
                 "nominal [[v5.T04.G1.success5.nominal|pp2ci]], thin [[v5.T04.G1.success5.mismatch|pp2ci]], dense "
                 "[[v5.T04.G1.success5.mismatch_high|pp2ci]], out of range [[v5.T04.G1.success5.out_of_range|pp2ci]]. "
                 "At FNPEG's own realised load (G4): [[v5.G4|pp2ci]]. Under density shear (DS1, D1): "
                 "[[v5.D1|pp2ci]], and on one GRAM-like profile [[v5.T13.D1.per.gram_like|pp2]]."],
             where=[f"{where_v5('T05_criteria', 'T04_rq1_paired_differences', 'T13_ds1_density_shear')}, written by "
                    f"{A5}; flights `ReEntryAI_jepa_v5/04_flights/results/A256/fnpeg/` and "
                    f"`ReEntryAI_jepa_v3/04_flights/results/v2single/4.5g/`. {fig('v5:F01_success_by_arm')}, "
                    f"{fig('v5:F02_success_vs_load')}."],
             qual=["'Matches' rests on intervals that include 0. G1 is a superiority criterion, and no equivalence test "
                   "against FNPEG was run. 'Not detectably different' is what v5 shows. D1's interval reaches 0 from "
                   "below.",
                   "On miss distance FNPEG is far ahead. v2single − FNPEG in mean log miss is "
                   "[[v5.T04.G1.log_miss.all|l3ci]], so v2single's geometric-mean miss is "
                   "[[v5.T04.G1.log_miss.all|ratio]] FNPEG's."]),
        dict(n=7, short="+37.5 pp under unmodeled vehicle aerodynamics", verdict="supports, qualified", studies="v5",
             quote="and beats it by 37.5 percentage points under unmodeled vehicle aerodynamics,",
             why="A1 is met. Both arms collapse on AS1, though, and explicit estimation lands more than the JEPA model "
                 "there.",
             ev=["A1, v2single − FNPEG in success@5km on AS1 (the published Orion aerodynamics, which no controller "
                 "is told): [[v5.A1|pp2ci]], met. Per vehicle: `bibb_ld` [[v5.T14.A1.per.bibb_ld|pp2]], `bibb_ld_cd` "
                 "[[v5.T14.A1.per.bibb_ld_cd|pp2]]. On the reachable conditions (A1-reach): [[v5.A1-reach|pp2ci]]."],
             where=[f"{where_v5('T05_criteria', 'T14_as1_aero_sensitivity', 'T14b_as1_vs_a256')}, written by {A5}; "
                    "flights `ReEntryAI_jepa_v5/04_flights/results/AS1/<arm>/`."],
             qual=["Both arms lose most of their landings. v2single lands [[v5.T14b.v2single.AS1_success5|pct2]] on AS1 "
                   "against [[v5.T14b.v2single.A256_success5|pct2]] on the same cases in nominal air; FNPEG lands "
                   "[[v5.T14b.fnpeg.AS1_success5|pct2]] against [[v5.T14b.fnpeg.A256_success5|pct2]].",
                   "Explicit estimation under the same planner lands [[v5.T14b.mppi_filtered.AS1_success5|pct2]] on "
                   "AS1. A3 (v2single − mppi_filtered) is [[v5.A3|pp2ci]], an estimate."]),
        dict(n=8, short="behind only on the shortest target", verdict="supports, qualified", studies="v5",
             quote="falling behind only on the shortest orbital return target where classical guidance exceeds the g "
                   "load limit to land.",
             why="On ORB-1 the whole deficit sits on target 0, where FNPEG exceeds 4.5 g. Part of that deficit "
                 "remains on cases that can be flown within the limit.",
             ev=["Q3a, v2single − FNPEG in success@5km on ORB-1 block 1: [[v5.Q3a|pp2ci]] pooled, not met. On "
                 "target 0 alone: [[v5.T08b.Q3a.target_0|pp2ci]] (v2single [[v5.T08b.Q3a.target_0.a|pct2]], FNPEG "
                 "[[v5.T08b.Q3a.target_0.b|pct2]]). Targets 1 and 2: [[v5.T08b.Q3a.target_1|pp2]] and "
                 "[[v5.T08b.Q3a.target_2|pp2]].",
                 "FNPEG on target 0 has a mean peak load of [[v5.T08.ORB1.fnpeg.target0.peak_g_mean|g]] and a maximum "
                 "of [[v5.T08.ORB1.fnpeg.target0.peak_g_max|g]]. Its target-0 landings that are within 5 km and stay at "
                 "or below 4.6 g: [[v5.T08.ORB1.fnpeg.target0.success_5km_load|pct2]]. Counting only such landings, "
                 "Q3a becomes [[v5.T08b.Q3a.load_ok|pp2ci]]."],
             where=[f"{where_v5('T05_criteria', 'T08_rq4_orb1', 'T08b_rq4_q3_sensitivity')}, written by {A5}; flights "
                    f"`ReEntryAI_jepa_v5/04_flights/results/ORB1/<arm>/`. {fig('v5:F07_orb1_miss_cdf')}, "
                    f"{fig('v5:F08_g_duration')}."],
             qual=["On the 677 load-feasible cases (4.5 g at constant bank), v2single is still behind FNPEG: "
                   "[[v5.T08b.Q3a.feasible|pp2ci]]. Targets 1 and 2 show no difference, so this deficit sits on "
                   "target 0's feasible cases (an inference from these rows). FNPEG's load exceedance does not explain "
                   "all of target 0.",
                   "Against PredGuid, Q3b is [[v5.Q3b|pp2ci]], and counting only landings at or below 4.6 g it is "
                   "still [[v5.T08b.Q3b.load_ok|pp2ci]]. The sentence holds for FNPEG, the strongest law, not for "
                   "PredGuid.",
                   "No arm meets the Orion-style accuracy requirement on block 1 (Q1: the 90% lower bound on "
                   "P(success@10km) must reach 0.99865). FNPEG reaches [[v5.T08.ORB1.fnpeg.all.requirement_lcb|p5]] and "
                   "v2single [[v5.T08.ORB1.v2single.all.requirement_lcb|p5]]. Block 1 is 1,000 of ORB-1's 3,000 "
                   "cases."]),
        dict(n=9, short="removing JEPA training: +18% miss", verdict="supports, qualified", studies="v5, v6",
             quote="Removing the JEPA objective from the same transformer increases miss distance by 18 percent.",
             why="J-r0_nojepa is met: the geometric-mean miss is ×1.18. The 18% is on geometric-mean miss, not "
                 "landing rate, and the two trainings differ in more than the loss.",
             ev=["J-r0_nojepa, r0_nojepa − R0 in mean paired log miss on A256 at 4.5 g: [[v5.J-r0_nojepa|l3ci]], "
                 "met, seeds holding [[v5.J-r0_nojepa|seeds]]. That is a geometric-mean miss of [[v5.J-r0_nojepa|ratio]] R0's. By atmosphere: "
                 "nominal [[v5.T06.J-r0_nojepa.log_miss.nominal|l3ci]], thin [[v5.T06.J-r0_nojepa.log_miss.mismatch|l3ci]], "
                 "dense [[v5.T06.J-r0_nojepa.log_miss.mismatch_high|l3ci]], out of range "
                 "[[v5.T06.J-r0_nojepa.log_miss.out_of_range|l3ci]].",
                 "v6 re-derived the same edge from the flights, with the clustered bootstrap: "
                 "[[v5x.staged.A256.log_miss.edge|l3ci]]."],
             where=[f"{where_v5('T05_criteria', 'T06_rq2_vs_r0')}, written by {A5}; flights "
                    "`ReEntryAI_jepa_v4/04_flights/results/R0/4.5g/` and "
                    "`ReEntryAI_jepa_v5/04_flights/results/A256/r0_nojepa/`. v6: "
                    f"{prov6('partA_comparisons')}, written by {at_v6a(11)}. {fig('v5:F03_rq2_forest')}."],
             qual=["'18 percent' is the geometric-mean miss (mean log miss). Landing rate does not change: R0 "
                   "[[v5.T01.A256.R0.all.success_5km|pct2]], r0_nojepa [[v5.T01.A256.r0_nojepa.all.success_5km|pct2]].",
                   "'The same transformer' is right: both are R0's architecture. The trainings differ in more than the "
                   "loss. R0's stage 1 runs [[v5x.staged.stage1.seed0.R0_steps|int]] steps at lr "
                   "[[v5x.staged.stage1.seed0.R0_lr|n4]] with latent prediction plus SIGReg, then a frozen-encoder "
                   "prober stage. r0_nojepa trains end to end for [[v5x.staged.stage1.seed0.r0_nojepa_steps|int]] "
                   "steps at lr [[v5x.staged.stage1.seed0.r0_nojepa_lr|n4]] (seed 0; every seed in §8.4). Every E3 "
                   "learning-rate pilot chose ×3, the top of its grid (entry E3-lr)."]),
        dict(n=10, short="the staging control and heating", verdict="supports, qualified", studies="v6 (provisional)",
             quote="A staging control confirms that both this precision gain and the steeper drop in landing rate "
                   "under vehicle mismatch come from the objective rather than encoder freezing, with no change in "
                   "capsule heating.",
             why="Part A's decision rule puts r0_staged on r0_nojepa's side for both: the A256 precision and the AS1 "
                 "landing. 'The objective' has to be read as the stage-1 objective with its stage-1 training. Heating "
                 f"changes by at most {HW['far_pct']} in median.",
             ev=["A256 precision: r0_staged closes [[v5x.staged.A256.log_miss.gap_closed|logci]] of the r0_nojepa "
                 "→ R0 gap (1 = like R0, 0 = like r0_nojepa). r0_staged − R0 is "
                 "[[v5x.staged.A256.log_miss.staged_vs_R0|l3ci]] (seeds holding [[v5x.staged.A256.log_miss.staged_vs_R0|seeds]]), and r0_staged − r0_nojepa is "
                 "[[v5x.staged.A256.log_miss.staged_vs_nojepa|l3ci]]. The study's decision: "
                 "“[[v5x.staged.decision.A256_precision|text]]”.",
                 "AS1 landing: the gap closed is [[v5x.staged.AS1.success5.gap_closed|logci]]. The edge r0_nojepa − "
                 "R0 is [[v5x.staged.AS1.success5.edge|pp2ci]], r0_staged − R0 is "
                 "[[v5x.staged.AS1.success5.staged_vs_R0|pp2ci]], and r0_staged − r0_nojepa is "
                 "[[v5x.staged.AS1.success5.staged_vs_nojepa|pp2ci]]. The study's decision: "
                 "“[[v5x.staged.decision.AS1_landing|text]]”. The 'steeper drop': from A256 to AS1, R0 loses "
                 "[[v5.T14b.R0.change_pp|pp2]] and r0_nojepa [[v5.T14b.r0_nojepa.change_pp|pp2]].",
                 "Heating under the true air (C1), median paired ratios across 12 comparisons. For example, A256 "
                 "r0_staged/R0 heat load is [[v6.heat.4.5g.A256.r0_staged_over_R0.heat_load_true.median_ratio|r5ci]] "
                 "and peak heat rate [[v6.heat.4.5g.A256.r0_staged_over_R0.peak_qdot_true.median_ratio|r5ci]]."],
             where=[f"Part A: {prov6('partA_comparisons', 'partA_decision', 'partA_stage1')}, written by {at_v6a(11)}. "
                    f"C1: {prov6('partC1_heating')}, written by {at_v6a(15)}. Flights "
                    f"{dpath('ReEntryAI_jepa_v6/04_flights/results/A256/r0_staged/4.5g')} and `.../AS1/r0_staged/4.5g`, "
                    f"flown by {at_v6('3')}; the frozen world models "
                    f"{dpath('ReEntryAI_jepa_v6/02_models/r0_staged/seed_0/model.json')} (seeds 0–4), trained by "
                    f"{at_v6('2')}. {fig('v6:partA_objective_or_recipe')}, {fig('v6:partC1_heating')}."],
             qual=["Provisional. v6's analysis never wrote to Drive; these numbers are the study's notebook run by the "
                   "ledger (§8.3). v6 is exploratory: it was added after v5's pre-registration.",
                   "'From the objective' means the stage-1 objective together with its stage-1 training "
                   "(`plan_v6.md` §8.3). r0_staged reuses r0_nojepa's stage 1, which differs from R0's in loss, "
                   "steps and learning rate (claim 9). 'Encoder freezing' understates what r0_staged copies: freezing "
                   "plus R0's whole stage-2 prober recipe (6,000 steps, batch 512, curriculum 16/32/48; `plan_v6.md` §2).",
                   f"'No change in heating': every median paired ratio lies within {HW['far_pct']} of 1; the farthest is "
                   f"[[{HW['far']}|r5ci]] ({HW['far_label']}). {HW['n_excl_word']} of the {HW['n']} 95% "
                   f"intervals exclude 1, each by at most {HW['excl_pct']} (§8.6). Heating is not in the planner's "
                   "cost and sits far below its limit (`plan_v6.md` §4c). DS1 has no edge to split: "
                   "[[v5x.staged.DS1.log_miss.edge|l3ci]]."]),
        dict(n=11, short="the edge within the first 30 s of prediction", verdict="supports, qualified",
             studies="v6 (provisional)",
             quote="Moreover, this edge appears within the first 30 seconds of prediction rather than growing over "
                   "long horizons.",
             why="Part D's rule reads 'front-loaded'. With 6 learned steps of 5 s, the plans already show the full "
                 "edge. '30 seconds of prediction' means 30 s of learned rollout inside each plan, not open-loop "
                 "prediction.",
             ev=["κ(6) = [[v6.horizon.kappa.L6|logci]], positive in [[v6.horizon.kappa.L6|seeds]] seeds. The study's "
                 "decision: “[[v6.horizon.decision|text]]”. Its “4 of 5 seeds” is the rule's threshold, a fixed "
                 "phrase of the decision text (`jepa/analysis_v6.py` line 427 at `872394c`), not the count. "
                 "ρ(6) = [[v6.horizon.rho.L6|logci]] is the share of "
                 "the full-horizon edge already reached at L = 6; σ(6) = [[v6.horizon.sigma.L6|logci]] is the "
                 "share of the learned models' gain over physics.",
                 "The edge itself: Δ(6) [[v6.horizon.delta.L6|l3ci]], Δ(24) [[v6.horizon.delta.L24|l3ci]], "
                 "Δ(48) [[v6.horizon.delta.L48|l3ci]], full [[v6.horizon.delta.full|l3ci]]. No level plans "
                 "blind (entry `v6.horizon.noblind`, §8.7)."],
             where=[f"{prov6('partD_kappa', 'partD_delta', 'partD_decision', 'partD_gain_over_filtered')}, written by "
                    f"{at_v6a(17)}; flights {dpath('ReEntryAI_jepa_v6/04_flights/results/A256/R0@L6/4.5g')} and the "
                    f"other `<arm>@L<L>` folders, flown by {at_v6('5')}. {fig('v6:partD_horizon')}."],
             qual=["The hybrid plan predicts L steps with the learned model, then `mppi_filtered`'s physics to the drogue. "
                   "κ(24) [[v6.horizon.kappa.L24|logci]] and κ(48) [[v6.horizon.kappa.L48|logci]] cover 0. The "
                   "slope of κ against log L, [[v6.horizon.kappa_slope_logL|logci]], is descriptive.",
                   "Part of the 30 s edge is the no-JEPA model hurting the plan. At L = 6, R0's model beats physics "
                   "alone ([[v6.horizon.gain.R0.L6|l3ci]]) and r0_nojepa's is worse than physics alone "
                   "([[v6.horizon.gain.r0_nojepa.L6|l3ci]]).",
                   "Open loop points the other way. From entry, R0's predicted drogue point is off by "
                   "[[v6.openloop.R0.full.median_err_km|km]] against r0_nojepa's "
                   "[[v6.openloop.r0_nojepa.full.median_err_km|km]]. Across model-seeds, larger open-loop state error "
                   "went with lower closed-loop miss: Spearman ρ [[v6.horizon.mech.spearman.L6|log]] at L = 6, "
                   "[[v6.horizon.mech.spearman.L24|log]] at 24, [[v6.horizon.mech.spearman.L48|log]] at 48. The edge "
                   "is not explained by better prediction.",
                   "`r0_staged` at L = 48 is not flown (phase 7, a secondary arm)."]),
        dict(n=12, short="a plain recurrent network matches the JEPA reference", verdict="qualifies", studies="v5",
             quote="Even so, a plain recurrent network matches the JEPA reference model on standard tests,",
             why="J-gru_direct is not met. Its interval includes 0 but is wide, and no equivalence test was run for "
                 "gru_direct.",
             ev=["J-gru_direct, gru_direct − R0 in mean log miss on A256 at 4.5 g: [[v5.J-gru_direct|l3ci]], holds "
                 "in [[v5.J-gru_direct|seeds]] seeds. As a geometric-mean miss ratio that is [[v5.J-gru_direct|ratioci]]. Landing rate: "
                 "gru_direct [[v5.T01.A256.gru_direct.all.success_5km|pct2]], R0 [[v5.T01.A256.R0.all.success_5km|pct2]]."],
             where=[f"{where_v5('T05_criteria', 'T06_rq2_vs_r0', 'T01_metrics_by_arm')}, written by {A5}; flights "
                    f"`ReEntryAI_jepa_v5/04_flights/results/A256/gru_direct/`. {fig('v5:F03_rq2_forest')}."],
             qual=["'Matches' should read 'is not detectably worse'. The interval allows anything from 26% less to 11% "
                   "more miss than R0. v5's equivalence test (J-equiv) was run for r0_nojepa only.",
                   "By atmosphere: in dense air gru_direct misses more ([[v5.T06.J-gru_direct.log_miss.mismatch_high|l3ci]]), "
                   "and out of range it misses less ([[v5.T06.J-gru_direct.log_miss.out_of_range|l3ci]]). 'Standard "
                   "tests' are A256: v3's 64 cases in four atmospheres."]),
        dict(n=13, short="it lands more often under vehicle mismatch", verdict="supports", studies="v5",
             quote="lands more often under vehicle mismatch,",
             why="On AS1 gru_direct lands about 18 pp more often than R0. This is an estimate, not a criterion.",
             ev=["T16, R0 − gru_direct in success@5km on AS1: [[v5.T16.AS1.gru_direct.success5|pp2ci]]. gru_direct "
                 "lands [[v5.T16.AS1.gru_direct.success5.arm|pct2]], R0 [[v5.T16.AS1.gru_direct.success5.R0|pct2]] "
                 "(128 paired flights)."],
             where=[f"{where_v5('T16_e3_robustness')}, written by {A5}; flights "
                    "`ReEntryAI_jepa_v5/04_flights/results/AS1/gru_direct/` and `.../AS1/R0/`."],
             qual=["r0_nojepa lands even more often on AS1 ([[v5.T16.AS1.r0_nojepa.success5.arm|pct2]]). On AS1's miss "
                   "distance, gru_direct − R0 covers 0 (T16, R0 − arm: "
                   "[[v5.T16.AS1.gru_direct.log_miss|l3ci]])."]),
        dict(n=14, short="five times faster on a GPU", verdict="supports, qualified", studies="v5",
             quote="and plans five times faster on a GPU.",
             why="On the L4 GPU, gru_direct's median planning time per decision is about a fifth of the R0 "
                 "architecture's.",
             ev=["T09, median ms per decision on the L4 GPU: gru_direct [[v5.T09.gru_direct.cuda.ms_median|ms]], "
                 "r0_nojepa (R0's architecture and parameter count) [[v5.T09.r0_nojepa.cuda.ms_median|ms]], v2single "
                 "[[v5.T09.v2single.cuda.ms_median|ms]]. The ratio is about ×5.1 (computed here from the two "
                 "medians)."],
             where=[f"{dpath('ReEntryAI_jepa_v5/01_checks/compute_per_decision.csv')}, written by "
                    f"{nbc('v5n', 'Compute per decision')}; {where_v5('T09_rq5_compute')}, written by {A5}."],
             qual=["R0 itself was not timed; r0_nojepa stands in. Each arm flew one flight. At the 99th percentile the "
                   "times are gru_direct [[v5.T09.gru_direct.cuda.ms_p99|ms]] and r0_nojepa "
                   "[[v5.T09.r0_nojepa.cuda.ms_p99|ms]]. On one CPU thread the times are "
                   "[[v5.T09.gru_direct.cpu.ms_median|ms]] and [[v5.T09.r0_nojepa.cpu.ms_median|ms]]."]),
        dict(n=15, short="the summary sentence", verdict="supports, qualified", studies="v3–v6",
             quote="These results show when world models beat classical guidance, when the JEPA objective helps, and "
                   "when simpler models or online filters suffice.",
             why="Each part of the sentence is backed: AS1 for world models, A256 precision for JEPA training, G5 and "
                 "A3 for filters. Results that cut against the reading are listed below.",
             ev=["World models beat classical guidance on AS1 (A1) and beat PredGuid on A256 (G2, [[v5.G2|pp2ci]]). They "
                 "do not beat FNPEG on A256 (G1) or on ORB-1 (Q3a). With the architecture fixed, JEPA training helps "
                 "A256 precision (J-r0_nojepa), and v6 ties that edge to stage 1 (claim 10).",
                 "Online filters are enough on A256: G5, v2single − mppi_filtered, is [[v5.G5|pp2ci]], not met. "
                 "On AS1, A3 favours mppi_filtered (an estimate, claim 7)."],
             where=["The rows below and claims 6–14."],
             qual=["See 'Results the abstract leaves out', directly below."]),
    ]


LEFT_OUT = [
    ("`mlp_direct` is more precise than the JEPA reference on A256 and collapses on AS1",
     "contradicts", "v5",
     "J-mlp_direct, mlp_direct − R0 in mean log miss on A256: [[v5.J-mlp_direct|l3ci]], so its geometric-mean miss "
     "is [[v5.J-mlp_direct|ratio]] R0's. This is the reverse of the criterion's direction (contradicted, seeds holding [[v5.J-mlp_direct|seeds]]). "
     "On AS1 it lands [[v5.T16.AS1.mlp_direct.success5.arm|pct2]] against R0's "
     "[[v5.T16.AS1.mlp_direct.success5.R0|pct2]]. A plain feed-forward model with no JEPA training is more precise "
     "than the JEPA reference on the standard suite: on A256, a learned model without JEPA training can be more "
     "precise than R0. This bears on the abstract's last sentence (claim 15)."),
    ("Part B (v6), the g-limit sweep: inconclusive", "not in the abstract", "v6",
     "Δ(g) = r0_nojepa − R0 in log miss: 3.5 g [[v6.gsweep.delta.r0_nojepa.3.5g|l3ci]], 4.5 g "
     "[[v6.gsweep.delta.r0_nojepa.4.5g|l3ci]], 8 g [[v6.gsweep.delta.r0_nojepa.8g|l3ci]]. The interaction "
     "Δ(3.5) − Δ(8) is [[v6.gsweep.interaction.r0_nojepa|l3ci]]. The study's decision: "
     "“[[v6.gsweep.decision|text]]”. The edge is not shown to hold at 8 g, so no 'across load limits' "
     "wording is earned (§8.5, " + fig("v6:partB_g_limit_sweep") + ")."),
    ("The open-loop mechanism runs against the learned model's prediction", "not in the abstract", "v4, v5, v6",
     "Across model-seeds in v6, larger open-loop state error went with lower closed-loop miss (claim 11). v5's J-mech is "
     "an estimate ([[v5.J-mech|log]]), and v4's M reports a positive ρ ([[v4.M|log]]) across its ablation models. "
     "The planner's gain is not a "
     "simple function of open-loop prediction quality."),
    ("v3's comparison with classical guidance was load-matched only roughly", "not in the abstract", "v3, v4",
     "C3 (v2 − classical mean peak g ≤ +0.5 g in every atmosphere): [[v3.C3|text]]. v4 matched the load per "
     "condition (L1 [[v4.L1|text]]), and v2 still beat classical at the same load (L2 [[v4.L2|pp2ci]])."),
]


def claims_section(w: float) -> List:
    s = [H1("0. The abstract, claim by claim")]
    s.append(P("The abstract is split into the claims it makes. For each claim: the verbatim words, a verdict, the "
               "evidence (every number keyed to its ledger ID), where the evidence is (notebook cells with GitHub and "
               "Colab links, Drive files with their Colab paths, figures), and what qualifies it. 'Results the abstract "
               "leaves out' lists findings that bear on the abstract but appear in no sentence of it. The study "
               "sections (3–8) open with a box that points back here."))
    box = [P(f"{TITLE} {SUBTITLE}", "boxhead"),
           P("Rishab Kokate, Department of Computer Science, Rutgers University, New Brunswick, NJ, USA", "box"),
           P(esc(ABSTRACT), "box"),
           P("(The abstract, verbatim. It is not in any repository file. The paper session's sections/00_abstract.tex of "
             "2026-11-27 is an older, different text.)", "caption")]
    s.append(X.boxed(box, w))
    CL = claims()
    for c in CL:
        if c["quote"] not in ABSTRACT:
            raise SystemExit(f"explainer_v1_v6: claim {c['n']}'s quote is not verbatim in the abstract")
    rows = [head_row(["#", "Claim (the abstract's words, shortened)", "Verdict", "Studies", "In one line"])]
    for c in CL:
        rows.append([C(str(c["n"])), C(esc(c["short"])), C(vtag(c["verdict"])), C(esc(c["studies"])), C(c["why"])])
    for t, v, st, _ in LEFT_OUT:
        rows.append([C("–"), C(t), C(vtag(v)), C(esc(st)), C("see 'Results the abstract leaves out'")])
    s += [tbl(rows, [0.04 * w, 0.24 * w, 0.13 * w, 0.1 * w, 0.49 * w]),
          cap("The verdicts in one table. Claims 10 and 11 rest on v6, whose numbers are provisional (the study's "
              "analysis notebook run by the ledger, §8.3).")]
    for c in CL:
        head = [P(f"Claim {c['n']}. {esc(c['short'][0].upper() + c['short'][1:])}", "h2"),
                P(f"“<i>{esc(c['quote'])}</i>”", "box"),
                P(f"**Verdict: {vtag(c['verdict'])}.** {c['why']} <font color='#52606d'>(Studies: "
                  f"{esc(c['studies'])}.)</font>")]
        s.append(KeepTogether(head))
        for e in c["ev"]:
            s.append(B(e))
        for e in c["where"]:
            s.append(B("**Where:** " + e))
        for e in c["qual"]:
            s.append(B("**Qualifies it:** " + e))
    s.append(H2("Results the abstract leaves out"))
    for t, v, st, text in LEFT_OUT:
        s.append(B(f"**{t}** ({vtag(v)}; {esc(st)}). {text}"))
    return s


# --------------------------------------------------------------------------------------------------------------------
# Framing boxes for the study sections (only numbers already keyed in section 0)
# --------------------------------------------------------------------------------------------------------------------

FRAMING = {
    "v1": [("not in the abstract", "None of the abstract's claims rests on v1. On 16 cases at an 8 g limit, the learned "
                                   "planner matched the classical controller's rate of landing within 25 km (v1's measure) "
                                   "in nominal air and did better in thinner air (the closed-loop table below). That makes v1 the starting point; v3 repeats the comparison "
                                   "properly.")],
    "v2": [("supports", "Claim 3, early: criteria 2 and 3 show that v2's gain over v1-wide on open-loop prediction is "
                        "the model's, not the data's."),
           ("qualifies", "Criterion 5 failed: v2 did not land within 25 km in 95% of flights under every truth, at 8 g. "
                         "The abstract does not rely on v2.")],
    "v3": [("supports", "Claim 3, 'rather than ensembling': C7 is not met ([[v3.C7|pp2ci]]). The five-member ensemble "
                        "shows no measurable gain over its single member, so v4 and v5 use one member."),
           ("supports", "Claim 2: v2 beats the simulator's classical predictor-corrector at 4.5 g (C2, met). That "
                        "comparison is the basis for v4's 'learned model, not the planner'."),
           ("qualifies", "C3 is not met: v2's mean peak load is up to 0.56 g above classical's (dense air), past the "
                         "criterion's +0.5 g (entry C3). v4 (L1, L2) and v5 (G4) match the load per condition "
                         "('Results the abstract leaves out').")],
    "v4": [("supports", "Claim 3: with the planner fixed, the learned model adds [[v4.P2|pp2ci]] over nominal physics "
                        "(P2) and [[v4.P5|pp2ci]] over its own physics prior (P5)."),
           ("supports, qualified", "Claim 4: long training horizons (A4) and model size (A7a, A7b) are necessary, but "
                                   "so is the 64-dim latent (A6, [[v4.A6_latent_32|l3ci]])."),
           ("supports, qualified", "Claim 5: P3 is within ±5 pp of MPPI on the true physics in every atmosphere. "
                                   "The 'ceiling' is a ceiling on landing rate, not on precision.")],
    "v5": [("qualifies", "Claim 6: G1 [[v5.G1|pp2ci]] and G4 show no detectable difference from FNPEG, not a match. "
                         "FNPEG's geometric-mean miss is far smaller."),
           ("supports, qualified", "Claims 7 and 8: A1 [[v5.A1|pp2ci]] on AS1; Q3a [[v5.Q3a|pp2ci]] on ORB-1, all of "
                                   "it on target 0."),
           ("supports, qualified", "Claim 9: J-r0_nojepa [[v5.J-r0_nojepa|l3ci]], a ×1.18 geometric-mean miss."),
           ("qualifies", "Claim 12: gru_direct is not detectably worse than R0 on A256, which the abstract calls "
                         "'matches'."),
           ("supports", "Claim 13: gru_direct lands more often than R0 on AS1 (an estimate, not a criterion)."),
           ("supports, qualified", "Claim 14: gru_direct plans about five times faster on the GPU than R0's "
                                   "architecture; R0 itself was not timed (r0_nojepa stands in)."),
           ("contradicts", "The reading that JEPA training gives the best precision: mlp_direct beats R0 on A256 "
                           "([[v5.J-mlp_direct|l3ci]]) and collapses on AS1. No arm meets ORB-1's accuracy "
                           "requirement.")],
    "v6": [("supports, qualified", "Claim 10 (part A): r0_staged stays on r0_nojepa's side for both the A256 precision "
                                   "(gap closed [[v5x.staged.A256.log_miss.gap_closed|logci]]) and the AS1 landing "
                                   "(gap closed [[v5x.staged.AS1.success5.gap_closed|logci]]). C1's median heating "
                                   "ratios stay within {far_pct} of 1."),
           ("supports, qualified", "Claim 11 (part D): κ(6) [[v6.horizon.kappa.L6|logci]], so the edge is "
                                   "front-loaded. The open-loop mechanism does not explain it."),
           ("not in the abstract", "Part B (the g-limit sweep) is inconclusive: Δ(8 g) "
                                   "[[v6.gsweep.delta.r0_nojepa.8g|l3ci]] covers 0. Phase 7 is incomplete: r0_staged at "
                                   "L = 48 was not flown.")],
}


def framing_box(study: str, w: float) -> List:
    k0 = len(X.REG.keys)
    items = [P(f"How {study} bears on the abstract (section 0)", "boxhead")]
    for v, t in FRAMING[study]:
        t = t.replace("{far_pct}", heat_words()["far_pct"]) if "{far_pct}" in t else t
        items.append(B(f"{vtag(v)}: {t}"))
    if len(X.REG.keys) != k0:
        new = list(X.REG.keys)[k0:]
        raise SystemExit(f"explainer_v1_v6: the {study} framing box uses numbers section 0 does not key: {new}")
    return [X.boxed(items, w), Spacer(1, 4)]


def with_box_and_figs(story: List, study: str, w: float, figs: Sequence[Tuple[str, str]] = ()) -> List:
    """A v1-v5 section from explainer_v1_v5, with its framing box after the heading and its Drive figures before its
    source list."""
    story = list(story)
    story[2:2] = framing_box(study, w)
    if figs:
        idx = next((i for i, f in enumerate(story) if str(getattr(f, "text", "")).startswith("Where the numbers in")),
                   len(story))
        if idx < len(story) and isinstance(story[idx - 1], CondPageBreak):
            idx -= 1
        fl = []
        for j, (key, why) in enumerate(figs):           # the heading stays on the page of the first figure
            f = drive_figure(key, w, why)
            fl += [KeepTogether([H2(f"Figures from {study}'s own analysis on Drive")] + f)] if j == 0 else f
        story[idx:idx] = fl
    return story


# --------------------------------------------------------------------------------------------------------------------
# Sections 1-2 with v6 added
# --------------------------------------------------------------------------------------------------------------------

def checks_section6(w: float) -> List:
    s = E5.checks_section(w)
    ch = LG.checks[LG.checks.study == "v6"]
    if len(ch):
        c = ch.result.value_counts().to_dict()
        s.append(B(f"**v6** ({len(ch)} checks: {c.get('same', 0)} the same, {c.get('DIFFERS', 0)} different, "
                   f"{c.get('n/a', 0)} informational). Neither v6 notebook kept outputs in git. Instead, the checks "
                   "compare the GPU notebook's stated design with Drive: flights per phase and arm against "
                   "`00_study/status.json` and the folders, the pinned commit against `RUN_SUMMARY.txt`, the g limits "
                   "and horizon levels against `study_config_v6.json`, the gates' flight counts and results against "
                   "`01_checks/`, and r0_staged's parameter count against `02_models/`. The phase-5 log lines on Drive "
                   "are checked against the ledger. So are the decisions the ledger's executed copy of the analysis "
                   "notebook displays, and that run's tables against the earlier 2026-12-05 run of the same notebook (§8.3)."))
        nd = ch[ch.result == "DIFFERS"]
        for r in nd.itertuples():
            s.append(B(f"v6 difference: {esc(r.check)} — notebook {esc(r.notebook_value)}, ledger "
                       f"{esc(r.ledger_value)}, Drive {esc(r.drive_value)}. {esc(r.note)}"))
        na = ch[ch.result == "n/a"]
        if len(na):
            s.append(B("v6's informational rows: " + "; ".join(f"{esc(r.check)} ({esc(r.note)})"
                                                               for r in na.itertuples()) + "."))
    return s


def map_section6(w: float) -> List:
    s = E5.map_section(w)
    rows = [head_row(["Notebook (branch)", "Experiments it holds", "Commits that wrote data", "Writes to (My Drive)"])]
    rows.append([C(f"{nbc('v6', cell=None, head_too=False)}<br/>(space-jepa6)"),
                 C("v6 notebook 1 (Colab, L4 GPU): gates G1–G5, `r0_staged` training and flights (part A), the "
                   "g-limit sweep (part B), the horizon sweep with the hybrid rollout (part D), open loop"),
                 C("a287b47 (first session, stopped on G1–G3), then 3e68df8 (every later session)"),
                 C("`ReEntryAI_jepa_v6/` (00_study, 01_checks, 02_models/r0_staged, 03_open_loop, 04_flights)", "src")])
    rows.append([C(f"{nbc('v6a', cell=None, head_too=False)}<br/>(space-jepa6)"),
                 C("v6 notebook 2 (local, no GPU): the power check, parts A, B, C1 (heating under the true air) and D, "
                   "the mechanism, the summary"),
                 C("872394c (its file is unchanged since 2374a76); run by the ledger, §8.3"),
                 C("nothing on Drive (writes a local folder); the ledger keeps its tables in "
                   "`paper/ledger/provisional/v6/`", "src")])
    s += [P("v6's two notebooks", "h2t"), tbl(rows, [0.27 * w, 0.37 * w, 0.18 * w, 0.18 * w]),
          cap("v6 reads, read only, v4's R0 and v5's flights and checkpoints (`ReEntryAI_jepa_v4/`, "
              "`ReEntryAI_jepa_v5/`) and the 6,000 training flights (part B's out-of-distribution check).")]
    return s


# --------------------------------------------------------------------------------------------------------------------
# Section 8: v6
# --------------------------------------------------------------------------------------------------------------------

def reading(rid: str) -> str:
    """The 'reading' part of a decision row's note (the paper-wording part is left to the plan, see the box)."""
    note = X._str(X.REG.row(rid)["note"])
    m = re.match(r"reading: (.*?)(?:; paper wording:|; Drive now)", note)
    return esc(m.group(1)) if m else ""


def study_v6(w: float) -> List:
    sec = Section6()
    m6 = LG.meta6
    s = [PageBreak(), H1("8. v6: objective or recipe, the load limit, heating, and the horizon (December 2026)")]
    s += framing_box("v6", w)
    s.append(P(f"**Questions** ({nbc('v6', 'Objective or recipe', span=1)}; `jepa/plan_v6.md` at `872394c`, "
               "approved 2026-11-28, with dated changes after a code audit on 2026-11-29/30 before any flight). "
               "v6 asks four questions, each with its decision rule written before any flight. **A:** does R0's edge "
               "over r0_nojepa come with the JEPA stage-1 objective or with R0's two-stage recipe? `r0_staged` freezes "
               "r0_nojepa's world model and trains R0's stage-2 prober on it. **B:** does the edge depend on how tight "
               "the load limit is? Arms fly again at 3.5 g and 8 g. **C1:** does heating differ under each flight's "
               "true air? **D:** does the edge depend on how far ahead the world model must predict? A hybrid rollout "
               "predicts the first L steps with the learned model and the rest with `mppi_filtered`'s physics. Every "
               "part is exploratory (added after v5's pre-registration), relative, and within one simulator."))
    s.append(P("**Two notebooks, one study.** The GPU notebook "
               f"{nbc('v6', cell=None, head_too=False)} (Colab, L4) is cited at the branch head `6267842`, saved from "
               "Colab on 2026-12-01. Its Setup cell pins the code at `3e68df8515`, the commit every session after the "
               "first stop ran (`00_study/RUN_SUMMARY.txt`; checked, §1). The analysis notebook "
               f"{nbc('v6a', cell=None, head_too=False)} runs locally without a GPU. Its file is unchanged since "
               f"`2374a76`. **Drive:** {dpath('ReEntryAI_jepa_v6/')} with `00_study/` (RUN_SUMMARY.txt, status.json, "
               "status_history.csv, study_config_v6.json, gpu_platform.json, logs/, phases/, stopped_history/), "
               "`01_checks/` (G1–G5), `02_models/r0_staged/seed_<k>/`, `03_open_loop/` and `04_flights/` "
               "(results/ and telemetry/); `05_analysis/` is empty. It reads, read only, v4's R0 and v5's flights and "
               "checkpoints."))

    s.append(H2("8.1 What ran: phases, gates, arms and flights"))
    rows = [head_row(["Phase", "What the notebook does (its cells' own description)", "GPU notebook cells",
                      "Drive output", "Results on Drive"])]
    n_pass = sum(X._str(X.REG.row(f"v6.gate.{g}.pass")["value"]) == "pass" for g in ("G1", "G2", "G3", "G4", "G5"))
    PH = [("S", "Setup: clones space-jepa6 at the pinned commit; checks the GPU, the frozen config and every input "
                "(R0's and the E3 arms' checkpoints, their stored 4.5 g flights)",
           "`00_study/study_config_v6.json`, `gpu_platform.json`", "-"),
          ("1", "Gates G1–G5 (table below); any failure is a stop rule", "`01_checks/G<k>.json`, `.csv`, `.done`",
           f"{n_pass} of 5 passed (§8.2)"),
          ("2", "Train `r0_staged`, 5 seeds (R0's stage-2 recipe on r0_nojepa's frozen world model)",
           "`02_models/r0_staged/seed_<k>/` (ckpt.pt, model.json, train_log.csv)", "5 seeds"),
          ("3", "Fly `r0_staged` at 4.5 g: A256 (5 seeds × 256) and AS1/DS1 (case mod 5)",
           "`04_flights/results/<suite>/r0_staged/4.5g/`", inv6_phase("3")),
          ("4", "g-limit sweep, primary arms: R0, r0_nojepa, mppi_filtered, FNPEG at 8 g and 3.5 g",
           "`.../A256/<arm>/{3.5g,8g}/`, `.../A256/fnpeg@<g>/`", inv6_phase("4")),
          ("5", "Horizon sweep, primary arms: R0, r0_nojepa at L = 6, 24, 48 (no-blind rule per level)",
           "`.../A256/<arm>@L<L>/4.5g/`", inv6_phase("5")),
          ("6", "g-limit sweep, secondary arms: gru_direct, mlp_direct, gru_pi, r0_staged",
           "`.../A256/<arm>/{3.5g,8g}/`", inv6_phase("6")),
          ("7", "Horizon sweep, secondary arms: gru_direct, r0_staged at L = 6, 24, 48",
           "`.../A256/<arm>@L<L>/4.5g/`", inv6_phase("7") + " (r0_staged at L = 48: "
                                           + inv6("r0_staged@L48", "4.5g") + ")"),
          ("8", "Open loop: state error at lookahead L and drogue-point error by time to go, for R0, r0_staged, "
                "r0_nojepa, gru_direct", "`03_open_loop/lead_<arm>_seed<k>.csv`, `footprint_<arm>_seed<k>.csv`", "done (`00_study/RUN_SUMMARY.txt`)")]
    for ph, what, drive, n in PH:
        rows.append([C(ph), C(what), C(at_v6(ph)), C(drive, "src"), C(n)])
    iv = LG.inv6
    lag = iv[(iv.status_json_done.astype(str) != iv.results.astype(str)) & (iv.results.astype(int) > 0)]
    lag_txt = "; ".join(f"`{esc(r.arm)}` shows {int(r.status_json_done):,} there and has {int(r.results):,} of "
                        f"{int(r.expected):,} on Drive" for r in lag.itertuples())
    s += [tbl(rows, [0.06 * w, 0.37 * w, 0.22 * w, 0.2 * w, 0.15 * w]),
          cap("v6's phases (plan §5b). Results on Drive come from the ledger's v6 inventory "
              "(`paper/ledger/inventory_v6.csv`, counted from the Drive listing) against the plan's numbers. "
              + (f"`00_study/status.json` was written at a session's start, so its counts lag the files: {lag_txt}."
                 if len(lag) else "`00_study/status.json` agrees with the files."))]
    s += E5.arms_table([
        ("r0_staged", "r0_nojepa's world model for seed k (`ReEntryAI_jepa_v5/02_models/r0_nojepa/seed_k/ckpt.pt`), "
                      "frozen, with a freshly initialised physics-informed prober trained by R0's stage-2 recipe "
                      "exactly (`study_v4.r0_pi`: 6,000 steps, batch 512, warmup 300, lr 1e-3, weight decay 1e-4, "
                      "curriculum 16/32/48 at 0/30/60%). It has R0's parameter count and flies under v2's MPPI at 4.5 g "
                      "like every E3 arm.", at_v6("2") + "; " + at_v6("3"),
         "`ReEntryAI_jepa_v6/02_models/r0_staged/seed_<k>/`; `.../04_flights/results/A256/r0_staged/4.5g/`",
         f"A256 {inv6('r0_staged', '4.5g')}; AS1 {inv6('r0_staged', '4.5g', 'AS1')}; DS1 {inv6('r0_staged', '4.5g', 'DS1')}"),
        ("R0, r0_nojepa @ 3.5 g, 8 g", "v4's R0 and v5's r0_nojepa checkpoints, unchanged. Each job is its stored 4.5 g "
                                       "job with only the soft g limit changed: same cases, seeds and noise streams, "
                                       "so the flights pair.", at_v6("4"),
         "`.../A256/R0/{3.5g,8g}/`, `.../A256/r0_nojepa/{3.5g,8g}/`",
         f"{inv6('R0', '3.5g')} + {inv6('R0', '8g')}; {inv6('r0_nojepa', '3.5g')} + {inv6('r0_nojepa', '8g')}"),
        ("mppi_filtered, fnpeg @ 3.5 g, 8 g", "The two classical baselines at each limit. They show whether a change is "
                                              "a floor that hits every controller. FNPEG keeps its 4.5 g tuning; only "
                                              "`amax_g` changes (plan §8.4).", at_v6("4"),
         "`.../A256/mppi_filtered/{3.5g,8g}/`, `.../A256/fnpeg@3.5g/`, `fnpeg@8g/`",
         f"{inv6('mppi_filtered', '3.5g')} + {inv6('mppi_filtered', '8g')}; {inv6('fnpeg@3.5g')} + {inv6('fnpeg@8g')}"),
        ("gru_direct, mlp_direct, gru_pi, r0_staged @ 3.5 g, 8 g", "The secondary arms of the sweep, from their v5 (and "
                                                                     "v6) checkpoints.", at_v6("6"),
         "`.../A256/<arm>/{3.5g,8g}/`", f"{inv6('gru_direct', '3.5g')} each"),
        ("R0@L, r0_nojepa@L (L = 6, 24, 48)", "The hybrid rollout (`HybridAdapter` in `jepa/horizon_v6.py`): each plan "
                                              "predicts the first L steps of 5 s with the learned model, then "
                                              "`mppi_filtered`'s physics model with that flight's filter estimates to "
                                              "the drogue crossing. The cost is unchanged. L = 0 is mppi_filtered; "
                                              "'full' is the stored flight.", at_v6("5"),
         "`.../A256/R0@L<L>/4.5g/`, `.../A256/r0_nojepa@L<L>/4.5g/`", f"{inv6('R0@L6', '4.5g')} per level and arm"),
        ("gru_direct@L, r0_staged@L", "The same hybrid for the secondary arms.", at_v6("7"),
         "`.../A256/gru_direct@L<L>/4.5g/`, `.../A256/r0_staged@L<L>/4.5g/`",
         f"gru_direct {inv6('gru_direct@L48', '4.5g')} at L = 48; r0_staged at L = 48 {inv6('r0_staged@L48', '4.5g')}"),
    ], w, "v6's arms (the GPU notebook's phase cells; definitions in `plan_v6.md` §2, §4b, §4d and §8 at "
          "`872394c`). Flight JSON: `.../results/<suite>/<arm>[@L<L>]/<load>/seed<k>/mppi0/<condition>.json`, telemetry "
          "the same under `telemetry/` as `.npz`.")

    s.append(H2("8.2 The gates, and the first session's stop"))
    rows = [head_row(["Gate", "What it checks (cell 8's description)", "Result", "Written (the record's own time and "
                                                                                 "commit)", "Drive file"])]
    GATE = {"G1": "32 stored R0 and 32 stored r0_nojepa A256 flights re-fly to the same result (v5's E0 rule); each "
                  "seed's checkpoint is the file v5 flew",
            "G2": "on 64 conditions, the hybrid at L = 0 equals mppi_filtered bit for bit in the same batch and chunks; "
                  "the re-flown flights match their stored ones (E0 rule, or a mean shift within ±0.05 log miss)",
            "G3": "32 hybrid flights at L = full equal the stored R0 and r0_nojepa flights (E0 rule)",
            "G4": "at the hand-off the physics tail starts exactly at the learned model's predicted state and bank",
            "G5": "an 8 g or 3.5 g job differs from the 4.5 g job only in g_limit (amax_g for FNPEG)"}
    for g, what in GATE.items():
        rid = f"v6.gate.{g}.pass"
        rows.append([C(g), C(what), cellv(rid, "text"), C(esc(X._str(X.REG.row(rid)["note"]))),
                     C(dpath(f"ReEntryAI_jepa_v6/01_checks/{g}.json"), "src")])
    s += [tbl(rows, [0.05 * w, 0.42 * w, 0.07 * w, 0.22 * w, 0.24 * w]),
          cap(f"Gates (IDs `v6.gate.<G>.pass`, official, from the gate JSON files), written by {at_v6('1')}.")]
    s.append(P("The first session (at `a287b47c29`) stopped on its stop rule before any study flight: "
               "[[v6.run.stop.2026-12-01_05_37_57|text]] "
               f"({dpath('ReEntryAI_jepa_v6/00_study/stopped_history/STOPPED_20261201_111448_gate_failed_G2_G1_G3.json')}). "
               "Every re-flown flight kept its outcome. The cause was the test, not the hybrid "
               "(`plan_v6.md` §9): G2 compared flights chunked differently, and G1/G3's 8 flights were too few for "
               "the interval. `3e68df8` makes G2 fly both halves in mppi_filtered's chunks and makes G1/G3 fly 32 "
               "flights per arm. G4 and G5 kept their passes; G1–G3 reran and passed."))

    s.append(H2("8.3 How the v6 numbers were made: the study's analysis notebook, run by the ledger"))
    runs = m6.get("runs") or []
    run_txt = " ".join(f"{esc(r.get('label', '')).capitalize()} ({esc(r.get('started_utc', ''))} to "
                       f"{esc(r.get('finished_utc', ''))} UTC): {esc(r.get('outcome', ''))}." for r in runs)
    cw = m6.get("compared_with") or {}
    tables_cmp = cw.get("tables") or {}
    n_eq = sum(1 for d in tables_cmp.values() if d.get("differ") == 0)
    s.append(P("v6's analysis never wrote to Drive. So the ledger ran the study's own analysis notebook, unchanged "
               f"at `{esc(str(m6.get('analysis_commit', ''))[:10])}`, with nbclient, from a checkout of that commit. "
               "Drive was read only, and every table went to a local folder (`JEPA_V6_ANALYSIS_OUT`) with the study's "
               "bootstrap size (`N_BOOT = 10_000`, full mode). "
               + (run_txt + " " if run_txt else "")
               + f"The tables, the executed copy with its outputs, and `meta.json` are in git at "
               "`StochasticEntrySim/paper/ledger/provisional/v6/` (LEDGER.md §1.8). In the executed copy "
               "(`ReEntryAI_JEPA_v6_analysis_local.executed.ipynb`), each table is displayed by the cell named in the "
               "source lists below. "
               + (f"Against an earlier run of the same notebook on 2026-12-05 (folder "
                  "`StochasticEntrySim/paper/v6_analysis/full` in worktree `great-pascal-3a6496` on `space-jepa6`, "
                  f"untracked: on this machine only, not in git or on Drive): {n_eq} of {len(tables_cmp)} tables are "
                  "equal cell for cell (numbers to 1e-9 relative, text exactly). "
                  + " ".join(f"`{esc(k)}`: {esc(v)}." for k, v in (m6.get("per_flight_cache_checks") or {}).items())
                  + " (The two per-flight caches stay out of git; meta.json keeps their sizes and SHA-256.) "
                  if tables_cmp else "")
               + "Every v6 number is therefore 'provisional': the study's code and rules, the ledger's run."))
    rows = [head_row(["Power check (cell 9, before any v6 flight)", "Value"])]
    for q in ("delta_full", "se_delta", "mde_delta", "half_effect", "mde_raw_contrast", "mde_raw_contrast_seed_t",
              "gbar_full", "kappa_identifiable", "mde_kappa", "partA_halfwidth"):
        rid = f"v6.power.{q}"
        rows.append([C(esc(X._str(X.REG.row(rid)["label"]))), cellv(rid, "n3")])
    s += [tbl(rows, [0.75 * w, 0.25 * w]),
          cap(f"The power check (IDs `v6.power.<quantity>`, provisional; {prov6('power_check')}, written by "
              f"{at_v6a(9)}). It uses the stored R0 and r0_nojepa A256 flights only and is reported, not a gate.")]

    # Part A
    s.append(H2("8.4 Part A: objective or recipe (`r0_staged`)"))
    rows = [head_row(["Suite, metric", "r0_nojepa − R0 (the edge)", "r0_staged − R0", "r0_staged − r0_nojepa",
                      "Gap closed by r0_staged"])]
    for suite, met, lab, spec in (("A256", "log_miss", "A256, log miss", "l3ci"),
                                  ("AS1", "success5", "AS1, success@5km (pp)", "pp2ci"),
                                  ("AS1", "log_miss", "AS1, log miss", "l3ci"),
                                  ("DS1", "log_miss", "DS1, log miss", "l3ci"),
                                  ("DS1", "success5", "DS1, success@5km (pp)", "pp2ci")):
        b = f"v5x.staged.{suite}.{met}"
        rows.append([C(lab), cellv(f"{b}.edge", spec, True), cellv(f"{b}.staged_vs_R0", spec, True),
                     cellv(f"{b}.staged_vs_nojepa", spec, True), cellv(f"{b}.gap_closed", "logci")])
    s += [tbl(rows, [0.16 * w, 0.21 * w, 0.21 * w, 0.21 * w, 0.21 * w]),
          cap("Part A (IDs `v5x.staged.<suite>.<metric>.<comparison>`, provisional; "
              f"{prov6('partA_comparisons')}, written by {at_v6a(11)}). Differences are the first arm minus the second "
              "(log miss: above 0 = the first misses more; success: above 0 = the first lands more), with the seeds "
              "holding in brackets. Gap closed = (r0_nojepa − r0_staged) / (r0_nojepa − R0): 1 is like R0, 0 like "
              "r0_nojepa. The rule (plan §8.3): a gap must exist first; then a 95% CI below 0.5 with "
              "r0_staged − R0 in r0_nojepa's direction in 4 of 5 seeds reads 'like r0_nojepa'. A256 uses the "
              "clustered bootstrap; AS1 and DS1 use v5's E3_robust scheme. DS1 has no edge to split.")]
    for q, rid in (("A256 precision", "v5x.staged.decision.A256_precision"), ("AS1 landing", "v5x.staged.decision.AS1_landing")):
        s.append(B(f"**Decision, {q}:** “[[{rid}|text]]”. The study's reading: {reading(rid)}."))
    s.append(B("**What the decision table allows the paper to say** (plan §4 and §8.3, at `872394c`). For the "
               "A256 row, the plan allows the paper's objective wording for the precision claim, worded as the stage-1 "
               "objective with its stage-1 training, with the share of the edge it carries. For the AS1 row, the plan "
               "attributes the brittleness under aero mismatch to the JEPA-trained latents rather than to the "
               "frozen-encoder recipe."))
    rows = [head_row(["Seed", "r0_nojepa stage 1: lr ×, lr, steps, fallback", "R0 stage 1: lr, steps",
                      "Data stats = R0's", "r0_staged: parameters, training time", "Validation loss (T16): first → end",
                      "Hash identical, config = R0's"])]
    for k in range(5):
        a, t = f"v5x.staged.stage1.seed{k}", f"v5x.staged.train.seed{k}"
        rows.append([C(str(k)),
                     C(f"{X.REG.cell(a + '.r0_nojepa_lr_mult', 'mult')}, {X.REG.cell(a + '.r0_nojepa_lr', 'n4')}, "
                       f"{X.REG.cell(a + '.r0_nojepa_steps', 'int')}, {X.REG.cell(a + '.fallback_run', 'text')}", "num"),
                     C(f"{X.REG.cell(a + '.R0_lr', 'n4')}, {X.REG.cell(a + '.R0_steps', 'int')}", "num"),
                     cellv(a + ".data_stats_equal_R0", "text"),
                     C(f"{X.REG.cell(t + '.params', 'int')}, {X.REG.cell(t + '.train_s', 's0')}", "num"),
                     C(f"{X.REG.cell(t + '.val_first_eval_T16', 'n4')} → {X.REG.cell(t + '.val_end_T16', 'n4')}", "num"),
                     C(f"{X.REG.cell(t + '.wm_hash_identical', 'text')}, {X.REG.cell(t + '.config_equal_R0', 'text')}", "num")])
    s += [tbl(rows, [0.05 * w, 0.22 * w, 0.13 * w, 0.1 * w, 0.18 * w, 0.17 * w, 0.15 * w]),
          cap("How each frozen world model's stage 1 was trained, and phase 2's checks. IDs `v5x.staged.stage1.seed<k>.*` "
              f"(provisional; {prov6('partA_stage1')}, written by {at_v6a(11)}) and `v5x.staged.train.seed<k>.*` "
              f"(official; {dpath('ReEntryAI_jepa_v6/02_models/r0_staged/seed_0/model.json')} and seeds 1–4, "
              f"written by {at_v6('2')}). The stage-1 runs differ in more than the loss; that is why 'the JEPA loss' "
              "means the stage-1 objective with its stage-1 training.")]
    s += v6_fig_part_a(w)

    # Part B
    s.append(H2("8.5 Part B: the g-limit sweep"))
    rows = [head_row(["Arm (minus R0)", "Δ(3.5 g)", "Δ(4.5 g)", "Δ(8 g)", "Interaction Δ(3.5) − Δ(8)"])]
    for arm in ("r0_nojepa", "r0_staged", "gru_pi", "gru_direct", "mlp_direct"):
        rows.append([C(f"`{arm}`" + (" (primary)" if arm == "r0_nojepa" else "")),
                     *[cellv(f"v6.gsweep.delta.{arm}.{g}", "l3ci", True) for g in ("3.5g", "4.5g", "8g")],
                     cellv(f"v6.gsweep.interaction.{arm}", "l3ci", True)])
    s += [tbl(rows, [0.2 * w] + [0.2 * w] * 4),
          cap("Part B, mean paired log miss, arm − R0 at the same limit, with seeds holding (IDs "
              f"`v6.gsweep.delta.<arm>.<g>`, `v6.gsweep.interaction.<arm>`, provisional; "
              f"{prov6('partB_delta', 'partB_interaction')}, written by {at_v6a(13)}). Rule (plan §8.4): 'holds "
              "across limits' needs the interaction's CI to cover 0 and Δ above 0 at every limit; 'shrinks' or "
              "'grows' needs the interaction's CI to exclude 0 in 4 of 5 seeds; the floor needs every primary arm at "
              "or below 50% at 3.5 g.")]
    s.append(B(f"**Decision:** “[[v6.gsweep.decision|text]]”. The study's reading: "
               f"{reading('v6.gsweep.decision')}."))
    rows = [head_row(["Arm", "Limit", "Flights", "success@5km", "Mean log miss", "Median miss", "Mean peak g",
                      "95th pct peak g", "Over limit + 0.1 g"])]
    for arm in ("R0", "r0_nojepa", "mppi_filtered", "fnpeg", "r0_staged", "gru_pi", "gru_direct", "mlp_direct"):
        for g in ("3.5g", "4.5g", "8g"):
            b = f"v6.gsweep.{arm}.{g}"
            rows.append([C(f"`{arm}`"), C(g), cellv(b + ".flights", "int"), cellv(b + ".success_5km", "frac1"),
                         cellv(b + ".mean_log_miss", "l3"), cellv(b + ".median_miss_km", "km"),
                         cellv(b + ".mean_peak_g", "g"), cellv(b + ".p95_peak_g", "g"),
                         cellv(b + ".frac_over_limit", "frac1")])
    s += [tbl(rows, [0.14 * w, 0.07 * w] + [0.0988 * w] * 7),
          cap(f"Part B's constraint table (IDs `v6.gsweep.<arm>.<g>.<metric>`, provisional; {prov6('partB_constraints')}, "
              f"written by {at_v6a(13)}). 'The limit acts' (phase 4's validity check) is mppi_filtered's mean peak g, "
              "higher at 8 g and lower at 3.5 g than at 4.5 g. FNPEG flies once per condition (256 flights).")]
    s += v6_fig_part_b(w)

    # C1
    s.append(H2("8.6 Part C1: heating under the true air"))
    rows = [head_row(["Limit", "Suite", "Ratio", "Metric", "Median paired ratio [95% CI]", "Geometric-mean ratio",
                      "Seeds agreeing"])]
    for g, suite, comp in HEAT_ROWS:
        for metric in ("peak_qdot_true", "heat_load_true"):
            rid = heat_id(g, suite, comp, metric)
            rows.append([C(g), C(suite), C(esc(comp.replace("_over_", " / "))), C(HEAT_METRIC[metric]),
                         cellv(rid, "r5ci"), cellv(heat_id(g, suite, comp, metric, "gm_ratio"), "r5"), C(seeds(rid))])
    s += [tbl(rows, [0.07 * w, 0.07 * w, 0.2 * w, 0.14 * w, 0.24 * w, 0.15 * w, 0.13 * w]),
          cap("Heating recomputed under each flight's true density with the simulator's own correlations (IDs "
              f"`v6.heat.<g>.<suite>.<arm>_over_<reference>.<metric>.<median_ratio|gm_ratio>`, provisional; {prov6('partC1_heating')}, "
              f"written by {at_v6a(15)} from the flights' telemetry on Drive). Plan §4c puts the peak heat rate at about "
              "0.43–0.53 MW/m², against the simulator's 15 MW/m² limit, and heating is not in the planner's cost. C2, a heat-aware "
              "planner, is off by decision.")]
    s += v6_fig_c1(w)

    # Part D
    s.append(H2("8.7 Part D: the horizon levels"))
    rows = [head_row(["Level", "Δ(L) = r0_nojepa − R0", "ρ(L) = Δ(L)/Δ(full)", "σ(L) = ḡ(L)/ḡ(full)",
                      "κ(L) = ρ − σ (decides)", "Raw Δ(L) − Δ(full)"])]
    for L in ("6", "24", "48"):
        rows.append([C(f"L = {L} ({int(L) * 5} s learned)"), cellv(f"v6.horizon.delta.L{L}", "l3ci", True),
                     cellv(f"v6.horizon.rho.L{L}", "logci"), cellv(f"v6.horizon.sigma.L{L}", "logci"),
                     cellv(f"v6.horizon.kappa.L{L}", "logci", True), cellv(f"v6.horizon.raw_contrast.L{L}", "l3ci")])
    rows.append([C("full (stored flights)"), cellv("v6.horizon.delta.full", "l3ci", True), C("1"), C("1"), C("0"),
                 C("-")])
    s += [tbl(rows, [0.16 * w, 0.18 * w, 0.165 * w, 0.165 * w, 0.18 * w, 0.15 * w]),
          cap("Part D (IDs `v6.horizon.<delta|rho|sigma|kappa|raw_contrast>.L<L>`, provisional; "
              f"{prov6('partD_delta', 'partD_kappa')}, written by {at_v6a(17)}). ḡ(L) is the learned models' mean "
              "gain over mppi_filtered. The denominators are Δ(full) [[v6.horizon.delta_full_denominator|l3ci]] "
              "and ḡ(full) [[v6.horizon.gbar_full|l3ci]]. Rule (plan §8.5): at the shortest valid, non-floor "
              "level, κ > 0 with the CI excluding 0 in 4 of 5 seeds is row 1 (front-loaded). The raw contrast is "
              "descriptive; it is negative under a pure-dilution null.")]
    s.append(B(f"**Decision:** “[[v6.horizon.decision|text]]”. Its “4 of 5 seeds” is the rule's threshold, a fixed "
               "phrase of the decision text (`jepa/analysis_v6.py` line 427 at `872394c`); the table above counts "
               f"κ(6) positive in [[v6.horizon.kappa.L6|seeds]] seeds. The study's reading: "
               f"{reading('v6.horizon.decision')}. The plan maps row 1 to 'long-horizon' wording in which the edge "
               "shrinks as the prediction horizon grows (plan §4d, row 1)."))
    rows = [head_row(["Arm", "L = 6", "L = 24", "L = 48", "full"])]
    for arm in ("R0", "r0_nojepa", "gru_direct", "r0_staged"):
        r = [C(f"`{arm}`")]
        for L in ("L6", "L24", "L48", "full"):
            rid = f"v6.horizon.gain.{arm}.{L}"
            if str(X.REG.row(rid)["status"]) == "pending":
                X.REG.table_ids.append(rid)
                r.append(C("pending (not flown)", "num"))
            else:
                r.append(cellv(rid, "l3ci", True))
        rows.append(r)
    s += [tbl(rows, [0.16 * w] + [0.21 * w] * 4),
          cap("Each model's gain over mppi_filtered (physics only), mppi_filtered − the hybrid at L in mean log miss: "
              "above 0 means the learned segment helps (IDs `v6.horizon.gain.<arm>.<L>`, provisional; "
              f"{prov6('partD_gain_over_filtered')}, written by {at_v6a(17)}). The floor at a level is both primary "
              "arms' 90% CI inside ±0.05.")]
    rows = [head_row(["Arm", "Level", "Flights", "No-cross share of samples", "Blind decisions", "Decisions",
                      "Mean planning time"])]
    for arm, levels in (("mppi_filtered", ("L0",)), ("R0", ("L6", "L24", "L48", "Lfull")),
                        ("r0_nojepa", ("L6", "L24", "L48", "Lfull")), ("gru_direct", ("L6", "L24", "L48", "Lfull")),
                        ("r0_staged", ("L6", "L24", "Lfull"))):
        for L in levels:
            b = f"v6.horizon.blind.{arm}.{L}"
            nc = f"{b}.nocross_share"
            rows.append([C(f"`{arm}`"), C(L.replace("L", "L = ") if L not in ("Lfull", "L0") else
                                          ("full (stored)" if L == "Lfull" else "0 (stored)")),
                         cellv(b + ".flights", "int"),
                         cellv(nc, "frac1") if nc in X.REG.by.index else C("not logged", "num"),
                         cellv(b + ".blind_decisions", "int"), cellv(b + ".decisions", "int"),
                         cellv(b + ".plan_ms_mean", "ms")])
    s += [tbl(rows, [0.14 * w, 0.12 * w, 0.1 * w, 0.18 * w, 0.14 * w, 0.14 * w, 0.18 * w]),
          cap("Blind planning per arm and level (IDs `v6.horizon.blind.<arm>.<L>.<metric>`, provisional; "
              f"{prov6('partD_blind_planning')}, written by {at_v6a(17)}). A blind decision has at least half of its "
              "samples never crossing the drogue altitude. The stored flights (L = 0 and full) do not log decisions. "
              "Entry `v6.horizon.noblind` sums the hybrid levels.")]
    rows = [head_row(["Arm"] + ["from entry"] + [f"{t} s to go" for t in (400, 300, 240, 200, 120, 100, 50, 30)])]
    for arm in ("R0", "r0_nojepa", "gru_direct", "r0_staged"):
        rows.append([C(f"`{arm}`")] + [cellv(f"v6.openloop.{arm}.{k}.median_err_km", "km")
                                       for k in ("full", "ttg400", "ttg300", "ttg240", "ttg200", "ttg120", "ttg100",
                                                 "ttg50", "ttg30")])
    s += [tbl(rows, [0.12 * w] + [0.0978 * w] * 9),
          cap("Open loop, the median drogue-point error from each time to go, on the test split (IDs "
              f"`v6.openloop.<arm>.<ttg>.median_err_km`, provisional; {prov6('open_loop_footprint_ttg')}, written by "
              f"{at_v6a(19)} from {dpath('ReEntryAI_jepa_v6/03_open_loop/')} `footprint_<arm>_seed<k>.csv`, written by "
              f"{at_v6('8')}).")]
    s.append(B("**Mechanism** (descriptive): Spearman's ρ between each model-seed's median open-loop state error at "
               "lookahead L and its hybrid's closed-loop mean log miss at L. At L = 6 it is "
               f"{X.REG.render('v6.horizon.mech.spearman.L6', 'log')} over "
               f"{int(X._num(X.REG.row('v6.horizon.mech.spearman.L6')['n']))} model-seeds, at L = 24 "
               f"{X.REG.render('v6.horizon.mech.spearman.L24', 'log')} over "
               f"{int(X._num(X.REG.row('v6.horizon.mech.spearman.L24')['n']))}, and at L = 48 "
               f"{X.REG.render('v6.horizon.mech.spearman.L48', 'log')} over "
               f"{int(X._num(X.REG.row('v6.horizon.mech.spearman.L48')['n']))}. A negative ρ means larger "
               "prediction error went with lower miss. Per model-seed: `v6.horizon.mech.<arm>.seed<k>.L<L>.*` "
               f"({prov6('partD_mechanism', 'partD_mechanism_spearman')}, written by {at_v6a(19)} from "
               "`03_open_loop/lead_<arm>_seed<k>.csv`)."))
    for arm in ("R0", "r0_nojepa", "gru_direct", "r0_staged"):
        for k in range(5):
            for L in ("L6", "L24", "L48"):
                for q in ("median_state_km", "closed_loop_mean_log_miss"):
                    rid = f"v6.horizon.mech.{arm}.seed{k}.{L}.{q}"
                    if rid in X.REG.by.index:
                        X.REG.table_ids.append(rid)
    s += v6_fig_part_d(w)

    s.append(H2("8.8 v6's ledger entries"))
    ids = [i for i in LG.ent.index if str(LG.ent.loc[i, "study"]) == "v6"]
    s += E5.entries_table(ids, w, "v6's entries (LEDGER.md; the study's analysis run by the ledger, provisional). "
                          "For v6 the 'Drive source' column names the provisional layer in git "
                          "(`StochasticEntrySim/paper/ledger/provisional/v6/`), because v6's analysis wrote nothing to "
                          "Drive; the flights it reads are on Drive (§8.1)")
    s.append(P("**What it means.** Part A puts r0_staged with r0_nojepa: R0's two-stage recipe alone recovers "
               "neither the A256 precision nor the AS1 brittleness. Both go with how R0's frozen world model was "
               "trained in stage 1: the JEPA loss, with its own steps and learning rate. Part D finds the edge "
               "front-loaded. Six learned steps already reach it, while the no-JEPA model at L = 6 does worse than "
               "physics alone. Part B cannot say whether the edge depends on the load limit, and C1 finds heating "
               "unchanged to within a fraction of a percent. Every v6 result is provisional, exploratory and "
               "relative."))
    s += sec.sources(w, "8 (v6)")
    return s


# --------------------------------------------------------------------------------------------------------------------
# Section 9: the Drive index, and the figure and notebook appendices
# --------------------------------------------------------------------------------------------------------------------

def drive_index6(w: float) -> List:
    s = [PageBreak(), H1("9. Drive index: every analysis table and figure, with the data it is built from")]
    s.append(P("From each study's `05_analysis/captions.json` on Drive, written by the study's analysis: the file, "
               "what it shows, and the Drive files its data come from. In Colab every path below is under "
               f"`{COLAB_DRIVE}/<folder>/05_analysis/`. v2 has no captions file (§4.2). v6 has none either: its "
               "analysis wrote nothing to Drive, and its tables are listed after v5's."))
    for study in ("v3", "v4", "v5"):
        folder = FOLDER[study]
        capd = captions(study)
        wk, wt = FIG_WRITER[study]
        rows = [head_row(["File", "What it shows (the study's caption)", "Data from"])]
        for name, c in capd.items():
            c = c if isinstance(c, dict) else {"caption": str(c)}
            rows.append([C(f"`{esc(name)}`", "src"), C(esc(c.get("caption", "")), "src"),
                         C(esc(c.get("data", "")), "src")])
        s += [P(f"{study}: `{folder}/05_analysis/`", "h2t"), tbl(rows, [0.2 * w, 0.55 * w, 0.25 * w]),
              cap(f"{dpath(folder + '/05_analysis/captions.json')} ({len(capd)} entries). Tables are in "
                  "`tables/<name>.csv` and figures in `figures/<name>.png` (and .pdf in v5). All were written by "
                  f"{nbc(wk, wt, head_too=False)}.")]
    rows = [head_row(["Table (git)", "What it holds", "Written by (the ledger's run)", "Drive inputs"])]
    V6T = [("inventory", "records read per arm, suite, limit and level, against the number expected", 7,
            "`ReEntryAI_jepa_v6/04_flights/results/`, v4's and v5's stored 4.5 g flights"),
           ("power_check", "the power check (§8.3)", 9, "v4's R0 and v5's r0_nojepa A256 flights"),
           ("partA_comparisons", "part A's differences and gaps (§8.4)", 11, "r0_staged's, R0's and r0_nojepa's flights"),
           ("partA_decision", "part A's decisions", 11, "-"),
           ("partA_stage1", "how each frozen world model's stage 1 was trained", 11,
            "`ReEntryAI_jepa_v6/02_models/r0_staged/seed_<k>/model.json`"),
           ("partB_delta", "Δ(g) per arm and limit (§8.5)", 13, "the sweep's flights"),
           ("partB_interaction", "the interactions", 13, "-"), ("partB_constraints", "the constraint table", 13, "-"),
           ("partB_decision", "part B's decision", 13, "-"),
           ("partC1_heating", "heating ratios (§8.6)", 15, "the flights' telemetry (`04_flights/telemetry/`)"),
           ("partD_delta", "Δ(L) (§8.7)", 17, "the hybrid flights"), ("partD_kappa", "κ, ρ, σ", 17, "-"),
           ("partD_gain_over_filtered", "gains over physics", 17, "-"), ("partD_blind_planning", "blind planning", 17, "-"),
           ("partD_decision", "part D's decision", 17, "-"),
           ("partD_mechanism", "per model-seed open-loop error and closed-loop miss", 19,
            "`ReEntryAI_jepa_v6/03_open_loop/lead_<arm>_seed<k>.csv`"),
           ("partD_mechanism_spearman", "the Spearman correlations", 19, "-"),
           ("open_loop_footprint_ttg", "open-loop footprint error by time to go", 19,
            "`ReEntryAI_jepa_v6/03_open_loop/footprint_<arm>_seed<k>.csv`")]
    for t, what, cell, inputs in V6T:
        rows.append([C(f"`paper/ledger/provisional/v6/{t}.csv`", "src"), C(what, "src"), C(at_v6a(cell), "src"),
                     C(inputs, "src")])
    s += [CondPageBreak(1.3 * inch), P("v6: the analysis notebook's tables, kept by the ledger", "h2t"),
          tbl(rows, [0.3 * w, 0.27 * w, 0.25 * w, 0.18 * w]),
          cap("v6's analysis tables (git, `StochasticEntrySim/paper/ledger/provisional/v6/`), with the executed notebook "
              "and `meta.json` (run times, hashes of the per-flight caches `records.csv` and `heating_true_air_v6.csv`, "
              "which are not copied).")]
    return s


def figures_appendix(w: float) -> List:
    rows = [head_row(["Figure", "File, and its Colab path", "Bytes, modified", "SHA-256", "Written by", "Data and IDs"])]
    for f in sorted(FIGS, key=lambda d: d["no"]):
        where = f"`{esc(f['file'])}`" + (f"<br/>Colab `{esc(f['colab'])}`" if f["colab"] else "")
        rows.append([C(f"{f['no']} ({esc(f['kind'])})", "src"), C(where, "src"),
                     C(f"{f['bytes']:,}, {esc(f['mtime'])}", "src"), C(f"`{f['sha256']}`", "src"),
                     C(f["writer"], "src"), C(f"{esc(f['data'])}; {f['ids']}", "src")])
    return [PageBreak(), H1("Appendix: every figure, traced back"),
            P("Each figure in this document, with the file it is, its size, time and SHA-256 (so the embedded image can "
              "be checked against the file), the cell that wrote it, and the data and ledger IDs behind it. The "
              "studies' figures are read from Drive unchanged. v6's are drawn by this document's builder from registry "
              "values, and their plotted values are in the CSV next to each image."),
            tbl(rows, [0.09 * w, 0.27 * w, 0.09 * w, 0.17 * w, 0.18 * w, 0.2 * w])]


def notebook_versions6(w: float) -> List:
    rows = [head_row(["Notebook", "Commit cited", "Branch", "GitHub", "Colab"])]
    for (key, fc), short in sorted(E5.CITED.items(), key=lambda kv: (E5.NB_PATHS[kv[0][0]][1], kv[1])):
        url = f"{E5.GITHUB}/{fc}/{E5.NB_PATHS[key][1]}"
        colab = f"{COLAB_NB}/{fc}/{E5.NB_PATHS[key][1]}"
        rows.append([C(f"`{E5.nb_name(key)}`", "src"), C(f"`{fc[:10]}`", "src"), C(esc(E5.NB_PATHS[key][0]), "src"),
                     C(f'<a href="{url}" color="#1d4e89">{esc(url)}</a>', "src"),
                     C(f'<a href="{colab}" color="#1d4e89">open in Colab</a>', "src")])
    return [CondPageBreak(1.5 * inch), H1("Notebook versions cited"),
            tbl(rows, [0.22 * w, 0.1 * w, 0.12 * w, 0.44 * w, 0.12 * w]),
            cap("Every notebook version this document cites, with its GitHub and Colab links. Cell numbers count every "
                "cell (markdown and code) from 1, as GitHub and Colab show them.")]


# --------------------------------------------------------------------------------------------------------------------
# Build
# --------------------------------------------------------------------------------------------------------------------

def build_story(w: float, commit: str) -> List:
    sec0 = Section6()
    story = front(w, commit)
    story += claims_section(w)
    story += sec0.sources(w, "the front page and section 0")
    story += [PageBreak()] + checks_section6(w)
    story += map_section6(w)
    story += with_box_and_figs(E5.study_v1(w), "v1", w)
    story += with_box_and_figs(E5.study_v2(w), "v2", w)
    story += with_box_and_figs(E5.study_v3(w), "v3", w, [
        ("v3:F12_paired_differences", "the paired differences behind C1, C2 and C7; C7's ensemble difference bears on "
                                      "claim 3."),
        ("v3:F13_load_and_heating", "peak g and heating per arm and atmosphere: C3's load gap and C5's heating "
                                    "(claims 3 and 10, and 'Results the abstract leaves out').")])
    story += with_box_and_figs(E5.study_v4(w), "v4", w, [
        ("v4:F11_gap_decomposition", "the classical → v2 gap split into planner and model, and the true-physics "
                                     "ceiling (claims 3 and 5)."),
        ("v4:F13_ablation_forest", "every ablation against its reference (claim 4)."),
        ("v4:F14_size_curve", "the size curve (claim 4).")])
    story += with_box_and_figs(E5.study_v5(w), "v5", w, [
        ("v5:F01_success_by_arm", "success@5km per arm and atmosphere on A256 (claim 6)."),
        ("v5:F02_success_vs_load", "success against peak load, FNPEG and v2 at matched load (claim 6)."),
        ("v5:F03_rq2_forest", "the E3 models against R0 (claims 9 and 12, and mlp_direct)."),
        ("v5:F04_open_vs_closed_loop", "open-loop error against closed-loop miss (J-mech; claim 11's mechanism)."),
        ("v5:F07_orb1_miss_cdf", "ORB-1 miss distributions (claim 8)."),
        ("v5:F08_g_duration", "ORB-1 g-duration envelopes (claims 0 and 8).")])
    story += study_v6(w)
    story += drive_index6(w)
    story += figures_appendix(w)
    story += E5.checks_appendix(w)
    story += notebook_versions6(w)
    return story


def prose_checks() -> List[Tuple[str, bool]]:
    """The few rounded numbers the prose states in words, checked against the registry when the PDF is built."""
    def f(i: str, k: str = "value") -> float:
        return X._num(X.REG.by.loc[i, k])
    ms = f("v5.T09.r0_nojepa.cuda.ms_median") / f("v5.T09.gru_direct.cuda.ms_median")
    return [
        ("claim 3: P2 'about 60 pp'", abs(f("v4.P2") - 60) < 1),
        ("claim 3: P5 '71 pp'", round(f("v4.P5")) == 71),
        ("claim 6: FNPEG lands 'about three times closer'", 2.5 <= math.exp(f("v5.T04.G1.log_miss.all")) < 3.5),
        ("claim 7: A1 = +37.5 pp", abs(f("v5.A1") - 37.5) < 1e-9),
        ("claim 8: Q3a's block 1 is 1,000 cases", f("v5.Q3a", "n") == 1000),
        ("claim 8: '677 load-feasible cases'", f("v5.T08b.Q3a.feasible", "n") == 677),
        ("claim 9: '×1.18' and '18 percent'", f"{math.exp(f('v5.J-r0_nojepa')):.2f}" == "1.18"
         and round(100 * (math.exp(f("v5.J-r0_nojepa")) - 1)) == 18),
        ("claim 12: '26% less to 11% more'", round(100 * (1 - math.exp(f("v5.J-gru_direct", "ci_lo")))) == 26
         and round(100 * (math.exp(f("v5.J-gru_direct", "ci_hi")) - 1)) == 11),
        ("claim 13: 'about 18 pp more often'", round(-f("v5.T16.AS1.gru_direct.success5")) == 18),
        ("claim 13: '128 paired flights'", "128 of 128 paired flights" in X._str(X.REG.by.loc[
            "v5.T16.AS1.gru_direct.success5", "note"])),
        ("claim 14: 'about ×5.1', 'about a fifth', 'five times'", f"{ms:.1f}" == "5.1"),
    ]


def main(argv=None) -> int:
    global LG
    sys.stdout.reconfigure(encoding="utf-8")
    if not E5.CHECKS.exists():
        raise SystemExit("run python -m paper.notebook_checks first")
    if not (DRIVE / "ReEntryAI_jepa_v6").exists():
        raise SystemExit(f"{DRIVE} is not mounted (the build reads the study folders read only)")
    X.load_fonts()
    X.ST = X.styles()
    X.REG = Reg6()
    X.TEXTS.clear()
    LG = Ledger6()
    E5.LG = LG
    commit = X.git_commit_of(LEDGER_DIR / "snapshot.json")
    mx, mt, mb = 0.55 * inch, 0.5 * inch, 0.55 * inch
    width = letter[0] - 2 * mx
    doc = BaseDocTemplate(str(OUT), pagesize=letter, leftMargin=mx, rightMargin=mx, topMargin=mt, bottomMargin=mb,
                          title="ReEntryJEPA v1-v6 against the abstract",
                          subject="The abstract claim by claim, every v1-v6 experiment and arm, with notebook cells, "
                                  "Drive files and ledger IDs",
                          author="ReEntryJEPA ledger (paper/explainer_v1_v6.py)", creator="paper/explainer_v1_v6.py")
    frame = Frame(mx, mb, width, letter[1] - mt - mb, leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0)
    doc.addPageTemplates([PageTemplate(id="page", frames=[frame])])
    pc = prose_checks()
    bad = [t for t, ok in pc if not ok]
    if bad:
        raise SystemExit(f"explainer_v1_v6: the prose no longer matches the registry: {bad}")
    story = build_story(width, commit)
    if MISSING_DRIVE:
        raise SystemExit(f"explainer_v1_v6: cited Drive files are missing: {sorted(set(MISSING_DRIVE))}")
    X.NumberedCanvas.footer_left = (f"ReEntryJEPA v1–v6 against the abstract · ledger snapshot "
                                    f"{LG.snap['snapshot_utc']} (commit {commit}) · python -m paper.explainer_v1_v6")
    doc.build(story, canvasmaker=X.NumberedCanvas)
    from pypdf import PdfReader
    reader = PdfReader(str(OUT))
    text = "\n".join(p.extract_text() or "" for p in reader.pages)
    flat = re.sub(r"\s+", " ", text)
    banned = [b for b in BANNED if b.lower() in flat.lower()]
    allowed = ABSTRACT.count("JEPA objective") + sum(c["quote"].count("JEPA objective") for c in claims())
    allowed += sum(X._str(LG.ent.loc[i, "result"]).count("JEPA objective") + X._str(LG.ent.loc[i, "question"]).count(
        "JEPA objective") for i in LG.ent.index if str(i).startswith("T15"))
    objective = len(re.findall(r"JEPA objective", flat))
    miss = X.missing_glyphs()
    unfilled = "{{" in text or "}}" in text or "[[" in flat
    by_status: Dict[str, int] = {}
    for rid in list(X.REG.keys) + X.REG.table_ids:
        k = str(X.REG.row(rid)["status"])
        by_status[k] = by_status.get(k, 0) + 1
    print(f"[explainer_v1_v6] wrote {OUT.relative_to(PAPER.parent)}: {len(reader.pages)} pages; {len(X.REG.keys)} keyed "
          f"numbers, {len(X.REG.table_ids)} table cells ({', '.join(f'{k} {v}' for k, v in sorted(by_status.items()))});"
          f" {len(E5.CITED)} notebook versions cited; {len(FIGS)} figures; snapshot {LG.snap['snapshot_utc']}, "
          f"commit {commit}")
    print(f"[explainer_v1_v6] missing glyphs: {miss or 'none'}; banned phrases: {banned or 'none'}; 'JEPA objective' "
          f"occurrences: {objective} (verbatim abstract and T15 quotes allow at most {allowed}); unfilled: {unfilled}")
    print(f"[explainer_v1_v6] prose checks: {sum(ok for _, ok in pc)} of {len(pc)} hold; heating wording: "
          f"{heat_words()['n_excl_word'].lower()} of {heat_words()['n']} C1 intervals exclude 1")
    ok = not miss and not banned and not unfilled and objective <= allowed
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
