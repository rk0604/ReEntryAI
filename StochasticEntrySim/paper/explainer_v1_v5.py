"""
paper/explainer_v1_v5.py

SpaceJEPA v1-v5, experiment by experiment and arm by arm, as a PDF (paper/EXPLAINER_V1_V5.pdf). For every study it
says which notebooks ran it (several notebooks can share an experiment, and one notebook can hold several), what each
experiment asked, what each arm did according to the notebook cells that define and run it, what came out, and where
each piece of evidence sits: the notebook version on GitHub and its cells, the files on Google Drive, and the ledger
ID and status of every number.

Sources, and nothing else:
* the notebooks, read from git at the commit whose session produced the data (origin/<study branch> = GitHub);
* the ledger snapshot (paper/ledger/numbers.csv, entries.csv, inventory_*.csv): every number is read by its ID;
* Google Drive, read only, for file listings and the studies' own figure and table captions (captions.json);
* paper/NOTEBOOK_CHECKS.csv (python -m paper.notebook_checks): the notebooks checked against the ledger and Drive.
Design facts not printed by a notebook cell (planner settings, variant definitions) come from the study plans the
notebooks link to, cited at the commit that produced the data.

Run from StochasticEntrySim/ after python -m paper.refresh and python -m paper.notebook_checks:

    python -m paper.explainer_v1_v5

The build fails if a ledger ID is missing, a notebook heading cannot be found at the cited commit, a placeholder is
left unfilled, a glyph is missing, or the text uses a phrase the paper avoids.
"""

from __future__ import annotations

import html
import json
import math
import re
import subprocess
import sys
from functools import lru_cache
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import pandas as pd
from reportlab.lib import colors
from reportlab.lib.pagesizes import letter
from reportlab.lib.units import inch
from reportlab.platypus import (BaseDocTemplate, CondPageBreak, Frame, KeepTogether, PageBreak, PageTemplate,
                                Paragraph, Spacer, Table, TableStyle)

from paper import explainer as X

PAPER = Path(__file__).resolve().parent
REPO = PAPER.parent.parent
DRIVE = Path(r"G:\My Drive")
OUT = PAPER / "EXPLAINER_V1_V5.pdf"
CHECKS = PAPER / "NOTEBOOK_CHECKS.csv"
GITHUB = "https://github.com/rk0604/ReEntryAI/blob"
BANNED = ("stress test", "AS1 is realistic", "plans as well", "for long-horizon planning")

NB_PATHS = {
    "v1": ("jepa-variant", "StochasticEntrySim/jepa_runs/full/ReEntryAI_JEPA_full_executed.ipynb"),
    "v1src": ("jepa-variant", "StochasticEntrySim/ReEntryAI_JEPA.ipynb"),
    "data": ("jepa-variant", "StochasticEntrySim/ReEntryAI_JEPA_data.ipynb"),
    "v2": ("jepa-v2", "StochasticEntrySim/ReEntryAI_JEPA_v2.ipynb"),
    "v3_0": ("jepa-v3", "StochasticEntrySim/ReEntryAI_JEPA_v3_0_testset.ipynb"),
    "v3_1": ("jepa-v3", "StochasticEntrySim/ReEntryAI_JEPA_v3_1_train.ipynb"),
    "v3_2": ("jepa-v3", "StochasticEntrySim/ReEntryAI_JEPA_v3_2_fly.ipynb"),
    "v3_3": ("jepa-v3", "StochasticEntrySim/ReEntryAI_JEPA_v3_3_analyze.ipynb"),
    "v3_pdf": ("jepa-v3", "StochasticEntrySim/ReEntryAI_JEPA_v3_resultspdf.ipynb"),
    "v4": ("space-jepa4", "StochasticEntrySim/ReEntryAI_JEPA_v4.ipynb"),
    "v5": ("space-jepa5", "StochasticEntrySim/ReEntryAI_JEPA_v5.ipynb"),
    "v5n": ("space-jepa5-needed", "StochasticEntrySim/ReEntryAI_JEPA_v5_needed.ipynb"),
    "rl5": ("space-jepa5", "StochasticEntrySim/ReEntryAI_RL_v5.ipynb"),
    "gpu": ("space-jepa5", "StochasticEntrySim/ReEntryAI_JEPA_v5_gpu_cost.ipynb"),
    "rlc": ("space-jepa5", "StochasticEntrySim/ReEntryAI_JEPA_v5_rl_cost.ipynb"),
    "kag": ("space-jepa5", "StochasticEntrySim/ReEntryAI_JEPA_v5_kaggle_rl.ipynb"),
}

# The version of each notebook cited by default: the commit of its data-producing session where the cells there
# hold the run (v3_3, v4: the executed copies saved to git; their layout equals the frozen commit's except a final
# "Done" cell), else the frozen commit. v5.ipynb stages are cited at their own session commits (see v5 below).
DEFAULT_COMMIT = {"v1": "f71fa96488", "v1src": "dc454a5917", "data": "00d205ecaa", "v2": "00a059a5e4",
                  "v3_0": "f0094aa6ca", "v3_1": "f0094aa6ca", "v3_2": "f0094aa6ca", "v3_3": "c747b92178",
                  "v3_pdf": "4f76edc0bb", "v4": "906ff425cd", "v5": "abbb3fc", "v5n": "f41340e8c4",
                  "rl5": "c7a8a12b0e", "gpu": "abbb3fc2d1", "rlc": "a1250cb5e6", "kag": "417409f548"}


def git(*args: str) -> str:
    return subprocess.run(["git", *args], cwd=str(REPO), check=True, capture_output=True, text=True,
                          encoding="utf-8").stdout


@lru_cache(maxsize=None)
def full_commit(c: str) -> str:
    return git("rev-parse", c).strip()


@lru_cache(maxsize=None)
def nb_json(key: str, commit: str) -> dict:
    return json.loads(git("show", f"{full_commit(commit)}:{NB_PATHS[key][1]}"))


@lru_cache(maxsize=None)
def head_commit(key: str) -> str:
    b, p = NB_PATHS[key]
    return git("log", "-1", "--format=%H", f"origin/{b}", "--", p).strip()


def heading_cell(key: str, text: str, commit: str) -> int:
    for i, c in enumerate(nb_json(key, commit)["cells"], 1):
        if c["cell_type"] == "markdown":
            first = "".join(c["source"]).strip().splitlines()
            if first and first[0].startswith("#") and text in first[0]:
                return i
    raise SystemExit(f"explainer_v1_v5: no heading containing {text!r} in {key} at {commit}")


CITED: Dict[Tuple[str, str], str] = {}


def nb_name(key: str) -> str:
    return NB_PATHS[key][1].split("/")[-1]


def nbc(key: str, text: Optional[str] = None, commit: Optional[str] = None, span: int = 2, cell: Optional[int] = None,
        head_too: bool = True) -> str:
    """A notebook citation: file @ commit, cells i-(i+span-1), linked to that version on GitHub."""
    commit = commit or DEFAULT_COMMIT[key]
    fc = full_commit(commit)
    CITED[(key, fc)] = commit
    if cell is None and text is not None:
        cell = heading_cell(key, text, commit)
    where = "" if cell is None else (f", cell {cell}" if span == 1 else f", cells {cell}\u2013{cell + span - 1}")
    url = f"{GITHUB}/{fc}/{NB_PATHS[key][1]}"
    s = f'<a href="{url}" color="#1d4e89"><u>{nb_name(key)}</u></a> @ `{commit[:7]}`{where}'
    hc = head_commit(key)
    if head_too and text is not None and hc != fc:
        try:
            hcell = heading_cell(key, text, hc)
            if hcell != cell:
                s += f" (cell {hcell} at the branch head `{hc[:7]}`)"
        except SystemExit:
            s += f" (not in the branch head `{hc[:7]}`)"
    return s


def drv(path: str) -> str:
    return f"`{path}`"


# --------------------------------------------------------------------------------------------------------------------
# Registry with a few extra formats; numbers get keys, and each study lists its keys with their sources
# --------------------------------------------------------------------------------------------------------------------

class Reg(X.Registry):
    def value(self, rid: str, spec: str) -> str:
        if spec in ("pct2", "km1", "n2", "int", "num0"):
            r = self.row(rid)
            v = X._num(r["value"])
            if not math.isfinite(v):
                raise SystemExit(f"explainer_v1_v5: {rid} has no numeric value for {spec}")
            self.units.setdefault(spec, set()).add(X._str(r["unit"]) or "-")
            return html.escape({"pct2": f"{v:.2f}%", "km1": f"{v:.1f} km", "n2": X._plain(v, 2),
                                "int": f"{v:,.0f}", "num0": f"{v:.0f}"}[spec])
        return super().value(rid, spec)


def esc(s) -> str:
    return html.escape(X._str(s))


_NOT_TAG = re.compile(r"<(?!/?(?:b|i|u|a|font|super|sub|br)\b)([^<>]*)>")


def angle(text: str) -> str:
    """Path placeholders such as <arm> or seed_<k> are text, not markup: escape every <...> that is not a tag."""
    return _NOT_TAG.sub(lambda m: f"&lt;{m.group(1)}&gt;", text)


def P(text: str, style: str = "body") -> Paragraph:
    return X.P(angle(text), style)


def B(text: str) -> Paragraph:
    return X.B(angle(text))


def C(text: str, style: str = "cell") -> Paragraph:
    return X.C(angle(text), style)


def cell(rid: str, spec: str) -> Paragraph:
    return C(X.REG.cell(rid, spec), "num")


def H1(t: str) -> Paragraph:
    return P(t, "h1")


def H2(t: str) -> Paragraph:
    return P(t, "h2")


def H2T(t: str) -> List:
    return [CondPageBreak(1.3 * inch), P(t, "h2t")]


def cap(t: str) -> Paragraph:
    return P(t, "caption")


def tbl(rows: List[List], widths: Sequence[float], extra=()) -> Table:
    return X.table(rows, widths, extra=extra)


def head_row(names: Sequence[str]) -> List:
    return [C(f"<b>{n}</b>", "head") for n in names]


# --------------------------------------------------------------------------------------------------------------------
# Ledger tables
# --------------------------------------------------------------------------------------------------------------------

class Ledger:
    def __init__(self):
        self.ent = pd.read_csv(PAPER / "ledger" / "entries.csv").set_index("id")
        self.inv = pd.read_csv(PAPER / "ledger" / "inventory_summary.csv")
        self.early = pd.read_csv(PAPER / "ledger" / "inventory_early.csv")
        self.snap = json.loads((PAPER / "ledger" / "snapshot.json").read_text(encoding="utf-8"))
        self.checks = pd.read_csv(CHECKS, dtype=str, keep_default_na=False)


LG: Ledger
PREFIX = {"v1": "v1", "v2": "v2", "v3": "v3", "v4": "v4", "v5": "v5", "legacy RL": "legacy"}


def entry_status(eid: str) -> str:
    st = LG.ent.loc[eid, "study"]
    for rid in (f"{PREFIX.get(st, st)}.{eid}", eid):
        if rid in X.REG.by.index:
            X.REG.table_ids.append(rid)
            return str(X.REG.by.loc[rid, "status"])
    return "(no registry number: a text entry)"


def entry_result(eid: str) -> str:
    t = X._str(LG.ent.loc[eid, "result"])
    if "JEPA objective" in t and not eid.startswith("T15"):
        # quoted only up to the study's own wording, which this document leaves to T15 (see the note on wording)
        t = re.sub(r":? ?the JEPA objective matters \(R0 better\)", " (R0 better) [\u2026]", t)
    return esc(t)


def entries_table(ids: Sequence[str], w: float, title: str) -> List:
    rows = [head_row(["ID", "Question (the study's own wording)", "Result, as the ledger quotes the study's table",
                      "Verdict / ledger status", "Drive source"])]
    for eid in ids:
        e = LG.ent.loc[eid]
        verdict = f"{esc(e['status'])} \u2192 <b>{esc(e['verdict'])}</b><br/>{entry_status(eid)}"
        src = esc(str(e["source"]).split(";")[0])
        rows.append([C(f"`{esc(eid)}`"), C(esc(e["question"])), C(entry_result(eid)), C(verdict), C(src, "src")])
    return [tbl(rows, [0.09 * w, 0.24 * w, 0.37 * w, 0.12 * w, 0.18 * w]),
            cap(f"{title}. Each row is a LEDGER.md entry (paper/ledger/entries.csv), which quotes the study's own "
                "criteria table on Drive. 'Verdict' is the study's status (met / not met / estimate) and the "
                "ledger's reading of it (supported / not supported / contradicted / open / estimate); below it, the "
                "registry status of the entry's number. Look an entry up with `python -m paper.query <study>.<ID>`.")]


def inv_cell(study: str, suite: str, arm: str, load: Optional[str] = None, stage: Optional[str] = None) -> str:
    s = LG.inv[(LG.inv.study == study) & (LG.inv.suite == suite) & (LG.inv.arm == arm)]
    if load is not None:
        s = s[s.load == load]
    if stage is not None:
        s = s[s.stage == stage]
    if not len(s):
        return "-"
    return f"{int(s.results.sum()):,} of {int(s.expected.sum()):,}"


def arms_table(rows: List[Tuple[str, str, str, str, str]], w: float, caption: str) -> List:
    out = [head_row(["Arm", "What it does (from the notebook)", "Where the notebook defines and runs it",
                     "Drive: flights / models", "Flights on Drive / design"])]
    for arm, what, where, drive, n in rows:
        out.append([C(f"`{arm}`"), C(what), C(where), C(drive, "src"), C(n)])
    return [tbl(out, [0.13 * w, 0.37 * w, 0.2 * w, 0.18 * w, 0.12 * w]), cap(caption)]


# --------------------------------------------------------------------------------------------------------------------
# Per-study number sources
# --------------------------------------------------------------------------------------------------------------------

class Section:
    """Records the keys and table IDs a study section uses, then lists their sources."""

    def __init__(self):
        self.k0 = len(X.REG.keys)
        self.t0 = len(X.REG.table_ids)

    def sources(self, w: float, label: str) -> List:
        keyed = [(rid, k) for rid, k in X.REG.keys.items() if k > self.k0]
        tids = list(dict.fromkeys(X.REG.table_ids[self.t0:]))
        if not keyed and not tids:
            return []
        rows = [head_row(["Key", "Ledger ID", "Status", "Drive file (or git) and row filter"])]
        for rid, k in sorted(keyed, key=lambda kv: kv[1]):
            r = X.REG.row(rid)
            col = X.STATUS_COLOR.get(str(r["status"]), "#333333")
            rows.append([C(f'<font color="{col}"><b>{k}</b></font>', "src"), C(f"`{esc(rid)}`", "src"),
                         C(f'<font color="{col}">{esc(r["status"])}</font>', "src"),
                         C(f"{esc(r['source_file'])}" + (f" \u2014 {esc(r['source_filter'])}" if X._str(r["source_filter"])
                                                          else ""), "src")])
        # table cells: group by source file and ID pattern
        groups: Dict[Tuple[str, str], List[str]] = {}
        for rid in tids:
            r = X.REG.row(rid)
            pat = re.sub(r"\.[^.]+$", ".*", rid) if rid.count(".") >= 2 else rid
            groups.setdefault((str(r["source_file"]), str(r["status"])), []).append(rid)
        for (src, stt), ids in groups.items():
            pats = sorted({re.sub(r"\.(n|success\w*|miss_\w+|peak_g\w*|rcs\w*|reversals|plan_ms|wall_s|score_km|"
                                  r"eff_rank|heat\w*|fp_med\w*@\d+s|val_\w+|std_med)$", ".<metric>", i) for i in ids})
            col = X.STATUS_COLOR.get(stt, "#333333")
            shown = ", ".join(f"`{esc(p)}`" for p in pats[:6]) + (f" (+{len(pats) - 6} more patterns)" if len(pats) > 6 else "")
            rows.append([C("table", "src"), C(f"{shown} ({len(ids)} cells)", "src"),
                         C(f'<font color="{col}">{esc(stt)}</font>', "src"), C(esc(src), "src")])
        t = tbl(rows, [0.05 * w, 0.37 * w, 0.08 * w, 0.5 * w])
        return [CondPageBreak(1.2 * inch), P(f"Where the numbers in {label} come from", "h2t"), t,
                cap("Every number above is read from the ledger registry (paper/ledger/numbers.csv) by this ID. The "
                    "Drive file is relative to My Drive; a 'git' source is the study branch on GitHub. "
                    "`python -m paper.query <ID>` prints the full record (computation, code commit, file time).")]


# --------------------------------------------------------------------------------------------------------------------
# Front matter
# --------------------------------------------------------------------------------------------------------------------

def front(w: float, commit: str) -> List:
    snap = LG.snap
    ch = LG.checks
    n_same = int((ch.result == "same").sum())
    n_na = int((ch.result == "n/a").sum())
    n_diff = int((ch.result == "DIFFERS").sum())
    s = [P("SpaceJEPA v1\u2013v5: every experiment and arm, with its sources", "title"),
         P("What each study asked, what each arm (a controller, or a model flown by the planner) did according to the "
           "notebook cells that define and run it, what came out, and where each piece of evidence is: the notebook "
           "version on GitHub and its cells, the folders and files on Google Drive, and the ledger ID of every number.",
           "subtitle"),
         P(f"Built by `paper/explainer_v1_v5.py` on branch `claude/source-of-truth-50f2e9`. Numbers: ledger snapshot "
           f"{esc(snap['snapshot_utc'])} (commit `{commit}`). Notebooks: github.com/rk0604/ReEntryAI, read with "
           f"`git show <commit>:<path>` (the local study branches equal GitHub's). Drive: My Drive, read only. "
           f"Checks: `paper/NOTEBOOK_CHECKS.csv`, {len(ch)} checks, {n_same} the same, {n_diff} different, {n_na} "
           "informational. v6 (`ReEntryAI_jepa_v6` on Drive, branch `space-jepa6`) is not covered.", "meta")]
    box = [P("How to read the citations", "boxhead"),
           B("**Notebook:** `file @ commit, cells a\u2013b` is the markdown heading cell a and the code cell b that "
             "runs it, numbered from 1 in that version of the notebook; the file name links to that version on "
             "GitHub. The commit is the one whose session produced the data (read from the Drive records; "
             "`paper/RUNS.md`). Where the branch head numbers the same section differently, its cell is given too."),
           B("**Drive:** paths are relative to My Drive. `04_flights/results/` holds one JSON per flight (and "
             "`telemetry/` its 1 Hz record), `02_models/<arm>/seed_<k>/` a trained model, `05_analysis/tables/` "
             "the study's own analysis, `05_analysis/captions.json` what each table and figure shows and which "
             "file its data comes from, `06_report/` the study's report."),
           B("**Numbers:** a small coloured key after a number points to the source table at the end of its study "
             "section (ledger ID, status, Drive file, row filter). Tables give their IDs in that list instead. "
             "Status: <font color='#15803d'>final</font> (v5's own finished tables), <font color='#0f766e'>official"
             "</font> (the study's own Drive output; v1 from git), <font color='#c2410c'>provisional</font>, "
             "<font color='#7c3aed'>pending</font>."),
           B("**Signs:** v5's J-each is arm \u2212 R0 on log miss (above 0: the arm misses more); T16 (E3 on AS1 and "
             "DS1) is R0 \u2212 arm; v5's G, D, A and Q criteria are v2single \u2212 baseline on success@5km; v4's "
             "ablations are variant \u2212 R0 (A) and variant \u2212 v1 (B) on log miss."),
           B("**Words:** success@5km = the capsule reaches drogue deploy (7.6 km altitude) less than 5 km from the "
             "target; log miss = ln(miss in km), so a mean paired difference of d is a geometric-mean miss ratio of "
             "e<super>d</super>; paired = the same entry case, atmosphere, training seed and planner noise stream "
             "(common random numbers); a seed is one training run of a model."),
           B("**Wording:** this document says 'JEPA training' for the latent-prediction loss plus SIGReg that the "
             "JEPA arms train with; the study's own phrase is quoted only in the T15 rows.")]
    s += [X.boxed(box, w), Spacer(1, 6)]
    return s


def checks_section(w: float) -> List:
    ch = LG.checks
    s = [H1("1. Do the notebooks agree with the ledger and with Drive?")]
    s.append(P("Before explaining anything, every notebook was checked against LEDGER.md (its registry and entries) "
               "and against the files on Drive, by `python -m paper.notebook_checks`. Only three notebooks kept their "
               "outputs in git: v1's executed full run, v3's analysis notebook and v4's notebook (an output saved "
               "mid-study). For those, each printed number was compared with the ledger and with the Drive file the "
               "ledger reads. For every notebook, the design its cells state (arms, suites, conditions, seeds, "
               "flight counts, trainings) was compared with what Drive holds, counted from the folders, and with the "
               "ledger's inventory. The ledger entries were compared with the Drive criteria tables they quote."))
    g = ch.groupby(["study", "kind", "result"]).size().unstack(fill_value=0)
    rows = [head_row(["Study", "Kind of check", "Same", "Different", "Informational"])]
    for (st, kind), r in g.iterrows():
        rows.append([C(esc(st)), C(esc(kind)), C(str(r.get("same", 0))), C(str(r.get("DIFFERS", 0))),
                     C(str(r.get("n/a", 0)))])
    s += [tbl(rows, [0.16 * w, 0.24 * w, 0.2 * w, 0.2 * w, 0.2 * w]),
          cap(f"{len(ch)} checks in `paper/NOTEBOOK_CHECKS.csv` (one row each: notebook and cell, Drive file, ledger "
              "ID, the three values and the result). The full list is the appendix.")]
    s.append(P("**What the checks found.**"))
    s.append(B("Every printed number and every stated design fact matches the ledger and Drive. Examples: v1's "
               "closed-loop table (cell 22 of the executed copy) against the ledger's 52 `v1.printed.*` numbers; v3's "
               "criteria C1\u2013C7 and Bridge (cell 8 of `v3_3_analyze`) against `05_analysis/tables/T05_criteria.csv` "
               "and LEDGER.md; v3's T01 printout (cell 9) against `T01_metrics_primary.csv`; v4's stage totals, E0 "
               "checks and training count (cells 7, 9, 13) against `01_checks/` and `02_models/`; v5's flight counts "
               "per suite and arm, the E3 trainings and the T05, T15 and T16 tables against LEDGER.md."))
    s.append(B("v1 has no Drive folder: its numbers exist only in the executed notebook in git, which the ledger reads "
               "(`inventory_early.csv`). The committed `ReEntryAI_JEPA.ipynb` on `jepa-variant` holds a quick-mode "
               "smoke run (24 episodes), not the study."))
    s.append(B("The cell numbering of three notebooks changed after their data were produced: `ReEntryAI_JEPA_v5.ipynb` "
               "(sections were renumbered and moved on 2026-11-18/19), `ReEntryAI_RL_v5.ipynb` (an extended-pilot "
               "section was added) and `v3_3_analyze` (a cell was added near the top). That is why every citation "
               "names the commit that ran it; the informational rows of the check list record it."))
    s.append(B("One cosmetic ledger point: the v2 arm 'v2 (no unc.)' has IDs with a double dot "
               "(`v2.closed_loop_summary.<truth>.v2_no_unc..<metric>`); the values are right."))
    return s


def map_section(w: float) -> List:
    s = [H1("2. Notebooks and experiments: which ran what")]
    s.append(P("The mapping is not one to one. One notebook can hold several experiments (v1's notebook trains, "
               "evaluates open loop and flies closed loop; `ReEntryAI_JEPA_v4.ipynb` runs E0\u2013E4). One experiment can "
               "span several notebooks (v3 is four notebooks; v5's E3 arm `mlp_direct` first trained in "
               "`ReEntryAI_JEPA_v5.ipynb` and was retrained in `ReEntryAI_JEPA_v5_needed.ipynb`; v5's criteria pair "
               "flights from three study folders). The table lists every notebook, the commits whose sessions "
               "wrote data, and where on Drive they wrote."))
    rows = [head_row(["Notebook (branch)", "Experiments it holds", "Commits that wrote data", "Writes to (My Drive)"])]
    data = [
        ("v1", "v1: data synthesis (320 flights), world model, probers, predictive baseline, open loop, closed loop",
         "the executed copy `f71fa96`", "nothing (run on a laptop; outputs in git, `jepa_runs/`)"),
        ("data", "the 6,000 wide-envelope training flights used by v2\u2013v5", "`00d205e` (no commit in the files)",
         "`ReEntryAI_jepa_data/wide_6000/`"),
        ("v2", "v2: SIGReg sweep, 5-member ensemble, v1-wide, open loop, closed loop, criteria 1\u20136",
         "not recorded (file times only)", "`ReEntryAI_jepa_v2/full/`"),
        ("v3_0", "v3: the 64-case test set", "frozen `f0094aa`", "`ReEntryAI_jepa_v3/01_testset/`"),
        ("v3_1", "v3: v1 and v2 training, 5 seeds each", "frozen `f0094aa`", "`ReEntryAI_jepa_v3/02_models/`"),
        ("v3_2", "v3: all 5,120 flights", "frozen `f0094aa`", "`ReEntryAI_jepa_v3/04_flights/`"),
        ("v3_3", "v3: open loop, tables, criteria C1\u2013C7 and Bridge", "frozen `f0094aa` (executed copy `c747b92`)",
         "`ReEntryAI_jepa_v3/03_open_loop/`, `05_analysis/`"),
        ("v3_pdf", "v3: the report PDF", "`4f76edc`", "`ReEntryAI_jepa_v3/06_report/`"),
        ("v4", "v4: E0 checks, E1 planner vs model, E2 load, E3 ablations (70 trainings), E4 case 10, open loop, "
               "analysis, report", "frozen `2565808` (7 activity windows)", "`ReEntryAI_jepa_v4/`"),
        ("v5", "v5: benchmark and gates, legacy RL, tuning, A256 laws, ORB-1 block 1 (laws, classical), DS1 and AS1 "
               "(laws, classical), exploratory arms, the first E3 attempt (`mlp_direct` \u00d73), RL imitation pilots",
         "`f4503a7`, `eb0ad95`, `20daea2`, `abbb3fc`, `4c4b011`, `417409f` (11 sessions)", "`ReEntryAI_jepa_v5/`"),
        ("v5n", "v5 notebook 1: E2 and robustness (v2single, mppi_filtered), R0 on AS1/DS1, E3 (four arms, "
                "5 seeds), open loop, timing, the final analysis (T01\u2013T16, T15) and report", "`f41340e` (16 sessions)",
         "`ReEntryAI_jepa_v5/` (the same folder; v5.ipynb then stops at Setup)"),
        ("rl5", "v5 notebook 2: RL gates RI and RP for three arms, analysis RQ3", "`c7a8a12`",
         "`ReEntryAI_rl_v5/` (reads v3, v4, v5 read only)"),
        ("gpu", "a cost probe: GPU hours of v5's remaining work (not a result)", "`abbb3fc`", "`ReEntryAI_v5_gpu_cost/`"),
        ("rlc", "a cost probe: RL hours (not a result)", "`a1250cb`", "`ReEntryAI_v5_rl_cost/`"),
        ("kag", "RL on Kaggle (planned; superseded)", "no Drive evidence of a run", "(only `00_study/kaggle/` hand-off files)"),
    ]
    for key, exp, commits, where in data:
        rows.append([C(f"{nbc(key, cell=None, head_too=False)}<br/>({esc(NB_PATHS[key][0])})"), C(exp), C(commits),
                     C(where, "src")])
    s += [tbl(rows, [0.27 * w, 0.37 * w, 0.18 * w, 0.18 * w]),
          cap("Commits from the flight and model records on Drive and `paper/RUNS.md` (v3 and v4 kept no session "
              "logs; v5's sessions are lines in `00_study/logs/setup.log`). Inputs read across studies: v3\u2013v5 read "
              "`ReEntryAI_jepa_data/wide_6000/`; v4 reads v3's flights and checkpoints; v5 reads v3's `v2single` "
              "and v4's `R0` flights and checkpoints; notebook 2 reads v3\u2013v5.")]
    return s


# --------------------------------------------------------------------------------------------------------------------
# v1
# --------------------------------------------------------------------------------------------------------------------

def study_v1(w: float) -> List:
    sec = Section()
    s = [PageBreak(), H1("3. v1: a latent world model planned with MPPI (October 2026)")]
    s.append(P(f"**Question** ({nbc('v1', 'ReEntryAI', span=1)}): can a JEPA-style latent world model, trained only on "
               "randomized simulator flights, steer the Orion capsule to the drogue-deploy target by planning with MPPI "
               "instead of with a learned policy? The bar is the classical predictor-corrector."))
    s.append(P(f"**Where it ran.** The study is the executed full run {nbc('v1', cell=None)} (cell 3: `MODE=full`, "
               "320 episodes, 16 test cases, 256 MPPI samples), run on a laptop CPU. The notebook "
               f"{nbc('v1src', cell=None)} on `jepa-variant` holds a quick-mode smoke run, not the study. **Drive:** "
               "none; v1 predates the Drive layout. The model checkpoint and the classical cache are in git "
               "(`jepa_runs/full/jepa_ckpt.pt`, `jepa_runs/classical_cache.pkl`). The plan is `jepa/PLAN.md` on "
               "`jepa-variant`."))
    s.append(P("**Experiments in this one notebook.**"))
    s.append(B(f"**Data** ({nbc('v1', 'Data synthesis')}): 320 flights, half with smooth random (Gaussian-process) bank "
               "profiles and half with reversal-structured ones (slowly varying magnitude, sign flips every 60\u2013200 s), "
               "each flown through the full simulator (bank actuator at 20\u00b0/s, roll loop, RCS, 3DOF), with the truth "
               "drawn per flight: density and L/D \u00d7U(0.85, 1.15), mass \u00d7U(0.95, 1.05). Split by episode "
               f"256/32/32 ({nbc('v1', 'Macro-step')})."))
    s.append(B(f"**World model, JEPA-trained** ({nbc('v1', 'Stage 1', span=3)}): a causal TCN encodes the last 35 s "
               "(7 steps of 5 s) of state into a 32-dim latent, a second TCN encodes the last 7 bank commands, and a "
               "GRU rolls the latent forward on the encoded commands. Loss: the rollout must match the encoded "
               "future (latent MSE) plus SIGReg, which keeps the latents isotropic Gaussian; no decoder. Cell 11 "
               "prints 26,208 parameters."))
    s.append(B(f"**Probers on the frozen latents** ({nbc('v1', 'Stage 2')}): the PI prober outputs three corrections "
               "(log drag factor, log L/D factor, bank offset) to a deliberately crude nominal model (one exponential "
               "atmosphere, one ballistic coefficient) integrated through the exact 3DOF equations; an MLP prober "
               "(free-form state increments) and the physics prior alone (corrections at zero) are ablations."))
    s.append(B(f"**Predictive baseline** ({nbc('v1', 'Baseline')}): the same encoders regressing the next physical "
               "state one step ahead (teacher-forced), then rolled out on its own predictions; cell 16 prints 12,890 "
               "parameters."))
    s.append(B(f"**Open loop** ({nbc('v1', 'Open-loop evaluation', span=4)}): rollout error against unroll length, "
               "and the predicted drogue point against the true one from 400 to 50 s to go, for JEPA+PI, JEPA+MLP, "
               "the physics prior, the predictive model and the classical predictor's physics at nominal "
               "parameters. These printouts (cells 18\u201320) are not in the ledger."))
    s.append(B(f"**Closed loop** ({nbc('v1', 'Closed loop', span=3)}): the three arms below on the first 16 cases of "
               "the frozen held-out test set, under two truths."))
    s += arms_table([
        ("classical", "The classical predictor-corrector (the simulator's baseline guidance); its predictor assumes "
                      "nominal density and L/D in both truths.", nbc("v1", "Closed loop"),
         "git: `jepa_runs/classical_cache.pkl` (no per-flight records)", "summary only (32)"),
        ("jepa", "MPPI every 5 s on the world model + PI prober: 256 bank sequences sampled around the warm start "
                 "(noise on 6 knots), each rolled to drogue altitude; cost = predicted miss + smoothness + load over "
                 "8 g + flight-path angle steeper than 82\u00b0; softmax average; reversals come from the cost.",
         nbc("v1", "Closed loop"), "git: `jepa_runs/full/jepa_ckpt.pt`", "summary only (32)"),
        ("pred", "The same MPPI on the predictive baseline (the SkyJEPA paper's comparison).", nbc("v1", "Closed loop"),
         "git: `jepa_runs/full/jepa_ckpt.pt`", "summary only (32)"),
    ], w, "v1's closed-loop arms. Truths: `nominal` (the classical predictor's own model) and `mismatch` (density "
          "\u00d70.88, L/D \u00d70.88; inside the world model's training range). 16 cases \u00d7 2 truths per arm; the "
          "notebook printed summaries only (`paper/ledger/inventory_early.csv`).")
    rows = [head_row(["Truth", "Arm", "Within 25 km", "Median miss", "p90 miss", "Mean peak g", "Planning per decision"])]
    for tag in ("nominal", "mismatch"):
        for arm in ("classical", "jepa", "pred"):
            b = f"v1.printed.{tag}.{arm}"
            rows.append([C(tag), C(f"`{arm}`"), cell(f"{b}.success", "pct2"), cell(f"{b}.miss_med_km", "km"),
                         cell(f"{b}.miss_p90_km", "km"), cell(f"{b}.peak_g_mean", "g"),
                         cell(f"{b}.plan_ms", "ms") if arm != "classical" else C("-", "num")])
    s += [tbl(rows, [0.13 * w, 0.13 * w] + [0.148 * w] * 5),
          cap("v1 closed loop, as printed in cell 22 of the executed copy (IDs `v1.printed.<truth>.<arm>.<metric>`, "
              "official, source git `origin/jepa-variant`). Success here is within 25 km (cell 24's bar).")]
    s += entries_table(["v1"], w, "v1's ledger entry (no pre-registered criterion; the ledger reads it as open)")
    s.append(P("**What it means.** On these 16 cases v1's planner reached the 25 km bar as often as the classical "
               f"controller in nominal air ({{{{v1.printed.nominal.jepa.success|pct2}}}} against "
               f"{{{{v1.printed.nominal.classical.success|pct2}}}}) and more often under the thinner-air mismatch "
               f"({{{{v1.printed.mismatch.jepa.success|pct2}}}} against {{{{v1.printed.mismatch.classical.success|pct2}}}}), "
               "while the prediction-only planner trailed both. Two cautions frame everything after v1: 16 cases is "
               "small, and the learned planner flew with an 8 g soft limit and pulled more load than the classical "
               f"controller ({{{{v1.printed.nominal.jepa.peak_g_mean|g}}}} against "
               f"{{{{v1.printed.nominal.classical.peak_g_mean|g}}}} mean peak in nominal air). v3 fixes both (64 cases, "
               "4 atmospheres, 5 seeds, 4.5 g)."))
    s += sec.sources(w, "v1")
    return s


# --------------------------------------------------------------------------------------------------------------------
# data + v2
# --------------------------------------------------------------------------------------------------------------------

def study_v2(w: float) -> List:
    sec = Section()
    s = [PageBreak(), H1("4. The wide training data, and v2: an attention-based ensemble (October 2026)")]
    s.append(H2("4.1 The 6,000 wide-envelope flights (shared by v2\u2013v5)"))
    s.append(P(f"{nbc('data', 'SpaceJEPA', span=1)} collects 6,000 flights across a wide entry envelope (entry altitude "
               "100\u2013140 km, speed 6.8\u20138.6 km/s, flight-path angle \u22121\u00b0 to \u22126\u00b0, any heading, start "
               "latitude \u00b130\u00b0; density and L/D \u00d70.70\u20131.30, mass \u00d70.90\u20131.10), with the same random "
               f"steering as v1 and the full simulator. It saves them in shards of 250 ({nbc('data', 'Collect all')}) "
               f"and merges them ({nbc('data', 'Merge', span=1)}). **Drive:** {drv('ReEntryAI_jepa_data/wide_6000/')}: "
               "`shard_000.pkl` to `shard_023.pkl` and `episodes_wide_6000.pkl` (24 shards and the merged file, checked). "
               "Every later study reads this folder read only. No ledger numbers."))
    s.append(H2("4.2 v2"))
    s.append(P(f"**Question** ({nbc('v2', 'SpaceJEPA v2', span=1)}): v1 matched the classical controller in nominal "
               "air but showed a bias in denser air. Does a much larger model trained on the wide data (an ensemble of "
               "five attention-based world models, 2.45M parameters each) remove that weakness, and is the gain the "
               "model's or the data's? **Notebook:** the one above (`jepa-v2`); its saved copy in git has no outputs. "
               f"**Drive:** {drv('ReEntryAI_jepa_v2/full/')} (closed_loop.csv, closed_loop_summary.csv, "
               "decision_criteria.csv, footprint_wide_test.csv, footprint_v1_home.csv, lambda_sweep.csv, sweep/, "
               "the checkpoints) and `ReEntryAI_jepa_v2/closed_loop_cache_full.pkl`. One run, 2026-10-18 (file times; "
               "`paper/RUNS.md`). Plan: `jepa/PLAN.md` \u00a711 on `jepa-v2`."))
    s.append(P("**Experiments in the notebook.**"))
    s.append(B(f"**The v2 model** ({nbc('v2', 'The v2 world model', span=3)}): inputs add the drag and L/D corrections "
               "measured from the IMU (`cD_meas`, `cL_meas`); the state encoder is a banded causal transformer with an "
               "exact 120 s receptive field; one action token per 5 s step from the last 4 commands; a causal "
               "transformer predictor; 5 members, each with its own encoder, predictor and prober."))
    s.append(B(f"**SIGReg weight sweep** ({nbc('v2', 'SIGReg weight sweep')}): one member per \u03bb, each scored on "
               "the validation footprint error (geometric mean of the median errors at 300, 200 and 100 s to go), not "
               "on the latent loss. Results in `lambda_sweep.csv` (table below)."))
    s.append(B(f"**Training** ({nbc('v2', 'Stage 1: the JEPA ensemble', span=3)}, {nbc('v2', 'Stage 2', span=2)}): "
               "JEPA training (masked multi-step latent MSE + per-step SIGReg) with the horizon curriculum 24 \u2192 48 "
               "\u2192 96 steps, then the physics-informed probers, which now also see the rollout's own altitude and "
               "speed."))
    s.append(B(f"**CPU work in the background** ({nbc('v2', 'Start the CPU work')}): `v1-wide` (v1's exact "
               "architecture and recipe retrained on the wide training split) and the classical flights."))
    s.append(B(f"**Open loop** ({nbc('v2', 'Open loop')}, {nbc('v2', 'The dense-air question', span=2)}, "
               f"{nbc('v2', 'home turf', span=3)}): footprint error on the wide test flights (`footprint_wide_test.csv`) "
               "and on v1's narrow test set (`footprint_v1_home.csv`); the signed along-track error by truth density; "
               "ensemble spread against error; a linear readout of the truth factors from the latent."))
    s.append(B(f"**Closed loop** ({nbc('v2', 'Closed loop', span=3)}) and **criteria** "
               f"({nbc('v2', 'Decision criteria')}): the arms below, then six criteria fixed before the full run."))
    s += arms_table([
        ("classical", "The predictor-corrector; its predictor keeps the nominal model.", nbc("v2", "Start the CPU work"),
         "`ReEntryAI_jepa_v2/full/closed_loop.csv` (controller == classical)", "64 of 64"),
        ("v1", "The shipped v1 model (320 narrow-corridor flights) through v1's unchanged MPPI.", nbc("v2", "Closed loop"),
         "same file", "64 of 64"),
        ("v1-wide", "v1's architecture and recipe retrained on the wide data: separates 'more data' from 'better "
                    "model'.", nbc("v2", "Start the CPU work"), "same file; `v1_wide_ckpt.pt`", "64 of 64"),
        ("v2", "v1's MPPI (same samples, knots, temperature and cost terms, 256 samples) with the cost averaged over "
               "the 5 members plus 1 km per km of rms spread of their predicted landing points (`w_unc_km = 1.0`, "
               "cell 29); all flights of a truth "
               "in lockstep on the GPU.", nbc("v2", "Closed loop"), "same file; `v2_ckpt.pt`", "64 of 64"),
        ("v2 (no unc.)", "The same ensemble with the disagreement penalty off: what the uncertainty term buys.",
         nbc("v2", "Closed loop"), "same file", "64 of 64"),
    ], w, "v2's closed-loop arms: 16 cases \u00d7 4 truths each, 8 g soft limit (v1's). Truths (cell 13): `nominal` "
          "\u00d71/\u00d71, `mismatch` density \u00d70.88 and L/D \u00d70.88, `mismatch_high` \u00d71.12/\u00d71.12 (v1's weak spot), "
          "`out_of_range` \u00d70.78/\u00d70.80 (outside v1's training range). Flight counts from `inventory_early.csv`, "
          "checked against the file.")
    rows = [head_row(["Truth", "classical", "v1", "v1-wide", "v2", "v2 (no unc.)"])]
    slug = {"v2 (no unc.)": "v2_no_unc."}
    for tag in ("nominal", "mismatch", "mismatch_high", "out_of_range"):
        r = [C(tag)]
        for arm in ("classical", "v1", "v1-wide", "v2", "v2 (no unc.)"):
            b = f"v2.closed_loop_summary.{tag}.{slug.get(arm, arm)}"
            r.append(C(f"{X.REG.cell(b + '.success', 'pct')} \u00b7 {X.REG.cell(b + '.miss_med_km', 'km')}", "num"))
        rows.append(r)
    s += [tbl(rows, [0.15 * w] + [0.17 * w] * 5),
          cap("v2 closed loop: within 25 km \u00b7 median miss, per truth and arm (IDs "
              "`v2.closed_loop_summary.<truth>.<arm>.success` and `.miss_med_km`, official, from "
              "`ReEntryAI_jepa_v2/full/closed_loop_summary.csv`; success there is within 25 km).")]
    rows = [head_row(["SIGReg \u03bb", "Score (km, lower is better)", "Effective rank of the latent (of 64)"])]
    for lam in ("0.01", "0.02", "0.04", "0.08", "0.16"):
        b = f"v2.lambda_sweep.lambda{lam}"
        rows.append([C(lam), cell(f"{b}.score_km", "n3"), cell(f"{b}.eff_rank", "n2")])
    s += [tbl(rows, [0.2 * w, 0.4 * w, 0.4 * w]),
          cap("v2's SIGReg sweep (IDs `v2.lambda_sweep.lambda<\u03bb>.score_km` and `.eff_rank`, official, from "
              "`ReEntryAI_jepa_v2/full/lambda_sweep.csv`). \u03bb = 0.08 has the lowest score; v3 fixes \u03bb at 0.08, "
              "'the value v2's validation sweep chose' (`jepa/v3_plan.md` \u00a72.2 at `f0094aa`).")]
    s += entries_table([f"v2-{i}" for i in range(1, 7)], w, "v2's six decision criteria (cell 31's table)")
    s.append(P("**What it means.** Criteria 2 and 3 hold: on the wide test flights v2's predicted landing point is "
               "closer to the truth than both v1-wide's and the nominal physics model's at 200 and 300 s to go, so the "
               "gain is the model's and not only the data's. Criteria 1, 4 and 6 were recorded as met by the notebook, "
               "which the ledger cannot recompute from the saved files (open). Criterion 5 fails: v2 did not land "
               "within 25 km in at least 95% of flights under every truth, and in dense air its median miss was above "
               "the classical controller's. As in v1, 16 cases is small and the 8 g limit lets the learned arms pull "
               "more load; v3 tests the same comparison properly."))
    s += sec.sources(w, "4")
    return s


# --------------------------------------------------------------------------------------------------------------------
# v3
# --------------------------------------------------------------------------------------------------------------------

def study_v3(w: float) -> List:
    sec = Section()
    s = [PageBreak(), H1("5. v3: the confirmatory study, v1 against v2 against classical at 4.5 g (October 2026)")]
    s.append(P(f"**Question** ({nbc('v3_0', 'SpaceJEPA v3', span=1)}): a pre-registered study of v1, v2 and the "
               "classical predictor-corrector: is v2 better than v1 at an equal training budget, and does it beat the "
               "classical controller when both are held to about the same load? Statistics and criteria were fixed "
               "before any v3 flight (`jepa/v3_plan.md` \u00a78 at `f0094aa`). **Four notebooks, one study,** all "
               "writing **Drive** `ReEntryAI_jepa_v3/`, frozen at `f0094aa` (v3's flight records carry no commit; "
               "`00_study/study_config.json` does)."))
    rows = [head_row(["Notebook", "What it does", "Drive"])]
    for key, what, where in [
        ("v3_0", f"Freezes the 64 entry cases ({nbc('v3_0', 'Freeze the committed', head_too=False)}): 16 bridge cases "
                 "(v1/v2's frozen test entries) and 48 new Sobol cases (entry altitude 105\u2013135 km, speed 7.2\u20138.4 "
                 "km/s, angle \u22121.5\u00b0 to \u22124\u00b0, any heading), all aimed at 15\u00b0N 15\u00b0E; feasibility per "
                 f"atmosphere at \u2264 4.5 g ({nbc('v3_0', 'Feasibility', head_too=False)}); coverage figures F01, F02.",
         "`01_testset/` (v3_testset.csv: 64 rows, checked; footprints.csv; F01, F02)"),
        ("v3_1", f"Trains v2 and v1 for seeds 0\u20134 ({nbc('v3_1', 'Train, seed by seed', head_too=False)}) on the "
                 "6,000 flights with one fixed 80/10/10 split.", "`02_models/{v1,v2}/seed_<k>/ckpt.pt` (5 each, "
                                                                  "checked), training logs and curves"),
        ("v3_2", f"Flies every flight, classical first on the CPU ({nbc('v3_2', 'Classical predictor', head_too=False)}),"
                 f" then the learned arms seed by seed ({nbc('v3_2', 'Learned controllers', head_too=False)}).",
         "`04_flights/results/<arm>/<load>/` (one JSON per flight) and `telemetry/` (1 Hz, with RCS fuel)"),
        ("v3_3", f"Open loop per model and seed ({nbc('v3_3', 'Open loop', head_too=False)}), then tables, "
                 f"statistics, criteria and figures ({nbc('v3_3', 'Closed loop: tables', span=3, head_too=False)}). "
                 "Its report cell failed (cell 11: `reportlab` missing).",
         "`03_open_loop/` (25 files), `05_analysis/tables/T01\u2013T11`, `figures/`, `captions.json`"),
        ("v3_pdf", "Builds the report PDF.", "`06_report/SpaceJEPA_v3_full_results.pdf`"),
    ]:
        rows.append([C(nbc(key, cell=None, head_too=False)), C(what), C(where, "src")])
    s += [tbl(rows, [0.26 * w, 0.47 * w, 0.27 * w]),
          cap("v3's notebooks (branch `jepa-v3`). `v3_3_analyze` is cited at `c747b92`, the executed copy saved to git "
              "with its outputs (cell 4 prints `git=f0094aa6ca`); at `f0094aa` the same sections sit one cell earlier.")]
    s.append(P("**Shared design** (`v3_plan.md` \u00a71.4, \u00a72, \u00a74 at `f0094aa`; the fly notebook's cell 1): 64 cases "
               "\u00d7 4 atmospheres = 256 conditions (`nominal`; thin `mismatch` \u00d70.88; dense `mismatch_high` "
               "\u00d71.12; `out_of_range` density \u00d70.78, L/D \u00d70.80). Every learned arm flies through one lockstep "
               "MPPI runner: 256 samples, 6 noise knots, 30\u00b0 noise, 4 iterations at entry interface and 1 after, "
               "the soft load limit as a cost of 50 km per g\u00b2 above it. A given (seed, case, atmosphere) gets the "
               "same MPPI noise stream for every learned arm (common random numbers), so paired differences come "
               "from the model alone."))
    s += arms_table([
        ("classical", "The predictor-corrector, deterministic, its own guidance; all 256 conditions re-flown so every "
                      "flight has telemetry.", nbc("v3_2", "Classical predictor", head_too=False),
         "`ReEntryAI_jepa_v3/04_flights/results/classical/`", inv_cell("v3", "A256", "classical")),
        ("v1", "v1's recipe (26k-parameter TCN + GRU and a 6k prober, one model) at v2's budget per member: 24,000 "
               "steps \u00d7 256 windows, then 6,000 \u00d7 512; pooled SIGReg \u03bb 0.02; soft limit 4.5 g.",
         nbc("v3_1", "Train, seed by seed", head_too=False) + "; " + nbc("v3_2", "Learned controllers", head_too=False),
         "`.../results/v1/4.5g/`; `02_models/v1/`", inv_cell("v3", "A256", "v1", "4.5g", stage="learned @4.5g")),
        ("v2", "The 5-member ensemble (12.3M parameters), per-step SIGReg \u03bb fixed at 0.08; MPPI cost averaged over "
               "the members plus the disagreement term; 4.5 g.", nbc("v3_2", "Learned controllers", head_too=False),
         "`.../results/v2/4.5g/`; `02_models/v2/`", inv_cell("v3", "A256", "v2", "4.5g", stage="learned @4.5g")),
        ("v2single", "Member 0 of each seed's ensemble flown alone (no averaging, no disagreement term): 'a better "
                     "model' against '5 models'.", nbc("v3_2", "Learned controllers", head_too=False),
         "`.../results/v2single/4.5g/`", inv_cell("v3", "A256", "v2single")),
        ("v1, v2 @ 8 g", "Seed 0 at the earlier 8 g limit: what load matching costs.", nbc("v3_2", "Learned controllers", head_too=False),
         "`.../results/v1/8g/`, `.../v2/8g/`", f"{inv_cell('v3', 'A256', 'v1', '8g')} + {inv_cell('v3', 'A256', 'v2', '8g')}"),
        ("v2 noise repeats", "Seed 0, two extra MPPI noise streams at 4.5 g: the planner's own randomness.",
         nbc("v3_2", "Learned controllers", head_too=False), "inside `.../results/v2/4.5g/` (1,792 files = 1,280 + 512)",
         inv_cell("v3", "A256", "v2", "4.5g", stage="planner-noise repeats")),
    ], w, "v3's arms (the fly notebook's cell 1 table). Flights on Drive from the ledger inventory; the checks counted "
          "the same files on Drive. In all, 5,120 flights, which cell 8 of `v3_3_analyze` reports analysing.")
    rows = [head_row(["Arm", "Atmosphere", "success@5km", "Median miss", "p90 miss", "Mean peak g"])]
    for arm in ("classical", "v1", "v2", "v2single"):
        for atm in ("nominal", "mismatch", "mismatch_high", "out_of_range"):
            b = f"v3.T01.{arm}.{atm}"
            rows.append([C(f"`{arm}`"), C(atm), cell(f"{b}.success5", "pct"), cell(f"{b}.miss_median_km", "km"),
                         cell(f"{b}.miss_p90_km", "km"), cell(f"{b}.peak_g_mean", "g")])
    s += [tbl(rows, [0.14 * w, 0.18 * w] + [0.17 * w] * 4),
          cap("v3's T01 at 4.5 g: mean over the 5 seeds (classical: one deterministic run). IDs "
              "`v3.T01.<arm>.<atmosphere>.<metric>`, official, from `ReEntryAI_jepa_v3/05_analysis/tables/"
              "T01_metrics_primary.csv`; the same table is printed in cell 9 of `v3_3_analyze` (checked).")]
    s += entries_table(["C1", "C2", "C3", "C4", "C5", "C6", "C7", "Bridge"], w,
                       "v3's pre-registered criteria (`v3_plan.md` \u00a78.2; printed in cell 8 of `v3_3_analyze`)")
    s.append(P("**What it means.** At an equal budget and a 4.5 g limit, v2 lands within 5 km far more often than v1 "
               "(C1) and than the classical controller (C2), in every seed, and stays above 90% on the feasible "
               "conditions of every atmosphere (C4) with no heating penalty (C5) and little seed-to-seed spread (C6). "
               "Two qualifications came out of v3 itself: C3 fails, since v2's mean peak g sits up to about half a g "
               "above classical's, so 'load-matched' holds only roughly (v4's E2 matches it per condition); and C7 "
               "is not met: the five-member ensemble shows no measurable gain over its single member. v4 and v5 "
               "build on the single member (`R0`, `v2single`). The Bridge check reproduces v2's first run on the 16 "
               "bridge cases."))
    s += sec.sources(w, "5")
    return s


# --------------------------------------------------------------------------------------------------------------------
# v4
# --------------------------------------------------------------------------------------------------------------------

V4_VARIANTS = [
    ("R0", "v2's recipe with one member: the reference every variant changes in one thing (24,000 \u00d7 256 stage 1 "
           "with horizon 24 \u2192 48 \u2192 96, 6,000 \u00d7 512 stage 2, \u03bb 0.08)."),
    ("A1_inputs_v1", "R0 with v1's 10 encoder input features (drops sin/cos bank, log a_D, cD_meas, cL_meas)."),
    ("A1b_no_measured_aero", "R0 without the measured-aero inputs only (cD_meas, cL_meas)."),
    ("A2_memory_35s", "R0 with a 35 s encoder memory instead of 120 s."),
    ("A3_blind_prober", "R0 whose prober sees only the latent, not the rollout's altitude and speed."),
    ("A4_train_T24", "R0 trained at v1's horizons (stage 1 T = 24, stage 2 T = 16), same steps."),
    ("A5_sigreg_pooled", "R0 with v1's regularizer: SIGReg pooled over time, \u03bb 0.02."),
    ("A6_latent_32", "R0 with a 32-dim latent instead of 64."),
    ("A7a_size_250k", "R0 shrunk to about 250k parameters (about 10\u00d7 fewer; widths scaled, depths kept)."),
    ("A7b_size_33k", "R0 shrunk to about 33k parameters (v1's size)."),
    ("A8_actions_v1", "R0 with v1's action input (7-command window, u/\u03c3max only)."),
    ("B1_v1_plus_inputs", "v1 (its recipe, v3's fair budget) plus v2's five extra input features."),
    ("B2_v1_plus_state_prober", "v1 whose prober also sees the rollout's altitude and speed."),
    ("B3_v1_plus_memory_120s", "v1's TCNs with a 120 s receptive field."),
]


def study_v4(w: float) -> List:
    sec = Section()
    s = [PageBreak(), H1("6. v4: why is v2 better? (October\u2013November 2026)")]
    s.append(P(f"**Question** ({nbc('v4', 'SpaceJEPA v4', span=1)}): v2 beat the classical controller in v3, but it "
               "differs from it in two things at once (the MPPI planner and the learned model) and from v1 in about "
               "eight design changes. v4 attributes the gain. **One notebook, five experiments:** "
               f"{nbc('v4', cell=None)} (branch `space-jepa4`), frozen at `2565808` (`00_study/study_config.json`; "
               "the saved copy at `906ff42` holds the outputs of a mid-study session, cell 5 prints "
               "`git=25658086fa`). **Drive:** `ReEntryAI_jepa_v4/` (`01_checks/`, `02_models/`, `03_open_loop/`, "
               "`04_flights/`, `05_analysis/`, `06_report/SpaceJEPA_v4_report.pdf`). Read only: v3's folder and the "
               "6,000 flights. Plan: `jepa/v4_plan.md` at `2565808` (\u00a74 experiments, \u00a78 criteria). Every v4 "
               "flight pairs with v3's: same cases, atmospheres, seeds, MPPI settings and noise streams."))
    s.append(H2("6.1 E0: reproducibility checks"))
    s.append(P(f"{nbc('v4', 'E0: reproducibility')}: E0a re-flies 32 of v3's classical flights (must be identical); "
               "E0b re-flies v3's `v1` and `v2single`, seed 0, all 256 conditions, with the v4 runner from v3's "
               "checkpoints (outcome agreement \u2265 98%, paired log-miss interval including 0); E0c checks the v4 "
               "runner bit for bit on the CPU; the physics port is compared with the simulator's equations. All "
               "passed (cell 9 output = `01_checks/E0_summary.json`, checked). These checks are on Drive "
               "(`01_checks/E0a.csv`, `E0b.csv`, `E0b_summary.json`, `E0c.csv`, `E0_physics_port.json`, "
               "`E0_physics_fidelity.csv`, and the report's T03) but not in the ledger registry."))
    s += arms_table([
        ("classical_E0a", "v3's classical flights re-flown on 8 cases \u00d7 4 atmospheres.", nbc("v4", "E0: reproducibility"),
         "`04_flights/results/classical_E0a/`", inv_cell("v4", "A256", "classical_E0a")),
        ("v1_v4run", "v3's v1 seed 0 re-flown by the v4 runner (4.5 g).", nbc("v4", "E0: reproducibility"),
         "`.../v1_v4run/4.5g/`", inv_cell("v4", "A256", "v1_v4run")),
        ("v2single_v4run", "v3's v2single seed 0 re-flown by the v4 runner.", nbc("v4", "E0: reproducibility"),
         "`.../v2single_v4run/4.5g/`", inv_cell("v4", "A256", "v2single_v4run")),
    ], w, "v4's E0 arms (544 flights; cell 7 of the saved copy counts them done).")
    s.append(H2("6.2 E1 planner against model (RQ1), E2 load (RQ2), E4 case 10 (RQ4)"))
    s.append(P(f"All three fly without training ({nbc('v4', 'E1, E2, E4')}). E1 is a grid of planner \u00d7 model, "
               "compared with v3's `classical` and `v2` flights; E2 flies v3's v2 ensemble at lower load limits; E4 "
               "records the planner's decision log on the case every learned arm missed."))
    s += arms_table([
        ("classical_oracle", "The classical controller whose predictor is told the true density and mass (not L/D: "
                             "its predictor resets the L/D scale; `v4_plan.md` \u00a714).", nbc("v4", "E1, E2, E4"),
         "`04_flights/results/classical_oracle/`", inv_cell("v4", "A256", "classical_oracle")),
        ("mppi_nominal", "MPPI (v3's settings) planning through the classical controller's own physics model, torch "
                         "port, nominal parameters, bank rate limited; at 4.5 g and at the matched load.",
         nbc("v4", "E1, E2, E4"), "`.../mppi_nominal/4.5g/`, `.../mppi_nominal/matched/`",
         f"{inv_cell('v4', 'A256', 'mppi_nominal', '4.5g')} + {inv_cell('v4', 'A256', 'mppi_nominal', 'matched')}"),
        ("mppi_truth", "The same physics model with each flight's true parameters: the ceiling for a perfect model.",
         nbc("v4", "E1, E2, E4"), "`.../mppi_truth/4.5g/`", inv_cell("v4", "A256", "mppi_truth")),
        ("mppi_prior", "MPPI through v2's own physics backbone with zero learned corrections: v2 with the learning "
                       "removed.", nbc("v4", "E1, E2, E4"), "`.../mppi_prior/4.5g/`", inv_cell("v4", "A256", "mppi_prior")),
        ("v2 @ 4.0 g, 3.5 g, matched", "v3's v2 ensemble checkpoints (no retraining) at lower soft limits, and at "
                                       "the classical controller's measured peak g on each condition.",
         nbc("v4", "E1, E2, E4"), "`.../v2/4g/`, `.../v2/3.5g/`, `.../v2/matched/`",
         f"{inv_cell('v4', 'A256', 'v2', '4g')} each"),
        ("diag_case10", "Case 10, nominal and dense air, v2 and v2single, 4.5 g and 8 g, 5 seeds, with the "
                        "decision log in the telemetry.", nbc("v4", "E1, E2, E4"), "`.../diag_case10/<arm>_<load>/`",
         "40 of 40"),
    ], w, "v4's E1, E2 and E4 arms (all paired with v3's flights by condition and noise stream).")
    s += entries_table(["P1", "P2", "P5", "P3", "P4", "P6", "L1", "L2", "L3", "case10"], w,
                       "v4's RQ1 (planner against model), RQ2 (load) and RQ4 (case 10) entries")
    s.append(P("**What it means.** P1 (an estimate): MPPI planning through the classical controller's own nominal "
               "physics does worse than the classical controller pooled over atmospheres; it is better in nominal and "
               "thin air and far worse in dense air. v2's learned model beats MPPI on nominal physics (P2) and on v2's "
               "own physics prior (P5), and is equivalent within \u00b15 pp to MPPI with the true physics in every "
               "atmosphere (P3): the gain is the model's. Knowing the true density and mass makes the classical "
               "controller slightly worse, not better (P4, contradicted; a lower bound, since its predictor keeps the "
               "nominal L/D). With its load matched per condition, v2 pulls less peak g than classical (L1) and still "
               "lands within 5 km far more often (L2). Case 10 (descriptive) lists each arm's rate on that case: at "
               "4.5 g every learned and MPPI arm misses part of its flights there, the classical controller none."))
    s.append(H2("6.3 E3: ablations of the v1 \u2192 v2 changes (RQ3)"))
    s.append(P(f"Training ({nbc('v4', 'E3 training')}): 14 single-member models \u00d7 5 seeds = 70 trainings, seed-major; "
               "each run writes `02_models/<variant>/seed_<k>/` with `variant.json` (its exact configuration and "
               "parameter count; 70 on Drive, checked), `ckpt.pt`, `train_log.csv`, `latent_health.csv`, "
               f"`F_curves.png`. Flights ({nbc('v4', 'E3 flights')}): each model \u00d7 5 seeds at 4.5 g on all 256 "
               f"conditions. Open loop ({nbc('v4', 'Open loop')}): each model and seed on the 600 test and 600 "
               "validation flights (`03_open_loop/footprint_<model>_seed<k>.csv`)."))
    rows = []
    for v, what in V4_VARIANTS:
        rows.append((v, what, nbc("v4", "E3 training", head_too=False),
                     f"`04_flights/results/{v}/4.5g/`; `02_models/{v}/`", inv_cell("v4", "A256", v)))
    s += arms_table(rows, w, "v4's E3 models (definitions: `v4_plan.md` \u00a74.3 at `2565808`; each run's "
                             "`variant.json` on Drive). A variants remove one v2 change from R0 (is it necessary?); B "
                             "variants add one to v1 (is it sufficient?); A7a, A7b and R0 form a size curve.")
    s += entries_table(["A1_inputs_v1", "A1b_no_measured_aero", "A2_memory_35s", "A3_blind_prober", "A4_train_T24",
                        "A5_sigreg_pooled", "A6_latent_32", "A7a_size_250k", "A7b_size_33k", "A8_actions_v1",
                        "B1_v1_plus_inputs", "B2_v1_plus_state_prober", "B3_v1_plus_memory_120s", "size", "M",
                        "R0-check", "ensemble"], w, "v4's ablation entries (Holm over the 13 variants)")
    s.append(P("**What it means.** Three changes are necessary on their own (criterion met): the long training "
               "horizon (A4), the 64-dim latent (A6) and model size (A7a, A7b, and the size curve). Removing the "
               "measured-aero inputs (A1b) raises the miss, with an interval above 0, but is recorded as not met. No "
               "single change added to v1 is sufficient (B1\u2013B3); B3 makes v1 worse (contradicted). Across the 15 "
               "models, open-loop prediction error goes with closed-loop miss (M, an estimate). R0 reproduces v3's "
               "v2single (R0-check), and the ensemble re-score agrees with v3's C7 (no measurable ensemble gain)."))
    s += sec.sources(w, "6")
    return s


# --------------------------------------------------------------------------------------------------------------------
# v5
# --------------------------------------------------------------------------------------------------------------------

def study_v5(w: float) -> List:
    sec = Section()
    s = [PageBreak(), H1("7. v5: strong baselines, a standard benchmark, and is JEPA training needed? (November 2026)")]
    s.append(P(f"**Questions** ({nbc('v5', 'SpaceJEPA v5', span=1)}, intro table): RQ1, does v2 still beat classical "
               "guidance when the classical side is a published, tuned, load-limited law, and does the learned model "
               "beat explicit online estimation under the same planner? RQ2, is JEPA training needed? RQ3, how close "
               "do properly built RL baselines get? RQ4, on a standard Orion-class scenario, which controllers meet an "
               "Orion-style accuracy requirement and crew g limits? DS1 and AS1, does RQ1's answer hold when the "
               "density error changes with altitude, or when the true vehicle has the published Orion "
               "aerodynamics? RQ5, what does a decision cost?"))
    s.append(P("**Many notebooks, one study.** `ReEntryAI_JEPA_v5.ipynb` (branch `space-jepa5`) ran first, in 11 "
               "sessions at six commits, on CPU and L4 runtimes. `ReEntryAI_JEPA_v5_needed.ipynb` (branch "
               "`space-jepa5-needed`, 'notebook 1') took over the same Drive folder on 2026-11-21 and ran 16 sessions "
               "at `f41340e`; the old notebook now stops at Setup (`superseded`). `ReEntryAI_RL_v5.ipynb` "
               "('notebook 2') ran RQ3 into its own folder. **Drive:** `ReEntryAI_jepa_v5/` (00_study, 01_benchmark, "
               "01_checks, 02_models, 02_policies, 03_open_loop, 03_tuning, 04_flights, 05_analysis, "
               "06_report/SpaceJEPA_v5_report.pdf) and `ReEntryAI_rl_v5/`. Read only: v3 (`v2single`), v4 (`R0`), "
               "the 6,000 flights, the legacy RL folder. Plans: `jepa/v5_plan.md` at `f4503a7`, "
               "`jepa/plan_jepa_needed_v5.md` and `plan_rl_v5.md`. The final analysis is notebook 1's "
               f"({nbc('v5n', 'Analysis (CPU runtime)')}); its tables are final in the ledger."))
    s.append(P("**The suites** (`v5_plan.md` \u00a73 at `f4503a7`; frozen in `01_benchmark/` with checksums). "
               "**A256**: v3's 64 cases \u00d7 4 atmospheres. **ORB-1**: 3,000 dispersed Orion-class LEO returns (entry "
               "at 121.92 km, 7,623.5 m/s, \u22121.40\u00b0; three target ranges; Gaussian dispersions of entry angle, "
               "azimuth, speed, mass, density, CD and CL) in three blocks of 1,000; block 1 flown; a learned arm flies "
               "case i with training seed i mod 5. **DEV48**: 12 new cases \u00d7 4 atmospheres, for tuning and gates "
               "only. **DS1**: A256's 64 cases \u00d7 4 altitude-varying density profiles (two linear shears, density "
               "\u00d71.15 above 70 km to \u00d70.85 below 40 km and the reverse; two GRAM-like random profiles, the second with L/D \u00d70.92). **AS1**: A256's 64 "
               "cases in nominal air with the true vehicle on the published Orion trim aerodynamics, `bibb_ld` "
               "(lower L/D) and `bibb_ld_cd` (lower L/D and CD); no controller's model is told; 60 of 64 targets stay "
               "reachable within 4.5 g. **HELD256**: the first 256 cases of the legacy held-out set (legacy RL only)."))

    s.append(H2("7.1 Gates, legacy RL and tuning (before any test flight)"))
    s.append(P(f"Benchmark gate S0 ({nbc('v5', 'Benchmark and gate S0', commit='f4503a7224')}): checksums, ORB-1 "
               f"targets inside the footprint, feasibility. Gates V1\u2013V4 and E0 ({nbc('v5', 'Gates V1', commit='eb0ad95')}): "
               "V1 FNPEG with the true parameters within 2 km on \u2265 11 of 12 DEV48 cases; V2 its load relief at 3 g; V3 "
               "the fading-memory filters within 3% of the true drag scale; V4 PredGuid within 3.5 km on \u2265 11 of 12;"
               "E0 the v5 runner equal to v4's bit for bit. **Drive:** `01_checks/S0.json`, `V1.json`\u2013`V4.json`, "
               "`E0.json` (with `.done` markers), table T03; all passed (entry G6). Legacy RL "
               f"({nbc('v5', 'Legacy RL', commit='eb0ad95')}): every final policy in `MyDrive/ReEntryAI/models/` re-flown "
               "with its own settings on HELD256 and A256 (`04_flights/results/{HELD256,A256}/rl_legacy_*/`, "
               "`00_study/legacy_rl_inventory.csv`, T11). Tuning on DEV48 only "
               f"({nbc('v5', 'Tuning', commit='20daea2')}, continued at `abbb3fc`): 24 random configurations each for "
               "FNPEG and PredGuid (configuration 0 = the defaults), 12 more around each law's best; objective "
               "success@5km then mean log miss, subject to mean peak g \u2264 4.6 g; `03_tuning/<law>/config_<j>.json`, "
               "`refine.json`, `chosen.json`; table T10."))
    s += entries_table(["G6", "legacy", "legacy-eval"], w, "v5's gate and legacy-RL entries")

    s.append(H2("7.2 RQ1: published guidance laws (E1) and explicit estimation (E2) on A256"))
    s += arms_table([
        ("fnpeg", "Lu (2014) fully numerical predictor-corrector entry guidance: Newton correction of a linear bank "
                  "profile each cycle, predictive load relief at 4.5 g, Brunner\u2013Lu fading-memory L and D filters in "
                  "the predictor; |bank| \u2264 90\u00b0; tuned on DEV48.",
         nbc("v5", "A256: FNPEG", commit="abbb3fc"), "`ReEntryAI_jepa_v5/04_flights/results/A256/fnpeg/`",
         inv_cell("v5", "A256", "fnpeg")),
        ("predguid", "Bairstow (2006) PredGuid as in its Appendix B, final-phase reference and gains designed per case "
                     "from nominal parameters; g limiter at 4.5 g; |bank| \u2264 90\u00b0; tuned on DEV48.",
         nbc("v5", "A256: FNPEG", commit="abbb3fc"), "`.../A256/predguid/`", inv_cell("v5", "A256", "predguid")),
        ("v2single", "v3's v2 checkpoints, member 0, under v2's MPPI at 4.5 g: v3's own A256 flights.",
         "flown in v3 (" + nbc("v3_2", "Learned controllers", head_too=False) + ")",
         "`ReEntryAI_jepa_v3/04_flights/results/v2single/4.5g/`", inv_cell("v3", "A256", "v2single")),
        ("v2single@fnpeg_matched", "The same model with its soft g limit set per condition to FNPEG's realized peak g.",
         nbc("v5n", "E2 and the robustness"), "`ReEntryAI_jepa_v5/04_flights/results/A256/v2single/`",
         inv_cell("v5", "A256", "v2single", "fnpeg_matched")),
        ("mppi_filtered", "v4's `mppi_nominal` (MPPI through the classical physics model) with the density and lift "
                          "scales set every decision from FNPEG's tuned filters: explicit online estimation under "
                          "the same planner. 5 noise indices.", nbc("v5n", "E2 and the robustness"),
         "`.../A256/mppi_filtered/`", inv_cell("v5", "A256", "mppi_filtered")),
        ("fnpeg_180, predguid_180", "Exploratory: the same tuned laws with the published 180\u00b0 bank range.",
         nbc("v5", "Exploratory arms", commit="4c4b011"), "`.../A256/fnpeg_180/`, `.../predguid_180/`",
         f"{inv_cell('v5', 'A256', 'fnpeg_180')} each"),
        ("fnpeg_oracle", "Exploratory: FNPEG's predictor told the true parameters, filters off (its ceiling).",
         nbc("v5", "Exploratory arms", commit="4c4b011"), "`.../A256/fnpeg_oracle/`", inv_cell("v5", "A256", "fnpeg_oracle")),
        ("fnpeg_norelief", "Exploratory: tuned FNPEG with Lu's load relief off, nothing else changed.",
         nbc("v5", "Exploratory arms", commit="4c4b011"), "`.../A256/fnpeg_norelief/`",
         inv_cell("v5", "A256", "fnpeg_norelief")),
    ], w, "RQ1's arms on A256. Definitions: the notebook cells and `v5_plan.md` \u00a74.1\u20134.2 at `f4503a7`. "
          "`v2single@fnpeg_matched` and `mppi_filtered` were planned in `ReEntryAI_JEPA_v5.ipynb` and flown by notebook 1.")
    s += entries_table(["G1", "G2", "G4", "G5", "G3", "G7a", "G7b", "G7c", "G7d", "G7e"], w,
                       "RQ1 entries (Holm family G1, G2, G4, G5; G7 exploratory)")
    s.append(P("**What it means.** On A256 v2 beats PredGuid by a wide margin (G2) but not FNPEG, at 4.5 g or at "
               "FNPEG's own load (G1, G4: both intervals include 0), and not explicit estimation under the same "
               "planner (G5 not met; its interval starts at 0). DS1 and AS1 ask whether this changes when the model "
               "error varies with altitude or lies in the aerodynamics (`v5_plan.md` §3.4 and §3.4b at "
               "`f4503a7`)."))

    s.append(H2("7.3 Robustness suites DS1 and AS1"))
    s += arms_table([
        ("classical, fnpeg, predguid", "As above, one flight per condition.",
         nbc("v5", "DS1: density", commit="abbb3fc") + "; " + nbc("v5", "AS1: the published", commit="4c4b011"),
         "`.../results/DS1/<arm>/`, `.../results/AS1/<arm>/`",
         f"DS1 {inv_cell('v5', 'DS1', 'fnpeg')}; AS1 {inv_cell('v5', 'AS1', 'fnpeg')} (each)"),
        ("v2single, mppi_filtered", "As above; seed (or noise index) = case mod 5.", nbc("v5n", "E2 and the robustness"),
         "`.../DS1/v2single/`, `.../AS1/mppi_filtered/` ...",
         f"DS1 {inv_cell('v5', 'DS1', 'v2single')}; AS1 {inv_cell('v5', 'AS1', 'v2single')} (each)"),
    ], w, "DS1 and AS1 arms. The guidance laws flew in `ReEntryAI_JEPA_v5.ipynb` (DS1 at `abbb3fc`; AS1 at `4c4b011`, "
          "8 of AS1's classical flights at `abbb3fc`), the MPPI arms in notebook 1 (`f41340e`). The RL arms planned "
          "for both suites were not flown (`inventory_summary.csv`: 0 of 256 and 0 of 128).")
    s += entries_table(["D1", "D2", "D3", "D4", "D-shift", "A1", "A1-reach", "A2", "A2-reach", "A3", "A4", "A-shift"], w,
                       "DS1 and AS1 entries (own Holm families {D1, D2} and {A1, A2})")
    s.append(P("**What it means.** Under density shear (DS1) v2 does not beat FNPEG or PredGuid (D1, D2 not met; "
               "D1's interval touches 0). On the published Orion aerodynamics (AS1) it beats both (A1, A2 met, also on "
               "the reachable conditions); against explicit estimation the estimate A3 favours `mppi_filtered`, with "
               "an interval that includes 0. The shift rows (descriptive) give each arm's success@5km on the suite "
               "minus its success on A256: on AS1 every arm loses; on DS1 every change is within a few points except "
               "PredGuid's gain."))

    s.append(H2("7.4 RQ4: ORB-1 block 1"))
    s += arms_table([
        ("classical, fnpeg, predguid", "Deterministic, every case 0\u2013999 once.", nbc("v5", "ORB-1 block 1", commit="abbb3fc"),
         "`.../results/ORB1/<arm>/`", f"{inv_cell('v5', 'ORB1', 'fnpeg')} each"),
        ("v2single, mppi_filtered", "Case i with training seed (noise index) i mod 5.", nbc("v5n", "E2 and the robustness"),
         "`.../ORB1/v2single/`, `.../ORB1/mppi_filtered/`", f"{inv_cell('v5', 'ORB1', 'v2single')} each"),
    ], w, "ORB-1 arms (block 1 of 3; blocks 2\u20133 and `mppi_truth` are Tier 2 and were not flown).")
    s += entries_table(["Q1-classical", "Q1-fnpeg", "Q1-predguid", "Q1-mppi_filtered", "Q1-v2single", "Q2-classical",
                        "Q2-fnpeg", "Q2-predguid", "Q2-mppi_filtered", "Q2-v2single", "Q3a", "Q3b", "Q3a-sens",
                        "Q3b-sens"], w, "ORB-1 entries")
    s.append(P("**What it means.** No arm meets the requirement on block 1 (Q1: the 90% Clopper\u2013Pearson lower "
               "bound on P(success@10km) must reach 0.99865; the Q1 rows are provisional in the ledger because their table covers "
               "1,000 of the 3,000 cases). On ORB-1 v2 loses to FNPEG and to PredGuid (Q3a, Q3b); the sensitivity "
               "rows show how much of that comes from the load-infeasible cases and target 0."))

    s.append(H2("7.5 RQ2 (E3): is JEPA training needed?"))
    s.append(P("Four non-JEPA dynamics models, each sized to R0's 2,454,531 parameters (\u00b110%), trained on R0's data, "
               "split, normalization and inputs with free-running rollouts (never teacher forcing) on the prober's "
               "state loss plus v2's auxiliary g-load term, 36,000 steps \u00d7 256 with the horizon curriculum 24 \u2192 48 "
               "\u2192 96; learning rate chosen from {\u00d70.3, \u00d71, \u00d73} on the validation split's open-loop loss "
               "(`v5_plan.md` \u00a74.3; `plan_jepa_needed_v5.md` \u00a72.2, \u00a73). Each flies under v2's MPPI at 4.5 g on "
               "A256 (5 seeds \u00d7 256), paired with R0's v4 flights, then on AS1 and DS1 (case mod 5) paired with R0's "
               "new flights there."))
    s += arms_table([
        ("R0", "v4's R0 (v2's recipe, one member): the reference. A256 flights are v4's; AS1 and DS1 flown by notebook 1 "
               "from v4's checkpoints.", "A256: v4 (" + nbc("v4", "E3 flights", head_too=False) + "); "
                                         + nbc("v5n", "R0 on AS1"),
         "`ReEntryAI_jepa_v4/04_flights/results/R0/4.5g/`; `ReEntryAI_jepa_v5/.../AS1/R0/`, `.../DS1/R0/`",
         f"A256 {inv_cell('v4', 'A256', 'R0')}; AS1 {inv_cell('v5', 'AS1', 'R0')}; DS1 {inv_cell('v5', 'DS1', 'R0')}"),
        ("r0_nojepa", "R0's architecture exactly (world model + physics-informed prober), trained end to end on the "
                      "prober's state loss only: no latent prediction loss, no SIGReg. It isolates JEPA training.",
         nbc("v5n", "E3 `r0_nojepa`"), "`02_models/r0_nojepa/seed_<k>/`; `.../A256/r0_nojepa/`",
         f"A256 {inv_cell('v5', 'A256', 'r0_nojepa')}; AS1 {inv_cell('v5', 'AS1', 'r0_nojepa')}; DS1 {inv_cell('v5', 'DS1', 'r0_nojepa')}"),
        ("gru_direct", "A GRU encoder over the history, a GRU cell driven by the action features in the rollout and "
                       "a linear head to the state change and g-load: black-box recurrent dynamics.",
         nbc("v5n", "E3 `gru_direct`"), "`02_models/gru_direct/seed_<k>/`; `.../A256/gru_direct/`",
         f"A256 {inv_cell('v5', 'A256', 'gru_direct')}; AS1 {inv_cell('v5', 'AS1', 'gru_direct')}; DS1 {inv_cell('v5', 'DS1', 'gru_direct')}"),
        ("mlp_direct", "An MLP over the flattened 120 s history and the next action features to the normalized 5 s "
                       "state change and g-load, rolled out on its own outputs: black-box feedforward dynamics. Its "
                       "chosen \u00d73 diverged on all 5 seeds in `ReEntryAI_JEPA_v5.ipynb` at `417409f` "
                       "(`seed_<k>/failed.json`, kept); notebook 1 retrained every seed at the next-best \u00d71.",
         nbc("v5", "E3 training", commit="417409f") + "; " + nbc("v5n", "E3 `mlp_direct`"),
         "`02_models/mlp_direct/seed_<k>/failed.json`, `seed_<k>/lr_x1/`; `.../A256/mlp_direct/`",
         f"A256 {inv_cell('v5', 'A256', 'mlp_direct')}; AS1 {inv_cell('v5', 'AS1', 'mlp_direct')}; DS1 {inv_cell('v5', 'DS1', 'mlp_direct')}"),
        ("gru_pi", "gru_direct's recurrent core feeding v2's physics-informed prober: the physics-informed decoder "
                   "without JEPA training.", nbc("v5n", "E3 `gru_pi`"), "`02_models/gru_pi/seed_<k>/`; `.../A256/gru_pi/`",
         f"A256 {inv_cell('v5', 'A256', 'gru_pi')}; AS1 {inv_cell('v5', 'AS1', 'gru_pi')}; DS1 {inv_cell('v5', 'DS1', 'gru_pi')}"),
    ], w, "E3 arms. Learning-rate pilots: `02_models/<arm>/lr_pilot/x{0.3,1,3}/` and `lr_choice.json`; which seed "
          "trained at which rate: T10b. Open loop (notebook 1, " + nbc("v5n", "Open loop", head_too=False) +
          "): `03_open_loop/footprint_<arm>_seed<k>.csv`, T06b.")
    s += entries_table(["J-r0_nojepa", "J-gru_direct", "J-mlp_direct", "J-gru_pi", "J-equiv", "J-mech", "E3-lr",
                        "E3-AS1", "E3-DS1"], w, "E3 entries (J-each: arm \u2212 R0; T16 rows: R0 \u2212 arm)")
    s.append(P(f"**What it means.** With the architecture held fixed, removing JEPA training makes the planner miss "
               f"more: r0_nojepa's geometric-mean miss is {{{{v5.J-r0_nojepa|ratio}}}} R0's (J-r0_nojepa met; J-equiv not "
               f"met). The physics-informed GRU also misses more than R0 ({{{{v5.J-gru_pi|ratio}}}}, met). The black-box "
               f"models do not: gru_direct's interval includes 0, and mlp_direct misses less than R0 on A256 "
               f"({{{{v5.J-mlp_direct|ratio}}}}), the reverse of the criterion's direction. On AS1 (estimates, R0 \u2212 arm) "
               "mlp_direct does far worse than R0, so its A256 advantage does not carry over to the aerodynamic model "
               "error. Every E3 arm's learning-rate pilot chose \u00d73, the top of the grid (E3-lr); mlp_direct's "
               "flown models trained at \u00d71 after \u00d73 diverged."))

    s.append(H2("7.6 The pre-registered answer (T15)"))
    s.append(P(f"Notebook 1's analysis ({nbc('v5n', 'Analysis (CPU runtime)')}) fills plan \u00a70's outcome table from "
               "G1, G2, G4, G5, D1\u2013D4, A1\u2013A4, Q3, J-each, J-equiv and J-mech "
               "(`05_analysis/tables/T15_is_jepa_needed.csv`, the report's 'Is JEPA needed?' page). The rows below "
               "quote T15 verbatim."))
    s += entries_table(["T15", "T15-not_needed", "T15-learned_needed", "T15-jepa_needed", "T15-jepa_not_needed",
                        "T15-inconclusive", "T15-decoder_not_needed"], w, "T15, the study's rule applied")
    s.append(P("**What it means.** By the study's own rule, a learned model is needed on AS1 (A1 met), and with the "
               "architecture held fixed JEPA training is needed (J-r0_nojepa met). The rule's last row (the "
               "physics-informed decoder is not needed) is not met, since J-mlp_direct and J-gru_direct are not met. "
               "mlp_direct is the exception to watch: it misses less than R0 on A256 (J-mlp_direct, contradicted) and "
               "far more on AS1 (E3-AS1)."))

    s.append(H2("7.7 RQ3: RL baselines, and RQ5: cost per decision"))
    s.append(P(f"`ReEntryAI_JEPA_v5.ipynb` defines gates RV1–RV2 for its imitation arms "
               f"({nbc('v5', 'RL imitation', commit='5471ceb')}). Their pilots (`pilot_dagger2`, `pilot_bc2`, a 'Part B' "
               "session at `5471ceb`, as notebook 2's `ReEntryAI_rl_v5/05_analysis/tables/RQ3_gates.csv` records "
               "them) failed: `dagger_fnpeg` "
               "{{rl5.gate.RV1_RV2.dagger_fnpeg|text}} (RV1 and RV2), `bcppo_fnpeg` "
               "{{rl5.gate.RV1_RV2.bcppo_fnpeg|text}} (RV1 passed, RV2 failed). No E4 arm flew "
               "(`inventory_summary.csv`), notebook 1 leaves E4 out, and its R rows read 'not in this notebook'. "
               "Notebook 2 "
               f"({nbc('rl5', 'RL baselines', span=1)}) built three new arms and gated them before any training "
               f"({nbc('rl5', 'Gates (CPU)')}): **`resid_fnpeg`**, residual RL on tuned FNPEG (the policy adds a bounded "
               "correction to FNPEG's bank magnitude, FNPEG keeps the sign; at initialization it is FNPEG); "
               "**`liu_track`**, PPO tracking a reference velocity vector designed per case, the bank sign from "
               "Liu's heading-error deadband at FNPEG's tuned width; **`ppo_hist`**, PPO from scratch with the world models' 120 s memory. Gate RP: each untuned "
               "pilot against FNPEG on 512 fixed fast-environment episodes. **Drive:** `ReEntryAI_rl_v5/01_checks/"
               "rl2_pilots/<arm>/`, `05_analysis/tables/RQ3_*.csv`."))
    rows = [head_row(["Arm", "Gate", "Pilot success@5km", "FNPEG", "Bar", "Ledger"])]
    for arm in ("resid_fnpeg", "liu_track", "ppo_hist"):
        b = f"rl5.gate.RP.{arm}"
        rows.append([C(f"`{arm}`"), C("RP " + X.REG.cell(b, "text")), cell(f"{b}.success_5km_fixed", "n3"),
                     cell(f"{b}.fnpeg_success_5km_fixed", "n3"), cell(f"{b}.bar", "n3"),
                     C(X.REG.cell(f"rl5.R-{arm}", "text"))])
    s += [tbl(rows, [0.16 * w, 0.12 * w, 0.18 * w, 0.14 * w, 0.14 * w, 0.26 * w]),
          cap("Notebook 2's gate RP (IDs `rl5.gate.RP.<arm>.*` and `rl5.R-<arm>`, from `ReEntryAI_rl_v5/05_analysis/"
              "tables/RQ3_gates.csv` and `RQ3_criteria.csv`; success as a fraction of the 512 episodes). "
              "`resid_fnpeg` passed RP but its comparison was not run (`rl5.R-resid_fnpeg` is pending).")]
    s.append(P(f"RQ5 ({nbc('v5n', 'Compute per decision')}): one flight per arm on a single CPU thread, and on the GPU "
               "for the MPPI arms (`01_checks/compute_per_decision.csv`, T09)."))
    s += entries_table(["RQ5", "R-dagger_fnpeg", "R-bcppo_fnpeg", "R-ppo_hist", "R-imit", "R-gap"], w,
                       "RQ5 and notebook 1's RL rows")
    s.append(P("Two cost probes, not results, measured the remaining work before it was bought: "
               f"{nbc('gpu', cell=None)} (`ReEntryAI_v5_gpu_cost/`, IDs `cost.gpu.*`) and {nbc('rlc', cell=None)} "
               f"(`ReEntryAI_v5_rl_cost/`, IDs `cost.rl.*`). {nbc('kag', cell=None)} was never run (no Drive evidence)."))
    s += sec.sources(w, "7")
    return s


# --------------------------------------------------------------------------------------------------------------------
# Drive index (captions.json) and the check list
# --------------------------------------------------------------------------------------------------------------------

def drive_index(w: float) -> List:
    s = [PageBreak(), H1("8. Drive index: every analysis table and figure, with the data it is built from")]
    s.append(P("From each study's `05_analysis/captions.json` on Drive (written by the study's analysis): the file, "
               "what it shows, and the Drive files its data come from. v2 has no captions file; its files are listed "
               "in \u00a74.2, notebook 2's in \u00a77.7."))
    for study, folder in (("v3", "ReEntryAI_jepa_v3"), ("v4", "ReEntryAI_jepa_v4"), ("v5", "ReEntryAI_jepa_v5")):
        with open(DRIVE / folder / "05_analysis" / "captions.json", encoding="utf-8") as f:
            capd = json.load(f)
        rows = [head_row(["File", "What it shows (the study's caption)", "Data from"])]
        for name, c in capd.items():
            c = c if isinstance(c, dict) else {"caption": str(c)}
            kind = "tables" if name.startswith("T") else "figures"
            rows.append([C(f"`{esc(name)}`", "src"), C(esc(c.get("caption", "")), "src"),
                         C(esc(c.get("data", "")), "src")])
        s += [P(f"{study}: `{folder}/05_analysis/`", "h2t"), tbl(rows, [0.2 * w, 0.55 * w, 0.25 * w]),
              cap(f"`{folder}/05_analysis/captions.json` ({len(capd)} entries). Tables are in `tables/<name>.csv`, "
                  "figures in `figures/<name>.png` (and .pdf in v5).")]
    return s


def checks_appendix(w: float) -> List:
    ch = LG.checks
    s = [PageBreak(), H1("Appendix: the notebook checks, one row each")]
    s.append(P("`paper/NOTEBOOK_CHECKS.csv`, written by `python -m paper.notebook_checks` from the notebooks in git, the "
               "ledger snapshot and Drive (read only). 'n/a' rows are informational (cell layouts that changed after "
               "a run)."))
    rows = [head_row(["Study", "Check", "Notebook, cell", "Drive", "Notebook / ledger / Drive value", "Result"])]
    for r in ch.itertuples(index=False):
        nb = r.notebook.split(":")[-1].split("/")[-1] if r.notebook else ""
        at = r.notebook.split(":")[0].split("@")[-1][:7] if r.notebook else ""
        vals = " / ".join(x for x in (r.notebook_value[:70], r.ledger_value[:70], r.drive_value[:70]) if x)
        col = {"same": "#15803d", "DIFFERS": "#b91c1c"}.get(r.result, "#52606d")
        rows.append([C(esc(r.study), "src"), C(esc(r.check) + (f" \u2014 {esc(r.note[:110])}" if r.note else ""), "src"),
                     C(f"{esc(nb)} @ {esc(at)}, {esc(r.cell)}" if nb else "", "src"), C(esc(r.drive[:90]), "src"),
                     C(esc(vals), "src"), C(f'<font color="{col}"><b>{esc(r.result)}</b></font>', "src")])
    s.append(tbl(rows, [0.06 * w, 0.26 * w, 0.16 * w, 0.2 * w, 0.25 * w, 0.07 * w]))
    return s


def notebook_versions(w: float) -> List:
    rows = [head_row(["Notebook", "Commit cited", "Branch", "GitHub"])]
    for (key, fc), short in sorted(CITED.items(), key=lambda kv: (NB_PATHS[kv[0][0]][1], kv[1])):
        url = f"{GITHUB}/{fc}/{NB_PATHS[key][1]}"
        rows.append([C(f"`{nb_name(key)}`", "src"), C(f"`{fc[:10]}`", "src"), C(esc(NB_PATHS[key][0]), "src"),
                     C(f'<a href="{url}" color="#1d4e89">{esc(url)}</a>', "src")])
    return [CondPageBreak(1.5 * inch), H1("Notebook versions cited"),
            tbl(rows, [0.26 * w, 0.12 * w, 0.14 * w, 0.48 * w]),
            cap("Every notebook version this document cites, with its GitHub link. Cell numbers count every cell "
                "(markdown and code) from 1, as GitHub and Colab show them.")]


# --------------------------------------------------------------------------------------------------------------------
# Build
# --------------------------------------------------------------------------------------------------------------------

def build_story(w: float, commit: str) -> List:
    story = front(w, commit)
    story += checks_section(w)
    story += map_section(w)
    story += study_v1(w)
    story += study_v2(w)
    story += study_v3(w)
    story += study_v4(w)
    story += study_v5(w)
    story += drive_index(w)
    story += checks_appendix(w)
    story += notebook_versions(w)
    return story


def main(argv=None) -> int:
    global LG
    sys.stdout.reconfigure(encoding="utf-8")
    if not CHECKS.exists():
        raise SystemExit("run python -m paper.notebook_checks first")
    X.load_fonts()
    X.ST = X.styles()
    X.REG = Reg()
    X.TEXTS.clear()
    LG = Ledger()
    commit = X.git_commit_of(PAPER / "ledger" / "snapshot.json")
    mx, mt, mb = 0.55 * inch, 0.5 * inch, 0.55 * inch
    width = letter[0] - 2 * mx
    doc = BaseDocTemplate(str(OUT), pagesize=letter, leftMargin=mx, rightMargin=mx, topMargin=mt, bottomMargin=mb,
                          title="SpaceJEPA v1-v5 experiments",
                          subject="Every v1-v5 experiment and arm, from the notebooks, with GitHub, Drive and ledger sources",
                          author="SpaceJEPA ledger (paper/explainer_v1_v5.py)", creator="paper/explainer_v1_v5.py")
    frame = Frame(mx, mb, width, letter[1] - mt - mb, leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0)
    doc.addPageTemplates([PageTemplate(id="page", frames=[frame])])
    story = build_story(width, commit)
    X.NumberedCanvas.footer_left = (f"SpaceJEPA v1\u2013v5 experiments \u00b7 ledger snapshot {LG.snap['snapshot_utc']} "
                                    f"(commit {commit}) \u00b7 python -m paper.explainer_v1_v5")
    doc.build(story, canvasmaker=X.NumberedCanvas)
    from pypdf import PdfReader
    reader = PdfReader(str(OUT))
    text = "\n".join(p.extract_text() or "" for p in reader.pages)
    banned = [b for b in BANNED if b.lower() in text.lower()]
    objective = [m.start() for m in re.finditer(r"JEPA objective", text)]
    miss = X.missing_glyphs()
    unfilled = "{{" in text or "}}" in text
    by_status: Dict[str, int] = {}
    for rid in list(X.REG.keys) + X.REG.table_ids:
        k = str(X.REG.row(rid)["status"])
        by_status[k] = by_status.get(k, 0) + 1
    print(f"[explainer_v1_v5] wrote {OUT.relative_to(PAPER.parent)}: {len(reader.pages)} pages; {len(X.REG.keys)} keyed "
          f"numbers, {len(X.REG.table_ids)} table cells ({', '.join(f'{k} {v}' for k, v in sorted(by_status.items()))});"
          f" {len(CITED)} notebook versions cited; snapshot {LG.snap['snapshot_utc']}, commit {commit}")
    print(f"[explainer_v1_v5] missing glyphs: {miss or 'none'}; banned phrases: {banned or 'none'}; "
          f"'JEPA objective' occurrences: {len(objective)} (allowed only in T15 quotes); unfilled: {unfilled}")
    ok = not miss and not banned and not unfilled
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
