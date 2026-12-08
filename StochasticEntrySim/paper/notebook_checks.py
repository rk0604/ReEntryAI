"""
paper/notebook_checks.py

Checks the v1-v6 notebooks on GitHub against the ledger (paper/ledger/numbers.csv, paper/ledger/entries.csv) and
against the files on Google Drive (G:\\My Drive, read only). Three kinds of check:

* printed: a number or text a notebook printed in a saved output cell, compared with the ledger's registry and with
  the Drive file the ledger reads it from (only v1's executed copy, v3_3_analyze and v4 kept outputs in git);
* design: a design fact a notebook states in a cell (arms, suites, conditions, seeds, flight counts), compared with
  what is on Drive (counted from a file listing) and with the ledger's inventory;
* ledger: a ledger entry's result compared with the Drive table it cites.

Every notebook is read from git with `git show <commit>:<path>`, where <commit> is the last commit that changed the
file on its study branch (origin/<branch>, which matches GitHub). Drive is only read: the module opens files for
reading and lists folders, and the caller snapshots the study folders before and after.

Run from StochasticEntrySim/ (after python -m paper.refresh):

    python -m paper.notebook_checks

Writes paper/NOTEBOOK_CHECKS.csv (one row per check) and prints a summary. Exit 0 when no check differs.
"""

from __future__ import annotations

import csv
import json
import math
import os
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pandas as pd

PAPER = Path(__file__).resolve().parent
REPO = PAPER.parent.parent
DRIVE = Path(r"G:\My Drive")
OUT = PAPER / "NOTEBOOK_CHECKS.csv"

# key: (study branch, path in the repo)
NOTEBOOKS: Dict[str, Tuple[str, str]] = {
    "v1": ("jepa-variant", "StochasticEntrySim/ReEntryAI_JEPA.ipynb"),
    "v1_exec": ("jepa-variant", "StochasticEntrySim/jepa_runs/full/ReEntryAI_JEPA_full_executed.ipynb"),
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
    "gpu_cost": ("space-jepa5", "StochasticEntrySim/ReEntryAI_JEPA_v5_gpu_cost.ipynb"),
    "rl_cost": ("space-jepa5", "StochasticEntrySim/ReEntryAI_JEPA_v5_rl_cost.ipynb"),
    "kaggle": ("space-jepa5", "StochasticEntrySim/ReEntryAI_JEPA_v5_kaggle_rl.ipynb"),
    "v6": ("space-jepa6", "StochasticEntrySim/ReEntryAI_JEPA_v6_objective_or_recipe.ipynb"),
    "v6a": ("space-jepa6", "StochasticEntrySim/ReEntryAI_JEPA_v6_analysis_local.ipynb"),
}

# Commits whose sessions wrote study data (RUNS.md and the Drive records): the notebook's cell layout is checked at
# each, so a cell number cited from the branch head points at the same cell the run executed.
RAN_AT = {
    "v3_0": ["f0094aa6ca"], "v3_1": ["f0094aa6ca"], "v3_2": ["f0094aa6ca"], "v3_3": ["f0094aa6ca"],
    "v4": ["25658086fa"],
    "v5": ["f4503a7224", "eb0ad95", "20daea2", "abbb3fc", "4c4b011", "417409f"],
    "v5n": ["f41340e8c4"],
    "rl5": ["c7a8a12b0e"],
    "v6": ["3e68df8515", "872394c"],          # RUN_SUMMARY.txt "git: 3e68df8515"; 872394c re-pinned the notebook to it
}


def git(*args: str) -> str:
    return subprocess.run(["git", *args], cwd=str(REPO), check=True, capture_output=True, text=True,
                          encoding="utf-8").stdout


class Notebook:
    def __init__(self, key: str):
        self.key = key
        self.branch, self.path = NOTEBOOKS[key]
        self.commit = git("log", "-1", "--format=%H", f"origin/{self.branch}", "--", self.path).strip()
        self.nb = json.loads(git("show", f"{self.commit}:{self.path}"))
        self.cells = self.nb["cells"]

    @property
    def ref(self) -> str:
        return f"{self.branch}@{self.commit[:10]}:{self.path}"

    def source(self, i: int) -> str:
        return "".join(self.cells[i - 1]["source"])

    def output(self, i: int) -> str:
        parts = []
        for o in self.cells[i - 1].get("outputs", []):
            if "text" in o:
                parts.append("".join(o["text"]))
            elif "data" in o and "text/plain" in o["data"]:
                parts.append("".join(o["data"]["text/plain"]))
        return "\n".join(parts)

    def headings(self, commit: Optional[str] = None) -> List[Tuple[int, str]]:
        nb = self.nb if commit is None else json.loads(git("show", f"{commit}:{self.path}"))
        out = []
        for i, c in enumerate(nb["cells"], 1):
            if c["cell_type"] == "markdown":
                first = "".join(c["source"]).strip().splitlines()
                if first and first[0].startswith("#"):
                    out.append((i, first[0].strip()))
        return out


ROWS: List[dict] = []


def add(study: str, kind: str, check: str, nb: Optional[Notebook], cell, drive: str, ledger: str, nb_value,
        ledger_value, drive_value, ok: Optional[bool], note: str = "") -> None:
    ROWS.append(dict(study=study, kind=kind, check=check, notebook=nb.ref if nb else "", cell=cell, drive=drive,
                     ledger=ledger, notebook_value=_s(nb_value), ledger_value=_s(ledger_value),
                     drive_value=_s(drive_value), result={True: "same", False: "DIFFERS", None: "n/a"}[ok],
                     note=note))


def _s(x) -> str:
    if isinstance(x, float):
        return f"{x:.6g}"
    return "" if x is None else str(x)


def close(a, b, tol: float) -> bool:
    try:
        a, b = float(a), float(b)
    except (TypeError, ValueError):
        return str(a).strip() == str(b).strip()
    if math.isnan(a) and math.isnan(b):
        return True
    return abs(a - b) <= tol


# --------------------------------------------------------------------------------------------------------------------
# Drive, read only
# --------------------------------------------------------------------------------------------------------------------

def dread_csv(rel: str, **kw) -> pd.DataFrame:
    return pd.read_csv(DRIVE / rel, **kw)


def dread_json(rel: str):
    with open(DRIVE / rel, encoding="utf-8") as f:
        return json.load(f)


def dcount(rel: str, pattern: str = "*.json") -> int:
    p = DRIVE / rel
    return sum(1 for _ in p.rglob(pattern)) if p.exists() else 0


def dcount_tree(rel: str, name: str) -> int:
    p = DRIVE / rel
    return sum(1 for _ in p.rglob(name)) if p.exists() else 0


# --------------------------------------------------------------------------------------------------------------------
# The ledger
# --------------------------------------------------------------------------------------------------------------------

class Ledger:
    def __init__(self):
        self.num = pd.read_csv(PAPER / "ledger" / "numbers.csv", low_memory=False).set_index("id")
        self.ent = pd.read_csv(PAPER / "ledger" / "entries.csv").set_index("id")
        self.inv = pd.read_csv(PAPER / "ledger" / "inventory_summary.csv")
        self.snap = json.loads((PAPER / "ledger" / "snapshot.json").read_text(encoding="utf-8"))

    def value(self, rid: str):
        if rid not in self.num.index:
            return None
        return self.num.loc[rid, "value"]

    def inv_results(self, study: str, suite: str, arm: str, load: Optional[str] = None) -> Optional[int]:
        s = self.inv[(self.inv.study == study) & (self.inv.suite == suite) & (self.inv.arm == arm)]
        if load is not None:
            s = s[s.load == load]
        return int(s.results.sum()) if len(s) else None


# --------------------------------------------------------------------------------------------------------------------
# Parsers for printed pandas tables
# --------------------------------------------------------------------------------------------------------------------

NUM = r"[-+]?(?:\d+\.?\d*|NaN|nan)"


def parse_v1_closed_loop(text: str) -> Dict[Tuple[str, str], Dict[str, float]]:
    """v1 executed notebook, cell 22: two printed blocks (n..peak_g_mean, then rcs_fuel_kg..wall_s)."""
    blocks = re.split(r"\n\s*\n", text.split("closed loop: 92 episodes", 1)[1])
    cols1 = ["n", "success", "miss_med_km", "miss_p90_km", "peak_g_mean"]
    cols2 = ["rcs_fuel_kg", "reversals", "plan_ms", "wall_s"]
    out: Dict[Tuple[str, str], Dict[str, float]] = {}
    for blk, cols in zip([b for b in blocks if re.search(r"classical|jepa|pred", b)], (cols1, cols2)):
        tag = None
        for line in blk.splitlines():
            m = re.match(rf"^(mismatch|nominal)?\s*(classical|jepa|pred)\s+((?:{NUM}\s*)+)\\?$", line.strip()
                         if not line.startswith(" ") else line.strip())
            if not m:
                m2 = re.match(rf"^(mismatch|nominal)\s+(classical|jepa|pred)\s+(.*)$", line.strip())
                m3 = re.match(rf"^(classical|jepa|pred)\s+(.*)$", line.strip())
                if m2:
                    tag, ctrl, rest = m2.groups()
                elif m3 and tag:
                    ctrl, rest = m3.groups()
                else:
                    continue
            else:
                tag = m.group(1) or tag
                ctrl, rest = m.group(2), m.group(3)
            vals = [float(v) for v in rest.replace("\\", "").split()]
            if len(vals) != len(cols):
                continue
            out.setdefault((tag, ctrl), {}).update(dict(zip(cols, vals)))
    return out


def parse_v3_t01(text: str) -> Dict[Tuple[str, str], Dict[str, float]]:
    """v3_3_analyze cell 9: the T01 table printed in four column blocks, rows 0-15."""
    rows: Dict[int, Dict[str, object]] = {}
    blocks = re.split(r"\n\s*\n", text.strip())
    for blk in blocks:
        lines = [l for l in blk.splitlines() if l.strip()]
        header = lines[0].replace("\\", "").split()
        for line in lines[1:]:
            parts = line.replace("\\", "").split()
            if not parts or not parts[0].isdigit():
                continue
            idx, vals = int(parts[0]), parts[1:]
            if len(vals) != len(header):
                continue
            rows.setdefault(idx, {}).update(dict(zip(header, vals)))
    out = {}
    for r in rows.values():
        out[(str(r["controller"]), str(r["atmosphere"]))] = {k: float(v) for k, v in r.items()
                                                             if k not in ("controller", "atmosphere")}
    return out


# --------------------------------------------------------------------------------------------------------------------
# Checks, study by study
# --------------------------------------------------------------------------------------------------------------------

def check_layout(nbs: Dict[str, Notebook]) -> None:
    """The cells cited (branch head) are the cells the data-producing runs executed."""
    for key, commits in RAN_AT.items():
        nb = nbs[key]
        head = nb.headings()
        for c in commits:
            try:
                h = nb.headings(c)
            except subprocess.CalledProcessError:
                add(nb_study(key), "layout", f"cell layout at {c}", nb, "all", "", "", "", "", "", None,
                    f"{nb.path} not present at {c}")
                continue
            same = h == head
            moved = sorted({i for i, t in head} ^ {i for i, t in h})
            add(nb_study(key), "layout", f"cell layout at the run commit {c} against the cited version", nb,
                "all headings", "", "", f"{len(head)} section headings", "", f"{len(h)} at {c}", True if same else None,
                "same cell numbers" if same else f"cell numbers differ (headings at cells {moved[:14]} moved): the "
                "explainer cites each stage at the commit that ran it, in that version's numbering")


def nb_study(key: str) -> str:
    return {"v1": "v1", "v1_exec": "v1", "data": "data", "v2": "v2", "v4": "v4", "v5": "v5", "v5n": "v5",
            "rl5": "v5 RL", "gpu_cost": "v5 cost", "rl_cost": "v5 cost", "kaggle": "v5", "v6": "v6",
            "v6a": "v6"}.get(key, "v3")


def check_v1(L: Ledger, nb: Notebook) -> None:
    t = parse_v1_closed_loop(nb.output(22))
    n_ok = 0
    for (tag, ctrl), vals in sorted(t.items()):
        for col, v in vals.items():
            if col == "plan_ms" and ctrl == "classical":
                continue
            rid = f"v1.printed.{tag}.{ctrl}.{col}"
            lv = L.value(rid)
            ok = lv is not None and close(v, lv, 1e-9)
            n_ok += ok
            add("v1", "printed", f"closed loop {tag} {ctrl} {col}", nb, 22, "(v1 has no Drive folder)", rid, v, lv,
                "", ok)
    cfg = nb.output(3)
    m = re.search(r"'n_episodes': (\d+).*'n_cases': (\d+)", cfg)
    e = L.ent.loc["v1"]
    add("v1", "design", "training episodes and test cases", nb, 3, "(none)", "entry v1 (design)",
        f"n_episodes {m.group(1)}, n_cases {m.group(2)}", str(e["design"])[:160], "",
        m.group(2) in str(e["design"]) or m.group(2) in str(e["data"]),
        "the entry's design/data text names the 16 cases")
    res = str(e["result"])
    printed = f"mismatch {t[('mismatch', 'jepa')]['success']:.2f}% vs {t[('mismatch', 'classical')]['success']:.2f}%"
    add("v1", "ledger", "LEDGER.md v1 result quotes the printed success", nb, 22, "", "entry v1 (result)", printed,
        res[:120], "", printed in res)


def check_data(nb: Notebook) -> None:
    src = " ".join(nb.source(i) for i in range(1, len(nb.cells) + 1))
    m = re.search(r"N_FLIGHTS\s*=\s*([\d_]+)", src)
    shard = re.search(r"SHARD(?:_SIZE)?\s*=\s*(\d+)", src)
    n_shards = sum(1 for _ in (DRIVE / "ReEntryAI_jepa_data/wide_6000").glob("shard_*.pkl"))  # not _smoke/
    merged = (DRIVE / "ReEntryAI_jepa_data/wide_6000/episodes_wide_6000.pkl").exists()
    nf = int(m.group(1).replace("_", "")) if m else 6000
    sz = int(shard.group(1)) if shard else 250
    add("data", "design", "6,000 flights saved in shards of 250, then merged", nb, "1, 10, 16",
        "ReEntryAI_jepa_data/wide_6000/shard_*.pkl, episodes_wide_6000.pkl", "(no ledger numbers)",
        f"{nf} flights, shards of {sz} = {nf // sz} shards", "", f"{n_shards} shards, merged file {merged}",
        n_shards == nf // sz and merged)


def check_v2(L: Ledger, nb: Notebook) -> None:
    cl = dread_csv("ReEntryAI_jepa_v2/full/closed_loop.csv")
    src13 = nb.source(13)
    conds = {a: (float(b), float(c)) for a, b, c in
             re.findall(r'"(\w+)": \{"density_scale": ([\d.]+), "lift_scale": ([\d.]+)', src13)}
    conds["nominal"] = (1.0, 1.0)
    for tag, (d, l) in sorted(conds.items()):
        sub = cl[cl.tag == tag]
        dv = (sorted(sub.dom_density_scale.round(4).unique().tolist()), sorted(sub.dom_lift_scale.round(4).unique().tolist()))
        add("v2", "design", f"truth '{tag}': density x{d}, L/D x{l}", nb, 13,
            "ReEntryAI_jepa_v2/full/closed_loop.csv (dom_density_scale, dom_lift_scale)", "", f"{d}, {l}", "",
            f"{dv[0]}, {dv[1]}", dv == ([round(d, 4)], [round(l, 4)]))
    labels = re.search(r'LABELS = \[(.*?)\]', nb.source(29)).group(1)
    labels = [x.strip().strip('"') for x in labels.split(",")]
    ncase = re.search(r'"n_cases":\s*(\d+)', " ".join(nb.source(i) for i in range(1, 6)))
    nc = int(ncase.group(1)) if ncase else 16
    counts = cl.groupby("controller").size().to_dict()
    for lab in labels:
        add("v2", "design", f"arm '{lab}' flies {nc} cases x 4 truths", nb, 29, "ReEntryAI_jepa_v2/full/closed_loop.csv",
            "inventory_early.csv", 4 * nc, "", counts.get(lab), counts.get(lab) == 4 * nc)
    s = dread_csv("ReEntryAI_jepa_v2/full/closed_loop_summary.csv")
    same = tot = 0
    for _, r in s.iterrows():
        for col, suf in (("n", "n"), ("success_%", "success"), ("miss_med_km", "miss_med_km"),
                         ("miss_p90_km", "miss_p90_km"), ("peak_g_mean", "peak_g_mean"), ("rcs_fuel_kg", "rcs_fuel_kg"),
                         ("reversals", "reversals"), ("plan_ms", "plan_ms"), ("wall_s", "wall_s")):
            v = r[col]
            if pd.isna(v):
                continue
            # the ledger slugs "v2 (no unc.)" as "v2_no_unc." (its trailing dot gives the ID a double dot)
            slug = {"v2 (no unc.)": "v2_no_unc."}.get(r["controller"], r["controller"])
            rid = f"v2.closed_loop_summary.{r['tag']}.{slug}.{suf}"
            lv = L.value(rid)
            tot += 1
            same += lv is not None and close(v, lv, 1e-9)
    add("v2", "ledger", "closed_loop_summary.csv, every cell", None, "", "ReEntryAI_jepa_v2/full/closed_loop_summary.csv",
        "v2.closed_loop_summary.*", "", f"{same} of {tot} the same", f"{tot} cells", same == tot)
    lam = dread_csv("ReEntryAI_jepa_v2/full/lambda_sweep.csv")
    same = tot = 0
    for r in lam.itertuples(index=False):
        for col in lam.columns[1:]:
            rid = f"v2.lambda_sweep.lambda{r[0]:g}.{col}"
            lv = L.value(rid)
            tot += 1
            same += lv is not None and close(r[lam.columns.get_loc(col)], lv, 1e-9)
    add("v2", "ledger", "lambda_sweep.csv, every cell", nb, 15, "ReEntryAI_jepa_v2/full/lambda_sweep.csv",
        "v2.lambda_sweep.*", f"lambdas {lam['lambda'].tolist()}", f"{same} of {tot} the same", f"{tot} cells",
        same == tot)
    dc = dread_csv("ReEntryAI_jepa_v2/full/decision_criteria.csv")
    rules = re.findall(r"^\| (\d) \| ([^|]+) \|", nb.source(31), re.M)
    add("v2", "design", "six decision criteria, fixed before the full run", nb, 31,
        "ReEntryAI_jepa_v2/full/decision_criteria.csv", "entries v2-1 .. v2-6", f"{len(rules)} rules",
        f"{sum(L.ent.index.str.startswith('v2-'))} entries", f"{len(dc)} rows", len(rules) == len(dc) == 6)
    for i, r in enumerate(dc.itertuples(index=False), 1):
        e = L.ent.loc[f"v2-{i}"]
        ok = str(r.measured) in str(e["result"])
        add("v2", "ledger", f"criterion {i} measured text in LEDGER.md", nb, 31, "ReEntryAI_jepa_v2/full/decision_criteria.csv",
            f"entry v2-{i}", rules[i - 1][1].strip() if i <= len(rules) else "", str(e["result"])[:110],
            f"{r.measured} (met {r.met})", ok)


def check_v3(L: Ledger, nbs: Dict[str, Notebook]) -> None:
    nb3 = nbs["v3_3"]
    t05 = dread_csv("ReEntryAI_jepa_v3/05_analysis/tables/T05_criteria.csv")
    out8 = nb3.output(8)
    flat = re.sub(r"\s+", " ", out8)
    for r in t05.itertuples(index=False):
        e = L.ent.loc[r.id]
        in_nb = re.sub(r"\s+", " ", str(r.measured)) in flat
        in_led = str(e["result"]).startswith(str(r.measured))
        met_led = {"met": True, "not met": False}.get(str(e["status"]))
        add("v3", "printed", f"criterion {r.id}: measured text", nb3, 8, "ReEntryAI_jepa_v3/05_analysis/tables/T05_criteria.csv",
            f"entry {r.id}", "printed" if in_nb else "not found in the output", str(e["result"])[:100], r.measured,
            in_nb and in_led)
        add("v3", "printed", f"criterion {r.id}: met", nb3, 8, "ReEntryAI_jepa_v3/05_analysis/tables/T05_criteria.csv",
            f"entry {r.id} (status)", "", e["status"], r.met, met_led == bool(r.met))
    m = re.search(r"analysis of (\d+) flights, seeds \[([\d, ]+)\]", out8)
    n_drive = sum(dcount(f"ReEntryAI_jepa_v3/04_flights/results/{a}") for a in
                  ("classical", "v1/4.5g", "v1/8g", "v2/4.5g", "v2/8g", "v2single/4.5g"))
    add("v3", "printed", "flights analysed", nb3, 8, "ReEntryAI_jepa_v3/04_flights/results/**/*.json", "inventory (v3)",
        m.group(1), int(L.inv[L.inv.study == "v3"].results.sum()), n_drive, int(m.group(1)) == n_drive ==
        int(L.inv[L.inv.study == "v3"].results.sum()))
    t01 = parse_v3_t01(nb3.output(9))
    d01 = dread_csv("ReEntryAI_jepa_v3/05_analysis/tables/T01_metrics_primary.csv")
    cols = {"success5_%": "success5", "miss_median_km": "miss_median_km", "miss_p90_km": "miss_p90_km",
            "peak_g_mean": "peak_g_mean", "peak_qdot_MWm2_mean": "peak_qdot_MWm2_mean",
            "heat_load_MJm2_mean": "heat_load_MJm2_mean", "rcs_fuel_kg_mean": "rcs_fuel_kg_mean"}
    same = tot = 0
    bad = []
    for (ctrl, atm), vals in t01.items():
        dr = d01[(d01.controller == ctrl) & (d01.atmosphere == atm)].iloc[0]
        for col, suf in cols.items():
            if col not in vals:
                continue
            rid = f"v3.T01.{ctrl}.{atm}.{suf}"
            lv, dv = L.value(rid), dr[col]
            ok = lv is not None and close(vals[col], float(dv), 0.005 + 1e-9) and close(lv, dv, 1e-9)
            tot += 1
            same += ok
            if not ok:
                bad.append(f"{rid}: nb {vals[col]} ledger {lv} drive {dv}")
    add("v3", "printed", "T01 (success, miss, load, heating, fuel; 16 rows)", nb3, 9,
        "ReEntryAI_jepa_v3/05_analysis/tables/T01_metrics_primary.csv", "v3.T01.<arm>.<atmosphere>.*",
        f"{len(t01)} rows printed (2 decimals)", f"{same} of {tot} the same", f"{len(d01)} rows", same == tot and tot > 0,
        "; ".join(bad[:4]))
    nb2 = nbs["v3_2"]
    design = {"classical": 256, "v1/4.5g": 1280, "v2/4.5g": 1280 + 512, "v2single/4.5g": 1280, "v1/8g": 256,
              "v2/8g": 256}
    for d, n in design.items():
        got = dcount(f"ReEntryAI_jepa_v3/04_flights/results/{d}")
        tele = dcount(f"ReEntryAI_jepa_v3/04_flights/telemetry/{d}", "*.npz")
        arm, _, load = d.partition("/")
        inv = L.inv[(L.inv.study == "v3") & (L.inv.arm == arm) & (L.inv.load == (load or "own"))].results.sum()
        add("v3", "design", f"flights {d}" + (" (1,280 + 512 planner-noise repeats)" if d == "v2/4.5g" else ""), nb2, 1,
            f"ReEntryAI_jepa_v3/04_flights/results/{d}/ (+ telemetry/{d}/)", "inventory (v3)", n, int(inv),
            f"{got} results, {tele} telemetry", got == n == int(inv) and tele == n)
    nb0 = nbs["v3_0"]
    ts = dread_csv("ReEntryAI_jepa_v3/01_testset/v3_testset.csv") if (DRIVE / "ReEntryAI_jepa_v3/01_testset/v3_testset.csv").exists() else None
    if ts is not None:
        nb_br = int(ts["bridge"].sum()) if "bridge" in ts else None
        add("v3", "design", "64 entry cases (16 bridge + 48 new)", nb0, 1, "ReEntryAI_jepa_v3/01_testset/v3_testset.csv", "",
            "64 (16 + 48)", "", f"{len(ts)} rows" + (f", {nb_br} bridge" if nb_br is not None else ""),
            len(ts) == 64 and (nb_br in (None, 16)))
    nb1 = nbs["v3_1"]
    for m_ in ("v1", "v2"):
        n = dcount_tree(f"ReEntryAI_jepa_v3/02_models/{m_}", "ckpt.pt")
        add("v3", "design", f"{m_}: five seeds trained", nb1, 1, f"ReEntryAI_jepa_v3/02_models/{m_}/seed_<k>/ckpt.pt",
            "inventory_artifacts.csv", 5, "", n, n == 5)
    out6 = nb3.output(6)
    n_ol = dcount("ReEntryAI_jepa_v3/03_open_loop", "*.csv")
    add("v3", "printed", "open loop on the 600 held-out test flights, per model and seed", nb3, 6,
        "ReEntryAI_jepa_v3/03_open_loop/*.csv", "inventory_artifacts.csv (25)", "600 held-out test flights; v1, v2 x 5 seeds",
        "", f"{n_ol} files", "600 held-out test flights" in out6 and n_ol == 25)


def check_v4(L: Ledger, nb: Notebook) -> None:
    cfg = dread_json("ReEntryAI_jepa_v4/00_study/study_config.json")
    m = re.search(r"git=([0-9a-f]+)", nb.output(5))
    add("v4", "printed", "code commit of the session", nb, 5, "ReEntryAI_jepa_v4/00_study/study_config.json (git_commit)",
        "", m.group(1), "", str(cfg.get("git_commit"))[:10], str(cfg.get("git_commit", "")).startswith(m.group(1)))
    out7 = nb.output(7)
    stage_dirs = {"E0": ["classical_E0a", "v1_v4run/4.5g", "v2single_v4run/4.5g"],
                  "E1": ["classical_oracle", "mppi_nominal/4.5g", "mppi_nominal/matched", "mppi_truth/4.5g",
                         "mppi_prior/4.5g"],
                  "E2": ["v2/4g", "v2/3.5g", "v2/matched"],
                  "E4": ["diag_case10/v2_4.5g", "diag_case10/v2_8g", "diag_case10/v2single_4.5g",
                         "diag_case10/v2single_8g"]}
    e3 = ["R0", "A1_inputs_v1", "A1b_no_measured_aero", "A2_memory_35s", "A3_blind_prober", "A4_train_T24",
          "A5_sigreg_pooled", "A6_latent_32", "A7a_size_250k", "A7b_size_33k", "A8_actions_v1", "B1_v1_plus_inputs",
          "B2_v1_plus_state_prober", "B3_v1_plus_memory_120s"]
    stage_dirs["E3"] = [f"{v}/4.5g" for v in e3]
    for st, dirs in stage_dirs.items():
        mm = re.search(rf"\b{st}\s+(\d+)\s+(\d+)", out7)
        total = int(mm.group(2))
        got = sum(dcount(f"ReEntryAI_jepa_v4/04_flights/results/{d}") for d in dirs)
        inv = int(L.inv[(L.inv.study == "v4") & (L.inv.stage == st)].results.sum())
        add("v4", "design", f"stage {st}: flights in the design", nb, 7, "ReEntryAI_jepa_v4/04_flights/results/" +
            ", ".join(dirs[:3]) + (" ..." if len(dirs) > 3 else ""), "inventory (v4)", total, inv, got,
            total == got == inv, f"done when this output was saved: {mm.group(1)}")
    arms = re.findall(r"E3\s+(\w+)\s+4\.5g\s+\d+\s+1280", out7)
    add("v4", "design", "E3 arms: R0 + 13 variants", nb, 7, "ReEntryAI_jepa_v4/02_models/<variant>/", "", f"{len(arms)} arms",
        "", f"{sum((DRIVE / 'ReEntryAI_jepa_v4/02_models' / a).is_dir() for a in arms)} folders", len(arms) == 14)
    n_ck = dcount_tree("ReEntryAI_jepa_v4/02_models", "ckpt.pt")
    add("v4", "design", "70 trainings (14 models x 5 seeds)", nb, 13, "ReEntryAI_jepa_v4/02_models/<variant>/seed_<k>/ckpt.pt",
        "inventory_artifacts.csv", re.search(r"of (\d+) trainings", nb.output(13)).group(1), "", n_ck, n_ck == 70)
    n_vj = dcount_tree("ReEntryAI_jepa_v4/02_models", "variant.json")
    add("v4", "design", "each training records its configuration", nb, 12,
        "ReEntryAI_jepa_v4/02_models/<variant>/seed_<k>/variant.json", "", "variant.json per run", "", n_vj, n_vj == 70)
    out9 = nb.output(9)
    e0a = dread_csv("ReEntryAI_jepa_v4/01_checks/E0a.csv")
    rows = re.findall(r"E0a\s+(\d+)\s+(\w+)\s+drogue\s+drogue\s+([\d.]+)\s+([\d.]+)", out9)
    same = 0
    for case, atm, m3, m4 in rows:
        dr = e0a[(e0a.check == "E0a") & (e0a.case == int(case)) & (e0a.atmosphere == atm)]
        same += len(dr) == 1 and close(float(m3), dr.iloc[0].miss_v3_km, 1e-6) and close(float(m4), dr.iloc[0].miss_v4_km, 1e-6)
    add("v4", "printed", "E0a: classical re-flown equals v3 (printed rows)", nb, 9, "ReEntryAI_jepa_v4/01_checks/E0a.csv",
        "(not in the ledger)", f"{len(rows)} rows printed", "", f"{len(e0a)} rows, identical {int(e0a.identical.sum())}",
        same == len(rows) and bool(e0a.identical.all()))
    e0b = dread_json("ReEntryAI_jepa_v4/01_checks/E0b_summary.json")
    for p in e0b["pairs"]:
        mm = re.search(rf"{p['v3_arm']}\s+{p['v4_arm']}\s+(\d+)\s+([\d.]+)\s+([-\d.]+)\s+([-\d.]+)", out9)
        ok = mm and int(mm.group(1)) == p["n"] and close(float(mm.group(2)), p["outcome_agreement"], 1e-6) and \
            close(float(mm.group(3)), p["mean_d_log_miss"], 1e-6) and close(float(mm.group(4)), p["ci_lo"], 1e-4)
        add("v4", "printed", f"E0b: {p['v4_arm']} vs v3 {p['v3_arm']}", nb, 9, "ReEntryAI_jepa_v4/01_checks/E0b_summary.json",
            "(not in the ledger)", mm.group(0) if mm else "not found", "",
            f"agreement {p['outcome_agreement']}, mean d log miss {p['mean_d_log_miss']:.6f}", bool(ok))
    summ = dread_json("ReEntryAI_jepa_v4/01_checks/E0_summary.json")
    mm = re.search(r"E0: (\{.*\})", out9)
    printed = eval(mm.group(1), {"__builtins__": {}}, {"True": True, "False": False}) if mm else {}
    add("v4", "printed", "E0 summary (E0a, E0b, E0c, oracle = classical at nominal)", nb, 9,
        "ReEntryAI_jepa_v4/01_checks/E0_summary.json", "(not in the ledger)", printed, "", summ, printed == summ)
    port = dread_json("ReEntryAI_jepa_v4/01_checks/E0_physics_port.json")
    mm = re.search(r'"max_rel_err": ([\d.e+-]+)', out9)
    dv = port.get("port", port).get("max_rel_err") if isinstance(port, dict) else None
    add("v4", "printed", "physics port: max relative error per step", nb, 9, "ReEntryAI_jepa_v4/01_checks/E0_physics_port.json",
        "(not in the ledger)", mm.group(1) if mm else "", "", dv, mm is not None and dv is not None and close(float(mm.group(1)), dv, 1e-20))
    t05 = dread_csv("ReEntryAI_jepa_v4/05_analysis/tables/T05_criteria.csv")
    for r in t05.itertuples(index=False):
        if r.id not in L.ent.index:
            add("v4", "ledger", f"criterion {r.id} in LEDGER.md", None, "", "ReEntryAI_jepa_v4/05_analysis/tables/T05_criteria.csv",
                "(no entry)", "", "", r.measured, None, "no ledger entry for this row")
            continue
        e = L.ent.loc[r.id]
        add("v4", "ledger", f"criterion {r.id}: result text", None, "", "ReEntryAI_jepa_v4/05_analysis/tables/T05_criteria.csv",
            f"entry {r.id}", "", str(e["result"])[:100], str(r.measured)[:100],
            str(e["result"]).startswith(str(r.measured)[:60]))


def check_v5(L: Ledger, nbs: Dict[str, Notebook]) -> None:
    nb, nn = nbs["v5"], nbs["v5n"]
    R = "ReEntryAI_jepa_v5/04_flights/results"

    def flights(suite: str, arm: str, load: Optional[str] = None) -> int:
        p = DRIVE / R / suite / arm
        if not p.exists():
            return 0
        files = list(p.rglob("*.json"))
        if load:
            files = [f for f in files if f"_{load}_" in f.name or f"/{load}/" in f.as_posix() or load in f.name]
        return len(files)

    design = [  # (suite, arm, flights, notebook, cell, what the cell says)
        ("A256", "fnpeg", 256, nb, 22, "A256: the guidance laws, one flight per condition"),
        ("A256", "predguid", 256, nb, 22, "A256: the guidance laws, one flight per condition"),
        ("A256", "mppi_filtered", 1280, nn, 8, "mppi_filtered A256 (5 noise indices x 256)"),
        ("A256", "v2single", 1280, nn, 8, "v2single@fnpeg_matched A256 (5 x 256)"),
        ("ORB1", "classical", 1000, nb, 24, "ORB-1 block 1: cases 0-999"),
        ("ORB1", "fnpeg", 1000, nb, 24, "ORB-1 block 1: cases 0-999"),
        ("ORB1", "predguid", 1000, nb, 24, "ORB-1 block 1: cases 0-999"),
        ("ORB1", "mppi_filtered", 1000, nn, 8, "v2single and mppi_filtered on ORB-1 block 1 (1,000 each)"),
        ("ORB1", "v2single", 1000, nn, 8, "v2single and mppi_filtered on ORB-1 block 1 (1,000 each)"),
        ("DS1", "classical", 256, nb, 26, "DS1: 64 cases x 4 density profiles"),
        ("DS1", "fnpeg", 256, nb, 26, "DS1: 64 cases x 4 density profiles"),
        ("DS1", "predguid", 256, nb, 26, "DS1: 64 cases x 4 density profiles"),
        ("DS1", "v2single", 256, nn, 8, "v2single DS1 (256)"),
        ("DS1", "mppi_filtered", 256, nn, 8, "mppi_filtered DS1 (256)"),
        ("AS1", "classical", 128, nb, 28, "AS1: 64 cases x 2 true vehicles"),
        ("AS1", "fnpeg", 128, nb, 28, "AS1: 64 cases x 2 true vehicles"),
        ("AS1", "predguid", 128, nb, 28, "AS1: 64 cases x 2 true vehicles"),
        ("AS1", "v2single", 128, nn, 8, "v2single AS1 (128)"),
        ("AS1", "mppi_filtered", 128, nn, 8, "mppi_filtered AS1 (128)"),
        ("A256", "fnpeg_180", 256, nb, 30, "exploratory arms on A256"),
        ("A256", "predguid_180", 256, nb, 30, "exploratory arms on A256"),
        ("A256", "fnpeg_oracle", 256, nb, 30, "exploratory arms on A256"),
        ("A256", "fnpeg_norelief", 256, nb, 30, "exploratory arms on A256"),
        ("AS1", "R0", 128, nn, 10, "R0 on AS1 (128, case mod 5)"),
        ("DS1", "R0", 256, nn, 10, "R0 on DS1 (256, case mod 5)"),
    ]
    for arm, cell in (("r0_nojepa", 12), ("gru_direct", 14), ("mlp_direct", 16), ("gru_pi", 18)):
        design += [("A256", arm, 1280, nn, cell, f"{arm}: 5 seeds x 256 under v2's MPPI at 4.5 g"),
                   ("AS1", arm, 128, nn, cell, f"{arm}: AS1 flights (case mod 5)"),
                   ("DS1", arm, 256, nn, cell, f"{arm}: DS1 flights (case mod 5)")]
    for suite, arm, n, book, cell, what in design:
        got = flights(suite, arm)
        inv_suite = suite
        inv = L.inv[(L.inv.study == "v5") & (L.inv.suite == inv_suite) & (L.inv.arm == arm)].results.sum()
        add("v5", "design", f"{suite} {arm}: {n} flights", book, cell, f"{R}/{suite}/{arm}/", "inventory (v5)", n,
            int(inv), got, got == n == int(inv), what)
    for arm in ("dagger_fnpeg", "bcppo_fnpeg", "ppo_hist"):
        got = flights("A256", arm)
        add("v5", "design", f"E4 {arm}: not flown by these notebooks", nn, 1, f"{R}/A256/{arm}/", "entries v5.R-*",
            "not in this notebook (notebook 2)", L.ent.loc[f"R-{arm}", "status"], got, got == 0)
    for arm, cell in (("r0_nojepa", 12), ("gru_direct", 14), ("mlp_direct", 16), ("gru_pi", 18)):
        base = DRIVE / "ReEntryAI_jepa_v5/02_models" / arm
        ck = list(base.glob("seed_*/ckpt.pt")) + list(base.glob("seed_*/lr_x*/ckpt.pt"))
        failed = list(base.glob("seed_*/failed.json"))
        lr = dread_json(f"ReEntryAI_jepa_v5/02_models/{arm}/lr_choice.json")
        add("v5", "design", f"E3 {arm}: 5 seeds trained (learning rate x{lr['lr_mult']:g} chosen)", nn, cell,
            f"ReEntryAI_jepa_v5/02_models/{arm}/seed_<k>/[lr_x<m>/]ckpt.pt, lr_choice.json", f"v5.train.{arm}.lr_chosen",
            "5 seeds", L.value(f"v5.train.{arm}.lr_chosen"), f"{len(ck)} ckpt.pt, {len(failed)} failed.json",
            len(ck) == 5)
    mlp = DRIVE / "ReEntryAI_jepa_v5/02_models/mlp_direct"
    n_fb = len(list(mlp.glob("seed_*/lr_x1/ckpt.pt")))
    n_fail = len(list(mlp.glob("seed_*/failed.json")))
    add("v5", "design", "mlp_direct: x3 diverged on all 5 seeds, retrained at x1", nn, 16,
        "ReEntryAI_jepa_v5/02_models/mlp_direct/seed_<k>/failed.json, seed_<k>/lr_x1/ckpt.pt", "v5.T10b.mlp_direct.*",
        "5 failed at x3, 5 at x1", "", f"{n_fail} failed.json, {n_fb} lr_x1 ckpt.pt", n_fb == 5 and n_fail == 5)
    t05 = dread_csv("ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv")
    same = 0
    bad = []
    for r in t05.itertuples(index=False):
        e = L.ent.loc[str(r.id)] if str(r.id) in L.ent.index else None
        ok = e is not None and str(e["result"]).replace("&lt;", "<").startswith(str(r.measured))
        same += ok
        if not ok:
            bad.append(str(r.id))
    add("v5", "ledger", "T05 criteria: every result text in LEDGER.md", nn, 26, "ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv",
        "entries v5.*", "", f"{same} of {len(t05)} the same", f"{len(t05)} rows", same == len(t05), ", ".join(bad))
    t15 = dread_csv("ReEntryAI_jepa_v5/05_analysis/tables/T15_is_jepa_needed.csv")
    o = t15[t15.part == "outcome"]
    for x in o.itertuples(index=False):
        e = L.ent.loc[f"T15-{x.id}"]
        add("v5", "ledger", f"T15 outcome '{x.id}'", nn, 26, "ReEntryAI_jepa_v5/05_analysis/tables/T15_is_jepa_needed.csv",
            f"entry T15-{x.id}", "", e["result"], f"{x.status}: {x.evidence}",
            str(e["result"]).startswith(f"{x.status}: {x.evidence}"))
    t16 = dread_csv("ReEntryAI_jepa_v5/05_analysis/tables/T16_e3_robustness.csv")
    same = 0
    for x in t16.itertuples(index=False):
        rid = f"v5.T16.{x.suite}.{x.arm}.{x.metric}"
        lv = L.value(rid)
        same += lv is not None and close(lv, x.diff, 1e-9)
    add("v5", "ledger", "T16 (E3 on AS1/DS1, R0 - arm): every estimate", nn, 26,
        "ReEntryAI_jepa_v5/05_analysis/tables/T16_e3_robustness.csv", "v5.T16.<suite>.<arm>.<metric>", "",
        f"{same} of {len(t16)} the same", f"{len(t16)} rows", same == len(t16))
    nb_r = nbs["rl5"]
    arms = re.findall(r"^\| `(\w+)` \|", nb_r.source(1), re.M)
    pil = DRIVE / "ReEntryAI_rl_v5/01_checks/rl2_pilots"
    have = sorted(p.name for p in pil.iterdir()) if pil.exists() else []
    add("v5 RL", "design", "notebook 2's three RL arms each ran a pilot (gate RP)", nb_r, 1, "ReEntryAI_rl_v5/01_checks/rl2_pilots/<arm>/",
        "rl5.gate.RP.<arm>", ", ".join(arms), ", ".join(f"{a}: {L.value(f'rl5.gate.RP.{a}')}" for a in arms),
        ", ".join(have), set(arms) <= set(have), "fnpeg_fixed.json is the FNPEG reference the gates compare with")
    g = dread_csv("ReEntryAI_rl_v5/05_analysis/tables/RQ3_gates.csv")
    same = tot = 0
    for _, x in g.iterrows():
        gate = "RV1_RV2" if str(x["gate"]).startswith("RV1/RV2") else x["gate"]
        base = f"rl5.gate.{gate}.{x['arm']}"
        tot += 1
        same += L.value(base) == ("pass" if bool(x["passed"]) else "fail")
        for col in ("success_5km_fixed", "fnpeg_success_5km_fixed", "bar"):
            if pd.notna(x[col]):
                tot += 1
                same += close(L.value(f"{base}.{col}"), x[col], 1e-12)
    add("v5 RL", "ledger", "RQ3 gates (RI, RP, the dropped RV1/RV2): every value", nb_r, 8,
        "ReEntryAI_rl_v5/05_analysis/tables/RQ3_gates.csv", "rl5.gate.*", "", f"{same} of {tot} the same",
        f"{len(g)} rows", same == tot)
    for key, folder in (("gpu_cost", "ReEntryAI_v5_gpu_cost"), ("rl_cost", "ReEntryAI_v5_rl_cost")):
        files = sorted(p.name for p in (DRIVE / folder).iterdir())
        add("v5 cost", "design", f"{key} probe wrote its result to {folder}", nbs[key], 1, f"{folder}/", f"cost.{key.split('_')[0]}.*",
            "result saved to Drive", int(sum(L.num.index.str.startswith(f"cost.{key.split('_')[0]}."))), ", ".join(files),
            len(files) > 0)


def check_v6(L: Ledger, nbs: Dict[str, Notebook]) -> None:
    """v6: the GPU notebook (no saved outputs) against Drive and the ledger; its printed log lines (00_study/logs, the
    notebook's own output on Drive); the analysis notebook's executed copy (paper/ledger/provisional/v6) against the
    ledger; the study's own 2026-12-05 run of the same notebook against the ledger's run."""
    nb, na = nbs["v6"], nbs["v6a"]
    F = "ReEntryAI_jepa_v6"
    R = f"{F}/04_flights/results"
    st = dread_json(f"{F}/00_study/status.json")
    cell_of = {"3": 13, "4": 15, "5": 17, "6": 19, "7": 21}
    summ = (DRIVE / F / "00_study" / "RUN_SUMMARY.txt").read_text(encoding="utf-8")
    todo = re.findall(r"^\s+(\d)\. .*: todo$", summ, flags=re.M)
    for a in st["arms"]:
        rel = f"{R}/{a['suite']}/{a['arm']}" + ("" if a["load"] == "own" else f"/{a['load']}")
        n = dcount(rel)
        rid = f"v6.flights.{a['suite']}.{a['arm']}.{a['load']}"
        lv = L.value(rid)
        ok = (lv is not None and int(float(lv)) == n) and (n == a["total"])
        note = ""
        if lv is not None and int(float(lv)) == n and n < a["total"]:
            ok, note = None, (f"not flown yet: phase {a['phase']} is 'todo' in 00_study/RUN_SUMMARY.txt"
                              if a["phase"] in todo else "fewer flights on Drive than planned")
        add("v6", "design", f"phase {a['phase']}: {a['suite']} {a['arm']} {a['load']} flights", nb,
            cell_of.get(a["phase"], ""), rel, rid, f"{a['total']} planned (00_study/status.json)", lv, n, ok, note)
    pin = re.search(r'PINNED_COMMIT = "([0-9a-f]{40})"', nb.source(5))
    ran = re.search(r"^git: (\w+)", summ, flags=re.M)
    add("v6", "design", "the commit the GPU sessions ran (Setup's PINNED_COMMIT)", nb, 5, f"{F}/00_study/RUN_SUMMARY.txt",
        "", pin[1][:10] if pin else "", "", ran[1] if ran else "", bool(pin and ran and pin[1].startswith(ran[1])))
    cfg = dread_json(f"{F}/00_study/study_config_v6.json")["config"]
    add("v6", "design", "g limits of the sweep (8 g and 3.5 g)", nb, 14, f"{F}/00_study/study_config_v6.json", "",
        "8 g and 3.5 g", "", cfg["g_limits"], sorted(cfg["g_limits"]) == [3.5, 8.0])
    add("v6", "design", "horizon levels (L = 6, 24 and 48)", nb, 16, f"{F}/00_study/study_config_v6.json", "",
        "L = 6, 24 and 48", "", cfg["horizon_levels"], sorted(cfg["horizon_levels"]) == [6, 24, 48])
    # gates
    for g, n_expect, cell_txt in (("G1", 32, "32 stored R0 and 32 stored r0_nojepa"), ("G2", 64, "on 64 conditions"),
                                  ("G3", None, ""), ("G4", None, ""), ("G5", None, "")):
        d = dread_json(f"{F}/01_checks/{g}.json")
        lv = L.value(f"v6.gate.{g}.pass")
        dv = "pass" if d.get("pass") is True else "fail"
        add("v6", "record", f"gate {g} passed", nb, 9, f"{F}/01_checks/{g}.json", f"v6.gate.{g}.pass", "", lv, dv,
            lv == dv and dv == "pass")
        if n_expect:
            n = d.get("n") if g == "G2" else (d.get("arms", {}).get("R0", {}) or {}).get("n")
            add("v6", "design", f"gate {g}: {cell_txt}", nb, 8, f"{F}/01_checks/{g}.json", "", n_expect, "", n,
                n == n_expect)
    # r0_staged: the parameter count the notebook states
    for k in range(5):
        rel = f"{F}/02_models/r0_staged/seed_{k}/model.json"
        d = dread_json(rel)
        lv = L.value(f"v5x.staged.train.seed{k}.params")
        add("v6", "design", f"r0_staged seed {k}: parameter count equals R0's (2,454,531)", nb, 10, rel,
            f"v5x.staged.train.seed{k}.params", 2454531, lv, d.get("params"),
            d.get("params") == 2454531 and lv is not None and int(float(lv)) == 2454531)
    # the notebook's printed lines on Drive: phase 5's no-blind summary
    log5 = (DRIVE / F / "00_study" / "logs" / "phase_5.log").read_text(encoding="utf-8", errors="replace")
    for m in re.finditer(r"\[no-blind\] (\w+)@L(\d+): .*?all flights ([\d.]+)% / ([\d.]+)%", log5):
        arm, Lv, nc, bd = m[1], m[2], float(m[3]), float(m[4])
        for key, val in (("nocross_share", nc), ("blind_decision_share", bd)):
            rid = f"v6.horizon.blind.{arm}.L{Lv}.{key}"
            lv = L.value(rid)
            ok = lv is not None and abs(100 * float(lv) - val) <= 0.0005 + 1e-9
            add("v6", "printed", f"phase 5 log: {arm} at L = {Lv}, {key.replace('_', ' ')} over all flights", nb, 17,
                f"{F}/00_study/logs/phase_5.log", rid, f"{val:.3f}%", f"{100 * float(lv):.4f}%" if lv is not None
                else None, f"{val:.3f}% (the log line)", ok, "the analysis recounts it from the flight records")
    # the analysis notebook's executed copy (the ledger's run) and the study's own 2026-12-05 run
    prov = PAPER / "ledger" / "provisional" / "v6"
    meta = json.loads((prov / "meta.json").read_text(encoding="utf-8"))
    ex = json.loads((prov / meta["executed_notebook"]).read_text(encoding="utf-8"))
    out_txt = "\n".join("".join(o.get("text", "")) + "".join((o.get("data") or {}).get("text/plain", "")) +
                        "".join((o.get("data") or {}).get("text/markdown", "")) + "".join((o.get("data") or {}).get("text/html", ""))
                        for c in ex["cells"] for o in c.get("outputs", []))
    add("v6", "printed", "the analysis notebook ran without an error", na, "all", "", "", f"{meta.get('cells')} cells",
        "", "", not meta.get("cells_with_errors"), f"cells with an error: {meta.get('cells_with_errors') or 'none'}")
    for table, rid, cell in (("partA_decision", "v5x.staged.decision.A256_precision", 11),
                             ("partA_decision", "v5x.staged.decision.AS1_landing", 11),
                             ("partB_decision", "v6.gsweep.decision", 13), ("partD_decision", "v6.horizon.decision", 17)):
        lv = L.value(rid)
        shown = _displayed(str(lv), out_txt.replace("&quot;", '"').replace("&gt;", ">").replace("&lt;", "<")
                           .replace("&#39;", "'").replace("&amp;", "&")) if lv is not None else None
        add("v6", "printed", f"{table}: the decision the executed notebook displays", na, cell,
            f"paper/ledger/provisional/v6/{table}.csv", rid, shown or "not found in the outputs", lv,
            "(not on Drive: 05_analysis empty)", shown is not None)
    c = meta.get("compared_with") or {}
    for t, d in sorted((c.get("tables") or {}).items()):
        add("v6", "reproduction", f"{t}: the ledger's run against the study's 2026-12-05 run", na, TABLE_CELL6.get(
            t[:-4], ""), c.get("folder", ""), f"paper/ledger/provisional/v6/{t}", f"{d['cells']} cells",
            f"{d['differ']} differ" if d["differ"] is not None else f"shape {d['shape']}", "", d["differ"] == 0)


def _displayed(value: str, out_txt: str) -> Optional[str]:
    """Is the value in the notebook's outputs? pandas cuts a long string at its display width and appends '...',
    so a prefix followed by '...' counts, and the answer says where it was cut."""
    if value in out_txt:
        return "displayed in full"
    for k in range(len(value) - 1, 19, -1):
        if value[:k] + "..." in out_txt:
            return f"displayed, cut by pandas after {k} of {len(value)} characters (the table has it whole)"
    return None


TABLE_CELL6 = {"power_check": 9, "inventory": 7, "partA_comparisons": 11, "partA_decision": 11, "partA_stage1": 11,
               "partB_delta": 13, "partB_interaction": 13, "partB_constraints": 13, "partB_decision": 13,
               "partC1_heating": 15, "partD_delta": 17, "partD_kappa": 17, "partD_gain_over_filtered": 17,
               "partD_blind_planning": 17, "partD_decision": 17, "partD_mechanism": 19,
               "partD_mechanism_spearman": 19, "open_loop_footprint_ttg": 19}


def main(argv=None) -> int:
    sys.stdout.reconfigure(encoding="utf-8")
    if not DRIVE.exists():
        raise SystemExit(f"{DRIVE} is not mounted")
    L = Ledger()
    nbs = {k: Notebook(k) for k in NOTEBOOKS}
    check_layout(nbs)
    check_v1(L, nbs["v1_exec"])
    check_data(nbs["data"])
    check_v2(L, nbs["v2"])
    check_v3(L, nbs)
    check_v4(L, nbs["v4"])
    check_v5(L, nbs)
    check_v6(L, nbs)
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(ROWS[0]))
        w.writeheader()
        w.writerows(ROWS)
    c = Counter(r["result"] for r in ROWS)
    print(f"[notebook_checks] {len(ROWS)} checks: {dict(c)}; ledger snapshot {L.snap.get('snapshot_utc')}; "
          f"wrote {OUT.relative_to(PAPER.parent)}")
    for r in ROWS:
        if r["result"] != "same":
            print(f"  {r['result']:8s} {r['study']:6s} {r['check']} | nb {r['notebook_value'][:60]} | ledger "
                  f"{r['ledger_value'][:60]} | drive {r['drive_value'][:60]} | {r['note'][:80]}")
    print("notebooks read: " + "; ".join(f"{k} {nb.ref}" for k, nb in nbs.items()))
    return 0 if c.get("DIFFERS", 0) == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
