"""
paper/ledger_docs.py

The documents the refresh writes from the numbers registry (paper/ledger/numbers.csv), the inventory and the Drive
listings:

    EXPERIMENTS.md     one row per study and per experiment or arm: question, Drive folder, notebook and builder,
                       plan section, analysis tables, ledger IDs and status
    RUNS.md            the run history rebuilt from Drive evidence only (session lines in the logs, status files,
                       flight and model records, file times); where evidence is missing it says so
    RECONCILIATION.md  the numbers quoted in chat before the ledger existed, each against the registry
    CHANGES.md         per refresh: values that changed, status transitions, verdicts that flipped, flights added
    numbers.tex        LaTeX macros keyed by ledger ID (value, CI; the status in a comment)
"""

from __future__ import annotations

import io
import json
import math
import re
import subprocess
from collections import Counter
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from paper import ledger_io as IO
from paper import ledger_inventory as INV
from paper import ledger_numbers as NUM

PAPER = Path(__file__).resolve().parent
LEDGER_DIR = PAPER / "ledger"
CACHE = LEDGER_DIR / ".cache"
REL_NUMBERS = "StochasticEntrySim/paper/ledger/numbers.csv"
REL_ENTRIES = "StochasticEntrySim/paper/ledger/entries.csv"


def utc(t) -> str:
    return NUM.utc(t)


def md_escape(s) -> str:
    return str(s).replace("|", "\\|").replace("\n", " ")


def md_table(rows: List[dict], cols: Sequence[str], heads: Optional[Sequence[str]] = None) -> List[str]:
    heads = list(heads or cols)
    out = ["| " + " | ".join(heads) + " |", "|" + "---|" * len(heads)]
    for r in rows:
        out.append("| " + " | ".join(md_escape(r.get(c, "")) for c in cols) + " |")
    return out


# ============================================================================
# EXPERIMENTS.md
# ============================================================================
B = "StochasticEntrySim/jepa/"
CATALOGUE = [
    # study, experiment, question, folder key, notebook, builder, plan (path @ commit, section), tables, ID prefixes
    ("v1", "v1 closed loop", "Does a JEPA world model under MPPI land Orion within 25 km as often as the classical "
     "predictor-corrector?", None, "ReEntryAI_JEPA.ipynb (executed copy: jepa_runs/full/ReEntryAI_JEPA_full_executed"
     ".ipynb)", B + "build_notebook.py", B + "PLAN.md §6 @ origin/jepa-variant", "none (notebook printout)", ["v1."]),
    ("v1/v2", "training data", "The shared training set for the world models", "data", "ReEntryAI_JEPA_data.ipynb",
     "(none)", B + "PLAN.md §3.1 @ origin/jepa-variant", "none", []),
    ("v2", "v2 decision criteria", "Does the v2 recipe (latent prober, memory, ensemble) fix v1's open-loop drift and "
     "closed-loop misses?", "v2", "ReEntryAI_JEPA_v2.ipynb", B + "build_notebook_v2.py", B + "PLAN.md §11.5 @ origin/jepa-v2",
     "full/closed_loop_summary.csv, full/lambda_sweep.csv, full/decision_criteria.csv", ["v2."]),
    ("v3", "confirmatory study", "Is v2 better than v1 and than classical guidance at an equal load (64 cases × 4 "
     "atmospheres × 5 seeds)?", "v3", "ReEntryAI_JEPA_v3_0_testset / _1_train / _2_fly / _3_analyze (+ _resultspdf)",
     B + "build_notebooks_v3.py", B + "v3_plan.md §8.2 @ f0094aa6ca", "T01–T11", ["v3."]),
    ("v4", "RQ1 gap decomposition (P1–P6)", "How much of v2's advantage is the planner and how much the model?",
     "v4", "ReEntryAI_JEPA_v4.ipynb", B + "build_notebook_v4.py", B + "v4_plan.md §4.1, §8.1 @ 25658086fa",
     "T04, T05, T06", ["v4.P", "v4.T04.", "v4.T06."]),
    ("v4", "RQ2 load curve (L1–L3)", "How does success trade against the peak-g limit?", "v4",
     "ReEntryAI_JEPA_v4.ipynb", B + "build_notebook_v4.py", B + "v4_plan.md §4.2, §8.2 @ 25658086fa", "T07",
     ["v4.L", "v4.T07."]),
    ("v4", "RQ3 ablations and size curve (A*, B*, M, size)", "Which v1→v2 change matters (13 variants, paired log "
     "miss vs R0), and does open-loop error predict it?", "v4", "ReEntryAI_JEPA_v4.ipynb", B + "build_notebook_v4.py",
     B + "v4_plan.md §4.3, §8.3 @ 25658086fa", "T08, T09, T10, T10b", ["v4.A", "v4.B", "v4.M", "v4.size",
                                                                        "v4.T08.", "v4.T09.", "v4.T10."]),
    ("v4", "RQ4 case 10, ensemble re-score, checks", "Why does case 10 fail; does the ensemble help; is R0 v3's v2?",
     "v4", "ReEntryAI_JEPA_v4.ipynb", B + "build_notebook_v4.py", B + "v4_plan.md §4.4–4.5, §8.4 @ 25658086fa",
     "T03, T11, T13", ["v4.case10", "v4.ensemble", "v4.R0-check", "v4.T03.", "v4.T11.", "v4.T13."]),
    ("v4", "metrics by variant and arm (T01, T02)", "Success, miss and load for every v4 arm and variant, on all "
     "conditions and on the feasible ones", "v4", "ReEntryAI_JEPA_v4.ipynb", B + "build_notebook_v4.py",
     B + "v4_plan.md §5, §10 @ 25658086fa", "T01, T02", ["v4.T01.", "v4.T02."]),
    ("v5", "gates (S0, V1–V4, E0)", "Do the published laws, the benchmark and the physics port work before any test "
     "flight?", "v5", "ReEntryAI_JEPA_v5.ipynb", B + "build_notebook_v5.py", B + "v5_plan.md §4.0 @ f4503a7224",
     "T03", ["v5.gate."]),
    ("v5", "E1/E2 RQ1 (G1–G7)", "Does v2 beat the published guidance laws (FNPEG, PredGuid), at FNPEG's own load, "
     "and explicit estimation (mppi_filtered)?", "v5", "ReEntryAI_JEPA_v5.ipynb; ReEntryAI_JEPA_v5_needed.ipynb (E2 "
     "blocks)", B + "build_notebook_v5.py; " + B + "build_notebook_v5_needed.py",
     B + "v5_plan.md §4.1–4.2, §8.1 @ f4503a7224; plan_jepa_needed_v5.md §2.1 @ f41340e8c4", "T04, T05",
     ["v5.G", "v5.T04.", "x.A256."]),
    ("v5", "metrics by arm, every suite (T01, T02)", "Success, miss, load and planning time per arm and condition, "
     "on all conditions and on the feasible ones", "v5", "ReEntryAI_JEPA_v5.ipynb; _needed",
     B + "build_notebook_v5.py", B + "v5_plan.md §5, §10 @ f4503a7224", "T01, T02", ["v5.T01.", "v5.T02."]),
    ("v5", "E3 RQ2: is the JEPA objective needed (J-*)", "Does R0 beat each non-JEPA model under the same MPPI "
     "(J-each), is r0_nojepa equivalent (J-equiv), does open-loop error predict closed loop (J-mech)?", "v5",
     "ReEntryAI_JEPA_v5_needed.ipynb", B + "build_notebook_v5_needed.py",
     B + "v5_plan.md §4.3, §8.2 @ f4503a7224; plan_jepa_needed_v5.md §0, §2.2, §3 @ f41340e8c4", "T05, T06, T06b, T10b, T15",
     ["v5.J-", "v5.T06.", "v5.T06b.", "v5.T10b.", "v5.T15.", "v5.train."]),
    ("v5", "E3 on AS1/DS1 (robustness, estimates)", "R0 against each E3 arm when the model is wrong (AS1) or the "
     "density shears (DS1)", "v5", "ReEntryAI_JEPA_v5_needed.ipynb", B + "build_notebook_v5_needed.py",
     B + "plan_jepa_needed_v5.md §2.2b @ f41340e8c4", "T16", ["v5.T16."]),
    ("v5", "ORB-1 RQ4 (Q1–Q3)", "Do the arms meet the EM-1 requirement and the g-duration limit on the Orion-class "
     "LEO return, and does v2 beat the laws there?", "v5", "ReEntryAI_JEPA_v5.ipynb; _needed (E2 arms)",
     B + "build_notebook_v5.py", B + "v5_plan.md §3.2, §8.4 @ f4503a7224", "T08, T08b",
     ["v5.Q", "v5.T08.", "v5.T08b.", "x.ORB1b1."]),
    ("v5", "DS1 density shear (D1–D4)", "Does v2 beat the laws when density errors change during flight?", "v5",
     "ReEntryAI_JEPA_v5.ipynb; _needed (E2 arms)", B + "build_notebook_v5.py", B + "v5_plan.md §3.4, §8.6 @ f4503a7224",
     "T13, T13b", ["v5.D", "v5.T13.", "v5.T13b.", "x.DS1."]),
    ("v5", "AS1 published Orion aerodynamics (A1–A4)", "Does v2 beat the laws when the true vehicle has the "
     "published aerodynamics?", "v5", "ReEntryAI_JEPA_v5.ipynb; _needed (E2 arms)", B + "build_notebook_v5.py",
     B + "v5_plan.md §3.4b, §8.7 @ f4503a7224", "T14, T14b", ["v5.A", "v5.T14.", "v5.T14b.", "x.AS1."]),
    ("v5", "E4 RQ3 in notebook 1 (RL tier 1)", "RL baselines inside the main notebook (moved to notebook 2)", "v5",
     "ReEntryAI_JEPA_v5.ipynb / ReEntryAI_JEPA_v5_kaggle_rl.ipynb", B + "build_notebook_v5_kaggle.py",
     B + "v5_plan.md §4.4, §8.3 @ f4503a7224", "T07, T07b", ["v5.R-", "v5.T07"]),
    ("v5", "RQ5 timing, tuning, legacy RL, explore arms", "Planning time per decision; DEV48 tuning; the legacy RL "
     "policies on HELD256/A256; the G7 explore arms", "v5", "ReEntryAI_JEPA_v5.ipynb", B + "build_notebook_v5.py",
     B + "v5_plan.md §4.5–4.6, §8.5 @ f4503a7224", "T09, T10, T11", ["v5.RQ5", "v5.T09.", "v5.T10.", "v5.T11.", "v5.legacy"]),
    ("v5 RL", "notebook 2: RL baselines that can fly (R-*)", "Do residual RL on FNPEG, Liu-style tracking or PPO "
     "with history pass their gates and beat FNPEG?", "rl_v5", "ReEntryAI_RL_v5.ipynb (at c7a8a12b0e)",
     B + "build_notebook_v5_rl.py (at c7a8a12b0e)", B + "plan_rl_v5.md §0, §3, §4.5 @ c7a8a12b0e", "RQ3_*",
     ["rl5."]),
    ("v5 cost", "GPU cost probe", "Seconds per training step and per flight on the L4", "v5_gpu_cost",
     "ReEntryAI_JEPA_v5_gpu_cost.ipynb (at abbb3fc2d1, the probe JSON's git)",
     B + "build_notebook_v5_gpucost.py (at abbb3fc2d1)", B + "v5_plan.md §4.9 @ abbb3fc2d1", "(JSON)",
     ["cost.gpu."]),
    ("v5 cost", "RL cost probe", "RL decisions per second and the projected training hours", "v5_rl_cost",
     "ReEntryAI_JEPA_v5_rl_cost.ipynb (at a1250cb5e6, the probe JSON's git)",
     B + "build_notebook_v5_rlcost.py (at a1250cb5e6)", B + "v5_plan.md §4.9 @ a1250cb5e6", "(JSON)",
     ["cost.rl."]),
    ("legacy", "legacy RL (June 2026)", "PPO / behaviour-clone policies trained before the JEPA work", "legacy_rl",
     "colab/ReEntryAI_RL_Colab.ipynb", "(none)", "(none)", "data/*.csv", ["legacy."]),
    ("ORB-1 diag", "ORB-1 target-0 diagnostic", "Why every arm but FNPEG misses ORB-1's target 0 (branch "
     "claude/strange-borg-dd1b94)", "orb1_diag", "(not built yet)", B + "diag_orb1.py (on the branch)",
     B + "plan_orb1_diag.md (on the branch)", "(none yet)", ["orb1diag."]),
    ("v6", "part A: r0_staged (objective or recipe)", "Is R0's A256 precision edge and AS1 brittleness carried by the "
     "stage-1 objective with its stage-1 training, or by R0's stage-2 recipe?", "v6",
     "ReEntryAI_JEPA_v6_objective_or_recipe.ipynb (GPU); ReEntryAI_JEPA_v6_analysis_local.ipynb (analysis)",
     B + "build_notebook_v6.py, build_notebook_v6_analysis.py", B + "plan_v6.md §1-§4, §8.3 @ 872394c",
     "partA_comparisons, partA_decision, partA_stage1", ["v5x.staged."]),
    ("v6", "part B: g-limit sweep", "Does the JEPA edge depend on the g limit (3.5, 4.5, 8 g)?", "v6",
     "ReEntryAI_JEPA_v6_objective_or_recipe.ipynb; ReEntryAI_JEPA_v6_analysis_local.ipynb",
     B + "build_notebook_v6.py, build_notebook_v6_analysis.py", B + "plan_v6.md §4b, §8.4 @ 872394c",
     "partB_delta, partB_interaction, partB_constraints, partB_decision", ["v6.gsweep."]),
    ("v6", "part C1: heating under the true air", "Recomputed under each flight's true density, does heating change "
     "between the JEPA and no-JEPA arms?", "v6", "ReEntryAI_JEPA_v6_analysis_local.ipynb",
     B + "build_notebook_v6_analysis.py, heat_true_air.py", B + "plan_v6.md §4c @ 872394c", "partC1_heating",
     ["v6.heat."]),
    ("v6", "part D: horizon sweep (hybrid rollout)", "Does the JEPA edge change with how far ahead the world model "
     "must predict?", "v6", "ReEntryAI_JEPA_v6_objective_or_recipe.ipynb; ReEntryAI_JEPA_v6_analysis_local.ipynb",
     B + "build_notebook_v6.py, build_notebook_v6_analysis.py, horizon_v6.py", B + "plan_v6.md §4d, §8.5 @ 872394c",
     "partD_delta, partD_kappa, partD_gain_over_filtered, partD_blind_planning, partD_decision, partD_mechanism*, "
     "open_loop_footprint_ttg", ["v6.horizon.", "v6.openloop."]),
    ("v6", "gates, power check, flights", "Do v6's gates pass, what can 5 seeds detect, are its flights on Drive?",
     "v6", "ReEntryAI_JEPA_v6_objective_or_recipe.ipynb; ReEntryAI_JEPA_v6_analysis_local.ipynb",
     B + "build_notebook_v6.py", B + "plan_v6.md §4d gate 5, §5b, §9 @ 872394c", "01_checks/G1-G5, power_check",
     ["v6.gate.", "v6.power.", "v6.flights.", "v6.read.", "v6.run."]),
]


def experiments(numbers: pd.DataFrame, inv_summary: pd.DataFrame, scans: Dict[str, pd.DataFrame],
                snap: IO.Snapshot) -> str:
    L = ["# SpaceJEPA experiments", "",
         f"Generated by `python -m paper.refresh` at {snap.local} ({snap.utc}). One row per study and per experiment "
         "or arm. **IDs** are ledger-ID prefixes in `paper/ledger/numbers.csv` (and `paper/numbers.tex`); the counts "
         "give each prefix's numbers by status. Plans are cited at the commit that produced the data; read them with "
         "`git show <commit>:<path>`.", ""]
    rows = []
    for st, exp, q, fk, nb, bd, plan, tabs, pref in CATALOGUE:
        m = numbers[numbers.id.str.startswith(tuple(pref))] if pref else numbers.iloc[0:0]
        c = m.status.value_counts().to_dict()
        status = ", ".join(f"{k} {c[k]}" for k in ("final", "official", "provisional", "pending") if k in c) or "no numbers"
        folder = INV.FOLDERS.get(fk, "") if fk else "(no Drive folder)"
        if fk and not len(scans.get(fk, pd.DataFrame())):
            folder += " (not on Drive)" if fk == "orb1_diag" else " (not scanned)"
        rows.append({"study": st, "experiment": exp, "question": q, "folder": folder, "notebook": nb, "builder": bd,
                     "plan": plan, "tables": tabs, "ids": ", ".join(f"`{p}*`" for p in pref) or "-",
                     "status": status})
    L += md_table(rows, ["study", "experiment", "question", "folder", "notebook", "builder", "plan", "tables", "ids",
                         "status"], ["study", "experiment", "question", "Drive folder", "notebook", "builder",
                                     "plan section", "tables", "IDs", "numbers by status"])
    allp = tuple(p for row in CATALOGUE for p in row[8])
    left = numbers[~numbers.id.str.startswith(allp)] if allp else numbers
    if len(left):
        fam = Counter(".".join(i.split(".")[:2]) for i in left.id)
        L += ["", f"Numbers in no row above: {len(left):,} (" + ", ".join(f"`{k}*` {v:,}" for k, v in
                                                                      fam.most_common(25)) + ")."]
    L += ["", "## v5 E3 arms, as each lands", "",
          "Per arm (plan_jepa_needed_v5.md §0, §2.2, §2.2b @ f41340e8c4): training state per seed (T10b), flights on "
          "Drive against the design (inventory), the J-each criterion (T05) and the AS1/DS1 estimates (T16). "
          "Statuses as in the registry.", ""]
    by = numbers.set_index("id")

    def cell(i: str) -> str:
        if i not in by.index:
            return "-"
        r = by.loc[i]
        d = _shown(r) if str(r["unit"]) != NUM.TEXT else str(r["display"])
        return f"{d if d not in ('', 'nan') else 'not flown'} ({r['status']})"
    rows = []
    for arm in ("r0_nojepa", "gru_direct", "mlp_direct", "gru_pi"):
        stt = [str(by.at[f"v5.T10b.{arm}.seed{k}.state", "display"]) for k in range(5)
               if f"v5.T10b.{arm}.seed{k}.state" in by.index]
        tr = "; ".join(f"{v} ×{n}" for v, n in Counter(stt).items()) or "no record"
        fl = []
        for suite in ("A256", "AS1", "DS1"):
            m = inv_summary[(inv_summary.study == "v5") & (inv_summary.arm == arm) & (inv_summary.suite == suite)
                            & ~inv_summary.status.isin(["not_a_result"])] if len(inv_summary) else inv_summary
            if len(m):
                fl.append(f"{suite} {int(m.results.sum())}/{int(m.expected.sum())}")
        rows.append({"arm": arm, "training": tr, "flights": ", ".join(fl) or "-",
                     "J-each": cell(f"v5.J-{arm}"), "AS1 log miss (R0 − arm)": cell(f"v5.T16.AS1.{arm}.log_miss"),
                     "DS1 log miss (R0 − arm)": cell(f"v5.T16.DS1.{arm}.log_miss")})
    L += md_table(rows, ["arm", "training", "flights", "J-each", "AS1 log miss (R0 − arm)",
                         "DS1 log miss (R0 − arm)"],
                  ["arm", "training (5 seeds, T10b)", "flights on Drive / design", "J-each (arm − R0, log miss)",
                   "AS1 log miss (R0 − arm)", "DS1 log miss (R0 − arm)"])
    L += ["", "J-equiv: " + cell("v5.J-equiv") + "; J-mech: " + cell("v5.J-mech") + "; the decision (T15): "
          + "; ".join(f"{k} {cell('v5.T15.' + k)}" for k in ("learned_needed", "jepa_needed", "jepa_not_needed",
                                                              "decoder_not_needed")) + "."]
    # per-arm flight status for v5 (the arms of each experiment, from the inventory)
    s5 = inv_summary[(inv_summary.study == "v5") & ~inv_summary.status.isin(["not_a_result", "extra"])] \
        if len(inv_summary) else inv_summary
    if len(s5):
        L += ["", "## v5 arms: flights on Drive against the design", "",
              "From the inventory (`paper/ledger/inventory_summary.csv`): the frozen design at f4503a7224 plus the "
              "flights `plan_jepa_needed_v5.md` §2.2b adds (stage `E3_robust`). Learning-curve, gate and tuning "
              "flights are not results and are left out.", ""]
        g = s5.groupby(["stage", "suite", "arm", "load"], sort=False).agg(
            expected=("expected", "sum"), results=("results", "sum"),
            status=("status", lambda x: "/".join(sorted(set(x))))).reset_index()
        L += md_table(g.to_dict("records"), ["stage", "suite", "arm", "load", "expected", "results", "status"])
    return "\n".join(L) + "\n"


# ============================================================================
# RUNS.md
# ============================================================================
MODE = re.compile(r"^(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d) MODE=(\w+)(?: TIER=(\d))? .*?device=(\w+) \(([^)]*)\) cpus=(\d+)")
SESSION = re.compile(r"^(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d) session: (.*)$")
TS = re.compile(r"^(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d)")


def _ts(s: str) -> float:
    return pd.Timestamp(s, tz="UTC").timestamp()


def _log_times(path: Path) -> List[float]:
    try:
        return [_ts(m[1]) for ln in path.read_text(encoding="utf-8", errors="replace").splitlines()
                if (m := TS.match(ln))]
    except OSError:
        return []


def _clusters(t: np.ndarray, gap: float) -> List[Tuple[float, float]]:
    t = np.sort(t[np.isfinite(t)])
    if not len(t):
        return []
    out, a = [], t[0]
    for x, y in zip(t, t[1:]):
        if y - x > gap:
            out.append((a, x))
            a = y
    out.append((a, t[-1]))
    return out


def _outputs(scan: pd.DataFrame, a: float, b: float, study: str) -> Tuple[str, int]:
    """What a study folder gained between a and b: flights by suite/arm, models, tables, reports."""
    w = scan[(scan.mtime >= a) & (scan.mtime < b)] if len(scan) else scan
    if not len(w):
        return "no files written", 0
    parts = []
    r = w[w.rel.str.startswith(INV.RES) & w.rel.str.endswith(".json")]
    if len(r):
        ids = r.rel.str.slice(len(INV.RES), -5)
        pf = pd.DataFrame([INV.parse_fid(f, study == "v5") for f in ids])
        c = pf.groupby(["suite", "arm"]).size().sort_values(ascending=False)
        top = "; ".join(f"{s} {arm} {n}" for (s, arm), n in c.head(8).items())
        parts.append(f"{len(r)} flights ({top}{'; …' if len(c) > 8 else ''})")
    for pat, name in ((r"02_models/.*/(?:model\.json|ckpt\.pt)$", "model files"), (r"02_models/.*/failed\.json$",
                      "failed.json"), (r"02_policies/.*\.pt$", "policies"), (r"01_checks/", "check/gate files"),
                      (r"03_tuning/", "tuning files"), (r"03_open_loop/", "open-loop files"),
                      (r"05_analysis/tables/", "analysis tables"), (r"05_analysis/figures/", "figures"),
                      (r"06_report/", "report files"), (r"01_testset/", "test-set files")):
        n = int(w.rel.str.contains(pat).sum())
        if n:
            parts.append(f"{n} {name}")
    return "; ".join(parts), len(w)


def runs(scans: Dict[str, pd.DataFrame], mfile: Callable[[str, str], Path], snap: IO.Snapshot,
         log=print) -> Tuple[str, pd.DataFrame]:
    R: List[dict] = []
    # ---- v5: the session lines in setup.log (one per notebook start), each window up to the next start
    sc5 = scans.get("v5", pd.DataFrame(columns=["rel", "size", "mtime"]))
    setup = mfile("v5", "00_study/logs/setup.log")
    starts = []
    try:
        lines = setup.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        lines = []
    # A session opens with its watchdog and "session:" lines (notebooks with a watchdog, from 2026-11-19) and writes
    # its MODE= line a few minutes later, once setup is done; earlier sessions write only the MODE= line. A session
    # that stopped before setup has no MODE= line.
    cur: Optional[dict] = None
    for ln in lines:
        m = TS.match(ln)
        if not m:
            continue
        t, body = _ts(m[1]), ln[len(m[0]):].strip()
        if body.startswith(("watchdog on", "session:")):
            if cur is None or cur.get("mode") or t - cur["t"] > 60:
                cur = {"t": t, "session_line": "", "mode": None}
                starts.append(cur)
            if body.startswith("session:"):
                cur["session_line"] = body[len("session:"):].strip()
            continue
        mm = MODE.match(ln)
        if mm:
            if cur is not None and cur.get("mode") is None and 0 <= t - cur["t"] <= 1800:
                s = cur
            else:
                s = {"t": t, "session_line": ""}
                starts.append(s)
            s.update(mode=mm[2], tier=mm[3], device=mm[4], hw=mm[5], cpus=mm[6], t_mode=t)
            cur = s
    for s in starts:
        sl = s.get("session_line", "")
        s["notebook"] = ("ReEntryAI_JEPA_v5.ipynb" if s.get("tier") else
                         "ReEntryAI_JEPA_v5_needed.ipynb" if "STOP_RULES" in sl else
                         "ReEntryAI_JEPA_v5.ipynb" if "STOP_ON_FAILURE" in sl else "v5 notebook (not identified)")
        if not s.get("mode"):
            s["notebook"] += " (stopped before setup: no MODE= line)"
    raw = {}
    try:
        raw = pd.read_pickle(CACHE / "raw_v5.pkl")
    except Exception:
        pass
    rec_t = np.array([v[1] for v in raw.values()], float) if raw else np.array([])
    rec_c = np.array([str(v[2].get("git_commit", ""))[:7] for v in raw.values()]) if raw else np.array([])
    logs = {p.name: _log_times(p) for p in (mfile("v5", "00_study/logs/x").parent).glob("*.log")}
    summ = (mfile("v5", "00_study/RUN_SUMMARY.txt").read_text(encoding="utf-8", errors="replace")
            if mfile("v5", "00_study/RUN_SUMMARY.txt").exists() else "")
    for i, s in enumerate(starts):
        a = s["t"]
        b = starts[i + 1]["t"] if i + 1 < len(starts) else float("inf")
        sel = (rec_t >= a) & (rec_t < b) if len(rec_t) else np.array([], bool)
        commits = Counter(rec_c[sel]) if sel.any() else Counter()
        out, nfiles = _outputs(sc5, a, b, "v5")
        w = sc5[(sc5.mtime >= a) & (sc5.mtime < b)] if len(sc5) else sc5
        mc = []
        for rel in w.rel[w.rel.str.match(r"02_models/.*/failed\.json$")]:
            c = (IO.read_json(mfile("v5", rel)) or {}).get("git_commit")
            if c:
                mc.append(str(c)[:7])
        commits.update(mc)
        stages = sorted(n[:-4] for n, ts in logs.items() if any(a <= t < b for t in ts) and n != "setup.log")
        last = max([t for ts in logs.values() for t in ts if a <= t < b] + ([float(w.mtime.max())] if len(w) else [])
                   + [a])
        is_last = i + 1 == len(starts)
        note = []
        if is_last and summ:
            m = re.search(r"^git: (\w+)", summ, re.M)
            if m:
                commits[m[1][:7]] += 0
                note.append(f"RUN_SUMMARY.txt: git {m[1]}, " + (re.search(r"^status: (.*)$", summ, re.M) or
                                                                 re.search(r"^RELEASED: (.*)$", summ, re.M) or
                                                                 [None, "status not stated"])[1])
        R.append({"study": "v5", "start_utc": utc(a), "end_utc": utc(last), "hours": round((last - a) / 3600, 2),
                  "notebook": s["notebook"], "commit": ", ".join(f"{c} ({n} flights)" if n else c
                                                                  for c, n in commits.most_common()) or
                  "not recorded (no flight or model record in the window)",
                  "runtime": f"{s['hw']} ({s['device']}), {s['cpus']} CPUs" if s.get("mode") else "not recorded",
                  "stages": ", ".join(stages) or "-",
                  "outputs": out, "evidence": "setup.log session line; flight/model records; log lines"
                  + ("; RUN_SUMMARY.txt" if is_last else ""), "note": "; ".join(note)})
    # ---- v3, v4: no session logs; windows of file activity (gaps over 3 h), the notebook from what was written
    for s in ("v3", "v4"):
        sc = scans.get(s, pd.DataFrame(columns=["rel", "size", "mtime"]))
        if not len(sc):
            continue
        act = sc[~sc.rel.str.startswith("00_study/")]
        for a, b in _clusters(act.mtime.to_numpy(float), 3 * 3600):
            out, n = _outputs(sc, a, b + 1, s)
            w = sc[(sc.mtime >= a) & (sc.mtime <= b)]
            kinds = []
            if s == "v3":
                for pat, nb in (("01_testset/", "v3_0_testset"), ("02_models/", "v3_1_train"),
                                ("04_flights/", "v3_2_fly"), ("05_analysis/", "v3_3_analyze"),
                                ("06_report/", "v3_resultspdf or v3_3_analyze")):
                    if w.rel.str.startswith(pat).any():
                        kinds.append(nb)
                nb = "ReEntryAI_JEPA_" + " + ".join(kinds) if kinds else "v3 (not identified)"
            else:
                nb = "ReEntryAI_JEPA_v4.ipynb"
            R.append({"study": s, "start_utc": utc(a), "end_utc": utc(b), "hours": round((b - a) / 3600, 2),
                      "notebook": nb, "commit": f"not recorded (v{s[1]} flight records carry no commit; the folder "
                                                f"was frozen with {NUM.FROZEN[s]})",
                      "runtime": "not recorded", "stages": "-", "outputs": out,
                      "evidence": "file times only (no session log in 00_study)", "note": ""})
    # ---- the RL study (notebook 2): its own RUN_SUMMARY and logs
    rl = scans.get("rl_v5", pd.DataFrame(columns=["rel", "size", "mtime"]))
    if len(rl):
        txt = mfile("rl_v5", "00_study/RUN_SUMMARY.txt")
        t = txt.read_text(encoding="utf-8", errors="replace") if txt.exists() else ""
        m = re.search(r"session started (\S+ \S+), updated (\S+ \S+)", t)
        a, b = (_ts(m[1]), _ts(m[2])) if m else (float(rl.mtime.min()), float(rl.mtime.max()))
        st = re.findall(r"^  (\w[\w ]*): (done[^\n]*)$", t, re.M)
        R.append({"study": "rl_v5", "start_utc": utc(a), "end_utc": utc(b), "hours": round((b - a) / 3600, 2),
                  "notebook": "ReEntryAI_RL_v5.ipynb (" + ((re.search(r"^notebook: (.*)$", t, re.M) or [0, "?"])[1])
                  + ")", "commit": (re.search(r"^git: (\w+)", t, re.M) or [0, "not recorded"])[1],
                  "runtime": (re.search(r"^runtime: (.*)$", t, re.M) or [0, "not recorded"])[1],
                  "stages": ", ".join(f"{k} {v}" for k, v in st) or "-", "outputs": _outputs(rl, a, b + 60, "rl")[0],
                  "evidence": "00_study/RUN_SUMMARY.txt (latest session only), file times", "note":
                  (re.search(r"^RELEASED: (.*)$", t, re.M) or [0, ""])[1]})
    # ---- cost probes: one JSON per run, named after the hardware and the time
    for key in ("v5_gpu_cost", "v5_rl_cost"):
        sc = scans.get(key, pd.DataFrame(columns=["rel", "size", "mtime"]))
        for rel in sorted(sc.rel[sc.rel.str.endswith(".json")]) if len(sc) else []:
            m = re.search(r"_(\d{8})_(\d{4})\.json$", rel)
            d = IO.read_json(mfile(key, rel)) or {}
            hw = re.sub(r"^(gpu|rl)_cost_|_\d{8}_\d{4}\.json$", "", rel.rsplit("/", 1)[-1]).replace("_", " ")
            t0 = pd.Timestamp(m[1] + m[2], tz="UTC").timestamp() if m else float(sc.mtime.min())
            R.append({"study": key, "start_utc": utc(t0), "end_utc": utc(NUM._scan_time(sc, rel)), "hours": "",
                      "notebook": f"ReEntryAI_JEPA_{key}.ipynb", "commit": str(d.get("git", "not recorded"))[:10],
                      "runtime": hw, "stages": "probe", "outputs": rel, "evidence": "the probe's JSON (name: hardware "
                      "and start time)", "note": ""})
    # ---- folders without session records
    for key, nb in (("v2", "ReEntryAI_JEPA_v2.ipynb"), ("data", "ReEntryAI_JEPA_data.ipynb"),
                    ("legacy_rl", "colab/ReEntryAI_RL_Colab.ipynb")):
        sc = scans.get(key, pd.DataFrame(columns=["rel", "size", "mtime"]))
        if not len(sc):
            continue
        for a, b in _clusters(sc.mtime.to_numpy(float), 24 * 3600):
            n = int(((sc.mtime >= a) & (sc.mtime <= b)).sum())
            R.append({"study": key, "start_utc": utc(a), "end_utc": utc(b), "hours": "", "notebook": nb + " (assumed "
                      "from the folder)", "commit": "not recorded", "runtime": "not recorded", "stages": "-",
                      "outputs": f"{n} files", "evidence": "file times only (gaps over a day split runs)", "note": ""})
    df = pd.DataFrame(R).sort_values(["start_utc"]).reset_index(drop=True)
    # ---- markdown
    L = ["# SpaceJEPA run history", "",
         f"Generated by `python -m paper.refresh` at {snap.local} ({snap.utc}), from Drive evidence only: v5's "
         "session lines (`00_study/logs/setup.log`, one per notebook start), the flight and model records each "
         "session wrote (their `git_commit`), the stage logs, `RUN_SUMMARY.txt` (the latest session of a folder "
         "only) and file times. Times are UTC. Where a field says *not recorded*, Drive holds no evidence for it.",
         "", "Caveats: v5's session line always prints `git=f4503a7224` (the folder's frozen commit), so a session's "
         "own code commit is read from the records it wrote; a session that wrote no flight or model record has no "
         "commit on Drive. v3 and v4 kept no session logs: their rows are windows of file activity (gaps of more than "
         "3 h split them), not notebook sessions. A session that wrote nothing leaves no trace except a v5 session "
         "line.", "", "## Which notebooks ran", ""]
    nbc = df.groupby("notebook").agg(runs=("start_utc", "size"), first=("start_utc", "min"),
                                     last=("start_utc", "max")).reset_index()
    L += md_table(nbc.to_dict("records"), ["notebook", "runs", "first", "last"],
                  ["notebook", "runs (rows below)", "first (UTC)", "last (UTC)"])
    seen = " ".join(nbc.notebook)
    missing = [n for n in ("ReEntryAI_run2.ipynb", "ReEntryAI_watchdog_test.ipynb", "ReEntryAI_JEPA_v5_kaggle_rl.ipynb",
                           "ReEntryAI_JEPA_v3_resultspdf.ipynb", "ReEntryAI_JEPA.ipynb") if n[:-6] not in seen]
    L += ["", "No Drive evidence of a run (in the folders the ledger reads): " + ", ".join(f"`{n}`" for n in missing)
          + ". v1 (`ReEntryAI_JEPA.ipynb`) predates the Drive layout: its run is the executed copy in git "
          "(`jepa_runs/full/ReEntryAI_JEPA_full_executed.ipynb`), not Drive evidence. "
          "`ReEntryAI_JEPA_v5_kaggle_rl.ipynb` ran on Kaggle; v5's `00_study/kaggle/` holds only the hand-off files."
          , "", "## Runs", ""]
    L += md_table(df.to_dict("records"), ["study", "start_utc", "end_utc", "hours", "notebook", "commit", "runtime",
                                          "stages", "outputs", "evidence", "note"],
                  ["study", "start (UTC)", "last activity (UTC)", "h", "notebook", "commit", "runtime",
                   "stages with log lines", "outputs", "evidence", "note"])
    return "\n".join(L) + "\n", df


# ============================================================================
# RECONCILIATION.md: the chat-quoted numbers (paper/SOURCE_OF_TRUTH.md: they are not ground truth)
# ============================================================================
# (group, quoted text, [(ledger id, quoted value, decimals)], quoted CI or None, CI decimals, why a CI may differ)
QUICK = ("the chat used a quick paired case bootstrap (2,000 resamples, 2026-11-22); the study's own interval "
         "resamples training seeds and then cases (A256: analyze_v4's hierarchical bootstrap; DS1/AS1/ORB-1: "
         "analyze_v5.orb_paired), with 10,000 resamples; the point estimate is the same")
CHAT = [
    ("E2 A256", "v2single success@5km 96.72%", [("v5.T01.A256.v2single.all.success_5km", 96.72, 2)], None, 0, ""),
    ("E2 A256", "mppi_filtered success@5km 96.33%", [("v5.T01.A256.mppi_filtered.all.success_5km", 96.33, 2)], None,
     0, ""),
    ("E2 A256", "v2single − mppi_filtered +0.39 pp [+0.00, +1.17] (G5)", [("v5.T04.G5.success5.all", 0.39, 2)],
     (0.00, 1.17), 2, QUICK),
    ("E2 A256", "v2single − mppi_filtered log miss −0.16 [−0.21, −0.11]", [("v5.T04.G5.log_miss.all", -0.16, 2)],
     (-0.21, -0.11), 2, QUICK),
    ("E2 A256", "v2single − fnpeg success −0.16 pp [−1.64, +1.17] (G1)", [("v5.T04.G1.success5.all", -0.16, 2)],
     (-1.64, 1.17), 2, QUICK),
    ("E2 A256", "v2single − fnpeg log miss +1.16 [+1.07, +1.26]", [("v5.T04.G1.log_miss.all", 1.16, 2)],
     (1.07, 1.26), 2, QUICK),
    ("E2 A256", "G4 v2single@fnpeg_matched − fnpeg −0.31 pp [−1.48, +0.55]", [("v5.T04.G4.success5.all", -0.31, 2)],
     (-1.48, 0.55), 2, QUICK),
    ("E2 A256", "feasible conditions only (n = 1,235): +0.40 pp",
     [("x.A256.feasible.v2single-mppi_filtered.success_5km", 0.40, 2), ("v5.T02.A256.v2single.all.n", 1235, 0)],
     None, 0, ""),
    ("E2 DS1", "v2single − mppi_filtered success −1.17 pp [−2.73, 0.00] (D3)", [("v5.T13.D3", -1.17, 2)],
     (-2.73, 0.00), 2, QUICK),
    ("E2 DS1", "v2single − mppi_filtered log miss −0.29 [−0.39, −0.18]",
     [("x.DS1.v2single-mppi_filtered.log_miss", -0.29, 2)], (-0.39, -0.18), 2, QUICK),
    ("E2 DS1", "v2single − fnpeg −1.56 pp [−3.12, −0.39] (D1)", [("v5.T13.D1", -1.56, 2)], (-3.12, -0.39), 2, QUICK),
    ("E2 AS1", "success 43.75% vs 57.03% (v2single, mppi_filtered)", [("v5.T14.A3.a", 43.75, 2),
                                                                     ("v5.T14.A3.b", 57.03, 2)], None, 0, ""),
    ("E2 AS1", "v2single − mppi_filtered −13.28 pp [−23.44, −2.34] (A3)", [("v5.T14.A3", -13.28, 2)],
     (-23.44, -2.34), 2, QUICK),
    ("E2 AS1", "v2single − mppi_filtered log miss +0.24 [−0.05, +0.52]",
     [("x.AS1.v2single-mppi_filtered.log_miss", 0.24, 2)], (-0.05, 0.52), 2, QUICK),
    ("E2 AS1", "v2single − fnpeg +37.50 pp [+26.56, +47.66] (A1)", [("v5.T14.A1", 37.50, 2)], (26.56, 47.66), 2,
     QUICK),
    ("E2 AS1", "fnpeg 6.25%", [("v5.T14.A1.b", 6.25, 2)], None, 0, ""),
    ("E2 ORB-1 block 1", "v2single 67.1%, mppi_filtered 66.6%", [("v5.T08b.Q3a.pooled.a", 67.1, 1),
                                                                 ("v5.T08.ORB1.mppi_filtered.all.success_5km", 66.6, 1)],
     None, 0, ""),
    ("E2 ORB-1 block 1", "v2single − mppi_filtered +0.5 pp [+0.1, +1.0]",
     [("x.ORB1b1.v2single-mppi_filtered.success_5km", 0.5, 1)], (0.1, 1.0), 1, QUICK),
    ("E2 ORB-1 block 1", "v2single − mppi_filtered log miss −0.19 [−0.24, −0.14]",
     [("x.ORB1b1.v2single-mppi_filtered.log_miss", -0.19, 2)], (-0.24, -0.14), 2, QUICK),
    ("E2 ORB-1 block 1", "fnpeg 97.7%", [("v5.T08b.Q3a.pooled.b", 97.7, 1)], None, 0, ""),
    ("E2 ORB-1 target 0", "334 cases; v2single 1.5%; mppi_filtered 0.0%",
     [("v5.T08b.Q3a.target_0.a", 1.5, 1), ("x.ORB1b1.target0.v2single.n", 334, 0),
      ("x.ORB1b1.target0.mppi_filtered.success_5km_pct", 0.0, 1)], None, 0, ""),
    ("E2 ORB-1 target 0", "median miss ~124 km (v2single; mppi_filtered)",
     [("x.ORB1b1.target0.v2single.median_miss_km", 124, 0),
      ("x.ORB1b1.target0.mppi_filtered.median_miss_km", 124, 0)], None, 0, ""),
    ("E2 ORB-1 target 0", "almost all crossrange (share of the squared miss that is crossrange, median)",
     [("x.ORB1b1.target0.v2single.median_crossrange_share_of_miss2", None, 0),
      ("x.ORB1b1.target0.mppi_filtered.median_crossrange_share_of_miss2", None, 0)], None, 0, ""),
    ("E2 ORB-1 target 0", "predguid 29.6% (on target 0)", [("v5.T08b.Q3b.target_0.b", 29.6, 1)], None, 0, ""),
    ("E2 ORB-1 target 0", "predguid: 51 of 334 within peak g ≤ 4.5",
     [("x.ORB1b1.target0.predguid.n_success_5km_and_peak_g_le_4.5", 51, 0), ("x.ORB1b1.target0.predguid.n", 334, 0),
      ("x.ORB1b1.target0.predguid.n_peak_g_le_4.5", None, 0),
      ("x.ORB1b1.target0.predguid.success_5km_load_pct", None, 0)], None, 0, "load"),
    ("E2 ORB-1 target 0", "fnpeg 93.1%, median peak g 5.23", [("v5.T08b.Q3a.target_0.b", 93.1, 1),
                                                             ("x.ORB1b1.target0.fnpeg.median_peak_g", 5.23, 2)],
     None, 0, ""),
    ("E3 J-r0_nojepa", "r0_nojepa − R0 on A256, 1,280 of 1,280 pairs: log miss +0.1637 [+0.1157, +0.2104]",
     [("v5.T06.J-r0_nojepa.log_miss.all", 0.1637, 4), ("v5.T06.J-r0_nojepa.log_miss.all", 1280, 0, "n")],
     (0.1157, 0.2104), 4, ""),
    ("E3 J-r0_nojepa", "90% CI [+0.1243, +0.2022]", [("v5.T06.J-r0_nojepa.log_miss.all.ci90", 0.1637, 4)],
     (0.1243, 0.2022), 4, ""),
    ("E3 J-r0_nojepa", "p_boot 0.0001", [("v5.T06.J-r0_nojepa.log_miss.all", None, 0)], None, 0, "p"),
    ("E3 J-r0_nojepa", "holds on 5 of 5 seeds; per seed +0.1853, +0.1414, +0.1447, +0.1647, +0.1825",
     [("v5.T06.J-r0_nojepa.log_miss.all", None, 0)], None, 0, "seeds"),
    ("E3 J-r0_nojepa", "clustered CI [+0.1104, +0.2153]", [("v5.T06.J-r0_nojepa.log_miss.all.clustered", 0.1637, 4)],
     (0.1104, 0.2153), 4, ""),
    ("E3 J-r0_nojepa", "success@5km +0.16 pp [−0.23, +0.78]", [("v5.T06.J-r0_nojepa.success5.all", 0.16, 2)],
     (-0.23, 0.78), 2, ""),
    ("E3 J-r0_nojepa", "per atmosphere: nominal +0.174, mismatch +0.168, mismatch_high +0.153 (CI includes 0), "
     "out_of_range +0.160", [("v5.T06.J-r0_nojepa.log_miss.nominal", 0.174, 3),
                             ("v5.T06.J-r0_nojepa.log_miss.mismatch", 0.168, 3),
                             ("v5.T06.J-r0_nojepa.log_miss.mismatch_high", 0.153, 3),
                             ("v5.T06.J-r0_nojepa.log_miss.out_of_range", 0.160, 3)], None, 0, "mh_ci"),
    ("E3 J-r0_nojepa", "J-each passes, J-equiv fails (margin ±0.15): the JEPA objective is needed",
     [("v5.J-r0_nojepa", None, 0), ("v5.J-equiv", None, 0), ("v5.T15.jepa_needed", None, 0)], None, 0, "verdicts"),
    ("E3 J-r0_nojepa", "misses 15% smaller with JEPA (e^−0.164 ≈ 0.85), 18% larger without; \"18% smaller\" was "
     "wrong", [("v5.T06.J-r0_nojepa.log_miss.all", None, 0)], None, 0, "ratio"),
    ("v4 open loop", "R0: 0.12 / 0.64 / 2.89 / 4.03 / 6.41 km at 50/100/200/300/400 s",
     [(f"v4.T10.R0.ttg{t}", v, 2) for t, v in zip((50, 100, 200, 300, 400), (0.12, 0.64, 2.89, 4.03, 6.41))],
     None, 0, ""),
    ("v4 open loop", "v1: 0.28 / 1.63 / 12.91 / 37.01 / 69.86 km",
     [(f"v4.T10.v1.ttg{t}", v, 2) for t, v in zip((50, 100, 200, 300, 400), (0.28, 1.63, 12.91, 37.01, 69.86))],
     None, 0, ""),
    ("v4 open loop", "criterion M: Spearman ρ +0.77 [+0.65, +0.89] over 15 models at 300 s", [("v4.M", 0.77, 2)],
     (0.65, 0.89), 2, ""),
    ("Training r0_nojepa", "seed 0 took ~7.05 h on an L4", [("v5.train.r0_nojepa.seed0.active_h", 7.05, 2)], None, 0,
     "hours"),
    ("Training r0_nojepa", "final validation loss ~0.08 (seed 0)", [("v5.train.r0_nojepa.seed0.last_val", 0.08, 2)],
     None, 0, "val"),
    ("Training r0_nojepa", "final validation loss ~0.058 (seed 4)", [("v5.train.r0_nojepa.seed4.last_val", 0.058, 3)],
     None, 0, "val4"),
    ("Training r0_nojepa", "the pilots chose ×3", [("v5.train.r0_nojepa.lr_chosen", 3, 0)], None, 0, ""),
    ("Training r0_nojepa", "pilot-end validation ×1 0.2451, ×0.3 0.4409, ×3 0.1831",
     [("v5.train.r0_nojepa.pilot.x1.last_val", 0.2451, 4), ("v5.train.r0_nojepa.pilot.x0.3.last_val", 0.4409, 4),
      ("v5.train.r0_nojepa.pilot.x3.last_val", 0.1831, 4)], None, 0, ""),
    ("Training r0_nojepa", "the selection line logged 0.205 / 0.398 / 0.148",
     [("v5.train.r0_nojepa.pilot.x1.val", 0.205, 3), ("v5.train.r0_nojepa.pilot.x0.3.val", 0.398, 3),
      ("v5.train.r0_nojepa.pilot.x3.val", 0.148, 3)], None, 0, "pilots"),
]
EXPLAIN = {
    "load": "the quoted 51 is the count of target-0 flights with success@5km and peak g ≤ 4.5 (shown first); the "
            "study's own load-feasible success, success_5km_load (shown last), uses peak g ≤ 4.6 (benchmark_v5."
            "LOAD_OK_G: the 4.5 g limit plus a 0.1 g margin), so it counts more flights",
    "hours": "active training time from the log's step lines (first 500 steps at the logged ms/step, then the gaps "
             "between step lines, one 18.6-min break at the step-34500 resume left out); model.json's train_s "
             "(1718 s) covers only the last session's segment, and the span from first to last step line is 7.32 h",
    "val": "the chat's number is the training loop's last printed val= (step 36000); the study's own record for the "
           "seed, model.json val_open_loop_T96, is a different measure",
    "val4": "the last printed val= for seed 4 (step 36000) is not ~0.058: 0.058 appears only mid-training (steps "
            "30500-34500); the study's record, model.json val_open_loop_T96, is a third value",
    "pilots": "these are the selection values in 02_models/r0_nojepa/lr_choice.json (criterion: validation "
              "open-loop state loss at T=96, each pilot's model.json); the pilot-end val= lines (0.2451 / 0.4409 / "
              "0.1831) are the training loop's own printout, a different measure. Both are in the log.",
}


def _cmp(v, q, d) -> bool:
    """True when the quoted q is a rounding of v to d decimals (at an exact half either way: the tables store five
    decimals, so 0.21535 may be 0.2153 or 0.2154)."""
    x = NUM.num(v)
    return bool(np.isfinite(x) and abs(x - float(q)) <= 0.5 * 10 ** (-d) + 1e-9)


ARTEMIS = ("b88b17e", "StochasticEntrySim/jepa/flight_reconstruction/check_results.json", "claude/great-pascal-3a6496")
ARTEMIS_QUOTE = ("reproduces Orion's second entry to within 6 km of downrange at drogue deploy and its peak loads to "
                 "within 12%")


def artemis_row() -> dict:
    """The Artemis I flight-reconstruction check is a git result, not a Drive number: its quote against the check's own
    results file, read at the commit that wrote it."""
    c, path, br = ARTEMIS
    base = {"group": "Artemis I check", "quoted": ARTEMIS_QUOTE, "status": "ad hoc, not in ledger"}
    d = IO.git_json(c, path)
    try:
        seg, full, fp = d["runs"]["segment/relative/ours"], d["runs"]["env/relative/ours"], d["flight"]["peak_g"]
        e1, e2, dr = float(full["peak_g_1_err"]), float(seg["peak_g_2_err"]), float(seg["downrange_err_km"])
    except (TypeError, KeyError, ValueError):
        return {**base, "ledger": f"git {c}:{path} not readable", "verdict": "not in ledger", "note": ""}
    ok = abs(dr) <= 6.5 and max(abs(e1 / fp[0]), abs(e2 / fp[1])) <= 0.125
    led = (f"git {c}:{path} (branch {br}; not on Drive). Second entry, flown from the flight's state at 551.4 s: "
           f"downrange error at drogue {dr:+.1f} km, crossrange {seg['crossrange_end_km']:+.1f} km "
           f"({seg['miss_vs_flight_drogue_km']:.1f} km from the flight's drogue point), drogue time "
           f"{seg['t_end_err']:+.1f} s, peak g {seg['peak_g_2']} vs the flight's {fp[1]} ({100 * e2 / fp[1]:+.1f}%). "
           f"First pulse: peak g {full['peak_g_1']} vs {fp[0]} ({100 * e1 / fp[0]:+.1f}%). Full replay from entry "
           f"interface: {full.get('note') or full.get('outcome')}")
    note = (f"every figure in the quote holds, but it leaves out three things: the 6 km is the downrange component "
            f"only (the simulated drogue point is {seg['miss_vs_flight_drogue_km']:.0f} km from the flight's, almost "
            "all crossrange); both peak loads are under-predicted; and with the study's L/D the full replay from entry "
            "interface skips out of the atmosphere") if ok else "the check's results do not support the quote"
    return {**base, "ledger": led, "verdict": "explained" if ok else "mismatch", "note": note}


def reconciliation(numbers: pd.DataFrame, snap: IO.Snapshot) -> Tuple[str, pd.DataFrame]:
    by = numbers.set_index("id")
    R = []
    for grp, text, items, ci, cid, why in CHAT:
        found, vals, ok_pt, ok_ci, st_set = [], [], True, True, set()
        for it in items:
            rid, q, d = it[:3]
            col = it[3] if len(it) > 3 else "value"
            if rid not in by.index:
                found.append(f"`{rid}`: not in the ledger")
                ok_pt = False
                continue
            r = by.loc[rid]
            st_set.add(str(r["status"]))
            disp = (f"{r['display']} {r['display_ci']}".strip() if str(r["display_ci"]) != "nan" else str(r["display"]))
            found.append(f"`{rid}` = {disp} ({r['status']})" if col == "value" else f"`{rid}` {col} = {r[col]:g}")
            if q is not None and not _cmp(r[col], q, d):
                ok_pt = False
            if ci is not None and col == "value":
                if not (_cmp(r["ci_lo"], ci[0], cid) and _cmp(r["ci_hi"], ci[1], cid)):
                    ok_ci = False
        extra = ""
        r0 = by.loc[items[0][0]] if items[0][0] in by.index else None
        if why == "p" and r0 is not None:
            ok_pt = _cmp(r0["p"], 0.0001, 4)
            extra = f"p_boot = {r0['p']:g}"
        elif why == "seeds" and r0 is not None:
            ok_pt = "holds in 5/5 seeds" in str(r0["note"]) and "[0.1853, 0.1414, 0.1447, 0.1647, 0.1825]" in str(
                r0["note"])
            extra = str(r0["note"])
        elif why == "mh_ci":
            mh = by.loc["v5.T06.J-r0_nojepa.log_miss.mismatch_high"] if "v5.T06.J-r0_nojepa.log_miss.mismatch_high" \
                in by.index else None
            if mh is not None and not (NUM.num(mh["ci_lo"]) < 0 < NUM.num(mh["ci_hi"])):
                ok_pt = False
            extra = f"mismatch_high CI {mh['display_ci'] if mh is not None else '?'}"
        elif why == "verdicts":
            v = [str(by.loc[it[0]]["verdict"]) if it[0] in by.index else "?" for it in items]
            ok_pt = v == ["met", "not met", "met"]
            extra = f"J-r0_nojepa {v[0]}, J-equiv {v[1]}, outcome jepa_needed {v[2]} (margin ±0.15: T05's question)"
        elif why == "ratio" and r0 is not None:
            x = NUM.num(r0["value"])
            ok_pt = round(math.exp(-x), 2) == 0.85 and round(math.exp(x), 2) == 1.18
            extra = (f"exp(−{x:.4f}) = {math.exp(-x):.3f} (15% smaller with JEPA), exp(+{x:.4f}) = {math.exp(x):.3f} "
                     "(18% larger without); \"18% smaller\" is wrong")
        elif items[0][1] is None and why == "" and r0 is not None:   # descriptive (crossrange share): report only
            extra = "a description with no figure: the ledger's medians are shown"
        if any("not in the ledger" in f for f in found):
            verdict = "not in ledger"
        elif ok_pt and ok_ci:
            verdict = "match"
        elif ok_pt and not ok_ci and why:
            verdict = "explained"
        elif why in EXPLAIN and why in ("hours", "val", "pilots") and ok_pt:
            verdict = "match"
        elif why == "val4":
            verdict = "mismatch"
        else:
            verdict = "mismatch"
        note = EXPLAIN.get(why, "") if why in EXPLAIN else (why if (not ok_ci and why) else "")
        # significance consequences of a different CI
        if verdict == "explained" and ci is not None and r0 is not None:
            w_q, w_l = ci[1] - ci[0], NUM.num(r0["ci_hi"]) - NUM.num(r0["ci_lo"])
            if np.isfinite(w_l):
                note += (f"; here the study's interval is {'wider' if w_l > w_q else 'narrower'} ({w_l:.{cid}f} wide, "
                         f"the chat's {w_q:.{cid}f})")
            q_excl = ci[0] > 0 or ci[1] < 0
            l_excl = NUM.num(r0["ci_lo"]) > 0 or NUM.num(r0["ci_hi"]) < 0
            if q_excl != l_excl:
                note += (". **The conclusion changes:** the chat's interval " + ("excludes" if q_excl else "includes")
                         + " 0, the study's " + ("excludes" if l_excl else "includes") + " 0")
        R.append({"group": grp, "quoted": text, "ledger": "; ".join(found) + (f"; {extra}" if extra else ""),
                  "verdict": verdict, "status": "/".join(sorted(st_set)), "note": note})
    R.append(artemis_row())                                  # a git result, not a Drive number
    df = pd.DataFrame(R)
    order = {"mismatch": 0, "not in ledger": 1, "explained": 2, "match": 3}
    df = df.iloc[sorted(range(len(df)), key=lambda i: (order.get(df.verdict.iloc[i], 9), i))].reset_index(drop=True)
    c = df.verdict.value_counts().to_dict()
    L = ["# Reconciliation of numbers quoted in chat", "",
         f"Generated by `python -m paper.refresh` at {snap.local} ({snap.utc}). Each number quoted to the user before "
         "the ledger existed, against the ledger (`paper/ledger/numbers.csv`). They are not ground truth. Rows are "
         "regenerated on every refresh, so a provisional number that moves shows here.", "",
         "Verdicts: **match** (the ledger's value rounds to the quoted figure, and so does its interval when one was "
         "quoted); **explained** (the point estimate matches, the interval differs for the stated reason); "
         "**mismatch**; **not in ledger** (no Drive number to compare).", "",
         "Summary: " + ", ".join(f"{k} {c[k]}" for k in ("mismatch", "not in ledger", "explained", "match") if k in c)
         + ".", ""]
    L += md_table(df.to_dict("records"), ["verdict", "group", "quoted", "ledger", "status", "note"],
                  ["verdict", "group", "quoted in chat", "ledger (ID = value [CI] (status))", "status", "why"])
    return "\n".join(L) + "\n", df


# ============================================================================
# CHANGES.md
# ============================================================================
def git_csv_head(rel: str) -> Optional[pd.DataFrame]:
    r = subprocess.run(["git", "-C", str(IO.REPO), "show", f"HEAD:{rel}"], capture_output=True)
    if r.returncode != 0:
        return None
    try:
        return pd.read_csv(io.BytesIO(r.stdout), low_memory=False)
    except Exception:
        return None


CRIT = re.compile(r"^(v3|v4|v5|rl5|legacy|v2)\.[A-Za-z][\w-]*$")


def _shown(r) -> str:
    ci = str(r["display_ci"]) if str(r["display_ci"]) not in ("", "nan") else ""
    return f"{r['display']} {ci}".strip()


def changes(new: pd.DataFrame, old: Optional[pd.DataFrame], old_entries: Optional[pd.DataFrame],
            inv_changes: Optional[pd.DataFrame], snap: IO.Snapshot, drive_newest_utc: str, path: Path) -> dict:
    """Prepend this refresh's section to CHANGES.md: against the previous snapshot's registry (`old`, the
    numbers.csv this refresh replaces), values whose display changed, status transitions, verdicts that flipped,
    numbers added and removed, and the inventory's changes (flights and artifacts). With no previous registry
    (the first snapshot), verdicts are compared with the previous ledger's entries."""
    sec = [f"## {snap.local} ({snap.utc})", "",
           f"Newest Drive file read: {drive_newest_utc} UTC. Registry: {len(new):,} numbers ("
           + ", ".join(f"{k} {v:,}" for k, v in new.status.value_counts().items()) + ").", ""]
    stats: dict = {}
    if old is None or not len(old):
        sec += ["First snapshot of the numbers registry: no earlier registry to compare values with. Criteria "
                "verdicts against the previous ledger's entries (`paper/ledger/entries.csv` as last committed: the "
                "2026-11-18 numbers, re-run unchanged on 2026-11-26):", ""]
        flips = []
        if old_entries is not None and len(old_entries):
            by = new.set_index("id")
            for r in old_entries.to_dict("records"):
                pre = "legacy" if r["study"] == "legacy RL" else r["study"]
                nid = f"{pre}.{r['id']}"
                # the registry's verdict is T05's status for v3-v5 criteria and the entry's own verdict for the
                # v1/v2/legacy entries; either vocabulary of the old entry counts as unchanged
                if nid in by.index and str(by.at[nid, "verdict"]) not in (str(r["status"]), str(r["verdict"])):
                    flips.append({"id": nid, "old": r["status"], "new": f"{by.at[nid, 'verdict']} "
                                  f"({by.at[nid, 'status']})", "value": _shown(by.loc[nid])})
        sec += md_table(flips, ["id", "old", "new", "value"], ["criterion", "previous ledger", "now (status)",
                                                                "value now"]) if flips else ["(none)"]
        stats = {"first": True, "verdict_flips": len(flips)}
    else:
        o, n = old.drop_duplicates("id").set_index("id"), new.set_index("id")
        both = o.index.intersection(n.index)
        ch = [i for i in both if _shown(o.loc[i]) != _shown(n.loc[i])]
        stt = [i for i in both if str(o.at[i, "status"]) != str(n.at[i, "status"])]
        flips = [i for i in both if CRIT.match(i) and str(o.at[i, "verdict"]) != str(n.at[i, "verdict"])]
        added, removed = sorted(set(n.index) - set(o.index)), sorted(set(o.index) - set(n.index))
        stats = {"changed": len(ch), "status": len(stt), "flips": len(flips), "added": len(added),
                 "removed": len(removed)}
        # every difference, one row per number: the full list behind this section's counts and samples
        chs, sts = set(ch), set(stt)
        prev = str(old.read_utc.dropna().astype(str).max()) if "read_utc" in old else ""

        def drow(i: str, kind: str) -> dict:
            a = o.loc[i] if i in o.index else None
            b = n.loc[i] if i in n.index else None
            g = lambda r, c: "" if r is None or str(r[c]) == "nan" else str(r[c])
            return {"id": i, "change": kind, "label": g(b if b is not None else a, "label"),
                    "study": g(b if b is not None else a, "study"), "old": "" if a is None else _shown(a),
                    "new": "" if b is None else _shown(b), "old_status": g(a, "status"), "new_status": g(b, "status"),
                    "old_verdict": g(a, "verdict"), "new_verdict": g(b, "verdict"), "new_source": g(b, "source_file"),
                    "previous_read_utc": prev, "snapshot_utc": snap.utc}
        full = ([drow(i, "value and status" if i in sts else "value") for i in sorted(chs)]
                + [drow(i, "status") for i in sorted(sts - chs)]
                + [drow(i, "added") for i in added] + [drow(i, "removed") for i in removed])
        full_csv = path.parent / "ledger" / "changes_vs_previous.csv"
        pd.DataFrame(full, columns=["id", "change", "label", "study", "old", "new", "old_status", "new_status",
                                    "old_verdict", "new_verdict", "new_source", "previous_read_utc",
                                    "snapshot_utc"]).to_csv(full_csv, index=False)
        stats["full_csv"] = str(full_csv)
        sec += [f"Since the previous snapshot: {len(ch):,} values changed, {len(stt):,} status transitions, "
                f"{len(flips)} verdicts flipped, {len(added):,} numbers added, {len(removed):,} removed. Every one, "
                f"with old and new value, status and verdict: `paper/ledger/changes_vs_previous.csv` "
                f"({len(full):,} rows).", ""]
        if flips:
            sec += ["### Verdicts that flipped", ""] + md_table(
                [{"id": i, "old": o.at[i, "verdict"], "new": n.at[i, "verdict"], "status": n.at[i, "status"],
                  "value": _shown(n.loc[i])} for i in flips], ["id", "old", "new", "status", "value"]) + [""]
        if stt:
            t = Counter(f"{o.at[i, 'status']} → {n.at[i, 'status']}" for i in stt)
            sec += ["### Status transitions", "", "; ".join(f"{k}: {v:,}" for k, v in t.most_common()), ""]
            crit = [i for i in stt if CRIT.match(i)]
            if crit:
                sec += md_table([{"id": i, "old": o.at[i, "status"], "new": n.at[i, "status"]} for i in crit],
                                ["id", "old", "new"]) + [""]
        if ch:
            show = sorted(ch, key=lambda i: (not CRIT.match(i), i))[:150]
            sec += [f"### Values that changed ({len(ch):,}; the first {len(show)}, criteria first)", ""]
            sec += md_table([{"id": i, "old": _shown(o.loc[i]), "new": _shown(n.loc[i]), "status": n.at[i, "status"]}
                             for i in show], ["id", "old", "new", "status"]) + [""]
        for what, ids in (("added", added), ("removed", removed)):
            if ids:
                fam = Counter(".".join(i.split(".")[:2]) for i in ids)
                sec += [f"### Numbers {what}", "", "; ".join(f"`{k}*` {v:,}" for k, v in fam.most_common(40)), ""]
    if inv_changes is not None and len(inv_changes):
        cols = [c for c in ("study", "stage", "suite", "arm", "load", "field", "before", "after")
                if c in inv_changes.columns]
        ps = inv_changes.get("previous_snapshot_utc", pd.Series(dtype=object)).dropna()
        prev = str(ps.iloc[0]) if len(ps) else "the previous ledger run"
        sec += ["", f"### Flights and artifacts since {prev} (inventory, {len(inv_changes)} changes; the first 80)", ""]
        sec += md_table(inv_changes[cols].head(80).to_dict("records"), cols)
    sec.append("")
    prev_txt = path.read_text(encoding="utf-8") if path.exists() else ""
    head = "# Changes between ledger snapshots\n\nNewest first. Written by `python -m paper.refresh` on every refresh.\n\n"
    body = prev_txt[len(head):] if prev_txt.startswith(head) else prev_txt
    path.write_text(head + "\n".join(sec) + "\n" + body, encoding="utf-8")
    return stats


# ============================================================================
# numbers.tex
# ============================================================================
TEX_ESC = {"\\": r"\textbackslash{}", "_": r"\_", "%": r"\%", "&": r"\&", "#": r"\#", "$": r"\$", "{": r"\{",
           "}": r"\}", "~": r"\textasciitilde{}", "^": r"\textasciicircum{}"}


def tex_text(s: str) -> str:
    s = str(s).replace("−", "-").replace("×", "x").replace("≤", "<=").replace("≥", ">=")
    s = "".join(TEX_ESC.get(ch, ch) for ch in s)
    return s.encode("ascii", "replace").decode("ascii")


def numbers_tex(numbers: pd.DataFrame, snap: IO.Snapshot, path: Path) -> int:
    d = numbers[numbers.tex.astype(str) == "True"]
    c = d.status.value_counts().to_dict()
    L = ["% paper/numbers.tex -- generated by `python -m paper.refresh` (paper/ledger_docs.py); do not edit by hand.",
         f"% SpaceJEPA ledger snapshot {snap.local} ({snap.utc}): {len(d)} numbers ("
         + ", ".join(f"{k} {c[k]}" for k in ("final", "official", "provisional", "pending") if k in c) + ").",
         "% Use: \\input{numbers} in the preamble; \\ledger{v5.G5} is the value, \\ledgerci{v5.G5} its interval,",
         "% \\ledgerstatus{v5.G5} its status. An unknown ID prints [?? id]; a pending number prints [pending].",
         "% Provisional numbers may still change (paper/SOURCE_OF_TRUTH.md). Units are not included; each line's",
         "% comment gives status | unit | interval method | source.",
         "\\makeatletter",
         "\\providecommand\\ledger@def[4]{\\@namedef{ledger@v@#1}{#2}\\@namedef{ledger@ci@#1}{#3}"
         "\\@namedef{ledger@st@#1}{#4}}",
         "\\providecommand\\ledger@get[2]{\\@ifundefined{ledger@#1@#2}{\\textbf{[??~\\detokenize{#2}]}}"
         "{\\@nameuse{ledger@#1@#2}}}",
         "\\providecommand\\ledger[1]{\\ledger@get{v}{#1}}",
         "\\providecommand\\ledgerci[1]{\\ledger@get{ci}{#1}}",
         "\\providecommand\\ledgerstatus[1]{\\ledger@get{st}{#1}}"]
    for r in d.to_dict("records"):
        st = str(r["status"])
        if st == "pending":
            v, ci = "\\textbf{[pending]}", ""
        elif str(r["unit"]) == NUM.TEXT:
            v, ci = f"\\textrm{{{tex_text(r['display'])}}}", ""
        else:
            v = f"\\ensuremath{{{r['display']}}}" if str(r["display"]) not in ("", "nan") else "\\textbf{[empty]}"
            ci = f"\\ensuremath{{{r['display_ci']}}}" if str(r["display_ci"]) not in ("", "nan") else ""
        src = str(r["source_file"]).replace("%", "pct")
        unit = "" if str(r["unit"]) == "nan" else str(r["unit"])
        meth = "" if str(r["ci_method"]) == "nan" else str(r["ci_method"])
        L.append(f"\\ledger@def{{{r['id']}}}{{{v}}}{{{ci}}}{{{st}}} % {st} | {unit} | {meth} | {src}")
    L += ["\\makeatother", ""]
    path.write_text("\n".join(L), encoding="utf-8")
    return len(d)
