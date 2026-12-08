"""
paper/ledger_v6.py

v6 in the ledger: ReEntryJEPA v6, "objective or recipe" (jepa/plan_v6.md on origin/space-jepa6, approved
2026-11-28, C2 off). Every part is exploratory: v6 was added after v5's preregistration.

  Part A   r0_staged: r0_nojepa's frozen stage-1 world model with a fresh prober trained by R0's stage-2 recipe. Does
           R0's A256 precision edge, and its AS1 brittleness, come from the stage-1 objective (with its stage-1
           training) or from the two-stage recipe? Ledger namespace v5x.staged.* (plan section 4).
  Part B   the g-limit sweep at 3.5 and 8 g: does the edge depend on the load limit? v6.gsweep.* (plan section 4b)
  Part C1  heating recomputed under each flight's true air from its telemetry. v6.heat.* (plan section 4c names no
           namespace)
  Part D   the horizon sweep: a hybrid rollout, learned for L steps, then mppi_filtered's physics tail. Is the edge a
           short-lookahead one? v6.horizon.* (plan section 4d)
  Also     phase 1's gates G1-G5 (v6.gate.*), the power check (v6.power.*), the open-loop footprint
           (v6.openloop.*), r0_staged's training records (v5x.staged.train.*) and v6's flights on Drive (v6.flights.*)

What Drive holds (ReEntryAI_jepa_v6, read only): 00_study (config, status, logs, phases), 01_checks (G1-G5),
02_models/r0_staged, 03_open_loop (footprint and lead files) and 04_flights (v6's own flights). v6 also reads v5's stored
flights and models and v4's R0 checkpoints. 05_analysis is empty: v6's analysis has not written its tables to Drive.

Status (the registry's rules, paper/ledger_numbers.py):
  official     a study record on Drive, read as written: the gates (01_checks/G*.json), r0_staged's model.json, the
               flight counts of the listing
  provisional  the study's own analysis notebook (ReEntryAI_JEPA_v6_analysis_local.ipynb), unchanged, at the commit
               meta.json names, run on the flights on Drive because no official analysis has seen them
  pending      the flights a number needs are not on Drive (phase 7's r0_staged at L = 48)

The provisional layer, paper/ledger/provisional/v6/, is written by stage() once per run of v6's analysis notebook: its
tables and summary, the executed notebook with its outputs, and meta.json. A refresh reads the layer and does not re-run
the notebook (about 40 minutes on Drive). When Drive holds v6 flights the layer did not read, every v6 row says so.

    python -m paper.ledger_v6 stage <the notebook's output folder> <the executed notebook> [--compare <folder>]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import shutil
import sys
from pathlib import Path
from typing import Callable, Dict, Iterable, List, Optional, Tuple

import numpy as np
import pandas as pd

PAPER = Path(__file__).resolve().parent
SIM_DIR = PAPER.parent
if str(SIM_DIR) not in sys.path:
    sys.path.insert(0, str(SIM_DIR))

from paper import ledger_io as IO  # noqa: E402

PROV6 = PAPER / "ledger" / "provisional" / "v6"
FOLDER = "ReEntryAI_jepa_v6"
BRANCH = "origin/space-jepa6"
ANALYSIS_NB = "StochasticEntrySim/ReEntryAI_JEPA_v6_analysis_local.ipynb"
GPU_NB = "StochasticEntrySim/ReEntryAI_JEPA_v6_objective_or_recipe.ipynb"
EXECUTED = "ReEntryAI_JEPA_v6_analysis_local.executed.ipynb"
RES, TEL = "04_flights/results/", "04_flights/telemetry/"
KEEP_OUT = ("records.csv", "heating_true_air_v6.csv")    # per-flight caches: hashed in meta.json, not copied
GATES = ("G1", "G2", "G3", "G4", "G5")
PART_CELL = {"setup": 5, "flights": 7, "power": 9, "A": 11, "B": 13, "C1": 15, "D": 17, "mech": 19, "summary": 21}
TABLE_CELL = {"power_check": 9, "inventory": 7, "partA_comparisons": 11, "partA_decision": 11, "partA_stage1": 11,
              "partB_delta": 13, "partB_interaction": 13, "partB_constraints": 13, "partB_decision": 13,
              "partC1_heating": 15, "partD_delta": 17, "partD_kappa": 17, "partD_gain_over_filtered": 17,
              "partD_blind_planning": 17, "partD_decision": 17, "partD_mechanism": 19,
              "partD_mechanism_spearman": 19, "open_loop_footprint_ttg": 19}
NAN = float("nan")


def log(msg: str) -> None:
    print(msg, flush=True)


# ============================================================================
# Small helpers
# ============================================================================
def num(x) -> float:
    try:
        v = float(x)
    except (TypeError, ValueError):
        return NAN
    return v if math.isfinite(v) else NAN


def fin(x) -> bool:
    return math.isfinite(num(x))


def sgn(x, d: int = 3) -> str:
    v = num(x)
    if not math.isfinite(v):
        return "n/a"
    s = f"{v:+.{d}f}"
    return ("+" + s[1:]) if float(s) == 0 else s


def ci_txt(r, d: int = 3, lo: str = "ci_lo", hi: str = "ci_hi", key: str = "diff") -> str:
    return f"{sgn(r.get(key), d)} [{sgn(r.get(lo), d)}, {sgn(r.get(hi), d)}]"


def utc(t) -> str:
    v = num(t)
    return pd.Timestamp(v, unit="s", tz="UTC").strftime("%Y-%m-%d %H:%M:%S") if math.isfinite(v) else ""


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def slug(s) -> str:
    s = str(s).replace("−", "-").replace("Δ", "delta").replace("κ", "kappa").replace("ρ", "rho")
    return re.sub(r"[^A-Za-z0-9_.@+-]+", "_", s).strip("_")


def g_key(g) -> str:
    """3.5 -> '3.5g', 8.0 -> '8g'."""
    v = num(g)
    return f"{v:g}g" if math.isfinite(v) else str(g)


def read_table(name: str, prov: Optional[Path] = None) -> pd.DataFrame:
    p = (prov or PROV6) / f"{name}.csv"
    try:
        return pd.read_csv(p, keep_default_na=False, na_values=[""])
    except (FileNotFoundError, pd.errors.EmptyDataError, OSError):
        return pd.DataFrame()


def meta(prov: Optional[Path] = None) -> dict:
    try:
        return json.loads(((prov or PROV6) / "meta.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def cell_ref(table: str, m: Optional[dict] = None) -> str:
    """The analysis notebook's cell that writes a table (1-based, as Jupyter and the explainer count)."""
    m = m or meta()
    c = TABLE_CELL.get(table)
    nb = f"{ANALYSIS_NB.rsplit('/', 1)[1]}@{str(m.get('analysis_commit', ''))[:7]}"
    return f"{nb} cell {c}" if c else nb


# ============================================================================
# The flights on Drive (the listing; nothing opened)
# ============================================================================
def present_flights(scan: Optional[pd.DataFrame]) -> pd.DataFrame:
    """v6's own flights, per (suite, arm, load): result and telemetry files, seeds, newest file. MPPI flights are
    04_flights/{results,telemetry}/<suite>/<arm>[@L<L>]/<load>/seed<k>/mppi0/<condition>; FNPEG flights are
    04_flights/{results,telemetry}/<suite>/fnpeg@<g>/<condition> (deterministic, no seed; load 'own')."""
    cols = ["suite", "arm", "load", "results", "telemetry", "seeds", "newest"]
    if scan is None or not len(scan):
        return pd.DataFrame(columns=cols)
    s = scan[scan.rel.str.startswith((RES, TEL))]
    rows = []
    for rel, mt in zip(s.rel, s.mtime):
        p = rel.split("/")
        if len(p) == 8:
            rows.append((p[1], p[2], p[3], p[4], p[5], mt))
        elif len(p) == 5:
            rows.append((p[1], p[2], p[3], "own", "", mt))
    if not rows:
        return pd.DataFrame(columns=cols)
    d = pd.DataFrame(rows, columns=["kind", "suite", "arm", "load", "seed", "mtime"])
    d["is_res"], d["is_tel"] = (d.kind == "results").astype(int), (d.kind == "telemetry").astype(int)
    d["seed"] = d.seed.where(d.seed != "", None)
    out = (d.groupby(["suite", "arm", "load"])
           .agg(results=("is_res", "sum"), telemetry=("is_tel", "sum"), seeds=("seed", "nunique"),
                newest=("mtime", "max")).reset_index())
    return out[cols]


def inventory(scan: Optional[pd.DataFrame], mfile: Callable[[str, str], Path]) -> pd.DataFrame:
    """Expected flights from 00_study/status.json (the GPU notebook's own job list: phase, suite, arm, load, total; its
    'done' counts are as of the session's start) against the files on Drive now."""
    st = IO.read_json(mfile("v6", "00_study/status.json")) or {}
    exp = pd.DataFrame(st.get("arms", []))
    pres = present_flights(scan)
    if not len(exp):
        out = pres.assign(phase="", expected=np.nan, status_json_done=np.nan)
    else:
        exp = exp.rename(columns={"total": "expected", "done": "status_json_done"})[
            ["phase", "suite", "arm", "load", "type", "expected", "status_json_done"]]
        out = exp.merge(pres, on=["suite", "arm", "load"], how="outer")
    for c in ("results", "telemetry", "seeds"):
        out[c] = out[c].fillna(0).astype(int)
    out["status"] = np.where(out.results == 0, "missing",
                             np.where((out.results >= out.expected) & (out.telemetry >= out.expected), "complete",
                                      "partial"))
    out.loc[out.expected.isna(), "status"] = "extra"
    out["newest_utc"] = out.newest.map(utc)
    out.attrs["status_json"] = {k: st.get(k) for k in ("time", "runtime", "flights_done", "flights_total",
                                                       "phases_left")}
    out.attrs["phases"] = st.get("phases", [])
    return out.sort_values(["phase", "suite", "arm", "load"], kind="stable").reset_index(drop=True)


def gates(mfile: Callable[[str, str], Path], scan: Optional[pd.DataFrame]) -> List[dict]:
    rels = set(scan.rel) if scan is not None and len(scan) else set()
    out = []
    for g in GATES:
        d = IO.read_json(mfile("v6", f"01_checks/{g}.json")) or {}
        out.append({"gate": g, "pass": d.get("pass"), "time": d.get("time", ""),
                    "git_commit": str(d.get("git_commit", ""))[:10], "n": d.get("n"),
                    "done_file": f"01_checks/{g}.done" in rels, "doc": d})
    return out


def stops(scan: Optional[pd.DataFrame], mfile: Callable[[str, str], Path]) -> List[dict]:
    """Sessions a stop rule ended: the [stop] lines of 00_study/logs/failures.log (UTC, when it fired), with the
    STOPPED file each was archived as (00_study/stopped_history, named by the time it was archived)."""
    if scan is None or not len(scan):
        return []
    try:
        lines = mfile("v6", "00_study/logs/failures.log").read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        lines = []
    fired = [(m[1], m[2]) for m in (re.match(r"^(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d) \[stop\] (\S+): ", ln)
                                   for ln in lines) if m]
    out = []
    for rel in sorted(scan.rel[scan.rel.str.startswith("00_study/stopped_history/")]):
        d = IO.read_json(mfile("v6", rel)) or {}
        t = rel.rsplit("STOPPED_", 1)[-1][:15]
        t = f"{t[:4]}-{t[4:6]}-{t[6:8]} {t[9:11]}:{t[11:13]}:{t[13:15]}" if re.match(r"\d{8}_\d{6}$", t) else t
        when = next((f for f, trig in fired if trig == d.get("trigger")), "")
        out.append({"file": rel, "trigger": d.get("trigger", ""), "time": when or t, "archived": t,
                    "fired_utc": when})
    return out


def currency(scan: Optional[pd.DataFrame], m: dict) -> dict:
    """Does the provisional layer still describe Drive? It read m['v6_results'] v6 flight results; Drive has n now."""
    n = int(scan.rel.str.startswith(RES).sum()) if scan is not None and len(scan) else 0
    newest = float(scan[scan.rel.str.startswith(RES)].mtime.max()) if n else NAN
    read = m.get("v6_results")
    cur = bool(m) and read is not None and int(read) == n and (
        not fin(m.get("v6_results_newest")) or not math.isfinite(newest) or newest <= float(m["v6_results_newest"]) + 1)
    return {"current": cur, "drive_results": n, "drive_newest_utc": utc(newest), "read_results": read,
            "read_newest_utc": utc(m.get("v6_results_newest")),
            "note": "" if cur or not m else
            f"Drive now has {n} v6 flight results (newest {utc(newest)} UTC); the provisional layer read {read}"}


# ============================================================================
# The provisional layer
# ============================================================================
def stage(src: Path, executed: Path, compare: Optional[Path] = None, drive: Optional[Path] = None,
          extra: Optional[dict] = None) -> dict:
    """Copy one run of v6's analysis notebook into paper/ledger/provisional/v6 (replacing the previous one) with
    meta.json. src: the notebook's output folder (JEPA_V6_ANALYSIS_OUT); executed: the executed notebook."""
    src, executed = Path(src), Path(executed)
    PROV6.mkdir(parents=True, exist_ok=True)
    for p in PROV6.iterdir():
        if p.is_file():
            p.unlink()
    copied, hashed = [], {}
    for p in sorted(src.iterdir()):
        if not p.is_file():
            continue
        if p.name in KEEP_OUT:
            hashed[p.name] = {"bytes": p.stat().st_size, "sha256": sha256(p),
                              "rows": int(sum(1 for _ in open(p, encoding="utf-8")) - 1)}
            continue
        if p.suffix in (".csv", ".md", ".json"):
            shutil.copy2(p, PROV6 / p.name)
            copied.append(p.name)
    shutil.copy2(executed, PROV6 / EXECUTED)
    nb = json.loads(executed.read_text(encoding="utf-8"))
    errors = [i + 1 for i, c in enumerate(nb.get("cells", []))
              if any(o.get("output_type") == "error" for o in c.get("outputs", []))]
    m = {**(extra or {}), "tables": copied, "per_flight_caches": hashed, "executed_notebook": EXECUTED,
         "executed_sha256": sha256(PROV6 / EXECUTED), "cells": len(nb.get("cells", [])), "cells_with_errors": errors}
    if drive is not None:
        root = Path(drive) / FOLDER / RES
        files = [p for p in root.rglob("*.json")] if root.is_dir() else []
        m["v6_results"] = len(files)
        m["v6_results_newest"] = max((p.stat().st_mtime for p in files), default=NAN)
    if compare is not None:
        m["compared_with"] = compare_runs(PROV6, Path(compare))
    (PROV6 / "meta.json").write_text(json.dumps(m, indent=1, default=str), encoding="utf-8")
    return m


def compare_runs(a: Path, b: Path) -> dict:
    """Every table of run a against the same table of run b: equal cell for cell (numbers to 1e-9 relative)."""
    out = {"folder": str(b), "tables": {}, "same": 0, "differ": [], "missing": []}
    for p in sorted(a.glob("*.csv")):
        q = b / p.name
        if not q.exists():
            out["missing"].append(p.name)
            continue
        x = pd.read_csv(p, keep_default_na=False, na_values=[""])
        y = pd.read_csv(q, keep_default_na=False, na_values=[""])
        same = x.shape == y.shape and list(x.columns) == list(y.columns)
        cells = int(x.size)
        bad = 0
        if same:
            for c in x.columns:
                xa, ya = x[c], y[c]
                xn = pd.to_numeric(xa, errors="coerce").astype("float64")
                yn = pd.to_numeric(ya, errors="coerce").astype("float64")
                both = xn.notna() & yn.notna()
                tol = 1e-9 * np.maximum(1.0, np.abs(yn[both]))
                bad += int((np.abs(xn[both] - yn[both]) > tol).sum())
                txt = ~both
                bad += int((xa[txt].astype(str) != ya[txt].astype(str)).sum())
        out["tables"][p.name] = {"cells": cells, "differ": bad if same else None,
                                 "shape": [list(x.shape), list(y.shape)]}
        if same and bad == 0:
            out["same"] += 1
        else:
            out["differ"].append(p.name)
    return out


# ============================================================================
# Registry rows (paper/ledger/numbers.csv)
# ============================================================================
POWER_KEYS = ((r"^current edge", "delta_full"), (r"^SE of", "se_delta"), (r"^MDE of Δ at one level", "mde_delta"),
              (r"^MDE of Δ\(6\) - Δ\(full\), seed", "mde_raw_contrast_seed_t"),
              (r"^MDE of Δ\(6\) - Δ\(full\)", "mde_raw_contrast"), (r"^gbar\(full\)", "gbar_full"),
              (r"^part D's kappa identifiable", "kappa_identifiable"), (r"^rough MDE of kappa", "mde_kappa"),
              (r"^part A: likely 95% half-width", "partA_halfwidth"), (r"^half the current effect", "half_effect"))


def _power_key(q: str) -> str:
    for pat, k in POWER_KEYS:
        if re.search(pat, str(q)):
            return k
    return slug(q)[:40]


def _a_key(comparison: str) -> Tuple[str, str, str]:
    """'AS1 landing: r0_staged - R0' -> ('AS1', 'success5', 'staged_vs_R0')."""
    head, _, tail = str(comparison).partition(": ")
    suite = head.split()[0]
    metric = "success5" if "landing" in head else "log_miss"
    if tail.startswith("gap closed"):
        k = "gap_closed"
    elif tail.startswith("r0_nojepa - R0"):
        k = "edge"
    elif tail.startswith("r0_staged - R0"):
        k = "staged_vs_R0"
    elif tail.startswith("r0_staged - r0_nojepa"):
        k = "staged_vs_nojepa"
    else:
        k = slug(tail)
    return suite, metric, k


def _status(r: dict) -> Tuple[str, str]:
    st = str(r.get("status", "")).strip()
    n, ne = num(r.get("n_pairs")), num(r.get("n_expected"))
    if st == "pending" or (math.isfinite(ne) and (not math.isfinite(n) or n < ne)):
        return "pending", (f"{int(n) if math.isfinite(n) else 0} of {int(ne)} pairs on Drive" if math.isfinite(ne)
                           else "pending")
    return "provisional", ""


def number_rows(m: dict, cur: dict, inv: pd.DataFrame, gts: List[dict], stp: List[dict],
                mfile: Callable[[str, str], Path], scan: Optional[pd.DataFrame]) -> Iterable[dict]:
    """Every v6 number: the provisional layer's tables, the gates and r0_staged's model.json (official), the flight
    counts (official)."""
    commit = str(m.get("analysis_commit", ""))[:10]
    base = {"study": "v6", "origin": "study code", "code_commit": commit,
            "source_time_utc": str(m.get("run_finished_utc", "")),
            "computation": f"{ANALYSIS_NB.rsplit('/', 1)[1]} at {commit} ({BRANCH}), unchanged, run with nbclient on "
                           f"the flights on Drive at {m.get('run_started_utc', '')} UTC; Drive read only"}
    stale = cur.get("note", "")

    def row(table, rid, label, experiment, quantity, unit, value, lo=NAN, hi=NAN, level=95, method="", n=NAN,
            note="", status="provisional", signed=True, src_filter="", verdict="", tex=True):
        notes = "; ".join(x for x in (note, stale, f"written by {cell_ref(table, m)}") if x)
        return {**base, "id": rid, "label": label, "experiment": experiment, "quantity": quantity, "unit": unit,
                "value": value, "ci_lo": lo, "ci_hi": hi, "ci_level": level if fin(lo) else NAN,
                "ci_method": method if fin(lo) else "", "n": n, "status": status, "signed": signed, "note": notes,
                "source_file": f"paper/ledger/provisional/v6/{table}.csv", "source_filter": src_filter,
                "verdict": verdict, "tex": tex}

    # ---- power check
    for r in read_table("power_check").to_dict("records"):
        k = _power_key(r["quantity"])
        unit = "" if k in ("kappa_identifiable",) else "log"
        yield row("power_check", f"v6.power.{k}", r["quantity"], "v6 power check", r["quantity"], unit,
                  num(r["value"]), note=str(r.get("note", "")), signed=False, src_filter=f"quantity == {r['quantity']}")

    # ---- part A
    A_METHOD = {"A256": "clustered bootstrap (seeds, then entry cases with all atmospheres), 10,000 draws",
                "AS1": "E3_robust bootstrap (training seeds, then cases within a seed), 10,000 draws",
                "DS1": "E3_robust bootstrap (training seeds, then cases within a seed), 10,000 draws"}
    for r in read_table("partA_comparisons").to_dict("records"):
        suite, metric, k = _a_key(r["comparison"])
        st, why = _status(r)
        unit = "" if k == "gap_closed" else ("pp" if metric == "success5" else "log")
        yield row("partA_comparisons", f"v5x.staged.{suite}.{metric}.{k}", r["comparison"], "v6 part A (r0_staged)",
                  r["metric"], unit, num(r["diff"]), num(r["ci_lo"]), num(r["ci_hi"]), method=A_METHOD.get(suite, ""),
                  n=num(r["n_pairs"]), status=st, src_filter=f"comparison == {r['comparison']}",
                  note="; ".join(x for x in (why, f"seeds holding {r['seeds_holding']}" if r.get("seeds_holding")
                                             else "", f"90% CI [{sgn(r.get('ci90_lo'))}, {sgn(r.get('ci90_hi'))}]")
                                 if x))
    for r in read_table("partA_decision").to_dict("records"):
        q = slug(str(r["question"]).replace(" ", "_"))
        yield row("partA_decision", f"v5x.staged.decision.{q}", f"part A decision: {r['question']}",
                  "v6 part A (r0_staged)", "the study's reading", "text", r["result"], signed=False,
                  note=f"reading: {r['reading']}; paper wording: {r['paper wording']}",
                  src_filter=f"question == {r['question']}")
    for r in read_table("partA_stage1").to_dict("records"):
        s = int(num(r["seed"]))
        for col, key, unit in (("r0_nojepa lr x", "r0_nojepa_lr_mult", "x"), ("r0_nojepa lr", "r0_nojepa_lr", "lr"),
                               ("r0_nojepa steps", "r0_nojepa_steps", "steps"), ("R0 lr", "R0_lr", "lr"),
                               ("R0 steps", "R0_steps", "steps"), ("fallback run", "fallback_run", "text"),
                               ("data stats equal R0's", "data_stats_equal_R0", "text"),
                               ("val fell (vs first evaluation)", "val_fell", "text")):
            v = r.get(col)
            yield row("partA_stage1", f"v5x.staged.stage1.seed{s}.{key}", f"seed {s}: {col}",
                      "v6 part A (r0_staged)", col, unit, v if unit == "text" else num(v), signed=False,
                      src_filter=f"seed == {s}", tex=False)

    # ---- part B
    for r in read_table("partB_delta").to_dict("records"):
        mm = re.match(r"Δ\(([\d.]+) g\): (\S+) - R0", str(r["comparison"]))
        if not mm:
            continue
        g, arm = mm.group(1), mm.group(2)
        st, why = _status(r)
        yield row("partB_delta", f"v6.gsweep.delta.{arm}.{g_key(g)}", r["comparison"], "v6 part B (g-limit sweep)",
                  "mean log miss, arm - R0 (positive: R0 better)", "log", num(r["diff"]), num(r["ci_lo"]),
                  num(r["ci_hi"]), method="clustered bootstrap (seeds, then entry cases), 10,000 draws",
                  n=num(r["n_pairs"]), status=st, src_filter=f"comparison == {r['comparison']}",
                  note="; ".join(x for x in (why, f"seeds holding {r['seeds_holding']}") if x))
    for r in read_table("partB_interaction").to_dict("records"):
        arm = str(r["comparison"]).rsplit(": ", 1)[-1]
        st, why = _status(r)
        yield row("partB_interaction", f"v6.gsweep.interaction.{arm}", r["comparison"], "v6 part B (g-limit sweep)",
                  "Δ(3.5 g) - Δ(8 g), log miss", "log", num(r["diff"]), num(r["ci_lo"]), num(r["ci_hi"]),
                  method="clustered bootstrap (seeds, then entry cases), 10,000 draws", n=num(r["n_pairs"]),
                  status=st, src_filter=f"comparison == {r['comparison']}",
                  note="; ".join(x for x in (why, f"seeds holding {r['seeds_holding']}",
                                             f"90% CI [{sgn(r.get('ci90_lo'))}, {sgn(r.get('ci90_hi'))}]") if x))
    for r in read_table("partB_constraints").to_dict("records"):
        arm, g = r["arm"], g_key(r["g"])
        for col, key, unit in (("flights", "flights", "count"), ("success_5km", "success_5km", "prob"),
                               ("mean_log_miss", "mean_log_miss", "log"), ("median_miss_km", "median_miss_km", "km"),
                               ("mean_peak_g", "mean_peak_g", "g"), ("p95_peak_g", "p95_peak_g", "g"),
                               ("frac_over_limit_0.1g", "frac_over_limit", "prob")):
            yield row("partB_constraints", f"v6.gsweep.{arm}.{g}.{key}", f"{arm} at {g}: {col}",
                      "v6 part B (g-limit sweep)", col, unit, num(r[col]), signed=False, n=num(r["flights"]),
                      src_filter=f"arm == {arm} and g == {r['g']}",
                      note="success_5km and frac_over_limit are fractions of the arm's flights (the table's units)"
                      if unit == "prob" else "", tex=key in ("success_5km", "mean_peak_g", "frac_over_limit"))
    for r in read_table("partB_decision").to_dict("records"):
        yield row("partB_decision", "v6.gsweep.decision", "part B decision", "v6 part B (g-limit sweep)",
                  "the study's reading", "text", r["result"], signed=False,
                  note=f"reading: {r['reading']}; paper wording: {r['paper wording']}")

    # ---- part C1
    for r in read_table("partC1_heating").to_dict("records"):
        k = f"v6.heat.{r['load']}.{r['suite']}.{r['other']}_over_{r['jepa']}.{r['metric']}"
        for stat, lo, hi in (("median_ratio", "median_lo", "median_hi"), ("gm_ratio", "gm_lo", "gm_hi")):
            yield row("partC1_heating", f"{k}.{stat}", f"{r['suite']} {r['load']}: {r['other']} / {r['jepa']}, "
                      f"{r['metric']} ({stat.replace('_', ' ')})", "v6 part C1 (heating, true air)",
                      f"{r['metric']}, paired ratio {r['other']} / {r['jepa']}", "ratio", num(r[stat]), num(r[lo]),
                      num(r[hi]), method="bootstrap: training seeds, then cases within a seed (2,000 draws)",
                      n=num(r["n_pairs"]), signed=False,
                      src_filter=f"load == {r['load']} and suite == {r['suite']} and jepa == {r['jepa']} and "
                                 f"other == {r['other']} and metric == {r['metric']}",
                      note=f"seeds agreeing with the overall direction {r['seeds_agree']}")

    # ---- part D
    for r in read_table("partD_delta").to_dict("records"):
        mm = re.match(r"Δ\(L=(\w+)\)", str(r["comparison"]))
        L = mm.group(1) if mm else slug(r["comparison"])
        st, why = _status(r)
        yield row("partD_delta", f"v6.horizon.delta.L{L}" if L != "full" else "v6.horizon.delta.full",
                  r["comparison"], "v6 part D (horizon)", "mean log miss, r0_nojepa - R0 (positive: R0 better)", "log",
                  num(r["diff"]), num(r["ci_lo"]), num(r["ci_hi"]),
                  method="clustered bootstrap (seeds, then entry cases), 10,000 draws", n=num(r["n_pairs"]),
                  status=st, src_filter=f"comparison == {r['comparison']}",
                  note="; ".join(x for x in (why, f"seeds holding {r['seeds_holding']}") if x))
    QK = (("rho = ", "rho"), ("sigma = ", "sigma"), ("kappa = ", "kappa"), ("raw ", "raw_contrast"),
          ("Δ(full)", "delta_full_denominator"), ("gbar(full)", "gbar_full"), ("slope of kappa", "kappa_slope_logL"))
    for r in read_table("partD_kappa").to_dict("records"):
        q = str(r["quantity"])
        k = next((v for p, v in QK if q.startswith(p)), slug(q)[:30])
        L = str(r["L"])
        rid = f"v6.horizon.{k}.L{L}" if k in ("rho", "sigma", "kappa", "raw_contrast") else f"v6.horizon.{k}"
        st, why = _status(r)
        yield row("partD_kappa", rid, q + (f" at L = {L}" if L.isdigit() else ""), "v6 part D (horizon)", q, "",
                  num(r["diff"]), num(r["ci_lo"]), num(r["ci_hi"]),
                  method="clustered bootstrap (seeds, then entry cases), 10,000 draws", n=num(r["n_pairs"]),
                  status=st, src_filter=f"quantity == {q} and L == {L}",
                  note="; ".join(x for x in (why, f"seeds positive {r['seeds positive']}") if x))
    for r in read_table("partD_gain_over_filtered").to_dict("records"):
        mm = re.match(r"gain over mppi_filtered: (\S+) at L=(\w+)", str(r["comparison"]))
        if not mm:
            continue
        arm, L = mm.group(1), mm.group(2)
        st, why = _status(r)
        yield row("partD_gain_over_filtered", f"v6.horizon.gain.{arm}.L{L}" if L != "full"
                  else f"v6.horizon.gain.{arm}.full", r["comparison"], "v6 part D (horizon)",
                  "mean log miss, mppi_filtered - hybrid at L (positive: the learned model helps)", "log",
                  num(r["diff"]), num(r["ci_lo"]), num(r["ci_hi"]),
                  method="clustered bootstrap (seeds, then entry cases), 10,000 draws", n=num(r["n_pairs"]),
                  status=st, src_filter=f"comparison == {r['comparison']}",
                  note="; ".join(x for x in (why, f"seeds holding {r['seeds_holding']}" if r.get("seeds_holding")
                                             else "", f"valid level {r.get('valid level')}",
                                             f"at the floor (90% CI inside ±0.05) {r.get('at the floor (90% CI inside ±0.05)')}")
                                 if x))
    for r in read_table("partD_blind_planning").to_dict("records"):
        arm, L = r["arm"], str(r["L"]).split(" ")[0]
        for col, key, unit in (("flights", "flights", "count"), ("plan_ms_mean", "plan_ms_mean", "ms"),
                               ("nocross_share", "nocross_share", "prob"),
                               ("blind_decision_share", "blind_decision_share", "prob"),
                               ("blind_decisions", "blind_decisions", "count"), ("decisions", "decisions", "count")):
            v = num(r.get(col))
            if not math.isfinite(v):
                continue
            yield row("partD_blind_planning", f"v6.horizon.blind.{arm}.L{L}.{key}", f"{arm} at L = {L}: {col}",
                      "v6 part D (horizon)", col, unit, v, signed=False, src_filter=f"arm == {arm} and L == {r['L']}",
                      note=f"GPU notebook: {r.get('GPU notebook', '')}", tex=key in ("blind_decision_share",
                                                                                     "plan_ms_mean"))
    for r in read_table("partD_decision").to_dict("records"):
        yield row("partD_decision", "v6.horizon.decision", "part D decision", "v6 part D (horizon)",
                  "the study's reading", "text", r["result"], signed=False,
                  note=f"reading: {r['reading']}; paper wording: {r['paper wording']}")
    for r in read_table("partD_mechanism").to_dict("records"):
        arm, s, L = r["arm"], int(num(r["seed"])), int(num(r["lead_steps"]))
        for col in ("median_state_km", "closed_loop_mean_log_miss"):
            yield row("partD_mechanism", f"v6.horizon.mech.{arm}.seed{s}.L{L}.{col}", f"{arm} seed {s} at L = {L}: "
                      f"{col}", "v6 part D mechanism (open loop against closed loop)", col,
                      "km" if col.endswith("_km") else "log", num(r[col]), signed=False,
                      src_filter=f"arm == {arm} and seed == {s} and lead_steps == {L}", tex=False,
                      note=f"valid level {r.get('valid level')}; {int(num(r['starts']))} open-loop starts")
    for r in read_table("partD_mechanism_spearman").to_dict("records"):
        L = int(num(r["lead_steps"]))
        yield row("partD_mechanism_spearman", f"v6.horizon.mech.spearman.L{L}", f"Spearman's rho at L = {L}: "
                  "open-loop state error against closed-loop mean log miss, across model-seeds",
                  "v6 part D mechanism (open loop against closed loop)", "spearman rho", "rho",
                  num(r["spearman_rho"]), n=num(r["model-seeds"]), signed=True, src_filter=f"lead_steps == {L}",
                  note="descriptive, no test")
    for r in read_table("open_loop_footprint_ttg").to_dict("records"):
        arm = r["arm"]
        k = "full" if str(r["lead"]) == "full" else f"ttg{int(num(r['ttg_s']))}"
        yield row("open_loop_footprint_ttg", f"v6.openloop.{arm}.{k}.median_err_km",
                  f"{arm}: footprint error, " + ("from entry" if k == "full" else f"last {int(num(r['ttg_s']))} s"),
                  "v6 open loop (phase 8)", "median drogue-point error", "km", num(r["median_err_km"]),
                  signed=False, src_filter=f"arm == {arm} and lead == {r['lead']} and ttg_s == {r['ttg_s']}",
                  tex=k in ("full", "ttg30", "ttg120", "ttg240"))
    for r in read_table("inventory").to_dict("records"):
        L = int(num(r["L"]))
        Lk = {-1: "own", 188: "full", 0: "L0"}.get(L, f"L{L}")
        st = "provisional" if num(r["records"]) >= num(r["expected"]) else "pending"
        yield row("inventory", f"v6.read.{r['arm']}.{r['suite']}.{g_key(r['g'])}.{Lk}", f"flights the analysis read: "
                  f"{r['arm']} {r['suite']} {g_key(r['g'])} L {Lk}", "v6 analysis inputs", "flight records read",
                  "count", num(r["records"]), n=num(r["expected"]), status=st, signed=False, tex=False,
                  note=f"expected {int(num(r['expected']))}", src_filter=f"arm == {r['arm']} and suite == "
                                                                         f"{r['suite']} and g == {r['g']} and L == {L}")

    # ---- official records on Drive: gates, the first stop, r0_staged's training, flight counts
    off = {"study": "v6", "status": "official", "origin": "record", "code_commit": ""}
    for g in gts:
        rel = f"01_checks/{g['gate']}.json"
        yield {**off, "id": f"v6.gate.{g['gate']}.pass", "label": f"phase 1 gate {g['gate']} passed",
               "experiment": "v6 phase 1 gates", "quantity": "pass", "unit": "text",
               "value": "pass" if g["pass"] is True else "fail" if g["pass"] is False else "not on Drive",
               "source_file": f"{FOLDER}/{rel}", "source_filter": "pass", "code_commit": g["git_commit"],
               "source_time_utc": g["time"], "status": "official" if g["pass"] is not None else "pending",
               "note": f"written {g['time']} by the GPU notebook at {g['git_commit']}"
                       + ("; .done file present" if g["done_file"] else "; no .done file")}
    for s in stp:
        yield {**off, "id": f"v6.run.stop.{slug(s['time'].replace(' ', '_'))}", "label": "a GPU session stopped by its stop rule",
               "experiment": "v6 run history", "quantity": "trigger", "unit": "text", "value": s["trigger"],
               "source_file": f"{FOLDER}/{s['file']}", "note": "the first run stopped at phase 1 (plan section 9); "
                                                               "fixed in 3e68df8 before any study flight"}
    for k in range(5):
        rel = f"02_models/r0_staged/seed_{k}/model.json"
        d = IO.read_json(mfile("v6", rel)) or {}
        if not d:
            continue
        crit = d.get("criteria", {})
        for key, v, unit in (("params", d.get("params"), "params"), ("train_s", d.get("train_s"), "s"),
                             ("val_first_eval_T16", d.get("val_first_eval_T_first"), "loss"),
                             ("val_end_T16", d.get("val_end_T_first"), "loss"),
                             ("wm_hash_identical", crit.get("wm_hash_identical"), "text"),
                             ("config_equal_R0", crit.get("config_equal"), "text"),
                             ("val_fell", crit.get("val_fell"), "text")):
            yield {**off, "id": f"v5x.staged.train.seed{k}.{key}", "label": f"r0_staged seed {k}: {key}",
                   "experiment": "v6 part A (r0_staged)", "quantity": key, "unit": unit,
                   "value": v if unit != "text" else str(v), "source_file": f"{FOLDER}/{rel}",
                   "source_filter": key, "tex": False,
                   "note": "frozen world model hash before = after" if key == "wm_hash_identical" else ""}
    tot_e, tot_r = int(np.nansum(inv.expected)) if len(inv) else 0, int(inv.results.sum()) if len(inv) else 0
    src = {**off, "origin": "inventory", "source_file": f"{FOLDER}/04_flights/results",
           "computation": "files counted in the Drive listing (nothing opened); expected from 00_study/status.json",
           "experiment": "v6 flights on Drive"}
    yield {**src, "id": "v6.flights.results", "label": "v6 flight results on Drive", "quantity": "result files",
           "unit": "count", "value": tot_r, "n": tot_e, "note": f"of {tot_e} planned (00_study/status.json)"}
    for r in inv.to_dict("records"):
        if not fin(r.get("expected")):
            continue
        st = "official" if r["status"] == "complete" else "pending"
        yield {**src, "id": f"v6.flights.{r['suite']}.{r['arm']}.{r['load']}", "status": st,
               "label": f"phase {r['phase']}: {r['suite']} {r['arm']} {r['load']}", "quantity": "result files",
               "unit": "count", "value": int(r["results"]), "n": int(r["expected"]), "tex": False,
               "source_file": f"{FOLDER}/04_flights/results/{r['suite']}/{r['arm']}"
                              + ("" if r["load"] == "own" else f"/{r['load']}"),
               "note": f"{int(r['results'])} of {int(r['expected'])} results, {int(r['telemetry'])} telemetry files"
                       f", {r['status']}" + (f"; newest {r['newest_utc']} UTC" if r.get("newest_utc") else "")}


# ============================================================================
# Entries (paper/ledger/entries.csv, LEDGER.md section 3)
# ============================================================================
def _row(df: pd.DataFrame, col: str, pat: str) -> dict:
    if not len(df):
        return {}
    m = df[df[col].astype(str).str.contains(pat, regex=False)]
    return m.iloc[0].to_dict() if len(m) else {}


def entries(m: dict, cur: dict, inv: pd.DataFrame, gts: List[dict], stp: List[dict]) -> List[dict]:
    if not m:
        return [{"study": "v6", "id": "v6", "experiment": "v6 (objective or recipe)", "status": "pending",
                 "verdict": "open", "question": "v6's analysis has not run into the ledger's provisional layer",
                 "source": "paper/ledger/provisional/v6 (missing)"}]
    commit = str(m.get("analysis_commit", ""))[:7]
    nb = f"{ANALYSIS_NB.rsplit('/', 1)[1]}@{commit}"
    stale = cur.get("note", "")
    cmp_ = m.get("compared_with") or {}
    chk = ("not on Drive: v6's analysis has not written 05_analysis. The ledger ran the study's analysis notebook "
           f"unchanged at {commit} on the flights on Drive (paper/ledger/provisional/v6)"
           + (f"; its {cmp_.get('same')} tables equal, cell for cell, those of the study's own run of the same "
              f"notebook on 2026-12-05 ({len(cmp_.get('differ', []))} differ)" if cmp_ else "")
           + (f"; {stale}" if stale else "") + ".")
    cav = "exploratory: v6 was added after v5's preregistration"
    E = []
    A = read_table("partA_comparisons")

    def ag(suite_head: str, tail: str) -> dict:
        return _row(A, "comparison", f"{suite_head}: {tail}")

    # ---- part A: A256 precision
    g, e, s, n = (ag("A256", "gap closed"), ag("A256", "r0_nojepa - R0"), ag("A256", "r0_staged - R0"),
                  ag("A256", "r0_staged - r0_nojepa"))
    dA = _row(read_table("partA_decision"), "question", "A256")
    st1 = read_table("partA_stage1")
    s1 = ""
    if len(st1):
        s1 = (f"stage 1 differs in more than the loss: r0_nojepa trained {int(st1['r0_nojepa steps'].iloc[0]):,} steps "
              f"at lr {st1['r0_nojepa lr'].iloc[0]:g} (×{st1['r0_nojepa lr x'].iloc[0]:g}), R0 "
              f"{int(st1['R0 steps'].iloc[0]):,} steps at lr {st1['R0 lr'].iloc[0]:g} (partA_stage1, every seed)")
    like_nj = "stays near r0_nojepa" in str(dA.get("result", ""))
    E.append({
        "study": "v6", "id": "v5x.staged.A256", "experiment": "v6 part A (r0_staged)", "family": "part A",
        "question": "Is R0's A256 precision edge over r0_nojepa carried by stage 1 (the JEPA loss with its stage-1 "
                    "training) or by R0's stage-2 recipe (freeze the world model, train a fresh prober)?",
        "claim": "A256: r0_staged ≈ r0_nojepa, worse than R0, so the stage-1 objective with its stage-1 training "
                 "gives the precision (plan_v6 section 4, row 1, read by the gap closed: section 8.3)",
        "design": "r0_staged = r0_nojepa's frozen stage-1 world model (v5 02_models/r0_nojepa, read only) + a fresh "
                  "PIProberV2 trained with R0's stage-2 recipe (6,000 steps, batch 512, curriculum 16/32/48); flown on "
                  "A256 (64 cases × 4 atmospheres × 5 seeds) at 4.5 g, paired with R0's and r0_nojepa's stored "
                  "flights. Gap closed = (r0_nojepa − r0_staged)/(r0_nojepa − R0) on mean log miss; 'like "
                  "r0_nojepa' needs its 95% CI below 0.5 and r0_staged − R0 on r0_nojepa's side in 4 of 5 seeds",
        "data": f"{int(num(g.get('n_pairs', 0)))} paired flights per arm ({FOLDER}/04_flights/results/A256/r0_staged/"
                "4.5g; R0 and r0_nojepa from v4 and v5)",
        "result": f"{dA.get('result', '')}; the edge r0_nojepa − R0 {ci_txt(e)} ({e.get('seeds_holding')} seeds); "
                  f"r0_staged − R0 {ci_txt(s)} ({s.get('seeds_holding')}); r0_staged − r0_nojepa {ci_txt(n)} "
                  f"({n.get('seeds_holding')}); log miss, positive = worse than the second arm",
        "value": num(g.get("diff")), "ci_lo": num(g.get("ci_lo")), "ci_hi": num(g.get("ci_hi")),
        "seeds_holding": s.get("seeds_holding", ""), "met": like_nj, "status": "provisional",
        "verdict": "supported" if like_nj else "not supported", "drive_check": chk,
        "source": f"paper/ledger/provisional/v6/partA_comparisons.csv, partA_decision.csv ({nb} cell 11)",
        "caveats": f"{cav}; 'the JEPA loss' means the stage-1 objective with its stage-1 training: {s1}; the study's "
                   f"paper wording: {dA.get('paper wording', '')}"})
    # ---- part A: AS1 landing
    g, e, s, n = (ag("AS1 landing", "gap closed"), ag("AS1 landing", "r0_nojepa - R0"), ag("AS1 landing", "r0_staged - R0"),
                  ag("AS1 landing", "r0_staged - r0_nojepa"))
    dL = _row(read_table("partA_decision"), "question", "AS1")
    like_nj = "lands like r0_nojepa" in str(dL.get("result", ""))
    E.append({
        "study": "v6", "id": "v5x.staged.AS1", "experiment": "v6 part A (r0_staged)", "family": "part A",
        "question": "Under AS1's vehicle-aerodynamics mismatch, does r0_staged land like R0 (low) or like r0_nojepa "
                    "(high)? Which difference causes R0's brittleness?",
        "claim": "AS1: r0_staged lands like r0_nojepa (high), so the stage-1 objective with its stage-1 training causes "
                 "the brittleness (plan_v6 section 4, row 4, read by the gap closed on success@5km)",
        "design": "AS1 (E3_robust's case split: case i flown by training seed i mod 5), 128 flights per arm, paired; "
                  "gap closed on success@5km, E3_robust bootstrap (training seeds, then cases within a seed)",
        "data": f"{int(num(g.get('n_pairs', 0)))} paired flights ({FOLDER}/04_flights/results/AS1/r0_staged/4.5g)",
        "result": f"{dL.get('result', '')}; r0_nojepa − R0 {ci_txt(e, 2)} pp ({e.get('seeds_holding')}); "
                  f"r0_staged − R0 {ci_txt(s, 2)} pp ({s.get('seeds_holding')}); r0_staged − r0_nojepa "
                  f"{ci_txt(n, 2)} pp ({n.get('seeds_holding')}); success@5km, positive = lands more",
        "value": num(g.get("diff")), "ci_lo": num(g.get("ci_lo")), "ci_hi": num(g.get("ci_hi")),
        "seeds_holding": s.get("seeds_holding", ""), "met": like_nj, "status": "provisional",
        "verdict": "supported" if like_nj else "not supported", "drive_check": chk,
        "source": f"paper/ledger/provisional/v6/partA_comparisons.csv, partA_decision.csv ({nb} cell 11)",
        "caveats": f"{cav}; 128 flights per arm; the same stage-1 caveat as v5x.staged.A256; the study's paper wording: "
                   f"{dL.get('paper wording', '')}"})
    # ---- part A: DS1 and the log-miss views (descriptive)
    rows = [("DS1", "log miss"), ("DS1 landing", "success@5km, pp"), ("AS1", "log miss")]
    parts = []
    for head, unit in rows:
        g, e, s = ag(head, "gap closed"), ag(head, "r0_nojepa - R0"), ag(head, "r0_staged - R0")
        d = 2 if "pp" in unit else 3
        parts.append(f"{head} ({unit}): edge r0_nojepa − R0 {ci_txt(e, d)} ({e.get('seeds_holding')}), r0_staged − R0 "
                     f"{ci_txt(s, d)} ({s.get('seeds_holding')}), gap closed {ci_txt(g, 2)}")
    E.append({
        "study": "v6", "id": "v5x.staged.other", "experiment": "v6 part A (r0_staged)", "family": "part A",
        "question": "Part A's other views: DS1 (density shear) on log miss and landing, AS1 on log miss",
        "claim": "", "design": "as v5x.staged.A256 and .AS1; no decision rule (descriptive)",
        "data": "DS1 256 and AS1 128 paired flights per arm",
        "result": "; ".join(parts), "status": "provisional", "verdict": "estimate", "drive_check": chk,
        "source": f"paper/ledger/provisional/v6/partA_comparisons.csv ({nb} cell 11)",
        "caveats": f"{cav}; on DS1 the edge itself is not established, so the gap closed is undefined in practice"})

    # ---- part B
    B, I = read_table("partB_delta"), read_table("partB_interaction")
    dB = read_table("partB_decision")
    dB = dB.iloc[0].to_dict() if len(dB) else {}
    i0 = _row(I, "comparison", "r0_nojepa")
    deltas = "; ".join(f"Δ({gg} g) {ci_txt(_row(B, 'comparison', f'Δ({gg} g): r0_nojepa - R0'))} "
                       f"({_row(B, 'comparison', f'Δ({gg} g): r0_nojepa - R0').get('seeds_holding')})"
                       for gg in ("3.5", "4.5", "8"))
    holds_all = all(num(_row(B, "comparison", f"Δ({gg} g): r0_nojepa - R0").get("ci_lo")) > 0
                    for gg in ("3.5", "4.5", "8"))
    covers = num(i0.get("ci_lo")) <= 0 <= num(i0.get("ci_hi"))
    E.append({
        "study": "v6", "id": "v6.gsweep", "experiment": "v6 part B (g-limit sweep)", "family": "part B",
        "question": "Does the JEPA edge (r0_nojepa − R0, log miss) depend on the g limit?",
        "claim": "the edge holds at every limit from 3.5 to 8 g and does not depend on it (plan_v6 section 4b, row 1: "
                 "the interaction's CI covers 0, and the edge is above 0 at every limit)",
        "design": "A256 at 3.5 and 8 g on top of the 4.5 g flights; primary arms R0, r0_nojepa, mppi_filtered and FNPEG "
                  "(amax_g); secondary gru_direct, mlp_direct, gru_pi, r0_staged. Primary contrast "
                  "Δ(3.5 g) − Δ(8 g) for r0_nojepa, clustered bootstrap, 4 of 5 seeds",
        "data": "1,280 flights per arm and limit (FNPEG 256), every one on Drive",
        "result": f"{dB.get('result', '')} (the study's reading: {dB.get('reading', '')}); interaction Δ(3.5 g) − Δ(8 g) "
                  f"{ci_txt(i0)} ({i0.get('seeds_holding')} seeds); {deltas}",
        "value": num(i0.get("diff")), "ci_lo": num(i0.get("ci_lo")), "ci_hi": num(i0.get("ci_hi")),
        "seeds_holding": i0.get("seeds_holding", ""), "met": bool(covers and holds_all), "status": "provisional",
        "verdict": "supported" if (covers and holds_all) else "not supported", "drive_check": chk,
        "source": f"paper/ledger/provisional/v6/partB_delta.csv, partB_interaction.csv, partB_decision.csv ({nb} cell 13)",
        "caveats": f"{cav}; the study's paper wording: {dB.get('paper wording', '')}"})
    C = read_table("partB_constraints")
    if len(C):
        def cr(arm, gg):
            r = _row(C[C.g.astype(float) == float(gg)], "arm", arm)
            return (f"{arm} {gg:g} g: success {100 * num(r.get('success_5km')):.1f}%, mean peak g "
                    f"{num(r.get('mean_peak_g')):.2f}, over limit + 0.1 g {100 * num(r.get('frac_over_limit_0.1g')):.1f}%")
        E.append({
            "study": "v6", "id": "v6.gsweep.constraints", "experiment": "v6 part B (g-limit sweep)", "family": "part B",
            "question": "Did the limit change how the planner flies (and is 3.5 g a floor for every controller)?",
            "claim": "", "design": "per arm and limit: success@5km, mean and 95th-percentile peak g, share of flights over "
                                   "the limit + 0.1 g", "data": "as v6.gsweep",
            "result": "; ".join(cr(a, gg) for a in ("R0", "r0_nojepa", "mppi_filtered", "fnpeg") for gg in (3.5, 4.5, 8.0)),
            "status": "provisional", "verdict": "estimate", "drive_check": chk,
            "source": f"paper/ledger/provisional/v6/partB_constraints.csv ({nb} cell 13)", "caveats": cav})

    # ---- part C1
    H = read_table("partC1_heating")
    if len(H):
        h = H.assign(lab=lambda d: d.suite + " " + d.load + " " + d.other + "/" + d.jepa)
        lo, hi = h.median_ratio.min(), h.median_ratio.max()
        exc = h[(h.median_lo > 1) | (h.median_hi < 1)]
        E.append({
            "study": "v6", "id": "v6.heat", "experiment": "v6 part C1 (heating under the true air)", "family": "part C",
            "question": "Recomputed under each flight's true density, does peak heat rate or heat load change between "
                        "the JEPA and no-JEPA arms (and r0_staged)?",
            "claim": "", "design": "Sutton–Graves + Tauber–Sutton stagnation heating (the simulator's own functions, "
                                   "nose radius 6 m) from every flight's 1 Hz telemetry under its true density; paired "
                                   "ratio other / reference, median (v3's C5 statistic) and geometric mean, bootstrap "
                                   "over training seeds then cases (2,000 draws)",
            "data": f"{int(h.n_pairs.max())} pairs per A256 comparison, 128 AS1, 256 DS1",
            "result": f"median paired ratios {lo:.4f} to {hi:.4f} across {len(h)} comparisons; 95% CIs excluding 1: "
                      + ("; ".join(f"{r.lab} {r.metric} {r.median_ratio:.4f} [{r.median_lo:.4f}, {r.median_hi:.4f}] "
                                   f"({r.seeds_agree} seeds)" for r in exc.itertuples()) or "none"),
            "status": "provisional", "verdict": "estimate", "drive_check": chk,
            "source": f"paper/ledger/provisional/v6/partC1_heating.csv ({nb} cell 15)",
            "caveats": f"{cav}; descriptive (no decision rule); heating is never in the planner's cost and never near "
                       "the simulator's limit (plan_v6 section 4c)"})

    # ---- part D
    K, D = read_table("partD_kappa"), read_table("partD_delta")
    dD = read_table("partD_decision")
    dD = dD.iloc[0].to_dict() if len(dD) else {}

    def kq(q, L):
        r = K[(K.quantity.astype(str).str.startswith(q)) & (K.L.astype(str) == str(L))] if len(K) else K
        return r.iloc[0].to_dict() if len(r) else {}

    k6 = kq("kappa", 6)
    front = "front-loaded" in str(dD.get("reading", ""))
    E.append({
        "study": "v6", "id": "v6.horizon", "experiment": "v6 part D (horizon sweep)", "family": "part D",
        "question": "Does the JEPA edge change with how far ahead the world model must predict?",
        "claim": "the edge is front-loaded: at the primary level (the shortest valid, non-floor L) κ(L) > 0 with its CI "
                 "excluding 0 in 4 of 5 seeds (plan_v6 section 4d, after section 8.5's dilution correction)",
        "design": "A256 at 4.5 g; a hybrid rollout: the learned model for L steps, then mppi_filtered's physics tail "
                  "(L = 0 is mppi_filtered, full is the stored flights); L = 6, 24, 48 (30 s, 2 min, 4 min). "
                  "Δ(L) = r0_nojepa − R0 (log miss); ρ = Δ(L)/Δ(full); σ = ḡ(L)/ḡ(full) with ḡ the two arms' mean gain "
                  "over mppi_filtered; κ = ρ − σ decides; a level counts only if its blind-planning share stays at "
                  "L = 0's + 1 pp",
        "data": "1,280 paired flights per arm and level for R0 and r0_nojepa (phase 5, complete)",
        "result": f"{dD.get('result', '')}; ρ(6) {ci_txt(kq('rho', 6))}, σ(6) {ci_txt(kq('sigma', 6))}; κ(24) "
                  f"{ci_txt(kq('kappa', 24))}, κ(48) {ci_txt(kq('kappa', 48))}; Δ(6) "
                  f"{ci_txt(_row(D, 'comparison', 'L=6'))}, Δ(full) {ci_txt(_row(D, 'comparison', 'L=full'))}; slope of "
                  f"κ against log L {ci_txt(kq('slope', 'slope'))}",
        "value": num(k6.get("diff")), "ci_lo": num(k6.get("ci_lo")), "ci_hi": num(k6.get("ci_hi")),
        "seeds_holding": k6.get("seeds positive", ""), "met": front, "status": "provisional",
        "verdict": "supported" if front else "not supported", "drive_check": chk,
        "source": f"paper/ledger/provisional/v6/partD_kappa.csv, partD_delta.csv, partD_decision.csv ({nb} cell 17)",
        "caveats": f"{cav}; the study's reading: {dD.get('reading', '')}; the study's paper wording: "
                   f"{dD.get('paper wording', '')}; the raw contrast Δ(6) − Δ(full) is descriptive (audit M10)"})
    BP = read_table("partD_blind_planning")
    if len(BP):
        v = BP[BP["GPU notebook"].astype(str) == "valid"]
        E.append({
            "study": "v6", "id": "v6.horizon.noblind", "experiment": "v6 part D (horizon sweep)", "family": "part D",
            "question": "Did any hybrid level go blind (every sample missing the drogue crossing)?",
            "claim": "no level plans blind: the share of blind decisions stays at L = 0's + 1 pp (gate 4)",
            "design": "per arm and level: decisions whose every MPPI sample carries the no-cross penalty",
            "data": f"{len(v)} arm-levels flown",
            "result": f"blind decisions {int(v.blind_decisions.sum())} of {int(v.decisions.sum()):,}; no-cross sample "
                      f"share {100 * v.nocross_share.min():.2f}% to {100 * v.nocross_share.max():.2f}%; mean planning "
                      f"time per decision {v.plan_ms_mean.min():.0f} to {v.plan_ms_mean.max():.0f} ms",
            "met": bool(v.blind_decisions.sum() == 0), "status": "provisional",
            "verdict": "supported" if v.blind_decisions.sum() == 0 else "contradicted", "drive_check": chk,
            "source": f"paper/ledger/provisional/v6/partD_blind_planning.csv ({nb} cell 17)", "caveats": cav})
    GF = read_table("partD_gain_over_filtered")
    if len(GF):
        pend = GF[GF.status.astype(str) == "pending"]
        E.append({
            "study": "v6", "id": "v6.horizon.secondary", "experiment": "v6 part D (horizon sweep)", "family": "part D",
            "question": "Each learned model's gain over physics alone at each level (secondary arms gru_direct and "
                        "r0_staged included)",
            "claim": "", "design": "mean log miss of mppi_filtered − that of the hybrid at L, paired",
            "data": "phase 5 (R0, r0_nojepa) complete; phase 7 (gru_direct, r0_staged) "
                    + ("incomplete: " + ", ".join(str(c).replace("gain over mppi_filtered: ", "") for c in pend.comparison)
                       + " not on Drive" if len(pend) else "complete"),
            "result": "; ".join(f"{str(r['comparison']).replace('gain over mppi_filtered: ', '')} {ci_txt(r)}"
                                for r in GF.to_dict("records") if str(r.get("status")) != "pending"),
            "status": "pending" if len(pend) else "provisional", "verdict": "open" if len(pend) else "estimate",
            "drive_check": chk,
            "source": f"paper/ledger/provisional/v6/partD_gain_over_filtered.csv ({nb} cell 17)", "caveats": cav})
    MS, FP = read_table("partD_mechanism_spearman"), read_table("open_loop_footprint_ttg")
    if len(MS):
        E.append({
            "study": "v6", "id": "v6.horizon.mechanism", "experiment": "v6 part D mechanism", "family": "part D",
            "question": "Does a model that predicts the state better at lookahead L also plan better at L?",
            "claim": "", "design": "per model and seed: the median open-loop state error at L (a start every 10 steps of "
                                   "each test episode) against the hybrid's closed-loop mean log miss at L; Spearman's ρ "
                                   "across model-seeds (descriptive)",
            "data": "03_open_loop/lead_<arm>_seed<k>.csv for R0, r0_nojepa, gru_direct, r0_staged",
            "result": "; ".join(f"L = {int(r['lead_steps'])}: ρ = {num(r['spearman_rho']):+.2f} over "
                                f"{int(r['model-seeds'])} model-seeds" for r in MS.to_dict("records"))
                      + " (a negative ρ: larger open-loop error went with lower closed-loop miss)",
            "status": "provisional", "verdict": "estimate", "drive_check": chk,
            "source": f"paper/ledger/provisional/v6/partD_mechanism.csv, partD_mechanism_spearman.csv ({nb} cell 19)",
            "caveats": f"{cav}; 15 to 20 model-seeds, no test; r0_staged at L = 48 not flown"})
    if len(FP):
        def fe(arm, k):
            r = FP[(FP.arm == arm) & ((FP.lead.astype(str) == "full") if k == "full"
                                      else (pd.to_numeric(FP.ttg_s, errors="coerce") == k))]
            return f"{num(r.median_err_km.iloc[0]):.2f}" if len(r) else "n/a"
        E.append({
            "study": "v6", "id": "v6.openloop", "experiment": "v6 open loop (phase 8)", "family": "part D",
            "question": "How far off is each model's predicted drogue point, from entry and from the last ttg seconds?",
            "claim": "", "design": "open-loop footprint error by time to go (not paired with the hybrid's L)",
            "data": "03_open_loop/footprint_<arm>_seed<k>.csv",
            "result": "; ".join(f"{a}: from entry {fe(a, 'full')} km, last 240 s {fe(a, 240)} km, last 30 s "
                                f"{fe(a, 30)} km" for a in ("R0", "r0_nojepa", "gru_direct", "r0_staged")),
            "status": "provisional", "verdict": "estimate", "drive_check": chk,
            "source": f"paper/ledger/provisional/v6/open_loop_footprint_ttg.csv ({nb} cell 19)", "caveats": cav})

    # ---- gates, power, flights
    ok = [g for g in gts if g["pass"] is True]
    E.append({
        "study": "v6", "id": "v6.gates", "experiment": "v6 phase 1 gates", "family": "checks",
        "question": "Do v6's flights reproduce the stored ones, and does the hybrid behave at its anchors?",
        "claim": "every phase 1 gate passes before any study flight",
        "design": "G1 re-flies stored R0 and r0_nojepa flights (E0 tolerance); G2 the L = 0 anchor against "
                  "mppi_filtered, bit for bit within a batch, and the no-blind reference; G3 the L = full anchor; G4 the "
                  "hand-off state; G5 a smoke of the staged prober",
        "data": "01_checks/G1-G5 (.json, .csv, .done) and their flights under 01_checks/G*_flights",
        "result": "; ".join(f"{g['gate']} {'pass' if g['pass'] else 'FAIL' if g['pass'] is False else 'missing'} "
                            f"({g['time']} UTC, {g['git_commit']})" for g in gts)
                  + ("; the first session stopped on " + "; ".join(
                      f"{s['trigger']} ({s['fired_utc'] + ' UTC, 00_study/logs/failures.log; ' if s['fired_utc'] else ''}"
                      f"archived as {s['file']})" for s in stp)
                     + ", fixed in 3e68df8 before any study flight (plan_v6 section 9)" if stp else ""),
        "met": len(ok) == len(GATES), "status": "official",
        "verdict": "supported" if len(ok) == len(GATES) else "contradicted",
        "drive_check": "read from Drive as written", "source": f"{FOLDER}/01_checks/G1.json … G5.json",
        "caveats": "; ".join(f"{', '.join(g['gate'] for g in gts if g['git_commit'] == c)} written at {c}"
                             for c in dict.fromkeys(g["git_commit"] for g in gts))
                   + " (the study config's pin is a287b47c29; the GPU sessions after the fix ran 3e68df8515)"})
    P = read_table("power_check")
    if len(P):
        E.append({
            "study": "v6", "id": "v6.power", "experiment": "v6 power check", "family": "checks",
            "question": "Before the flights: what can 5 seeds detect, and is part D's κ identifiable?",
            "claim": "", "design": "from the stored A256 flights (plan_v6 section 4d, gate 5)",
            "data": "the stored 4.5 g flights",
            "result": "; ".join(f"{r['quantity']}: {num(r['value']):.3f}" for r in P.to_dict("records")
                                if _power_key(r["quantity"]) in ("delta_full", "mde_delta", "mde_kappa",
                                                                 "partA_halfwidth", "gbar_full")),
            "status": "provisional", "verdict": "estimate", "drive_check": chk,
            "source": f"paper/ledger/provisional/v6/power_check.csv ({nb} cell 9)", "caveats": cav})
    if len(inv):
        miss = inv[inv.status != "complete"]
        E.append({
            "study": "v6", "id": "v6.flights", "experiment": "v6 flights on Drive", "family": "checks",
            "question": "Are all of v6's planned flights on Drive?",
            "claim": "every planned flight is on Drive",
            "design": "the Drive listing against 00_study/status.json's job list",
            "data": f"{int(inv.results.sum()):,} of {int(np.nansum(inv.expected)):,} result files",
            "result": ("missing or partial: " + "; ".join(f"phase {r.phase} {r.suite} {r.arm} {r.load}: {r.results} of "
                                                          f"{int(r.expected)}" for r in miss.itertuples())
                       if len(miss) else "complete"),
            "met": not len(miss), "status": "official" if not len(miss) else "pending",
            "verdict": "supported" if not len(miss) else "open", "drive_check": "the Drive listing",
            "source": f"{FOLDER}/04_flights/results; {FOLDER}/00_study/status.json",
            "caveats": "phase 7 (secondary horizon arms) did not finish; nothing in parts A-C or part D's primary "
                       "decision needs its missing flights" if len(miss) else ""})
    return E


# ============================================================================
# LEDGER.md (section 1.8)
# ============================================================================
def render(inv: pd.DataFrame, gts: List[dict], stp: List[dict], m: dict, cur: dict, md_table) -> List[str]:
    L = ["### 1.8 v6 (objective or recipe): flights, gates and the provisional layer", ""]
    if not len(inv):
        return L + [f"`{FOLDER}` not found on Drive.", ""]
    sj = inv.attrs.get("status_json", {})
    L += [f"v6's own flights on Drive (`{FOLDER}/04_flights`) against the GPU notebook's job list "
          f"(`00_study/status.json`, written {sj.get('time')} UTC at a session's start: its own 'done' counts are as of "
          f"then): **{int(inv.results.sum()):,} of {int(np.nansum(inv.expected)):,} result files**. v6 also reads v5's "
          "stored 4.5 g flights and v4's and v5's models (read only).", "",
          md_table(inv.assign(expected=inv.expected.map(lambda x: "" if pd.isna(x) else int(x)),
                              status_json_done=inv.status_json_done.map(lambda x: "" if pd.isna(x) else int(x))),
                   ["phase", "suite", "arm", "load", "expected", "results", "telemetry", "seeds", "status",
                    "status_json_done", "newest_utc"]), ""]
    L += ["Phase 1 gates (`01_checks`, read as written):", "",
          md_table(pd.DataFrame([{k: g[k] for k in ("gate", "pass", "time", "git_commit", "n", "done_file")}
                                 for g in gts]), ["gate", "pass", "time", "git_commit", "n", "done_file"]), ""]
    if stp:
        L += ["Stopped sessions: " + "; ".join(f"{s['trigger']} at {s['fired_utc'] or '?'} UTC "
                                              f"(`00_study/logs/failures.log`; archived as `{s['file']}`)" for s in stp)
              + ".", ""]
    if m:
        c = m.get("compared_with") or {}
        L += [f"**Provisional layer** (`paper/ledger/provisional/v6`): `{ANALYSIS_NB}` at "
              f"`{str(m.get('analysis_commit', ''))[:10]}` ({BRANCH}), unchanged, run with nbclient from "
              f"{m.get('run_started_utc')} to {m.get('run_finished_utc')} UTC on the flights on Drive (read only; the "
              f"Drive listing before and after the run is identical: {m.get('drive_unchanged', 'not checked')}). It read "
              f"{m.get('v6_results')} v6 flight results. {len(m.get('tables', []))} tables, the summary and the "
              f"executed notebook ({m.get('cells')} cells, errors in cells {m.get('cells_with_errors') or 'none'})."
              + (f" Against the study's own run of the same notebook on 2026-12-05: {c.get('same')} of "
                 f"{len(c.get('tables', {}))} tables equal cell for cell"
                 + (f"; differ: {', '.join(c.get('differ', []))}" if c.get("differ") else "") + "." if c else "")
              + (f" **{cur['note']}.**" if cur.get("note") else ""), ""]
    else:
        L += ["**Provisional layer:** not yet written (`python -m paper.ledger_v6 stage ...`).", ""]
    return L


# ============================================================================
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="v6 in the ledger: stage one run of v6's analysis notebook")
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("stage", help="copy one run of the analysis notebook into paper/ledger/provisional/v6")
    s.add_argument("src", help="the notebook's output folder (JEPA_V6_ANALYSIS_OUT)")
    s.add_argument("executed", help="the executed notebook")
    s.add_argument("--compare", help="another run's output folder to compare with, table by table")
    s.add_argument("--drive", help="the Drive root, to count the v6 flight results the run read")
    s.add_argument("--meta", help="a JSON file with the run's facts (commit, times, how it was run)")
    a = ap.parse_args(argv)
    extra = json.loads(Path(a.meta).read_text(encoding="utf-8")) if a.meta else {}
    m = stage(Path(a.src), Path(a.executed), Path(a.compare) if a.compare else None,
              Path(a.drive) if a.drive else None, extra)
    c = m.get("compared_with") or {}
    log(f"staged {len(m['tables'])} tables and the executed notebook into {PROV6}"
        + (f"; against {c.get('folder')}: {c.get('same')} same, differ {c.get('differ')}, missing {c.get('missing')}"
           if c else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
