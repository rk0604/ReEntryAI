"""
paper/ledger_entries.py

The ledger's step 3: one entry per experiment, v1 to v6 and the legacy RL policies (v6: paper/ledger_v6.py). Each number is recomputed
from the per-flight records with the frozen analysis's statistics and random streams (the reproduction gate,
ledger_gate.py, shows this code reproduces the published headlines) and compared, cell by cell, with the
study's own tables on Drive. An entry gives the question, the design as the frozen code runs it, what exists on
Drive, the result with its interval and source, its status, caveats, and a verdict on its claim:

    supported      the pre-registered criterion is met
    contradicted   the data point the other way: the interval excludes zero against the claim, or a check fails
    not supported  decided on complete data, the criterion is not met, and nothing points the other way
    open           flights missing or incomplete (not run, pending), or no per-flight record to recompute from
    estimate       a pre-registered estimate or a descriptive result: no pass/fail claim

    v3_entries     analyze_v3 at f0094aa6: C1-C7 and the bridge to v2
    v4_entries     analyze_v4 at 25658086: RQ1 P1-P6 (gap decomposition), RQ2 L1-L3 (load curve), RQ3 A1-A8 and
                   B1-B3 (ablations; the size curve), R0-check, M (mechanism), case 10, the ensemble re-score
    v5_entries     analyze_v5 at f4503a7: RQ1 G1-G7 (E1/E2 and the explore arms), RQ2 J (E3), RQ3 R (E4),
                   RQ4 Q1-Q3 (ORB-1), DS1, AS1, RQ5 timing, the legacy policies re-flown
    early_entries  v1 (the executed notebook), v2 (closed_loop.csv, decision_criteria.csv), the legacy RL
                   policies' own evaluations (ReEntryAI/data)
    run            everything: {"entries", "criteria", "details", "cells", "boot"}
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import zlib
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from paper import ledger_gate as GATE
from paper import ledger_inventory as INV
from paper import ledger_io as IO
from paper import ledger_stats as ST
from paper import ledger_v6 as V6

G, OWN = GATE.G, GATE.OWN
ATM_LAB = {"nominal": "nominal", "mismatch": "thin ×0.88", "mismatch_high": "dense ×1.12",
           "out_of_range": "×0.78 / L/D ×0.80", "all": "pooled"}
VERDICTS = ("supported", "contradicted", "not supported", "open", "estimate")
ENTRY_COLS = ["study", "id", "experiment", "family", "question", "claim", "design", "data", "result", "headline",
              "value", "ci_lo", "ci_hi", "p", "p_holm", "seeds_holding", "met", "status", "verdict", "drive_check",
              "source", "caveats"]
NAN = float("nan")


# ============================================================================
# Shared machinery
# ============================================================================
class Boot:
    """ST.hboot with the frozen key -> random stream rule (crc32 of '<stream>|<atm>'), cached on disk by the key
    and a hash of the inputs, so a re-run costs only what changed."""

    def __init__(self, path: Path, n_boot: int, cache: Optional[dict] = None, counts: Optional[dict] = None):
        self.path, self.n_boot = Path(path), int(n_boot)
        if cache is None:
            try:
                cache = pd.read_pickle(self.path) if self.path.exists() else {}
            except Exception:                               # a torn cache is rebuilt, never trusted
                cache = {}
        self.cache = cache
        self.counts = counts if counts is not None else {"computed": 0, "reused": 0}

    computed = property(lambda self: self.counts["computed"])
    reused = property(lambda self: self.counts["reused"])

    def at(self, n_boot: int) -> "Boot":
        """The same cache at another study's resample count (the count is part of every cache key)."""
        return self if int(n_boot) == self.n_boot else Boot(self.path, n_boot, self.cache, self.counts)

    def __call__(self, key: str, cubes: Sequence[np.ndarray], fn: str, atm: Optional[int] = None,
                 stream: Optional[str] = None, clustered: bool = False, seed: Optional[int] = None) -> dict:
        stream = stream or key
        h = hashlib.sha1(json.dumps([key, fn, self.n_boot, atm, stream, clustered, seed]).encode())
        for X in cubes:
            h.update(str(X.shape).encode())
            h.update(np.ascontiguousarray(X, dtype=np.float64).tobytes())
        h = h.hexdigest()
        if h in self.cache:
            self.counts["reused"] += 1
            return dict(self.cache[h])
        s = seed if seed is not None else ST.stream_seed(stream, atm)
        r = ST.hboot(list(cubes), fn, self.n_boot, s, atm=atm, clustered=clustered)
        self.cache[h] = r
        self.counts["computed"] += 1
        return dict(r)

    def v3(self, key: str, XA: np.ndarray, XB: np.ndarray, stat: str, seed: int, atm: Optional[int] = None) -> dict:
        """ST.hboot_v3 (analyze_v3.hboot: a fixed random seed per row, 17 pooled and 18-21 per atmosphere)."""
        fn = {"mean": "diff_mean", "median": "diff_median", "p90": "diff_p90"}[stat]
        r = self(key, [XA, XB], fn, atm=atm, seed=seed)
        return {k: r[k] for k in ("diff", "ci_lo", "ci_hi", "p_boot")}

    def save(self) -> None:
        pd.to_pickle(self.cache, self.path)


def fin(x) -> bool:
    try:
        return x is not None and np.isfinite(float(x))
    except (TypeError, ValueError):
        return False


def verdict(kind: str, met, status: str, ci=(NAN, NAN), sign: float = 1.0) -> str:
    """kind: test (a superiority claim, sign = the direction it claims), check (a property that holds or not),
    equivalence, estimate. status: met / not met / estimate / pending / not run / no records."""
    if status in ("pending", "not run", "no records", "not in this notebook"):
        return "open"
    if kind == "estimate":
        return "estimate"
    if met is True:
        return "supported"
    if met is None:
        return "open"
    if kind == "check":
        return "contradicted"
    lo, hi = ci
    if kind == "test" and fin(lo) and fin(hi) and ((sign > 0 and hi < 0) or (sign < 0 and lo > 0)):
        return "contradicted"
    return "not supported"


def status_of(met, status: Optional[str] = None) -> str:
    if status:
        return status
    return "estimate" if met is None else ("met" if met else "not met")


def drive_check(cells: pd.DataFrame, table: str, rows: Sequence[str]) -> str:
    """'T05 P2: 9 of 9 cells equal' or the differing cells, for the given rows of one compared table."""
    d = cells[(cells.table == table) & cells.row.isin(list(rows))]
    if not len(d):
        return f"{table}: no Drive row"
    bad = d[~d.equal]
    name = table.split(" ")[1] if " " in table else table
    what = f"{name} {', '.join(rows)}" if len(rows) <= 3 else f"{name} ({d.row.nunique()} rows)"
    if not len(bad):
        return f"{what}: {len(d)} of {len(d)} cells equal"
    return (f"{what}: {len(d) - len(bad)} of {len(d)} equal; differs in "
            + "; ".join(f"{r.row} {r.column} (Drive {r.drive}, ledger {r.ledger})" for r in bad.head(4).itertuples()))


def compare_rows(table: str, mine: pd.DataFrame, drive: pd.DataFrame, keys: List[str], decimals: Optional[int],
                 cols: Optional[Sequence[str]] = None, text_cols: Sequence[str] = ()) -> pd.DataFrame:
    """GATE.compare_cells on the columns both tables have (or cols), with text columns compared as strings and
    JSON lists (per_seed) compared element by element at the table's precision."""
    if not len(drive):
        return pd.DataFrame(columns=["table", "row", "column", "drive", "ledger", "equal"])
    cols = [c for c in (cols or drive.columns) if c not in keys and c in mine.columns and c in drive.columns]
    num = [c for c in cols if c not in text_cols and c != "per_seed"]
    out = [GATE.compare_cells(table, mine, drive, keys, num, decimals)] if num else []
    m, d = mine.set_index(keys), drive.set_index(keys)
    rows = []
    for c in [c for c in cols if c in text_cols or c == "per_seed"]:
        for idx in d.index:
            dv = d.at[idx, c]
            lv = m.at[idx, c] if idx in m.index else None
            if c == "per_seed":
                try:
                    a, b = json.loads(dv), json.loads(lv)
                    eq = len(a) == len(b) and all(abs(x - y) <= 0.5 * 10 ** -(decimals or 9) + 1e-12
                                                  for x, y in zip(a, b))
                except (TypeError, ValueError):
                    eq = (pd.isna(dv) and lv is None) or str(dv) == str(lv)
            else:
                eq = (str(dv) == str(lv)) or (pd.isna(dv) and (lv is None or (isinstance(lv, float) and np.isnan(lv))))
            rows.append({"table": table, "row": " | ".join(map(str, idx if isinstance(idx, tuple) else (idx,))),
                         "column": c, "drive": dv, "ledger": lv, "equal": bool(eq)})
    if rows:
        out.append(pd.DataFrame(rows))
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def _bool(v) -> Optional[bool]:
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return None
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    s = str(v).strip().lower()
    return True if s in ("true", "1", "1.0") else (False if s in ("false", "0", "0.0") else None)


def crit_cells(table: str, mine: pd.DataFrame, drive: pd.DataFrame, cols: Sequence[str],
               text_cols: Sequence[str] = ("measured", "question", "seeds_holding", "status"),
               bool_cols: Sequence[str] = ("met", "valid")) -> pd.DataFrame:
    """A criteria table (T05) against Drive's, unrounded: numbers to 1e-9, text exactly, flags as booleans."""
    rows = []
    m = mine.set_index("id")
    for r in drive.itertuples(index=False):
        r = r._asdict()
        i = r["id"]
        for c in cols:
            if c not in drive.columns:
                continue
            dv = r[c]
            lv = m.at[i, c] if (i in m.index and c in m.columns) else "(absent)"
            if c in bool_cols:
                eq = _bool(dv) == _bool(lv)
            elif c in text_cols:
                eq = (pd.isna(dv) and (lv is None or (isinstance(lv, float) and np.isnan(lv)))) or str(dv) == str(lv)
            else:
                eq = GATE.same_at(None if lv is None else lv, dv, None) if not isinstance(lv, str) else False
            rows.append({"table": table, "row": i, "column": c, "drive": dv, "ledger": lv, "equal": bool(eq)})
    for i in m.index.difference(pd.Index(drive.id)):
        rows.append({"table": table, "row": i, "column": "(row)", "drive": "(absent)", "ledger": "(present)",
                     "equal": False})
    return pd.DataFrame(rows)


def _ci_text(v, lo, hi, fmt="{:+.1f}", unit="") -> str:
    if not fin(v):
        return "n/a"
    return f"{fmt.format(v)}{unit} [{fmt.format(lo)}, {fmt.format(hi)}]" if fin(lo) and fin(hi) else f"{fmt.format(v)}{unit}"


def n_have(X: np.ndarray) -> Tuple[int, int]:
    return int(np.isfinite(X).sum()), int(X.size)


# ============================================================================
# v4 (analyze_v4 at 25658086)
# ============================================================================
V4_LAB = {"classical": "classical", "classical_oracle": "classical, knows density & mass",
          "mppi_nominal": "MPPI + nominal physics", "mppi_truth": "MPPI + true physics",
          "mppi_prior": "MPPI + v2's physics prior", "v2": "v2 ensemble", "v2single": "v2 single member",
          "v1": "v1 (fair budget)", "R0": "R0 (v2 recipe, 1 member)"}
V4_NON_TABLE_ARMS = ("diag_case10", "classical_E0a", "v1_v4run", "v2_v4run", "v2single_v4run", "E0c")
CL4, OR4 = ("classical", OWN), ("classical_oracle", OWN)
MN4, MNm4, MT4, MP4 = ("mppi_nominal", G), ("mppi_nominal", "matched"), ("mppi_truth", G), ("mppi_prior", G)
V2_4, V2m4, V2S4, V1_4, R0_4 = ("v2", G), ("v2", "matched"), ("v2single", G), ("v1", G), ("R0", G)
V4_RQ1 = [("P1", MN4, CL4), ("P2", V2_4, MN4), ("P3", MT4, V2_4), ("P4", OR4, CL4), ("P5", V2_4, MP4),
          ("total", V2_4, CL4), ("P1@matched", MNm4, CL4), ("P2@matched", V2m4, MNm4), ("total@matched", V2m4, CL4),
          ("truth-nominal", MT4, MN4)]
V4_LOAD_ARMS = [("v2", "matched"), ("v2", "3.5g"), ("v2", "4g"), ("v2", G), ("v2", "8g")]
METRIC = {"success5": ("success_5km", "diff_mean", 100.0), "success2": ("success_2km", "diff_mean", 100.0),
          "log_miss": ("log_miss", "paired_mean", 1.0)}
SCALED = ("diff", "ci_lo", "ci_hi", "ci90_lo", "ci90_hi")


def label4(arm: str, load: str = G) -> str:
    base = V4_LAB.get(arm, arm)
    return base if load in (G, OWN) else f"{base} @{load}"


def v4_comp(df, boot: Boot, name, a, b, metric, seeds, atms, cases) -> List[dict]:
    """analyze_v4.analyze.comp: A - B pooled and per atmosphere (stream '<name>|<a>|<b>|<metric>'), per-seed tests."""
    if not (GATE._present(df, a) and GATE._present(df, b)):
        return []
    col, fn, scale = METRIC[metric]
    XA, XB = GATE._cube4(df, a, col, seeds, atms, cases), GATE._cube4(df, b, col, seeds, atms, cases)
    ps = ST.per_seed_tests(XA, XB, list(seeds), "success" if metric.startswith("success") else "logmiss")
    rows = []
    for i, t in [(None, "all")] + list(enumerate(atms)):
        r = boot(f"{name}|{a}|{b}|{metric}", [XA, XB], fn, i)
        r = {k: (v * scale if k in SCALED else v) for k, v in r.items()}
        row = {"id": name, "a": label4(*a), "b": label4(*b), "metric": metric, "atmosphere": t, **r,
               "n_a": n_have(XA)[0], "n_b": n_have(XB)[0], "n_want": max(XA.size, XB.size)}
        if t == "all":
            k, n = ST.holds(ps, np.sign(r["diff"]) if fin(r["diff"]) and r["diff"] != 0 else 1.0)
            row.update({"seeds_holding": k, "n_seeds": n, "per_seed": json.dumps([round(p["diff"], 4) for p in ps])})
        rows.append(row)
    return rows


def v4_load_curve(main, atms) -> pd.DataFrame:
    """analyze_v4 T07: the load curve (classical, MPPI + nominal physics, v2 at each load)."""
    rows = []
    for al in [CL4, MN4, MNm4] + V4_LOAD_ARMS:
        d = main[(main.arm == al[0]) & (main.load == al[1])]
        if not len(d):
            continue
        for t, g in [("all", d)] + [(t, d[d.atmosphere == t]) for t in atms]:
            if not len(g):
                continue
            lim = pd.to_numeric(g.g_limit, errors="coerce") if "g_limit" in g else pd.Series(dtype=float)
            rows.append({"arm": label4(*al), "arm_key": al[0], "load": al[1], "atmosphere": t, "n": len(g),
                         "n_seeds": g.seed.nunique(), "g_limit_mean": float(lim.mean()) if lim.notna().any() else NAN,
                         "peak_g_mean": g.peak_g.mean(), "success5_%": 100 * g.success_5km.mean(),
                         "success2_%": 100 * g.success_2km.mean(), "log_miss_mean": g.log_miss.mean(),
                         "miss_median_km": g.miss_km.median()})
    return pd.DataFrame(rows)


def v4_ablations(df, boot: Boot, cfg, seeds, atms, cases, params: Dict[str, float], changes: Dict[str, str]):
    """analyze_v4 T08 / T09: every variant against its reference (A: R0, B: v1)."""
    cb = lambda al, col: GATE._cube4(df, al, col, seeds, atms, cases)
    rows, seed_rows = [], []
    for v in [v for v in cfg["variants"] if v != "R0"]:
        ref = R0_4 if v.startswith("A") else V1_4
        va = (v, G)
        if not (GATE._present(df, va) and GATE._present(df, ref)):
            rows.append({"variant": v, "reference": ref[0], "change": changes.get(v, v), "ran": False})
            continue
        XA, XB = cb(va, "log_miss"), cb(ref, "log_miss")
        r = boot(f"abl|{v}|log_miss", [XA, XB], "paired_mean")
        ps = ST.per_seed_tests(XA, XB, list(seeds), "logmiss")
        k, n = ST.holds(ps, 1.0 if v.startswith("A") else -1.0)
        row = {"variant": v, "reference": ref[0], "change": changes.get(v, v), "ran": True, "d_log_miss": r["diff"],
               "ci_lo": r["ci_lo"], "ci_hi": r["ci_hi"], "p_boot": r["p_boot"], "seeds_holding": k, "n_seeds": n,
               "geo_miss_ratio": math.exp(r["diff"]) if fin(r["diff"]) else NAN, "n_a": n_have(XA)[0],
               "n_b": n_have(XB)[0], "n_want": XA.size}
        for metric, col in (("success5", "success_5km"), ("success2", "success_2km")):
            rr = boot(f"abl|{v}|{metric}", [cb(va, col), cb(ref, col)], "diff_mean")
            row[f"d_{metric}_pp"], row[f"d_{metric}_ci_lo"], row[f"d_{metric}_ci_hi"] = (
                100 * rr["diff"], 100 * rr["ci_lo"], 100 * rr["ci_hi"])
            with np.errstate(all="ignore"):
                row[f"{metric}_%"] = 100 * float(np.nanmean(cb(va, col)))
        with np.errstate(all="ignore"):
            for col in ("peak_g", "rcs_fuel_kg"):
                row[f"{col}_mean"] = float(np.nanmean(cb(va, col)))
                row[f"{col}_mean_ref"] = float(np.nanmean(cb(ref, col)))
        if v.startswith("B") and GATE._present(df, R0_4):
            gc = boot(f"abl|{v}|gap_closed", [cb(V1_4, "log_miss"), XA, cb(R0_4, "log_miss")], "gap_closed")
            row.update({"gap_closed": gc["diff"], "gap_closed_ci_lo": gc["ci_lo"], "gap_closed_ci_hi": gc["ci_hi"]})
        row["params_per_member"] = params.get(v, NAN)
        rows.append(row)
        for p in ps:
            with np.errstate(all="ignore"):
                si = list(seeds).index(p["seed"]) if p["seed"] in list(seeds) else None
                seed_rows.append({"variant": v, "reference": ref[0], "seed": p["seed"], "d_log_miss": p["diff"],
                                  "sign_test_p": p["p"], "a_wins": p["a_wins"], "nonties": p["nonties"],
                                  "success5_%": 100 * float(np.nanmean(cb(va, "success_5km")[si])) if si is not None
                                  else NAN,
                                  "success2_%": 100 * float(np.nanmean(cb(va, "success_2km")[si])) if si is not None
                                  else NAN})
    t08 = pd.DataFrame(rows)
    ran = [i for i, r in enumerate(rows) if r.get("ran") and fin(r.get("p_boot", NAN))]
    t08["p_holm"] = NAN
    if ran:
        for i, pa in zip(ran, ST.holm([rows[i]["p_boot"] for i in ran])):
            t08.loc[i, "p_holm"] = pa
    return t08, pd.DataFrame(seed_rows)


def v4_criteria(cfg, df, main, t04, t06, t07, t08, mech, seeds, atms, cases) -> pd.DataFrame:
    """analyze_v4.criteria (T05), line for line: the same measured text, decisions and Holm families."""
    rows = []
    g_mean = main.groupby(["arm", "load", "atmosphere"]).peak_g.mean()

    def row(id_, family_, q, measured, met, value=NAN, ci=(NAN, NAN), p=None, holding=None, valid=None):
        rows.append({"id": id_, "family": family_, "question": q, "measured": measured, "value": value,
                     "ci_lo": ci[0], "ci_hi": ci[1], "p": p, "p_holm": None, "seeds_holding": holding,
                     "met": met, "valid": valid})

    def g(id_, metric="success5", atm="all"):
        if not len(t04):
            return None
        r = t04[(t04.id == id_) & (t04.metric == metric) & (t04.atmosphere == atm)]
        return r.iloc[0] if len(r) else None

    def per_atm(id_, metric="success5"):
        return ", ".join(f"{ATM_LAB[t]} {r['diff']:+.1f} [{r['ci_lo']:+.1f}, {r['ci_hi']:+.1f}]"
                         for t in atms if (r := g(id_, metric, t)) is not None)

    def seeds_ok(r):
        return int(r["seeds_holding"]) >= max(1, int(r["n_seeds"]) - 1)

    r = g("P1")
    row("P1", "RQ1", "How much does the planner add? (MPPI + nominal physics − classical)",
        "not run" if r is None else f"success@5km {r['diff']:+.1f} pp [{r['ci_lo']:+.1f}, {r['ci_hi']:+.1f}] pooled; "
        + per_atm("P1"), None, *(() if r is None else (r["diff"], (r["ci_lo"], r["ci_hi"]))))
    for id_, q in (("P2", "Does the learned model add beyond the planner? (v2 − MPPI + nominal physics)"),
                   ("P5", "Do the learned corrections matter? (v2 − MPPI + v2's physics prior)")):
        r = g(id_)
        if r is None:
            row(id_, "RQ1", q, "not run", False)
            continue
        met = r["diff"] > 0 and r["ci_lo"] > 0 and seeds_ok(r)
        hs = f"{int(r['seeds_holding'])}/{int(r['n_seeds'])}"
        row(id_, "RQ1", q, f"success@5km {r['diff']:+.1f} pp [{r['ci_lo']:+.1f}, {r['ci_hi']:+.1f}], holds in "
            f"{hs} seeds", met, r["diff"], (r["ci_lo"], r["ci_hi"]), r["p_boot"], hs)
    rs = {t: g("P3", "success5", t) for t in atms}
    if all(v is not None for v in rs.values()):
        ok = all(-cfg["equiv_pp"] < v["ci90_lo"] and v["ci90_hi"] < cfg["equiv_pp"] for v in rs.values())
        row("P3", "RQ1", "Is v2's model close to a perfect one? (MPPI + true physics − v2, equivalent within ±5 pp)",
            ", ".join(f"{ATM_LAB[t]} {v['diff']:+.1f} (90% [{v['ci90_lo']:+.1f}, {v['ci90_hi']:+.1f}])"
                      for t, v in rs.items()), ok)
    else:
        row("P3", "RQ1", "Is v2's model close to a perfect one?", "not run", False)
    q4 = ("Does the classical controller suffer from its model? (knowing true density & mass − classical; a lower "
          "bound: its predictor keeps the nominal L/D)")
    r = g("P4")
    if r is None:
        row("P4", "RQ1", q4, "not run", False)
    else:
        row("P4", "RQ1", q4, f"success@5km {r['diff']:+.1f} pp [{r['ci_lo']:+.1f}, {r['ci_hi']:+.1f}]; " + per_atm("P4"),
            r["diff"] > 0 and r["ci_lo"] > 0, r["diff"], (r["ci_lo"], r["ci_hi"]), r["p_boot"])
    if len(t06):
        parts = []
        for load in (G, "matched"):
            for metric in ("success5", "log_miss"):
                x = t06[(t06.load == load) & (t06.metric == metric) & (t06.atmosphere == "all")]
                if len(x):
                    x = x.iloc[0]
                    parts.append(f"{metric} @{load}: planner {x.planner_share:.2f} [{x.planner_share_ci_lo:.2f}, "
                                 f"{x.planner_share_ci_hi:.2f}], model {x.model_share:.2f} [{x.model_share_ci_lo:.2f}, "
                                 f"{x.model_share_ci_hi:.2f}]")
        row("P6", "RQ1", "Decomposition: planner and model shares of the classical → v2 gap", "; ".join(parts), None)
    else:
        row("P6", "RQ1", "Decomposition", "not run", None)
    l1 = None
    if GATE._present(df, V2m4) and GATE._present(df, CL4):
        gaps = {t: g_mean.get(("v2", "matched", t), NAN) - g_mean.get(("classical", "own", t), NAN) for t in atms}
        l1 = all(np.isfinite(v) and v <= cfg["l1_tol_g"] for v in gaps.values())
        row("L1", "RQ2", "Is the matched arm really matched? (v2@matched mean peak g ≤ classical's + 0.1 g)",
            ", ".join(f"{ATM_LAB[t]} {v:+.2f} g" for t, v in gaps.items()), l1)
    else:
        row("L1", "RQ2", "Is the matched arm really matched?", "not run", False)
    r = g("total@matched")
    if r is None:
        row("L2", "RQ2", "Does v2 beat classical at matched load?", "not run", False)
    else:
        worse = [t for t in atms if (rr := g("total@matched", "success5", t)) is not None and rr["ci_hi"] < 0]
        met = r["diff"] > 0 and r["ci_lo"] > 0 and seeds_ok(r) and not worse
        hs = f"{int(r['seeds_holding'])}/{int(r['n_seeds'])}"
        row("L2", "RQ2", "Does v2 beat classical at matched load? (v2@matched − classical)",
            f"success@5km {r['diff']:+.1f} pp [{r['ci_lo']:+.1f}, {r['ci_hi']:+.1f}], holds in {hs} seeds; "
            f"classical significantly better in: {', '.join(worse) if worse else 'none'}"
            + ("" if l1 else " (FLAGGED: L1 not met, the comparison is not load-matched)"),
            met, r["diff"], (r["ci_lo"], r["ci_hi"]), r["p_boot"], hs, valid=l1)
    lc = t07[(t07.atmosphere == "all") & (t07.arm_key == "v2")] if len(t07) else t07
    row("L3", "RQ2", "What does load buy? (v2: success@5km and mean log miss against mean peak g)",
        "; ".join(f"{x.load}: {x.peak_g_mean:.2f} g, {x['success5_%']:.1f}%, log miss {x.log_miss_mean:.2f}"
                  for _, x in lc.iterrows()) or "not run", None)
    for _, x in t08.iterrows():
        v = x.variant
        if not x.get("ran", False):
            row(v, "RQ3", f"{'Necessary' if v.startswith('A') else 'Sufficient'}: {x.change}", "not run", False)
            continue
        k, n = int(x.seeds_holding), int(x.n_seeds)
        if v.startswith("A"):
            met = x.d_log_miss > 0 and x.ci_lo > 0 and k >= max(1, n - 1)
            meas = (f"log miss vs R0 {x.d_log_miss:+.3f} [{x.ci_lo:+.3f}, {x.ci_hi:+.3f}] (×{x.geo_miss_ratio:.2f} "
                    f"geometric-mean miss), holds in {k}/{n} seeds")
        else:
            met = x.d_log_miss < 0 and x.ci_hi < 0 and k >= max(1, n - 1)
            gc = x.get("gap_closed", NAN)
            own = bool(np.isfinite(gc) and gc >= cfg["gap_closed_min"] and x.get("gap_closed_ci_lo", NAN) > 0)
            meas = (f"log miss vs v1 {x.d_log_miss:+.3f} [{x.ci_lo:+.3f}, {x.ci_hi:+.3f}], holds in {k}/{n} seeds; "
                    f"gap closed {gc:.2f} [{x.get('gap_closed_ci_lo', NAN):.2f}, {x.get('gap_closed_ci_hi', NAN):.2f}]"
                    f" -> {'sufficient on its own' if own else 'not sufficient on its own'}")
        row(v, "RQ3", f"{'Necessary' if v.startswith('A') else 'Sufficient'}: {x.change}", meas, met, x.d_log_miss,
            (x.ci_lo, x.ci_hi), x.p_boot, f"{k}/{n}")
    if GATE._present(df, R0_4) and GATE._present(df, V2S4):
        with np.errstate(all="ignore"):
            d = {t: 100 * (np.nanmean(GATE._cube4(df, R0_4, "success_5km", seeds, atms, cases)[:, i])
                           - np.nanmean(GATE._cube4(df, V2S4, "success_5km", seeds, atms, cases)[:, i]))
                 for i, t in enumerate(atms)}
        row("R0-check", "check", "Does retraining reproduce v3's v2single? (R0 − v2single within ±3 pp per atmosphere)",
            ", ".join(f"{ATM_LAB[t]} {v:+.1f} pp" for t, v in d.items()),
            all(np.isfinite(v) and abs(v) <= cfg["r0_check_pp"] for v in d.values()))
    else:
        row("R0-check", "check", "Does retraining reproduce v3's v2single?", "not run", False)
    if mech.get("rho") is not None and np.isfinite(mech["rho"]):
        row("M", "RQ3", "Mechanism: does open-loop error predict closed-loop log miss across the 15 models?",
            f"Spearman rho {mech['rho']:+.2f} [{mech['ci_lo']:+.2f}, {mech['ci_hi']:+.2f}] over {mech['n_models']} models "
            f"(open loop at {cfg['mechanism_ttg_s']} s, test split)", None, mech["rho"], (mech["ci_lo"], mech["ci_hi"]))
    else:
        row("M", "RQ3", "Mechanism: open-loop error vs closed-loop log miss", "not run", None)
    for fam, ids in (("RQ1", ("P2", "P4", "P5")), ("RQ2", ("L2",)),
                     ("RQ3", tuple(v for v in cfg["variants"] if v != "R0"))):
        idx = [i for i, r in enumerate(rows) if r["id"] in ids and r["p"] is not None and np.isfinite(r["p"])]
        if idx:
            for i, pa in zip(idx, ST.holm([rows[i]["p"] for i in idx])):
                rows[i]["p_holm"] = pa
                rows[i]["met"] = bool(rows[i]["met"] and pa < 0.05)
    return pd.DataFrame(rows)


def v4_case10(df, case: int) -> pd.DataFrame:
    """analyze_v4.case10_table, part 'by_arm' (the per-flight 'diag' part needs the decision-log telemetry)."""
    d = df[(df.case == case) & (df.mppi_rep <= 0)]
    rows = []
    for (arm, load, t), g in d.groupby(["arm", "load", "atmosphere"]):
        rows.append({"part": "by_arm", "arm": arm, "load": load, "atmosphere": t, "n": len(g),
                     "success5_%": 100 * g.success_5km.mean(), "miss_median_km": g.miss_km.median()})
    return pd.DataFrame(rows)


def v4_ensemble(df, boot: Boot, seeds, atms, cases) -> pd.DataFrame:
    """analyze_v4.ensemble_rescore (T13): v2 ensemble − v2 single member with the v4 metrics."""
    if not (GATE._present(df, V2_4) and GATE._present(df, V2S4)):
        return pd.DataFrame()
    rows = []
    for metric, col, fn, sc in (("log_miss", "log_miss", "paired_mean", 1.0),
                                ("success2", "success_2km", "diff_mean", 100.0),
                                ("success5", "success_5km", "diff_mean", 100.0)):
        XA, XB = (GATE._cube4(df, al, col, seeds, atms, cases) for al in (V2_4, V2S4))
        for i, t in [(None, "all")] + list(enumerate(atms)):
            r = boot(f"ens|{metric}", [XA, XB], fn, i)
            rows.append({"metric": metric, "atmosphere": t, "diff": r["diff"] * sc, "ci_lo": r["ci_lo"] * sc,
                         "ci_hi": r["ci_hi"] * sc, "p_boot": r["p_boot"]})
    return pd.DataFrame(rows)


V4_CLAIMS = {
    "P1": ("estimate", "What the MPPI planner adds over classical guidance when both use nominal physics", 1),
    "P2": ("test", "v2's learned model, not the planner, carries the gain: v2 beats MPPI with nominal physics", 1),
    "P3": ("equivalence", "v2's model is as good as the true physics for planning (within ±5 pp everywhere)", 1),
    "P4": ("test", "Classical guidance suffers from its model: knowing true density and mass helps it", 1),
    "P5": ("test", "v2's learned corrections matter: v2 beats MPPI with v2's own physics prior", 1),
    "P6": ("estimate", "How the classical → v2 gap splits between planner and model", 1),
    "L1": ("check", "v2 at the matched load flies at classical's peak g (within +0.1 g in every atmosphere)", 1),
    "L2": ("test", "v2 beats classical at the same load", 1),
    "L3": ("estimate", "What extra load buys v2", 1),
    "R0-check": ("check", "Retraining v2's recipe reproduces v3's v2single (within ±3 pp per atmosphere)", 1),
    "M": ("estimate", "Open-loop prediction error predicts closed-loop miss across the 15 models", 1),
}


def v4_experiment(i: str) -> str:
    if i in ("P1", "P2", "P3", "P4", "P5", "P6"):
        return "gap decomposition"
    if i.startswith("L"):
        return "load curve"
    if i.startswith("A7"):
        return "size curve"
    if i[:1] in "AB" and "_" in i:
        return "ablations"
    return {"M": "mechanism", "R0-check": "checks"}.get(i, "other")


def v4_entries(ctx: dict, boot: Boot, log=print) -> dict:
    df, cfg, mfile = ctx["df4"], ctx["cfg4"], ctx["mfile"]
    seeds, atms, cases = ctx["seeds4"], ctx["atm4"], ctx["cases4"]
    commit = ctx["commit4"][:8]
    main = df[~df.arm.isin(V4_NON_TABLE_ARMS) & (df.mppi_rep <= 0)]
    tab = lambda n: pd.read_csv(mfile("v4", f"05_analysis/tables/{n}.csv"))
    t04 = pd.DataFrame([r for nm, a, b in V4_RQ1 for m in ("success5", "log_miss")
                        for r in v4_comp(df, boot, nm, a, b, m, seeds, atms, cases)])
    log(f"  [entries] v4: T04 {len(t04)} rows")
    t07 = v4_load_curve(main, atms)
    var = {}
    for v in cfg["variants"]:
        p = mfile("v4", f"02_models/{v}/seed_0/variant.json")
        var[v] = IO.read_json(p) or {}
    params = {v: float((d.get("params") or {}).get("per_member", NAN)) for v, d in var.items()}
    changes = {v: d.get("change", v) for v, d in var.items()}
    t08, t09 = v4_ablations(df, boot, cfg, seeds, atms, cases, params, changes)
    log(f"  [entries] v4: T08 {int(t08.ran.sum())} variants")
    t05 = v4_criteria(cfg, df, main, t04, ctx["t06"], t07, t08, ctx["mech"], seeds, atms, cases)
    t08["met"] = [next((c["met"] for c in t05.to_dict("records") if c["id"] == v), None) for v in t08.variant]
    t11 = v4_case10(df, int(cfg["diag_case"]))
    t13 = v4_ensemble(df, boot, seeds, atms, cases)

    cells = [compare_rows("v4 T04", t04, tab("T04_rq1_paired_differences"), ["id", "metric", "atmosphere"], 4,
                          text_cols=("a", "b")),
             compare_rows("v4 T07", t07, tab("T07_load_curve"), ["arm_key", "load", "atmosphere"], 4,
                          text_cols=("arm",)),
             compare_rows("v4 T08", t08, tab("T08_ablations"), ["variant"], 4, text_cols=("reference", "change")),
             compare_rows("v4 T09", t09, tab("T09_ablations_per_seed"), ["variant", "seed"], 4,
                          text_cols=("reference",)),
             crit_cells("v4 T05", t05, tab("T05_criteria"),
                        ["question", "measured", "value", "ci_lo", "ci_hi", "p", "p_holm", "seeds_holding", "met",
                         "valid"]),
             compare_rows("v4 T11", t11, tab("T11_case10_diagnosis").query("part == 'by_arm'"),
                          ["part", "arm", "load", "atmosphere"], None, cols=["n", "success5_%", "miss_median_km"]),
             compare_rows("v4 T13", t13, tab("T13_ensemble_rescore"), ["metric", "atmosphere"], 4)]
    cells = pd.concat([c for c in cells if len(c)], ignore_index=True)

    # ---- entries ----
    def comp_row(id_, metric="success5", atm="all"):
        r = t04[(t04.id == id_) & (t04.metric == metric) & (t04.atmosphere == atm)]
        return r.iloc[0] if len(r) else None

    n_seeds = len(seeds)
    grid = f"{len(cases)} cases × {len(atms)} atmospheres × seeds {list(seeds)}"
    boot_txt = (f"paired hierarchical bootstrap (seeds, then cases within each atmosphere; {cfg['n_boot']:,} "
                "resamples; stream = crc32 of the comparison key and atmosphere)")
    src = (f"v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at {commit} (analyze.comp, criteria); "
           "Drive tables T04, T05")
    cav_all = ("v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss "
               "difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and "
               "v2single.")
    E: List[dict] = []
    for c in t05.to_dict("records"):
        i = c["id"]
        kind, claim, sign = V4_CLAIMS.get(i, ("test", "", 1))
        rid = [i]
        if i[:1] in "AB" and "_" in i:
            nec = i.startswith("A")
            kind, sign = "test", (1 if nec else -1)
            ch = changes.get(i, i)
            claim = (f"Necessary: removing '{ch}' from v2's recipe (R0) makes it miss more" if nec else
                     f"Sufficient: adding '{ch}' to v1 makes it miss less")
            x = t08[t08.variant == i].iloc[0]
            design = (f"{i} against {'R0 (v2 recipe, 1 member)' if nec else 'v1'} at 4.5 g, {grid}; mean paired "
                      f"difference of ln(miss) (variant − reference), {boot_txt}, stream 'abl|{i}|log_miss'; met: "
                      + ("> 0 with the 95% interval above 0" if nec else "< 0 with the 95% interval below 0")
                      + " and the same sign in at least n−1 seeds (per-seed sign tests), and Holm p < 0.05 over the "
                      "13 variants" + ("" if nec else f"; gap closed = (v1 − {i}) / (v1 − R0), 'sufficient on its own' "
                                                      f"when ≥ {cfg['gap_closed_min']} with its interval above 0"))
            data = (f"{int(x.n_a)} of {int(x.n_want)} variant flights, {int(x.n_b)} reference; "
                    f"{params.get(i, NAN):,.0f} parameters per member")
            check = drive_check(cells, "v4 T05", rid) + "; " + drive_check(cells, "v4 T08", rid)
        elif i in ("P1", "P2", "P3", "P4", "P5", "L2"):
            cid = {"L2": "total@matched"}.get(i, i)
            r = comp_row(cid)
            a, b = next((a, b) for nm, a, b in V4_RQ1 if nm == cid)
            rule = {"P1": "estimate (no pass/fail)",
                    "P2": "met: > 0, 95% interval above 0, same sign in ≥ n−1 seeds, Holm p < 0.05 in RQ1 (P2, P4, P5)",
                    "P5": "met: > 0, 95% interval above 0, same sign in ≥ n−1 seeds, Holm p < 0.05 in RQ1 (P2, P4, P5)",
                    "P4": "met: > 0 with the 95% interval above 0, Holm p < 0.05 in RQ1 (P2, P4, P5)",
                    "P3": f"met: every atmosphere's 90% interval inside ±{cfg['equiv_pp']:g} pp (equivalence)",
                    "L2": "met: > 0, 95% interval above 0, same sign in ≥ n−1 seeds, classical not significantly "
                          "better in any atmosphere, Holm p < 0.05 (RQ2); valid only if L1 holds"}[i]
            design = (f"{label4(*a)} − {label4(*b)}, success@5km in pp, {grid} (deterministic arms flown once, repeated "
                      f"over seeds); {boot_txt}, stream '{cid}|{a}|{b}|success5'; per-seed McNemar tests; {rule}")
            data = (f"{int(r.n_a)} of {int(r.n_want)} flights of A, {int(r.n_b)} of B" if r is not None
                    else "an arm is missing")
            check = drive_check(cells, "v4 T05", rid) + "; " + drive_check(cells, "v4 T04", [f"{cid} | success5 | all"])
        elif i == "P6":
            design = ("T06: the classical → v2 gap at 4.5 g and at the matched load, split into planner (MPPI + nominal "
                      "physics − classical) and model (v2 − MPPI + nominal physics); shares with intervals from one "
                      f"shared resample stream per load and metric ('gap|<load>|<metric>'), {cfg['n_boot']:,} resamples")
            data = f"v2, MPPI + nominal physics, classical: {grid}"
            check = drive_check(cells, "v4 T05", rid) + "; T06: in the reproduction gate (340 of 340 cells equal)"
        elif i in ("L1", "L3"):
            design = ("L1: mean peak g of v2 at the matched limit (classical's own peak g per condition) minus "
                      "classical's, per atmosphere; met when ≤ +0.1 g in all four" if i == "L1" else
                      "T07: v2 at the matched limit and at 3.5, 4, 4.5 and 8 g (8 g: v3, seed 0), with classical and "
                      "MPPI + nominal physics: mean peak g, success@5km and @2km, mean log miss, median miss")
            data = f"{int((main.arm == 'v2').sum()):,} v2 flights over {main[main.arm == 'v2'].load.nunique()} loads"
            check = drive_check(cells, "v4 T05", rid) + ("; " + drive_check(cells, "v4 T07", [f"v2 | {l} | all" for l in
                                                         ("matched", "3.5g", "4g", "4.5g", "8g")]) if i == "L3" else "")
        elif i == "R0-check":
            design = ("success@5km of R0 (v2's recipe retrained with one member) minus v3's v2single, per atmosphere, "
                      f"{grid}; met when |difference| ≤ {cfg['r0_check_pp']:g} pp in all four")
            data = "R0 and v2single at 4.5 g"
            check = drive_check(cells, "v4 T05", rid)
        elif i == "M":
            design = (f"Spearman ρ across R0, the 13 variants and v1 between the open-loop median landing-point error "
                      f"(test split, {cfg['mechanism_ttg_s']} s to go; 03_open_loop) and the closed-loop mean log miss, "
                      f"each averaged over seeds; interval by resampling seeds ({cfg['n_boot']:,} resamples, stream "
                      "crc32('mechanism'))")
            data = f"{ctx['mech']['n_models']} models × {n_seeds} seeds"
            check = drive_check(cells, "v4 T05", rid) + "; T10 and ρ: in the reproduction gate"
        else:
            design, data, check = "", "", drive_check(cells, "v4 T05", rid)
        st = status_of(c["met"], "not run" if c["measured"] == "not run" else None)
        E.append({"study": "v4", "id": i, "experiment": v4_experiment(i), "family": c["family"], "question": c["question"],
                  "claim": claim, "design": design, "data": data, "result": c["measured"], "value": c["value"],
                  "ci_lo": c["ci_lo"], "ci_hi": c["ci_hi"], "p": c["p"], "p_holm": c["p_holm"],
                  "seeds_holding": c["seeds_holding"], "met": c["met"], "status": st,
                  "verdict": verdict(kind, c["met"], st, (c["ci_lo"], c["ci_hi"]), sign), "drive_check": check,
                  "source": src + (", T08" if i[:1] in "AB" and "_" in i else ""), "caveats": cav_all})
    # the size curve: R0 and the two size ablations
    a7 = t08[t08.variant.isin(["A7a_size_250k", "A7b_size_33k"])]
    if len(a7):
        met7 = [bool(m) for m in a7.met]
        E.append({"study": "v4", "id": "size", "experiment": "size curve", "family": "RQ3",
                  "question": "How does v2's recipe degrade as the model shrinks? (R0 → about 250k → about 33k "
                              "parameters per member)",
                  "claim": "Model size matters: both smaller models miss more than R0",
                  "design": "A7a and A7b against R0, as in the ablations (paired log miss, Holm over the 13 variants)",
                  "data": "; ".join(f"{v}: {params.get(v, NAN):,.0f}" for v in ("R0", "A7a_size_250k", "A7b_size_33k"))
                          + " parameters per member",
                  "result": "; ".join(f"{x.variant} log miss {x.d_log_miss:+.3f} [{x.ci_lo:+.3f}, {x.ci_hi:+.3f}] "
                                      f"(×{x.geo_miss_ratio:.2f} miss), success@5km {x['success5_%']:.1f}% "
                                      f"({x.d_success5_pp:+.1f} pp)" for _, x in a7.iterrows()),
                  "value": NAN, "ci_lo": NAN, "ci_hi": NAN, "p": None, "p_holm": None, "seeds_holding": None,
                  "met": all(met7), "status": "met" if all(met7) else "not met",
                  "verdict": "supported" if all(met7) else "not supported",
                  "drive_check": drive_check(cells, "v4 T08", ["A7a_size_250k", "A7b_size_33k"]),
                  "source": src + ", T08; 02_models/<variant>/seed_0/variant.json (parameter counts)",
                  "caveats": cav_all + " Parameter counts are the frozen models' own records, not recounted."})
    # case 10
    c10 = t11[t11.arm.isin(["classical", "v2", "v2single", "mppi_nominal", "mppi_truth"])]
    if len(c10):
        pooled = c10.groupby(["arm", "load"]).apply(lambda g: pd.Series({"n": g.n.sum(), "s5": (g["success5_%"] * g.n).sum()
                                                                         / g.n.sum()}), include_groups=False)
        E.append({"study": "v4", "id": "case10", "experiment": "case 10", "family": "RQ4",
                  "question": f"Why do the learned planners fail on case {cfg['diag_case']}? (descriptive)",
                  "claim": f"Case {cfg['diag_case']} is a planner/model failure, not a test-set artefact (descriptive)",
                  "design": f"T11 part by_arm: every arm's success@5km and median miss on case {cfg['diag_case']}; part "
                            "diag: per diagnostic flight, where it separates from classical and what the planner "
                            "predicted (decision-log telemetry)",
                  "data": f"{int(t11.n.sum())} flights on the case; the diag part's telemetry was not re-read",
                  "result": "; ".join(f"{a}@{l} {r.s5:.0f}% of {int(r.n)}" for (a, l), r in pooled.iterrows()),
                  "headline": "success@5km on the case: " + ", ".join(
                      f"{a}@{l} {r.s5:.0f}% of {int(r.n)}" for (a, l), r in pooled.iterrows() if l in (G, OWN)),
                  "value": NAN, "ci_lo": NAN, "ci_hi": NAN, "p": None, "p_holm": None, "seeds_holding": None,
                  "met": None, "status": "estimate", "verdict": "estimate",
                  "drive_check": drive_check(cells, "v4 T11", list(t11.assign(k=t11.part + " | " + t11.arm + " | "
                                                                              + t11.load + " | " + t11.atmosphere).k)),
                  "source": "flights (by_arm, recomputed); T11 part diag (telemetry; Drive table only, not recomputed)",
                  "caveats": "The diagnostic half is reported from the Drive table, not recomputed."})
    if len(t13):
        r = t13[(t13.metric == "log_miss") & (t13.atmosphere == "all")].iloc[0]
        s = t13[(t13.metric == "success5") & (t13.atmosphere == "all")].iloc[0]
        E.append({"study": "v4", "id": "ensemble", "experiment": "ensemble re-score", "family": "secondary",
                  "question": "Does v2's 5-member ensemble beat a single member? (v3's C7 re-scored with v4's metrics)",
                  "claim": "The ensemble matters",
                  "design": f"v2 ensemble − v2 single member at 4.5 g, {grid}; paired log miss, success@2km and @5km; "
                            f"{boot_txt}, stream 'ens|<metric>'; an estimate (no pass/fail)",
                  "data": "v3's v2 and v2single flights at 4.5 g",
                  "result": f"log miss {r['diff']:+.3f} [{r.ci_lo:+.3f}, {r.ci_hi:+.3f}]; success@5km "
                            f"{s['diff']:+.1f} pp [{s.ci_lo:+.1f}, {s.ci_hi:+.1f}]",
                  "value": r["diff"], "ci_lo": r.ci_lo, "ci_hi": r.ci_hi, "p": r.p_boot, "p_holm": None,
                  "seeds_holding": None, "met": None, "status": "estimate", "verdict": "estimate",
                  "drive_check": drive_check(cells, "v4 T13", list(t13.metric + " | " + t13.atmosphere)),
                  "source": "v3 flights; analyze_v4.ensemble_rescore; T13", "caveats": ""})
    return {"entries": E, "criteria": t05.assign(study="v4"), "cells": cells,
            "details": {"v4_T04": t04, "v4_T07": t07, "v4_T08": t08, "v4_T09": t09, "v4_T11_by_arm": t11, "v4_T13": t13}}


# ============================================================================
# v5 (analyze_v5 at f4503a7)
# ============================================================================
V5_LAB = {"classical": "classical (v3)", "fnpeg": "FNPEG (Lu 2014)", "predguid": "PredGuid (Bairstow 2006)",
          "mppi_filtered": "MPPI + filtered physics", "v2single": "v2 single member", "v2": "v2 ensemble",
          "R0": "R0 (v2 recipe, 1 member)", "v1": "v1", "mppi_nominal": "MPPI + nominal physics",
          "mppi_truth": "MPPI + true physics", "fnpeg_180": "FNPEG |σ| ≤ 180°", "predguid_180": "PredGuid |σ| ≤ 180°",
          "fnpeg_oracle": "FNPEG, true parameters", "fnpeg_norelief": "FNPEG, no load relief",
          "mlp_direct": "MLP direct", "gru_direct": "GRU direct", "gru_pi": "GRU + PI prober",
          "r0_nojepa": "R0 without JEPA", "dagger_fnpeg": "DAgger (FNPEG expert)", "bcppo_fnpeg": "BC → PPO (FNPEG)",
          "ppo_hist": "PPO", "sac_hist": "SAC", "ppo_matched": "PPO, full sim"}            # analyze_v5.LAB
CL5, FN5, PG5 = ("classical", OWN), ("fnpeg", OWN), ("predguid", OWN)
MF5, V2S5, V2Sm5, R0_5 = ("mppi_filtered", G), ("v2single", G), ("v2single", "fnpeg_matched"), ("R0", G)
FN180, PG180, FNO, FNR = ("fnpeg_180", OWN), ("predguid_180", OWN), ("fnpeg_oracle", OWN), ("fnpeg_norelief", OWN)
V5_RQ1 = [("G1", V2S5, FN5), ("G2", V2S5, PG5), ("G4", V2Sm5, FN5), ("G5", V2S5, MF5), ("G6a", FN5, CL5),
          ("G6b", PG5, CL5), ("G7a", FN180, FN5), ("G7b", PG180, PG5), ("G7c", FNO, FN5), ("G7d", FNR, FN5),
          ("G7e", V2S5, FNR)]
ARMS_E3 = ("mlp_direct", "gru_direct", "gru_pi", "r0_nojepa")                       # models_v5.ARMS_E3
RL1, RL2 = tuple(INV.V5_RL_TIER1), tuple(INV.V5_RL_TIER2)                           # study_v5.RL_TIER1, RL_TIER2
DS1_COMPARISONS = (("D1", "v2single", "fnpeg"), ("D2", "v2single", "predguid"), ("D3", "v2single", "mppi_filtered"),
                   ("D4", "v2single", "classical")) + tuple((f"D-{a}", "v2single", a) for a in RL1)
AS1_COMPARISONS = (("A1", "v2single", "fnpeg"), ("A2", "v2single", "predguid"), ("A3", "v2single", "mppi_filtered"),
                   ("A4", "v2single", "classical")) + tuple((f"A-{a}", "v2single", a) for a in RL1)
DS1_FAMILY, AS1_FAMILY = ("D1", "D2"), ("A1", "A2")
V5_HOLM_FAMILIES = {"RQ1": ("G1", "G2", "G4", "G5"), "RQ2": tuple(f"J-{a}" for a in ARMS_E3),
                    "RQ3": tuple(f"R-{a}" for a in RL1), "RQ4": ("Q3a", "Q3b"), "DS1": DS1_FAMILY, "AS1": AS1_FAMILY}
LOAD_OK_G = 4.6                                                                     # benchmark_v5.LOAD_OK_G
BENCH = "StochasticEntrySim/configs/benchmark_v5"
# 4c4b011 (7311be7) appends the seed-level t-test to a comparison's measured text; stripped before comparing T05
T_CLAUSE = re.compile(r"; seed-level t \(\d+ seeds(, 90%)?\) \[[^\]]*\]( \(DISAGREES with the bootstrap\))?")
EMPTY_OL = ["model", "seed", "split", "ttg_s", "err_median_km", "err_p90_km", "n"]


def label5(arm: str, load: str = G) -> str:
    base = V5_LAB.get(arm, arm)
    return base if load in (G, OWN) else f"{base} @{load}"


def key_of(arm: str, load: str) -> str:
    return arm if load in (G, OWN) else f"{arm}@{load}"


def _b(v) -> bool:
    """analyze_v5._b."""
    return str(v).lower() in ("true", "1", "1.0")


def v5_flights_all(f3: Path, f4: Path, f5: Path, cfg: dict, cases: Sequence[int], e0b_failed: bool,
                   orb45: Dict[int, bool]) -> pd.DataFrame:
    """analyze_v5.load_flights_v5, every suite (GATE.v5_flights is its A256 part): v3's and v4's flights.csv read as
    the analysis read them (default parser), v5's as the result JSONs (round-trip parser). ORB-1's feasibility is the
    frozen suite's 4.5 g constant-bank flag, as the analysis set it; A256's flags feed only T02 and are not attached."""
    parts = []
    for f, src in ((f3, "v3"), (f4, "v4"), (f5, "v5")):
        d = pd.read_csv(f, low_memory=False, **({"float_precision": "round_trip"} if src == "v5" else {}))
        d["source"] = src
        parts.append(d)
    df = pd.concat(parts, ignore_index=True, sort=False)
    if "arm" not in df:
        df["arm"] = np.nan
    df["arm"] = df["arm"].where(df["arm"].notna(), df["controller"]).astype(str)
    if e0b_failed:
        df = df[~((df.source == "v3") & df.arm.isin(["v1", "v2", "v2single"]) & (df.load == G))]
        df["arm"] = df.arm.replace({"v1_v4run": "v1", "v2_v4run": "v2", "v2single_v4run": "v2single"})
    df["suite"] = df.get("suite", pd.Series(np.nan, index=df.index)).fillna("A256").astype(str)
    df["stage"] = df.get("stage", pd.Series(np.nan, index=df.index)).fillna("").astype(str)
    df.loc[df.source != "v5", "stage"] = df.loc[df.source != "v5", "source"]
    df["load"] = df["load"].fillna(OWN).astype(str).replace({"nan": OWN, "None": OWN})
    df["seed"] = pd.to_numeric(df["seed"], errors="coerce").fillna(-1).astype(int)
    df["mppi_rep"] = pd.to_numeric(df.get("mppi_rep"), errors="coerce").fillna(-1).astype(int)
    df["case"] = pd.to_numeric(df["case"], errors="coerce").astype(int)
    df["miss_km"] = pd.to_numeric(df["miss_km"], errors="coerce")
    df["peak_g"] = pd.to_numeric(df["peak_g"], errors="coerce")
    landed = df.outcome == "drogue"
    df["success_2km"] = landed & (df.miss_km < 2.0)
    df["success_5km"] = landed & (df.miss_km < 5.0)
    df["success_10km"] = landed & (df.miss_km <= 10.0)
    df["success_25km"] = landed & (df.miss_km < 25.0)
    df["success_5km_load"] = df.success_5km & (df.peak_g <= LOAD_OK_G)
    df["log_miss"] = np.log(df.miss_km.clip(lower=cfg["log_miss_floor_km"]))
    df["block"] = pd.to_numeric(df.get("block"), errors="coerce")
    df["target_index"] = pd.to_numeric(df.get("target_index"), errors="coerce")
    df["key"] = [key_of(a, l) for a, l in zip(df.arm, df.load)]
    pairs = {s: {(int(c), a) for c in cases for a in cfg[k]}
             for s, k in (("A256", "atmospheres"), ("DS1", "ds1_atmospheres"), ("AS1", "as1_vehicles"))}
    keep = np.ones(len(df), dtype=bool)
    for s, pr in pairs.items():
        keep &= (df.suite != s).to_numpy() | np.array([(c, a) in pr for c, a in zip(df.case, df.atmosphere)])
    df = df[keep].copy()
    feas = df.get("feasible", pd.Series(np.nan, index=df.index)).map(lambda v: np.nan if pd.isna(v) else _b(v))
    feas = feas.astype(object)
    is_o = (df.suite == "ORB1").to_numpy()
    feas[is_o] = [orb45.get(int(c)) for c in df.case[is_o]]
    df["feasible"] = feas.astype(object)
    return df.reset_index(drop=True)


def orb_paired(key: str, a, b, strata, n_boot: int) -> dict:
    """analyze_v5.orb_paired at f4503a7: each case one unit, cases resampled within training-seed strata (stream
    crc32(key)). 4c4b011 (7311be7) replaced it with seeds, then cases within each seed."""
    a, b, strata = np.asarray(a, float), np.asarray(b, float), np.asarray(strata, int)
    ok = np.isfinite(a) & np.isfinite(b)
    a, b, strata = a[ok], b[ok], strata[ok]
    n = len(a)
    if n == 0:
        return {"diff": NAN, "ci_lo": NAN, "ci_hi": NAN, "p_boot": NAN, "n": 0}
    d = a - b
    rng = np.random.default_rng(zlib.crc32(key.encode()) & 0x7FFFFFFF)
    tot = np.zeros(n_boot)
    for s in np.unique(strata):
        ds = d[strata == s]
        tot += ds[rng.integers(0, len(ds), (n_boot, len(ds)))].sum(1)
    v = tot / n
    lo, hi = np.percentile(v, [2.5, 97.5])
    p = min(1.0, 2 * min((v <= 0).mean(), (v >= 0).mean()))
    return {"diff": float(d.mean()), "ci_lo": float(lo), "ci_hi": float(hi), "p_boot": float(max(p, 1.0 / n_boot)),
            "n": int(n)}


def v5_comp(main, boot: Boot, name, a, b, metric, seeds, atms, cases) -> List[dict]:
    """analyze_v5.Comparer (presence rule, labels, clustered interval) through the cache; plus 4c4b011's seed-level t
    columns (7311be7), which no frozen criterion uses but Drive's T04 carries."""
    pres = lambda al: bool(((main.arm == al[0]) & (main.load == al[1]) & (main.suite == "A256")).any())
    if not (pres(a) and pres(b)):
        return []
    col, fn, scale = METRIC[metric]
    XA, XB = GATE._cube5(main, a, col, seeds, atms, cases), GATE._cube5(main, b, col, seeds, atms, cases)
    if XA.shape[0] > 1 and XB.shape[0] > 1 and XA.shape[0] != XB.shape[0]:
        return []
    ps = ST.per_seed_tests(XA, XB, list(seeds), "success" if metric.startswith("success") else "logmiss")
    key = f"v5|{name}|{a}|{b}|{metric}|{list(seeds)}"
    rows = []
    for i, t in [(None, "all")] + list(enumerate(atms)):
        r = boot(key, [XA, XB], fn, i)
        r = {k: (v * scale if k in SCALED else v) for k, v in r.items()}
        have, want = GATE._n_pairs(XA, XB, i)
        row = {"id": name, "a": label5(*a), "b": label5(*b), "a_key": key_of(*a), "b_key": key_of(*b),
               "metric": metric, "atmosphere": t, **r, "n_pairs": have, "n_expected": want, "complete": bool(have == want)}
        if t == "all":
            rc = boot(key + "|clustered", [XA, XB], fn, None, clustered=True)
            row.update({"ci_lo_clustered": rc["ci_lo"] * scale, "ci_hi_clustered": rc["ci_hi"] * scale,
                        "p_boot_clustered": rc["p_boot"]})
            k, n = ST.holds(ps, np.sign(r["diff"]) if fin(r["diff"]) and r["diff"] != 0 else 1.0)
            row.update({"seeds_holding": k, "n_seeds": n, "per_seed": json.dumps([round(float(p["diff"]), 4) for p in ps]),
                        **ST.seed_t([p["diff"] for p in ps])})
        rows.append(row)
    return rows


def v5_mechanism(cfg: dict, df: pd.DataFrame, ol: pd.DataFrame, seeds) -> dict:
    """analyze_v5.mechanism: Spearman ρ across R0, v1 and the E3 models (open-loop median error vs closed-loop mean log
    miss, A256 at 4.5 g); None below 3 models with both."""
    if not len(ol):
        return {"rho": None, "n_models": 0, "table": pd.DataFrame()}
    av = sorted(ol.ttg_s.unique())
    ttg = 300.0 if 300.0 in av else float(max(av))
    x = ol[(ol.split == "test") & (ol.ttg_s == ttg)]
    rows = []
    for m in ["R0", "v1"] + list(ARMS_E3):
        for s in seeds:
            xo = x[(x.model == m) & (x.seed == s)].err_median_km
            d = df[(df.arm == m) & (df.load == G) & (df.seed == s) & (df.suite == "A256")]
            if len(xo) and len(d):
                rows.append({"model": m, "seed": s, "ol_err_km": float(xo.iloc[0]), "log_miss": float(d.log_miss.mean())})
    tab = pd.DataFrame(rows)
    if not len(tab) or tab.model.nunique() < 3:
        return {"rho": None, "n_models": int(tab.model.nunique()) if len(tab) else 0, "table": tab, "ttg_s": ttg}
    px = tab.pivot_table(index="model", columns="seed", values="ol_err_km")
    py = tab.pivot_table(index="model", columns="seed", values="log_miss")
    return {**ST.mechanism_rho(px, py, cfg["n_boot"], seed_key=b"v5 mechanism"), "table": tab, "ttg_s": ttg}


def score_all(d: pd.DataFrame) -> pd.DataFrame:
    """benchmark_v5.score, the 'all' group per suite and arm (arm = key, as analyze_v5 calls it)."""
    rows = []
    for (suite, arm), g in d.groupby(["suite", "key"]):
        n = len(g)
        landed = g.outcome == "drogue"
        k10 = int((landed & (g.miss_km <= 10)).sum())
        comp = (g["g_duration_compliant"].dropna().map(lambda v: str(v).lower() in ("true", "1", "1.0"))
                if "g_duration_compliant" in g else pd.Series([], dtype=bool))
        lo, hi = ST.clopper_pearson(int(comp.sum()), int(len(comp)))
        lcb = ST.requirement_lcb(k10, n)
        rows.append({"suite": suite, "arm": arm, "group": "all", "n": n,
                     "success_5km": float((landed & (g.miss_km < 5)).mean()),
                     "success_5km_load": float((landed & (g.miss_km < 5) & (g.peak_g <= LOAD_OK_G)).mean()),
                     "success_10km": float((landed & (g.miss_km <= 10)).mean()), "n_miss_10km": n - k10,
                     "requirement_lcb": lcb, "requirement_met": bool(lcb >= ST.EM1_REQUIREMENT),
                     "g_compliant_frac": comp.mean() if len(comp) else NAN, "g_compliant_lo": lo, "g_compliant_hi": hi})
    return pd.DataFrame(rows)


def shift_analysis(cfg: dict, main: pd.DataFrame, suite: str, comparisons, n_exp: int, base_atmospheres=None,
                   reach_ids=(), n_reach: int = 0) -> dict:
    """analyze_v5.shift_analysis (DS1, AS1): the paired comparisons v2single − X (success@5km, a case's atmospheres
    averaged, cases resampled within training-seed strata), the '-reach' repeats, each arm's change from A256."""
    d = main[main.suite == suite]
    out = {"n_expected": n_exp, "comp": [], "drop": []}
    if not len(d):
        return out

    def paired(dd, tag, id_, a, b, n_expected):
        piv = dd.pivot_table(index=["case", "atmosphere"], columns="key", values="success_5km", aggfunc="first")
        if a not in piv or b not in piv:
            return None
        p = piv[[a, b]].astype(float).dropna()
        if not len(p):
            return None
        cm = p.groupby(level="case").mean()
        cs = cm.index.to_numpy()
        r = orb_paired(f"v5|{id_}|{tag}", cm[a].to_numpy(), cm[b].to_numpy(), cs % len(cfg["seeds"]), cfg["n_boot"])
        per_atm = {atm: 100 * float(g[a].mean() - g[b].mean()) for atm, g in p.groupby(level="atmosphere")}
        return {"id": id_, "a": a, "b": b, "n_pairs": int(len(p)), "n_expected": n_expected,
                "complete": bool(len(p) == n_expected), "a_%": 100 * float(p[a].mean()),
                "b_%": 100 * float(p[b].mean()), "diff_pp": 100 * r["diff"], "ci_lo_pp": 100 * r["ci_lo"],
                "ci_hi_pp": 100 * r["ci_hi"], "p_boot": r["p_boot"], "n_cases": r["n"],
                "per_atmosphere_pp": json.dumps({k: round(v, 2) for k, v in per_atm.items()})}

    for id_, a, b in comparisons:
        c = paired(d, suite, id_, a, b, n_exp)
        if c is not None:
            out["comp"].append(c)
    if reach_ids:
        dr = d[[_b(v) is True for v in d.feasible]]
        for id_, a, b in comparisons:
            if id_ in reach_ids and len(dr):
                c = paired(dr, suite + "-reach", id_ + "-reach", a, b, n_reach)
                if c is not None:
                    out["comp"].append(c)
    a256 = main[main.suite == "A256"]
    if base_atmospheres is not None:
        a256 = a256[a256.atmosphere.isin(list(base_atmospheres))]
    cs = sorted(d.case.unique())
    for key in sorted(d.key.unique()):
        x, y = d[d.key == key], a256[(a256.key == key) & a256.case.isin(cs)]
        out["drop"].append({"arm": key, f"{suite}_success5_%": 100 * float(x.success_5km.mean()),
                            f"{suite}_n": int(len(x)),
                            "A256_success5_%": 100 * float(y.success_5km.mean()) if len(y) else NAN,
                            "A256_n": int(len(y)),
                            "change_pp": 100 * float(x.success_5km.mean() - y.success_5km.mean()) if len(y) else NAN,
                            f"{suite}_median_miss_km": float(x.miss_km.median()),
                            "A256_median_miss_km": float(y.miss_km.median()) if len(y) else NAN})
    return out


def v5_orb(cfg: dict, main: pd.DataFrame, n_total: int, n_b1: int) -> dict:
    """analyze_v5 T08 / T08b: the ORB-1 score ('all' rows), Q3a/Q3b on block 1 and their sensitivity subsets."""
    orb = {"n_total": n_total, "n_block1": n_b1}
    od = main[main.suite == "ORB1"]
    sens: List[dict] = []
    if not len(od):
        return orb
    orb["score"] = score_all(od)
    b1 = od[od.block == 0]
    feas = b1.feasible.map(lambda v: v is True or _b(v))
    subsets = [("pooled (pre-registered)", "success_5km", None),
               ("load-feasible cases (4.5 g at constant bank)", "success_5km", feas),
               (f"within 5 km and peak g <= {LOAD_OK_G:g}", "success_5km_load", None)]
    subsets += [(f"target {t} only", "success_5km", b1.target_index == t)
                for t in sorted(b1.target_index.dropna().astype(int).unique())]
    for id_, other in (("Q3a", "fnpeg"), ("Q3b", "predguid")):
        for k, (name, col, mask) in enumerate(subsets):
            d = b1 if mask is None else b1[mask]
            piv = d.pivot_table(index="case", columns="key", values=col, aggfunc="first") if len(d) else {}
            if "v2single" not in piv or other not in piv:
                continue
            a_, b_ = piv["v2single"].astype(float).to_numpy(), piv[other].astype(float).to_numpy()
            r = orb_paired(f"v5|{id_}|orb1_block1" + ("" if k == 0 else f"|{name}"), a_, b_,
                           piv.index.to_numpy() % len(cfg["seeds"]), cfg["n_boot"])
            if k == 0:
                orb[id_] = r
            ok = np.isfinite(a_) & np.isfinite(b_)
            sens.append({"id": id_, "comparison": f"v2single − {other}", "subset": name, "metric": col, "n": r["n"],
                         "v2single_%": 100 * a_[ok].mean() if ok.any() else NAN,
                         "other_%": 100 * b_[ok].mean() if ok.any() else NAN, "diff_pp": 100 * r["diff"],
                         "ci_lo_pp": 100 * r["ci_lo"], "ci_hi_pp": 100 * r["ci_hi"], "p_boot": r["p_boot"]})
    orb["sens"] = {i: [x for x in sens if x["id"] == i and x["subset"] != subsets[0][0]] for i in ("Q3a", "Q3b")}
    orb["sens_table"] = pd.DataFrame(sens)
    return orb


def v5_rl_runs(main: pd.DataFrame, rels: set, mfile, rl_seeds) -> Tuple[pd.DataFrame, dict]:
    """analyze_v5 T07b: per trained policy (02_policies/<arm>/seed_<k>/policy.pt on Drive) the full-simulator and
    fast-environment success@5km on A256; the sim-to-sim gap per arm (R-gap)."""
    rows = []
    for arm in RL1 + RL2:
        for s in rl_seeds:
            base = f"02_policies/{arm}/seed_{int(s)}"
            if f"{base}/policy.pt" not in rels:
                continue
            run = IO.read_json(mfile("v5", f"{base}/run.json")) or {}
            fe_ = IO.read_json(mfile("v5", f"{base}/fast_eval.json")) or {}
            full = main[(main.arm == arm) & (main.seed == s) & (main.suite == "A256")]
            fa = (fe_.get("A256") or {}).get("success_5km_fast", NAN)
            rows.append({"arm": arm, "seed": s, "full_success5_%": 100 * full.success_5km.mean() if len(full) else NAN,
                         "full_median_miss_km": full.miss_km.median() if len(full) else NAN,
                         "fast_A256_success5_%": 100 * fa,
                         "fast_train_dist_success5_%": 100 * (fe_.get("train_distribution") or {}).get(
                             "success_5km_fast", NAN), "decisions": run.get("decisions"),
                         "iterations": run.get("iterations"), "episodes": run.get("episodes"),
                         "train_s": run.get("train_s", run.get("wall_s"))})
    t = pd.DataFrame(rows)
    gaps = {}
    if len(t):
        t["gap_fast_minus_full_pp"] = t["fast_A256_success5_%"] - t["full_success5_%"]
        gaps = t.groupby("arm").gap_fast_minus_full_pp.mean().round(2).to_dict()
    return t, gaps


def v5_criteria(cfg, main, t04, t06, t07, mech, orb, gates, seeds, rl_seeds, ds, as1, atms) -> pd.DataFrame:
    """analyze_v5.criteria at f4503a7 (T05), line for line: the same measured text, decisions and Holm families."""
    rows = []

    def _n(r):
        n = int(r["n_pairs"]) if r is not None and "n_pairs" in r and fin(r["n_pairs"]) else 0
        e = int(r["n_expected"]) if r is not None and "n_expected" in r and fin(r["n_expected"]) else 0
        return n, e, bool(e > 0 and n == e)

    def _prov(r):
        n, e, done = _n(r)
        return "" if done else f"PROVISIONAL ({n} of {e} paired flights): "

    def row(id_, fam, q, measured, met, value=NAN, ci=(NAN, NAN), p=None, holding=None, valid=None, status=None,
            r=None, pairs=None):
        n, e = pairs if pairs is not None else (_n(r)[:2] if r is not None else (NAN, NAN))
        clo = float(r.get("ci_lo_clustered", NAN)) if r is not None else NAN
        chi = float(r.get("ci_hi_clustered", NAN)) if r is not None else NAN
        rows.append({"id": id_, "family": fam, "question": q, "measured": measured, "value": value, "ci_lo": ci[0],
                     "ci_hi": ci[1], "p": p, "p_holm": None, "seeds_holding": holding, "met": met, "valid": valid,
                     "status": status, "n_pairs": n, "n_expected": e, "ci_lo_clustered": clo, "ci_hi_clustered": chi,
                     "clustered_excludes_0": bool(clo > 0 or chi < 0) if np.isfinite(clo) and np.isfinite(chi) else None})

    def get(t, id_, metric="success5", atm="all"):
        if t is None or not len(t):
            return None
        r = t[(t.id == id_) & (t.metric == metric) & (t.atmosphere == atm)]
        return r.iloc[0] if len(r) else None

    def per_atm(t, id_, metric="success5", fmt="{:+.1f}"):
        return ", ".join(f"{ATM_LAB[a]} {fmt.format(r['diff'])} [{fmt.format(r['ci_lo'])}, {fmt.format(r['ci_hi'])}]"
                         for a in atms if (r := get(t, id_, metric, a)) is not None)

    def s5_text(r, unit="pp"):
        return (f"success@5km {r['diff']:+.1f} {unit} [{r['ci_lo']:+.1f}, {r['ci_hi']:+.1f}], holds in "
                f"{int(r['seeds_holding'])}/{int(r['n_seeds'])} seeds")

    def clu(r, fmt="{:+.1f}"):
        lo, hi = r.get("ci_lo_clustered", NAN), r.get("ci_hi_clustered", NAN)
        return (f"; cases clustered across atmospheres [{fmt.format(lo)}, {fmt.format(hi)}]"
                if np.isfinite(lo) and np.isfinite(hi) else "")

    def holm(ids):
        fam = [r for r in rows if r["id"] in ids and r["p"] is not None and np.isfinite(r["p"])]
        if fam:
            for r, p in zip(fam, ST.holm([r["p"] for r in fam])):
                r["p_holm"] = float(p)
                if r["met"] is not None:
                    r["met"] = bool(r["met"] and p < 0.05)

    _pass = lambda v: "pass" if v is True else ("FAIL" if v is False else "pending")

    # ---- RQ1 ----
    for id_, q in (("G1", "Does v2 beat FNPEG? (v2single − fnpeg)"), ("G2", "Does v2 beat PredGuid? (v2single − predguid)"),
                   ("G4", "Does v2 beat FNPEG at FNPEG's own load? (v2single@fnpeg_matched − fnpeg)"),
                   ("G5", "Does the learned model beat explicit estimation? (v2single − mppi_filtered)")):
        r = get(t04, id_)
        if r is None:
            row(id_, "RQ1", q, "not run", None, status="not run")
            continue
        done = _n(r)[2]
        worse = [a for a in atms if (x := get(t04, id_, "success5", a)) is not None and x["ci_hi"] < 0]
        need = 4 if int(r["n_seeds"]) >= 5 else max(1, int(r["n_seeds"]) - 1)
        met = bool(r["diff"] > 0 and r["ci_lo"] > 0 and int(r["seeds_holding"]) >= need and not worse) if done else None
        row(id_, "RQ1", q, _prov(r) + s5_text(r) + clu(r) + "; " + per_atm(t04, id_)
            + (f"; B significantly better in {worse}" if worse else ""),
            met, r["diff"], (r["ci_lo"], r["ci_hi"]), r["p_boot"], f"{int(r['seeds_holding'])}/{int(r['n_seeds'])}",
            status=None if done else "pending", r=r)
    a = main[main.suite == "A256"]
    pk = {k: a[a.key == k].groupby("atmosphere").peak_g.mean() for k in ("fnpeg", "v2single@fnpeg_matched")}
    g4 = get(t04, "G4")
    g4_done = _n(g4)[2]
    q3_ = "Is the load comparison valid? (fnpeg mean peak g ≤ 4.6 g; matched arm ≤ fnpeg + 0.1 g, per atmosphere)"
    if len(pk["fnpeg"]) and len(pk["v2single@fnpeg_matched"]):
        f_ok = bool((pk["fnpeg"] <= cfg["tune_peak_g_max"] + 1e-9).all())
        m_ok = all(pk["v2single@fnpeg_matched"].get(t, np.inf) <= pk["fnpeg"].get(t, -np.inf) + 0.1 for t in pk["fnpeg"].index)
        row("G3", "RQ1", q3_, (_prov(g4) if not g4_done else "") + "; ".join(
            f"{ATM_LAB[t]}: fnpeg {pk['fnpeg'][t]:.2f} g, matched {pk['v2single@fnpeg_matched'].get(t, NAN):.2f} g"
            for t in pk["fnpeg"].index), (f_ok and m_ok) if g4_done else None, status=None if g4_done else "pending")
    else:
        row("G3", "RQ1", q3_, "not run", None, status="not run")
    g3 = rows[-1]["met"]
    for r_ in rows:
        if r_["id"] == "G4":
            r_["valid"] = None if g3 is None else bool(g3)
    gp = {k: v.get("pass") for k, v in gates.items()}
    vs = ("V1", "V2", "V3", "V4")
    g_done = all(gp.get(k) is not None for k in vs)
    parts = [f"gates {', '.join(f'{k} {_pass(gp.get(k))}' for k in list(vs) + [k for k in gp if k not in vs])}"]
    for id_ in ("G6a", "G6b"):
        r = get(t04, id_)
        if r is not None:
            parts.append(f"{_prov(r)}{r['a']} − classical: {per_atm(t04, id_)}")
    row("G6", "RQ1", "Are the baselines competent? (V1-V4 passed; fnpeg and predguid vs classical per atmosphere)",
        "; ".join(parts), all(gp.get(k) is True for k in vs) if g_done else None, status=None if g_done else "pending")
    for id_, q in (("G7a", "What does the 90° handle cost FNPEG? (fnpeg_180 − fnpeg, exploratory)"),
                   ("G7b", "What does the 90° handle cost PredGuid? (predguid_180 − predguid, exploratory)"),
                   ("G7c", "How far is FNPEG from its own ceiling? (fnpeg_oracle − fnpeg, exploratory)"),
                   ("G7d", "What does the load relief cost or gain FNPEG? (fnpeg_norelief − fnpeg, exploratory)"),
                   ("G7e", "Does v2 beat FNPEG flown without load relief? (v2single − fnpeg_norelief, exploratory)")):
        r = get(t04, id_)
        if r is None:
            row(id_, "RQ1", q, "not run", None, status="not run")
        else:
            row(id_, "RQ1", q, f"{_prov(r)}success@5km {r['diff']:+.1f} pp [{r['ci_lo']:+.1f}, {r['ci_hi']:+.1f}]"
                f"{clu(r)}; {per_atm(t04, id_)}", None, r["diff"], (r["ci_lo"], r["ci_hi"]), r=r)
    holm(("G1", "G2", "G4", "G5"))

    # ---- RQ2 ----
    jr = []
    for arm in ARMS_E3:
        id_ = f"J-{arm}"
        r = get(t06, id_, "log_miss")
        q = f"Does R0 beat {arm}? (paired log miss {arm} − R0)"
        if r is None:
            row(id_, "RQ2", q, "not run", None, status="not run")
            continue
        done = _n(r)[2]
        need = 4 if int(r["n_seeds"]) >= 5 else max(1, int(r["n_seeds"]) - 1)
        met = bool(r["diff"] > 0 and r["ci_lo"] > 0 and int(r["seeds_holding"]) >= need) if done else None
        row(id_, "RQ2", q, f"{_prov(r)}mean paired log miss {r['diff']:+.3f} [{r['ci_lo']:+.3f}, {r['ci_hi']:+.3f}] "
            f"(miss ratio ×{math.exp(r['diff']):.2f}), holds in {int(r['seeds_holding'])}/{int(r['n_seeds'])} seeds"
            + clu(r, "{:+.3f}") + "; " + per_atm(t06, id_, "log_miss", "{:+.3f}"), met, r["diff"],
            (r["ci_lo"], r["ci_hi"]), r["p_boot"], f"{int(r['seeds_holding'])}/{int(r['n_seeds'])}",
            status=None if done else "pending", r=r)
        jr.append(id_)
    holm(jr)
    r = get(t06, "J-r0_nojepa", "log_miss")
    if r is not None:
        done = _n(r)[2]
        eq = bool(-cfg["equiv_log"] < r["ci90_lo"] and r["ci90_hi"] < cfg["equiv_log"])
        each = next((x["met"] is True for x in rows if x["id"] == "J-r0_nojepa"), False)
        ans = "the JEPA objective matters (R0 better)" if each else ("equivalent: the objective does not matter" if eq
                                                                      else "inconclusive")
        row("J-equiv", "RQ2", f"Is r0_nojepa equivalent to R0? (90% CI inside ±{cfg['equiv_log']})",
            f"{_prov(r)}90% CI [{r['ci90_lo']:+.3f}, {r['ci90_hi']:+.3f}]: {ans}", eq if done else None, r["diff"],
            (r["ci90_lo"], r["ci90_hi"]), status=None if done else "pending", pairs=_n(r)[:2])
    else:
        row("J-equiv", "RQ2", "Is r0_nojepa equivalent to R0?", "not run", None, status="not run")
    if mech.get("rho") is not None:
        row("J-mech", "RQ2", f"Does open-loop error at {mech['ttg_s']:.0f} s predict closed-loop log miss? (Spearman ρ "
            f"across {mech['n_models']} models)", f"ρ = {mech['rho']:+.2f} [{mech['ci_lo']:+.2f}, {mech['ci_hi']:+.2f}]",
            None, mech["rho"], (mech["ci_lo"], mech["ci_hi"]))
    else:
        row("J-mech", "RQ2", "Does open-loop error predict closed-loop log miss?", "fewer than 3 models with both", None,
            status="not run")

    # ---- RQ3 ----
    rr = []
    for arm in RL1 + RL2:
        id_ = f"R-{arm}"
        r = get(t07, id_)
        if r is None:
            if arm in RL1:
                row(id_, "RQ3", f"Does v2 beat {arm}?", "not run", None, status="not run")
            continue
        n = int(r["n_seeds"])
        done = _n(r)[2]
        need = 4 if n >= 5 else n
        met = bool(r["diff"] > 0 and r["ci_lo"] > 0 and int(r["seeds_holding"]) >= need) if done else None
        row(id_, "RQ3" if arm in RL1 else "RQ3 (Tier 2, outside the Holm family)",
            f"Does v2 beat {arm}? (v2single − {arm}, seeds {list(rl_seeds)})", _prov(r) + s5_text(r) + clu(r), met,
            r["diff"], (r["ci_lo"], r["ci_hi"]), r["p_boot"], f"{int(r['seeds_holding'])}/{n}",
            status=None if done else "pending", r=r)
        if arm in RL1:
            rr.append(id_)
    holm(rr)
    r = get(t07, "R-imit")
    if r is None:
        row("R-imit", "RQ3", "Imitation gap (dagger_fnpeg − fnpeg, estimate)", "not run", None, status="not run")
    else:
        row("R-imit", "RQ3", "Imitation gap (dagger_fnpeg − fnpeg, estimate)", f"{_prov(r)}success@5km {r['diff']:+.1f} pp "
            f"[{r['ci_lo']:+.1f}, {r['ci_hi']:+.1f}]{clu(r)}", None, r["diff"], (r["ci_lo"], r["ci_hi"]), r=r)
    gaps = t07.attrs.get("gaps", {}) if t07 is not None else {}
    row("R-gap", "RQ3", "Sim-to-sim gap (success@5km fast env − full simulator, same policy and A256 cases)",
        "; ".join(f"{a} {v:+.1f} pp" for a, v in gaps.items()) or "not run", None, status=None if gaps else "not run")

    # ---- RQ4 ----
    n_total, n_b1 = int(orb.get("n_total") or 0), int(orb.get("n_block1") or 0)
    sc = orb.get("score")
    if sc is not None and len(sc):
        for r in sc[sc.group == "all"].itertuples():
            nm = int(r.n_miss_10km)
            met = True if bool(r.requirement_met) else (False if nm >= 2 else None)
            row(f"Q1-{r.arm}", "RQ4", f"Does {r.arm} meet the accuracy requirement? (P(miss ≤ 10 km) LCB ≥ "
                f"{ST.EM1_REQUIREMENT})", f"{int(r.n)} of {n_total} cases flown, {nm} beyond 10 km, LCB "
                f"{r.requirement_lcb:.5f}" + ("" if met is not None else " (too few flights to decide; blocks 2–3 are "
                                              "Tier 2)"), met, r.requirement_lcb,
                status=None if met is not None else "pending", pairs=(int(r.n), n_total))
        for r in sc[sc.group == "all"].itertuples():
            row(f"Q2-{r.arm}", "RQ4", f"Does {r.arm} respect the crew g-duration limits? (descriptive)",
                f"{100 * r.g_compliant_frac:.1f}% of flights compliant [{100 * r.g_compliant_lo:.1f}, "
                f"{100 * r.g_compliant_hi:.1f}]" if np.isfinite(r.g_compliant_frac) else "no g history",
                None, r.g_compliant_frac, (r.g_compliant_lo, r.g_compliant_hi))
    q3 = []
    for id_, other in (("Q3a", "fnpeg"), ("Q3b", "predguid")):
        r = orb.get(id_)
        q = f"Does v2 beat {other} on ORB-1 block 1? (v2single − {other})"
        if not r or not r.get("n"):
            row(id_, "RQ4", q, "not run", None, status="not run")
            continue
        done = n_b1 > 0 and int(r["n"]) == n_b1
        met = bool(r["diff"] > 0 and r["ci_lo"] > 0) if done else None
        row(id_, "RQ4", q, ("" if done else f"PROVISIONAL ({int(r['n'])} of {n_b1} block-1 cases): ")
            + f"success@5km {100 * r['diff']:+.1f} pp [{100 * r['ci_lo']:+.1f}, {100 * r['ci_hi']:+.1f}] "
            f"over {r['n']} cases", met, 100 * r["diff"], (100 * r["ci_lo"], 100 * r["ci_hi"]), r["p_boot"],
            status=None if done else "pending", pairs=(int(r["n"]), n_b1))
        q3.append(id_)
    holm(q3)
    for id_, other in (("Q3a", "fnpeg"), ("Q3b", "predguid")):
        ss = (orb.get("sens") or {}).get(id_) or []
        txt = "; ".join(f"{x['subset']}: {x['diff_pp']:+.1f} pp [{x['ci_lo_pp']:+.1f}, {x['ci_hi_pp']:+.1f}] (n {x['n']})"
                        for x in ss)
        row(f"{id_}-sens", "RQ4", f"Is {id_} driven by target 0 or by the load limit? (v2single − {other}; "
            "sensitivity estimates, T08b)", txt or "not run", None, status=None if ss else "not run")

    # ---- DS1 and AS1 (own Holm families D1-D2, A1-A2) ----
    for suite, comps, fam_ids, res, unit in (("DS1", DS1_COMPARISONS, DS1_FAMILY, ds, "atmospheres"),
                                             ("AS1", AS1_COMPARISONS, AS1_FAMILY, as1, "vehicles")):
        comp = {c["id"]: c for c in (res or {}).get("comp", [])}
        fam_rows = []
        for id_, a_, b_ in comps:
            fam = suite if id_ in fam_ids else f"{suite} (estimate)"
            q = (f"Does v2 beat {b_} under density shear? ({a_} − {b_}, DS1)" if suite == "DS1" else
                 f"Does v2 beat {b_} when the true vehicle has the published Orion aerodynamics? ({a_} − {b_}, AS1)")
            c = comp.get(id_)
            if c is None:
                if id_ in fam_ids:
                    row(id_, fam, q, "not run", None, status="not run")
                continue
            done = bool(c["complete"])
            met = bool(c["diff_pp"] > 0 and c["ci_lo_pp"] > 0) if (done and id_ in fam_ids) else None
            row(id_, fam, q, ("" if done else f"PROVISIONAL ({c['n_pairs']} of {c['n_expected']} paired flights): ")
                + f"success@5km {c['diff_pp']:+.1f} pp [{c['ci_lo_pp']:+.1f}, {c['ci_hi_pp']:+.1f}] over {c['n_cases']} "
                f"cases ({unit} averaged within a case); per {'atmosphere' if suite == 'DS1' else 'vehicle'} "
                f"{c['per_atmosphere_pp']}", met, c["diff_pp"], (c["ci_lo_pp"], c["ci_hi_pp"]),
                c["p_boot"] if id_ in fam_ids else None, status=None if done or id_ not in fam_ids else "pending",
                pairs=(c["n_pairs"], c["n_expected"]))
            if id_ in fam_ids:
                fam_rows.append(id_)
                cr = comp.get(id_ + "-reach") if suite == "AS1" else None
                if cr is not None:
                    row(id_ + "-reach", "AS1 (estimate)", f"{id_} on the conditions whose target the true vehicle can "
                        "still reach within 4.5 g (sensitivity estimate)", f"success@5km {cr['diff_pp']:+.1f} pp "
                        f"[{cr['ci_lo_pp']:+.1f}, {cr['ci_hi_pp']:+.1f}] ({cr['n_pairs']} of {cr['n_expected']} "
                        "reachable conditions flown by both)", None, cr["diff_pp"], (cr["ci_lo_pp"], cr["ci_hi_pp"]))
        holm(fam_rows)
        drop = (res or {}).get("drop") or []
        if drop:
            q = ("How much does each arm lose from A256 (constant errors) to DS1 (density shear), same 64 cases? "
                 "(descriptive)" if suite == "DS1" else "How much does each arm lose from A256's nominal atmosphere to "
                 "AS1 (published Orion aerodynamics), same 64 cases? (descriptive)")
            row("D-shift" if suite == "DS1" else "A-shift", f"{suite} (estimate)", q,
                "; ".join(f"{x['arm']} {x['change_pp']:+.1f} pp" for x in drop if np.isfinite(x["change_pp"])), None)
    for r_ in rows:
        if r_["status"] is None:
            r_["status"] = "estimate" if r_["met"] is None else ("met" if r_["met"] else "not met")
    return pd.DataFrame(rows)


V5_CLAIMS = {
    "G1": ("test", "v2 beats FNPEG (Lu 2014) on success@5km at 4.5 g", 1),
    "G2": ("test", "v2 beats PredGuid (Bairstow 2006) on success@5km at 4.5 g", 1),
    "G4": ("test", "v2 beats FNPEG at FNPEG's own realized load", 1),
    "G5": ("test", "v2's learned model beats explicit parameter estimation (MPPI + filtered physics)", 1),
    "G3": ("check", "The load comparison is valid (FNPEG ≤ 4.6 g; the matched v2 arm ≤ FNPEG + 0.1 g)", 1),
    "G6": ("check", "The baselines are competent (gates V1-V4 pass)", 1),
    "J-equiv": ("check", "The JEPA objective does not matter: r0_nojepa equivalent to R0 (90% interval inside the "
                         "margin)", 1),
    "J-mech": ("estimate", "Open-loop error predicts closed-loop miss across R0, v1 and the E3 models", 1),
    "R-imit": ("estimate", "The imitation gap of DAgger behind its FNPEG expert", 1),
    "R-gap": ("estimate", "The RL policies' sim-to-sim gap", 1),
    "D-shift": ("estimate", "How much each arm loses under density shear", 1),
    "A-shift": ("estimate", "How much each arm loses on the published Orion aerodynamics", 1),
}


def v5_claim(i: str):
    if i in V5_CLAIMS:
        return V5_CLAIMS[i]
    if i.startswith("G7"):
        return ("estimate", "Exploratory variant of a baseline (no claim)", 1)
    if i.startswith("J-"):
        return ("test", f"v2's recipe (R0) beats the E3 world model {i[2:]} (it misses less)", 1)
    if i.startswith("R-"):
        return ("test", f"v2 beats the RL policy {i[2:]}", 1)
    if i.startswith("Q1-"):
        return ("check", f"{i[3:]} meets the ORB-1 accuracy requirement (P(miss ≤ 10 km), 90% lower bound ≥ "
                         f"{ST.EM1_REQUIREMENT})", 1)
    if i.startswith("Q2-"):
        return ("estimate", f"{i[3:]}'s share of ORB-1 flights within the crew g-duration limits", 1)
    if i in ("Q3a", "Q3b"):
        return ("test", f"v2 beats {'FNPEG' if i == 'Q3a' else 'PredGuid'} on ORB-1 block 1", 1)
    if i.endswith("-sens") or i.endswith("-reach"):
        return ("estimate", "Sensitivity analysis (no claim)", 1)
    if i in ("D1", "D2", "A1", "A2"):
        return ("test", f"v2 beats {'FNPEG' if i[1] == '1' else 'PredGuid'} "
                        f"{'under density shear (DS1)' if i[0] == 'D' else 'on the published Orion aerodynamics (AS1)'}", 1)
    return ("estimate", "Estimate (no claim)", 1)


def v5_experiment(i: str) -> str:
    if i in ("G1", "G2", "G3", "G4", "G5", "G6"):
        return "E1/E2 (RQ1)"
    if i.startswith("G7"):
        return "explore arms"
    if i.startswith("J-"):
        return "E3 (RQ2)"
    if i.startswith("R-"):
        return "E4 (RQ3)"
    if i.startswith("Q"):
        return "ORB-1 (RQ4)"
    if i.startswith("D"):
        return "DS1"
    if i.startswith("A"):
        return "AS1"
    return "other"


def seed_t_text(tt: dict, ci, fmt: str = "{:+.1f}", equiv: Optional[float] = None) -> str:
    """The post-freeze seed-level t-test (v5 audit A1, 7311be7) next to a bootstrap verdict: the 5 per-seed
    differences as the units; whether it reaches the bootstrap's answer."""
    if not tt or not (fin(tt.get("t_lo")) and fin(tt.get("t_hi"))):
        return ""
    lo, hi = (tt["t_lo90"], tt["t_hi90"]) if equiv is not None else (tt["t_lo"], tt["t_hi"])
    if equiv is not None:
        b_ans, t_ans = bool(-equiv < ci[0] and ci[1] < equiv), bool(-equiv < lo and hi < equiv)
    else:
        b_ans, t_ans = bool(ci[0] > 0 or ci[1] < 0), bool(lo > 0 or hi < 0)
    return (f" Seed-level t-test ({int(tt['t_n'])} seeds{', 90%' if equiv is not None else ''}; a post-freeze check, "
            f"v5 audit A1): [{fmt.format(lo)}, {fmt.format(hi)}], "
            + ("agrees with the bootstrap." if b_ans == t_ans else "DISAGREES with the bootstrap ("
               + ("the bootstrap interval excludes 0, the t-interval does not" if b_ans else
                  "the t-interval excludes 0, the bootstrap interval does not") + ")."))


def v5_final_state(mfile, scan5) -> dict:
    """Is v5 finished, with Drive's tables current? status.json has every flight, training and stage done, and no
    result file on Drive is newer than the analysis that wrote 05_analysis (inputs.json's time). Then the entries
    report Drive's final tables as written (paper/ledger_numbers.py marks the same rows final)."""
    from paper import ledger_numbers as NUM                # not at the top: ledger_numbers is the registry's builder
    done = NUM.v5_done(mfile)
    inp = IO.read_json(mfile("v5", "05_analysis/inputs.json")) or {}
    t_an = str(inp.get("time", "") or "")
    t_ts = pd.Timestamp(t_an, tz="UTC").timestamp() if t_an else NAN
    n_res, newest = NUM._results_newest(scan5) if scan5 is not None and len(scan5) else (0, NAN)
    current = bool(t_an and fin(t_ts) and (not fin(newest) or newest <= t_ts))
    return {"final": bool(done["complete"] and current), "current": current, "done": done, "analysis_utc": t_an,
            "n_flights": inp.get("n_flights"), "commit": NUM.drive_table_commit_v5(t_an) if t_an else "",
            "basis": f"{done['basis']}; Drive's analysis {t_an or '?'} UTC read {inp.get('n_flights', '?')} flights; "
                     f"{n_res:,} v5 result files, the newest {NUM.utc(newest)} UTC"}


# the frozen-scheme notes the provisional entries carry; a final entry says what the difference is instead
_FROZEN_NOTES = (" 4c4b011 (7311be7) resamples seeds, then cases within each seed, for ORB-1; this ledger uses the "
                 "frozen scheme, so when v2single has flown ORB-1 the two intervals will differ by design.",
                 " 4c4b011 (7311be7) resamples seeds, then cases within each seed, here too; this ledger uses the "
                 "frozen scheme.")


def v5_drive_final(E: List[dict], d05: pd.DataFrame, fs: dict, frozen: str, cav_all: str, src: str) -> List[dict]:
    """Each v5 criterion entry as Drive's final T05 states it: result (the measured text, whole), value, interval,
    p, Holm p, seeds, met and status, all read from the table; the verdict follows from them. The ledger's own
    recomputation at the frozen commit stays in the entry as a check."""
    d = {str(r["id"]): r for r in d05.to_dict("records")} if len(d05) else {}
    vocab = ("met", "not met", "estimate", "pending", "not run", "not in this notebook")
    cav_final = (f"v5 is finished ({fs['done']['basis']}). The result is Drive's final table T05, written "
                 f"{fs['analysis_utc']} UTC by the study's analysis (session commit {fs['commit'] or '?'}), read as "
                 "written, with its seed-level t clause.")
    out = []
    for e in E:
        r = d.get(str(e["id"]))
        if r is None:
            out.append(e)
            continue
        kind, _claim, sign = v5_claim(e["id"])
        met = _bool(r.get("met"))
        st_d = str(r.get("status", ""))
        st = st_d if st_d in vocab else status_of(met)
        lo, hi = num_or_nan(r.get("ci_lo")), num_or_nan(r.get("ci_hi"))
        meas = str(r.get("measured", "")) if str(r.get("measured", "")) != "nan" else ""
        mine = str(e.get("result", "") or "")
        same = T_CLAUSE.sub("", meas) == mine
        cav = str(e.get("caveats", "") or "").replace(cav_all, cav_final)
        for x in _FROZEN_NOTES:
            cav = cav.replace(x, "")
        why = ""
        if not same:
            vm, vd = num_or_nan(e.get("value")), num_or_nan(r.get("value"))
            same_pt = fin(vm) and fin(vd) and abs(vm - vd) < 1e-6
            why = (" The point estimates agree; the intervals differ by design: from 4c4b011 (7311be7) the study "
                   "resamples seeds, then cases within each seed, where the frozen scheme resamples cases within "
                   "training-seed strata." if same_pt and e["experiment"] in ("DS1", "AS1", "ORB-1 (RQ4)") else
                   " See section 3.2 for the cells that differ.")
        cav += (f" The ledger's own recomputation (analyze_v5 at the frozen {frozen[:7]}): {mine or '(none)'}"
                + (": the same as Drive's." if same else f".{why}"))
        n_p, n_e = num_or_nan(r.get("n_pairs")), num_or_nan(r.get("n_expected"))
        data = e.get("data", "")
        if fin(n_p) and fin(n_e):
            data = f"{int(n_p):,} of {int(n_e):,} paired flights (Drive's T05)"
            if n_p < n_e:
                data += "; " + str(e.get("data", ""))
                cav += (f" Flights are incomplete by the table's own count ({int(n_p):,} of {int(n_e):,}); the "
                        "registry keeps this row provisional.")
        sfx = str(e.get("source", ""))[len(src):] if str(e.get("source", "")).startswith(src) else ""
        out.append({**e, "result": meas or mine, "value": num_or_nan(r.get("value")), "ci_lo": lo, "ci_hi": hi,
                    "p": r.get("p") if fin(r.get("p")) else None,
                    "p_holm": r.get("p_holm") if fin(r.get("p_holm")) else None,
                    "seeds_holding": r.get("seeds_holding") if str(r.get("seeds_holding")) != "nan" else None,
                    "met": met, "status": st, "verdict": verdict(kind, met, st, (lo, hi), sign), "data": data,
                    "source": ("ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis)"
                               + (f"; Drive tables {sfx[2:]}" if sfx.startswith(", ") else "")
                               + "; recomputed from v3, v4 and v5 "
                               f"04_flights/flights.csv with analyze_v5 at {frozen[:7]}"),
                    "caveats": cav})
    return out


def num_or_nan(v) -> float:
    return float(v) if fin(v) else NAN


def v5_drive_extra(mfile, tab, fs: dict) -> List[dict]:
    """Entries the finished v5 adds, each read from Drive: T15's pre-registered answer and outcomes, the E3 learning
    rates (02_models/<arm>/lr_choice.json and T10b), and the E3 robustness estimates (T16)."""
    from paper import ledger_numbers as NUM
    E: List[dict] = []
    base = {"study": "v5", "value": NAN, "ci_lo": NAN, "ci_hi": NAN, "p": None, "p_holm": None,
            "seeds_holding": None, "drive_check": "",
            "caveats": f"Read from the finished v5's Drive files ({fs['done']['basis']})."}
    t15 = tab("T15_is_jepa_needed")
    if len(t15):
        o = t15[t15.part == "outcome"]
        met = [str(x.conclusion) for x in o.itertuples() if str(x.status) == "met"]
        pend = [str(x.id) for x in o.itertuples() if str(x.status) == "pending"]
        ans = ("; ".join(met) if met else "no outcome decided yet") + (f" (pending: {', '.join(pend)})" if pend else "")
        E.append({**base, "id": "T15", "experiment": "Is JEPA needed?", "family": "T15",
                  "question": "Is JEPA needed? The pre-registered answer",
                  "claim": "The pre-registered answer to 'Is JEPA needed?' (T15)",
                  "design": "T15's outcome rows, each decided by the criteria its evidence names; the answer joins the "
                            "conclusions of the outcome rows that are met with '; ', then names any still pending "
                            "(analyze_v5.needed_answer)",
                  "data": f"{len(o)} outcome rows, {len(t15) - len(o)} criterion rows",
                  "result": ans, "headline": ans, "met": None, "status": "pending" if pend else "decided",
                  "verdict": "open" if pend else "estimate",
                  "source": "ReEntryAI_jepa_v5/05_analysis/tables/T15_is_jepa_needed.csv (part outcome)",
                  "caveats": base["caveats"] + " Quoted as the table states it; 06_report/SpaceJEPA_v5_report.pdf "
                             "prints it as 'Answer so far'."})
        for x in o.itertuples():
            s = str(x.status)
            E.append({**base, "id": f"T15-{x.id}", "experiment": "Is JEPA needed?", "family": "T15",
                      "question": str(x.question), "claim": str(x.conclusion),
                      "design": f"decided from {x.evidence}", "data": "the criteria rows of T05 / T15",
                      "result": f"{s}: {x.evidence}", "met": True if s == "met" else False if s == "not met" else None,
                      "status": s, "verdict": verdict("test", True if s == "met" else False if s == "not met"
                                                      else None, s),
                      "source": f"ReEntryAI_jepa_v5/05_analysis/tables/T15_is_jepa_needed.csv (id {x.id})"})
    # ---- E3 learning rates: the pilots each arm's lr_choice.json records, and the runs T10b lists
    t10b = tab("T10b_e3_learning_rates")
    parts, srcs, notes = [], [], []
    for arm in ARMS_E3:
        d = IO.read_json(mfile("v5", f"02_models/{arm}/lr_choice.json"))
        if not d:
            continue
        pil = sorted(d.get("pilots", []), key=lambda p: float(p["lr_mult"]))
        lowest = min(pil, key=lambda p: float(p["val"])) if pil else None
        top = bool(pil) and float(d["lr_mult"]) == max(float(p["lr_mult"]) for p in pil)
        parts.append(f"{arm}: " + ", ".join(f"x{float(p['lr_mult']):g} {float(p['val']):.4f}" for p in pil)
                     + f"; chosen x{float(d['lr_mult']):g}"
                     + (" (the lowest)" if lowest is not None and float(lowest["lr_mult"]) == float(d["lr_mult"]) else "")
                     + (", the top of the grid" if top else ""))
        srcs.append(f"02_models/{arm}/lr_choice.json")
        if len(t10b):
            g = t10b[t10b.arm == arm]
            bad = g[g.state.astype(str).str.startswith("stopped")]
            fly = g[g.flies.astype(str) == "True"]
            if len(bad):
                steps = sorted(int(s) for s in bad.diverged_step.dropna())
                notes.append(f"{arm}: x{float(d['lr_mult']):g} stopped on {len(bad)} of {g.seed.nunique()} seeds "
                             f"({bad.state.iloc[0]}, steps {steps[0]:,}-{steps[-1]:,}); the flown models train at "
                             + ", ".join(sorted({f'x{float(m):g}' for m in fly.lr_mult})))
    if parts:
        steps = IO.read_json(mfile("v5", f"02_models/{ARMS_E3[0]}/lr_choice.json")) or {}
        E.append({**base, "id": "E3-lr", "experiment": "E3 (RQ2)", "family": "E3 training",
                  "question": "Which learning rate did each E3 arm train at?",
                  "claim": "Each E3 arm's learning rate, chosen by pilot (descriptive)",
                  "design": f"pilots of {steps.get('pilot_steps', '?')} steps at x0.3, x1 and x3 of R0's rate; chosen "
                            f"on the {steps.get('criterion', '?')}, lowest wins; a seed whose full training diverges is "
                            "retrained at the fallback x1 (T10b)",
                  "data": f"{len(parts)} lr_choice.json files; {len(t10b)} training runs in T10b",
                  "result": "; ".join(parts) + ("; " + "; ".join(notes) if notes else ""),
                  "headline": "every arm chose the top of {x0.3, x1, x3}" if all("top of the grid" in p for p in parts)
                              else parts[0],
                  "met": None, "status": "estimate", "verdict": "estimate",
                  "source": "ReEntryAI_jepa_v5/" + ", ".join(srcs) + "; 05_analysis/tables/T10b_e3_learning_rates.csv",
                  "caveats": base["caveats"] + f" The x10 pilot, one step beyond the grid, was not run: "
                             f"{NUM.LR_X10['source'].split(';')[0]} (not a Drive record), reported as a limitation."})
    # ---- E3 robustness (T16): R0 − each arm on AS1 and DS1, paired, exploratory
    t16 = tab("T16_e3_robustness")
    for suite in (t16.suite.unique() if len(t16) else []):
        g = t16[t16.suite == suite]
        res = []
        for arm, h in g.groupby("arm", sort=False):
            bits = []
            for m in ("success5", "log_miss"):
                x = h[h.metric == m]
                if not len(x):
                    continue
                x = x.iloc[0]
                f = "{:+.2f}" if m == "success5" else "{:+.3f}"
                bits.append(f"{'success@5km' if m == 'success5' else 'log miss'} {f.format(x['diff'])} "
                            f"[{f.format(x.ci_lo)}, {f.format(x.ci_hi)}]"
                            + (f" (R0 {x.R0:.2f}%, {arm} {x.arm_value:.2f}%)" if m == "success5" else ""))
            n = h.iloc[0]
            res.append(f"{arm}: " + ", ".join(bits) + f" ({int(n.n_pairs)} of {int(n.n_expected)} paired flights)")
        E.append({**base, "id": f"E3-{suite}", "experiment": suite, "family": "T16",
                  "question": f"How do R0 and each E3 arm compare on {suite}? (R0 − arm)",
                  "claim": f"R0 against each E3 world model on {suite} (estimate, no claim)",
                  "design": "R0 − arm, success@5km (pp; positive = R0 lands more often) and paired log miss "
                            "(negative = R0's misses smaller), paired by condition, cases resampled; exploratory",
                  "data": "; ".join(f"{a}: {int(h.n_pairs.iloc[0])} of {int(h.n_expected.iloc[0])}"
                                    for a, h in g.groupby("arm", sort=False)),
                  "result": "; ".join(res), "headline": res[0] if res else "", "met": None, "status": "estimate",
                  "verdict": "estimate",
                  "source": "ReEntryAI_jepa_v5/05_analysis/tables/T16_e3_robustness.csv",
                  "caveats": base["caveats"] + " T16 is R0 − arm, the opposite sign of J-each (arm − R0)."})
    return E


def v5_entries(ctx: dict, boot: Boot, log=print) -> dict:
    cfg, mfile, commit = ctx["cfg5"], ctx["mfile"], ctx["commit5"]
    atms, cases = list(ctx["atm5"]), list(ctx["cases5"])
    seeds, rl_seeds = list(cfg["seeds"]), list(cfg["rl_seeds"])
    rels = ctx.get("rels5", set())
    orb_csv = IO.git_csv(commit, f"{BENCH}/ORB1.csv", comment="#")
    orb45 = {int(r.case): (bool(r.feasible_4p5g) if isinstance(r.feasible_4p5g, (bool, np.bool_)) else _b(r.feasible_4p5g))
             for r in orb_csv.itertuples(index=False)}
    conds = INV.v5_conditions(commit, cfg, cases)
    n_total, n_b1 = len(conds["ORB1"]), sum(1 for c in conds["ORB1"] if int(c[3]) == 0)
    f3, f4, f5 = (mfile(s, "04_flights/flights.csv") for s in ("v3", "v4", "v5"))
    df = v5_flights_all(f3, f4, f5, cfg, cases, ctx["e0b_failed"], orb45)
    main = GATE.v5_main(df)
    comp = lambda nm, a, b, m, ss: v5_comp(main, boot, nm, a, b, m, ss, atms, cases)
    t04 = pd.DataFrame([r for nm, a, b in V5_RQ1 for m in ("success5", "log_miss") for r in comp(nm, a, b, m, seeds)])
    t06 = pd.DataFrame([r for a in ARMS_E3 for m in ("log_miss", "success5")
                        for r in comp(f"J-{a}", (a, G), R0_5, m, seeds)])
    rows = [r for a in RL1 + RL2 for r in comp(f"R-{a}", V2S5, (a, OWN), "success5", rl_seeds)]
    rows += comp("R-imit", ("dagger_fnpeg", OWN), FN5, "success5", rl_seeds)
    t07 = pd.DataFrame(rows)
    t07b, gaps = v5_rl_runs(main, rels, mfile, rl_seeds)
    t07.attrs["gaps"] = gaps

    def olt(study):
        fs = sorted(mfile(study, "03_open_loop").glob("footprint_*_seed*.csv"))
        return GATE.open_loop_table(fs) if fs else pd.DataFrame(columns=EMPTY_OL)
    ol = [t for t in (olt("v5"), olt("v4")) if len(t)]
    ol = pd.concat(ol, ignore_index=True) if ol else pd.DataFrame(columns=EMPTY_OL)
    mech = v5_mechanism(cfg, df, ol, seeds)
    orb = v5_orb(cfg, main, n_total, n_b1)
    gates = {}
    for g_ in ("S0", "V1", "V2", "V3", "V4", "E0"):
        d = IO.read_json(mfile("v5", f"01_checks/{g_}.json"))
        if d is not None:
            gates[g_] = d
    as1doc = IO.git_json(commit, f"{BENCH}/AS1.json") or {"vehicles": {}}
    n_reach = sum(1 for c in cases for v in cfg["as1_vehicles"]
                  if bool(as1doc["vehicles"].get(v, {}).get("feasible", {}).get(str(int(c)), False)))
    ds = shift_analysis(cfg, main, "DS1", DS1_COMPARISONS, len(conds["DS1"]))
    a1 = shift_analysis(cfg, main, "AS1", AS1_COMPARISONS, len(conds["AS1"]), base_atmospheres=("nominal",),
                        reach_ids=AS1_FAMILY, n_reach=n_reach)
    t05 = v5_criteria(cfg, main, t04, t06, t07, mech, orb, gates, seeds, rl_seeds, ds, a1, atms)
    lg = df[df.arm.str.startswith("rl_legacy_")]
    t11 = (lg.groupby(["arm", "suite"]).agg(n=("miss_km", "size"), success5_pct=("success_5km", lambda s: 100 * s.mean()),
                                            success25_pct=("success_25km", lambda s: 100 * s.mean()),
                                            median_miss_km=("miss_km", "median"),
                                            landed_pct=("outcome", lambda s: 100 * (s == "drogue").mean()))
           .reset_index() if len(lg) else pd.DataFrame())
    log(f"  [entries] v5: {len(main):,} result flights; T04 {len(t04)} rows, T06 {len(t06)}, T07 {len(t07)}, "
        f"T05 {len(t05)} criteria")

    # ---- cell by cell against Drive's tables (4c4b011's provisional analysis) ----
    def tab(n):
        p = mfile("v5", f"05_analysis/tables/{n}.csv")
        try:
            return pd.read_csv(p) if p.exists() else pd.DataFrame()
        except pd.errors.EmptyDataError:                    # an empty table is written as an empty file
            return pd.DataFrame()
    d05 = tab("T05_criteria")
    d05 = d05.assign(measured=d05.measured.astype(str).map(lambda s: T_CLAUSE.sub("", s)).where(d05.measured.notna()))
    d08 = tab("T08_rq4_orb1")
    d11 = tab("T11_legacy_rl")
    cmp_cols = ("a", "b", "a_key", "b_key", "complete")
    t13, t13b = pd.DataFrame(ds["comp"]), pd.DataFrame(ds["drop"])
    t14, t14b = pd.DataFrame(a1["comp"]), pd.DataFrame(a1["drop"])
    cells = [compare_rows("v5 T04", t04, tab("T04_rq1_paired_differences"), ["id", "metric", "atmosphere"], 5,
                          text_cols=cmp_cols),
             crit_cells("v5 T05", t05, d05, ["question", "measured", "value", "ci_lo", "ci_hi", "p", "p_holm",
                                             "seeds_holding", "met", "valid", "status", "n_pairs", "n_expected",
                                             "ci_lo_clustered", "ci_hi_clustered", "clustered_excludes_0"],
                        bool_cols=("met", "valid", "clustered_excludes_0"))]
    for name, mine, keys, extra in (("T06_rq2_vs_r0", t06, ["id", "metric", "atmosphere"], {"text_cols": cmp_cols}),
                                    ("T07_rq3_rl", t07, ["id", "metric", "atmosphere"], {"text_cols": cmp_cols}),
                                    ("T07b_rl_runs", t07b, ["arm", "seed"], {}),
                                    ("T13_ds1_density_shear", t13, ["id"], {"text_cols": ("a", "b", "complete",
                                                                                          "per_atmosphere_pp")}),
                                    ("T13b_ds1_vs_a256", t13b, ["arm"], {}),
                                    ("T14_as1_aero_sensitivity", t14, ["id"], {"text_cols": ("a", "b", "complete",
                                                                                             "per_atmosphere_pp")}),
                                    ("T14b_as1_vs_a256", t14b, ["arm"], {})):
        d = tab(name)
        if len(d) or len(mine):
            if len(mine) and len(d):
                cells.append(compare_rows(f"v5 {name.split('_')[0]}", mine, d, keys, 5 if name != "T07b_rl_runs" else 4,
                                          **extra))
            else:
                cells.append(pd.DataFrame([{"table": f"v5 {name.split('_')[0]}", "row": "(table)", "column": "(rows)",
                                            "drive": len(d), "ledger": len(mine), "equal": False}]))
    if len(d08) or orb.get("score") is not None:
        cells.append(compare_rows("v5 T08", orb.get("score", pd.DataFrame()), d08[d08.group == "all"],
                                  ["suite", "arm", "group"], 5,
                                  cols=["n", "success_5km", "success_5km_load", "success_10km", "n_miss_10km",
                                        "requirement_lcb", "requirement_met", "g_compliant_frac", "g_compliant_lo",
                                        "g_compliant_hi"]))
    sens = orb.get("sens_table", pd.DataFrame())
    d08b = tab("T08b_rq4_q3_sensitivity")
    if len(sens) or len(d08b):
        cells.append(compare_rows("v5 T08b", sens, d08b, ["id", "subset"], 5, text_cols=("comparison", "metric"))
                     if len(sens) and len(d08b) else
                     pd.DataFrame([{"table": "v5 T08b", "row": "(table)", "column": "(rows)", "drive": len(d08b),
                                    "ledger": len(sens), "equal": False}]))
    if len(t11) or (len(d11) and "part" in d11 and (d11.part == "evaluation").any()):
        cells.append(compare_rows("v5 T11", t11, d11[d11.part == "evaluation"], ["arm", "suite"], None,
                                  cols=["n", "success5_pct", "success25_pct", "median_miss_km", "landed_pct"]))
    cells = pd.concat([c for c in cells if len(c)], ignore_index=True)

    # ---- entries ----
    def comp_row(t, id_, metric="success5", atm="all"):
        r = t[(t.id == id_) & (t.metric == metric) & (t.atmosphere == atm)] if len(t) else t
        return r.iloc[0] if len(r) else None

    def flown(key, suite="A256"):
        return int(((main.key == key) & (main.suite == suite)).sum())

    def count_rels(pattern):
        rx = re.compile(pattern)
        return sum(1 for r in rels if rx.fullmatch(r))

    n_e3 = count_rels(rf"02_models/({'|'.join(ARMS_E3)})/seed_\d+/model\.json")
    n_pol = count_rels(rf"02_policies/({'|'.join(RL1)})/seed_\d+/policy\.pt")
    grid = f"{len(cases)} cases × {len(atms)} atmospheres; MPPI arms seeds {seeds}"
    boot_txt = (f"paired hierarchical bootstrap (seeds, then cases within each atmosphere; {cfg['n_boot']:,} "
                "resamples; stream crc32('v5|<id>|<a>|<b>|<metric>|<seeds>|<atmosphere>')), plus the interval with each "
                "case's four atmospheres resampled together")
    seed_rule = "same sign in ≥ 4 of 5 seeds (per-seed McNemar tests)"
    src = (f"v3, v4 and v5 04_flights/flights.csv (= the result JSONs); analyze_v5 at {commit[:7]} (Comparer, criteria); "
           "Drive tables T04, T05 (4c4b011's provisional analysis)")
    cav_all = ("v5 is still being flown: numbers are as of the snapshot. v5's flights so far come from five commits "
               "(frozen f4503a7 and four later ones whose diffs touch orchestration and cache keys only). Drive's tables "
               "are the provisional analysis run by 4c4b011, which adds a seed-level t-test to the comparisons (stripped "
               "from the measured text before comparing; its columns are compared) and changes ORB-1's resampling.")
    E: List[dict] = []
    for c in t05.to_dict("records"):
        i = c["id"]
        kind, claim, sign = v5_claim(i)
        check = drive_check(cells, "v5 T05", [i])
        exp = v5_experiment(i)
        cav = cav_all
        src_i = src
        r = comp_row(t04, i) if i in ("G1", "G2", "G4", "G5") or i.startswith("G7") else None
        if i in ("G1", "G2", "G4", "G5") or i.startswith("G7"):
            a, b = next((a, b) for nm, a, b in V5_RQ1 if nm == i)
            rule = ("an estimate (exploratory, no pass/fail)" if i.startswith("G7") else
                    f"met: > 0 with the 95% interval above 0, {seed_rule}, B not significantly better in any atmosphere, "
                    "Holm p < 0.05 over G1, G2, G4, G5; decided only when every paired flight exists")
            design = f"{label5(*a)} − {label5(*b)}, success@5km (pp) on A256 at 4.5 g, {grid}; {boot_txt}; {rule}"
            data = (f"{int(r.n_pairs):,} of {int(r.n_expected):,} paired flights" if r is not None else
                    f"no A256 flight of {key_of(*a) if not flown(key_of(*a)) else key_of(*b)} yet")
            if r is not None:
                check += "; " + drive_check(cells, "v5 T04", [f"{i} | success5 | all"])
                if not i.startswith("G7"):
                    cav += seed_t_text(r.to_dict(), (r.ci_lo, r.ci_hi))
            if i in ("G1", "G2", "G5", "G7e"):
                cav += (" v2single's A256 flights are v3's (flown at v3's frozen commit; v4's E0b re-flight matched them),"
                        " the baselines' are v5's.")
            lm = comp_row(t04, i, "log_miss")
            if lm is not None and i in ("G1", "G2", "G7a", "G7e"):
                cav += (f" On log miss the same comparison is {lm['diff']:+.3f} [{lm.ci_lo:+.3f}, {lm.ci_hi:+.3f}] "
                        f"(geometric-mean miss ×{math.exp(lm['diff']):.2f})"
                        + (f", same sign in {int(lm.seeds_holding)} of {int(lm.n_seeds)} seeds." if int(lm.n_seeds) > 1
                           else "; both arms are deterministic, one flight per condition."))
            if i == "G7a" and lm is not None:
                cav += " So the explore arm fnpeg_180 is not FNPEG flown again: its misses differ slightly."
        elif i == "G3":
            design = ("mean peak g per atmosphere of FNPEG (≤ 4.6 g) and of v2single flown at FNPEG's realized peak g "
                      "(≤ FNPEG's + 0.1 g); decided with G4's flights")
            data = f"v2single@fnpeg_matched: {flown('v2single@fnpeg_matched'):,} A256 flights"
        elif i == "G6":
            design = ("gates V1-V4 (FNPEG and PredGuid verification, 01_checks/V*.json) must pass; FNPEG − classical and "
                      "PredGuid − classical per atmosphere (G6a, G6b) reported with it")
            data = "gate files on Drive: " + ", ".join(f"{k} ({_pass_txt(v.get('pass'))})" for k, v in gates.items())
            check += "; " + drive_check(cells, "v5 T04", ["G6a | success5 | all", "G6b | success5 | all"])
        elif exp == "E3 (RQ2)":
            design = (f"each E3 world model − R0 (v4's one-member v2 recipe) under the same MPPI at 4.5 g on A256, {grid}; "
                      f"mean paired ln(miss); {boot_txt}; J-each met: > 0 with the 95% interval above 0, {seed_rule}, "
                      f"Holm over the four; J-equiv: r0_nojepa's 90% interval inside ±{cfg['equiv_log']}; J-mech: "
                      "Spearman ρ across R0, v1 and the E3 models (open-loop error at 300 s vs closed-loop log miss)")
            rr_ = (comp_row(t06, "J-r0_nojepa" if i == "J-equiv" else i, "log_miss")
                   if i.startswith("J-") and i != "J-mech" else None)
            data = (f"{int(rr_.n_pairs):,} of {int(rr_.n_expected):,} paired flights" if rr_ is not None else
                    f"{n_e3} of {len(ARMS_E3) * len(seeds)} E3 models trained; no E3 flight yet" if i != "J-mech" else
                    f"models with both open-loop and closed-loop data: {mech.get('n_models', 0)} (R0 and v1 from v4)")
            src_i = src + ", T06"
            if rr_ is not None and i != "J-equiv":
                cav += seed_t_text(rr_.to_dict(), (rr_.ci_lo, rr_.ci_hi), "{:+.3f}")
        elif exp == "E4 (RQ3)":
            design = (f"v2single − each RL policy, success@5km on A256, RL training seeds {rl_seeds} paired with v2's "
                      f"seeds; {boot_txt}; R-each met: > 0 with the 95% interval above 0, {seed_rule}, Holm over Tier 1 "
                      f"({', '.join(RL1)}); R-imit: dagger_fnpeg − fnpeg; R-gap: fast environment − full simulator")
            rr_ = comp_row(t07, i) if i not in ("R-gap",) else None
            data = (f"{int(rr_.n_pairs):,} of {int(rr_.n_expected):,} paired flights" if rr_ is not None else
                    f"{n_pol} of {len(RL1) * len(rl_seeds)} Tier-1 policies trained; no E4 flight yet")
            src_i = src + ", T07, T07b"
            if rr_ is not None and i != "R-imit":
                cav += seed_t_text(rr_.to_dict(), (rr_.ci_lo, rr_.ci_hi))
        elif exp == "ORB-1 (RQ4)":
            if i.startswith("Q1-") or i.startswith("Q2-"):
                design = ("ORB-1 (the frozen configs/benchmark_v5/ORB1.csv): Q1, the one-sided 90% Clopper-Pearson lower "
                          f"bound on P(miss ≤ 10 km) must reach {ST.EM1_REQUIREMENT}, a fail is final at 2 misses beyond "
                          "10 km; Q2, the share of flights within the crew g-duration limits (NASA-STD-3000, deconditioned "
                          "crew) with its 95% interval, descriptive")
                x = orb["score"][orb["score"].arm == i[3:]].iloc[0]
                data = f"{int(x.n)} of {n_b1} block-1 cases flown ({n_total} in all three blocks)"
                check += "; " + drive_check(cells, "v5 T08", [f"ORB1 | {i[3:]} | all"])
            else:
                design = ("ORB-1 block 1: v2single − FNPEG / PredGuid, success@5km paired by case, cases resampled within "
                          "training-seed strata (case mod 5); met: > 0 with the 95% interval above 0, Holm over Q3a, "
                          "Q3b; '-sens': the same on the load-feasible cases, within the load limit, and per target")
                data = (f"v2single: {flown('v2single', 'ORB1')} ORB-1 flights; block 1 has {n_b1} cases")
                cav += (" 4c4b011 (7311be7) resamples seeds, then cases within each seed, for ORB-1; this ledger uses the "
                        "frozen scheme, so when v2single has flown ORB-1 the two intervals will differ by design.")
            src_i = src + ", T08, T08b"
        elif exp in ("DS1", "AS1"):
            suite = exp
            res = ds if suite == "DS1" else a1
            if i in ("D-shift", "A-shift"):
                design = (f"each arm's success@5km on {suite} minus its success@5km on A256's same cases"
                          + (" (all four A256 atmospheres)" if suite == "DS1" else " (A256's nominal atmosphere only)")
                          + "; descriptive (the error sets differ, so this is not a paired effect)")
                data = "; ".join(f"{x['arm']}: {x[f'{suite}_n']} {suite} flights" for x in res["drop"])
                check += "; " + drive_check(cells, f"v5 {'T13b' if suite == 'DS1' else 'T14b'}",
                                            [x["arm"] for x in res["drop"]])
            else:
                design = (f"{suite} ({'four altitude-varying density profiles' if suite == 'DS1' else 'the true vehicle on the published Orion trim aerodynamics'}) "
                          f"on A256's {len(cases)} cases: v2single − FNPEG / PredGuid, success@5km paired by condition, "
                          "a case's conditions averaged, cases resampled within training-seed strata; met: > 0 with the "
                          f"95% interval above 0, Holm over {' and '.join(DS1_FAMILY if suite == 'DS1' else AS1_FAMILY)}"
                          + ("; '-reach': the same on the conditions whose target the true vehicle can still reach "
                             f"({n_reach} of {len(conds['AS1'])})" if suite == "AS1" else ""))
                data = f"v2single: {flown('v2single', suite)} {suite} flights of {len(conds[suite])}"
                cav += (" 4c4b011 (7311be7) resamples seeds, then cases within each seed, here too; this ledger uses "
                        "the frozen scheme.")
            src_i = src + (", T13, T13b" if suite == "DS1" else ", T14, T14b")
        else:
            design, data = "", ""
        st = status_of(c["met"], c["status"] if c["status"] in ("pending", "not run") else None)
        E.append({"study": "v5", "id": i, "experiment": exp, "family": c["family"], "question": c["question"],
                  "claim": claim, "design": design, "data": data, "result": c["measured"], "value": c["value"],
                  "ci_lo": c["ci_lo"], "ci_hi": c["ci_hi"], "p": c["p"], "p_holm": c["p_holm"],
                  "seeds_holding": c["seeds_holding"], "met": c["met"], "status": st,
                  "verdict": verdict(kind, c["met"], st, (c["ci_lo"], c["ci_hi"]), sign), "drive_check": check,
                  "source": src_i, "caveats": cav})
    # Holm over only the family members that have a p-value yet: adding the rest can only raise a p_holm, and never
    # above m x p (Bonferroni over the whole planned family), so a verdict below that bound cannot flip on Holm's account
    has_p = {r["id"] for r in t05.to_dict("records") if fin(r.get("p"))}
    for fam, ids in V5_HOLM_FAMILIES.items():
        missing = [x for x in ids if x not in has_p]
        if not missing:
            continue
        for e in E:
            if e["id"] in ids and fin(e["p"]):
                m, bound = len(ids), min(1.0, len(ids) * float(e["p"]))
                e["caveats"] += (f" Holm ({fam}) adjusts over {m - len(missing)} of the {m} planned hypotheses so far "
                                 f"({', '.join(missing)} not run); running them can only raise this p_holm, to at most "
                                 f"{m} × p = {bound:.2g}" + (
                                     ", below 0.05, so Holm cannot overturn this verdict." if e["met"] is True and
                                     bound < 0.05 else
                                     ", above 0.05: this verdict can still change on Holm's account." if e["met"] is True
                                     else "."))
    fs = v5_final_state(mfile, ctx.get("scan5"))
    log(f"  [entries] v5 {'finished, Drive tables current: entries report them' if fs['final'] else 'not final'}"
        f" ({fs['basis']})")
    if fs["final"]:
        E = v5_drive_final(E, tab("T05_criteria"), fs, commit, cav_all, src)
        E += v5_drive_extra(mfile, tab, fs)
        cav_all = f"Read from the finished v5's Drive files ({fs['done']['basis']})."
    timing = mfile("v5", "01_checks/compute_per_decision.csv")
    tdf = IO.read_csv(timing) if timing.exists() else None
    E.append({"study": "v5", "id": "RQ5", "experiment": "timing (RQ5)", "family": "RQ5",
              "question": "What does a guidance decision cost? (compute per decision, median and p99 ms)",
              "claim": "v2's planner fits the decision budget (descriptive)",
              "design": "01_checks/compute_per_decision.csv: per arm, one A256 flight in nominal air, ms per guidance "
                        "decision on one CPU thread and on the GPU of record, and parameter counts",
              "data": "no timing file on Drive yet" if tdf is None else f"{len(tdf)} rows",
              "result": "not run" if tdf is None else "; ".join(
                  f"{r.arm} ({r.device}): median {r.ms_median:.1f} ms, p99 {r.ms_p99:.1f} ms" for r in tdf.itertuples()),
              "value": NAN, "ci_lo": NAN, "ci_hi": NAN, "p": None, "p_holm": None, "seeds_holding": None, "met": None,
              "status": "not run" if tdf is None else "estimate", "verdict": "open" if tdf is None else "estimate",
              "drive_check": "", "source": "01_checks/compute_per_decision.csv",
              "headline": "" if tdf is None or "device" not in tdf else "median ms per decision on the GPU (cuda): " + "; ".join(
                  f"{r.arm} {r.ms_median:.0f}" for r in tdf[tdf.device == "cuda"].itertuples()),
              "caveats": "The GPU of record is an NVIDIA L4 (decided in 7311be7, 2026-11-17); the timing must say so."})
    if len(t11):
        E.append({"study": "v5", "id": "legacy", "experiment": "legacy RL", "family": "section 4.6",
                  "question": "How do the legacy RL policies fly in v5's simulator? (descriptive)",
                  "claim": "The legacy RL policies are not competitive (descriptive)",
                  "design": "each final legacy model flown with its own settings on heldout_testset.csv (first "
                            f"{cfg.get('legacy_heldout_n', '?')} cases, its own held-out set) and on A256 (outside its "
                            "training distribution); success at 5 and 25 km, median miss, landed share",
                  "data": f"{int(t11.n.sum()):,} flights of {t11.arm.nunique()} models",
                  "result": "; ".join(f"{r.arm.replace('rl_legacy_', '')} on {r.suite}: {r.success5_pct:.1f}% @5 km, "
                                      f"{r.success25_pct:.1f}% @25 km, median miss {r.median_miss_km:.0f} km, landed "
                                      f"{r.landed_pct:.0f}%" for r in t11.itertuples()),
                  "headline": "within 25 km, by suite: " + "; ".join(
                      f"{arm.replace('rl_legacy_', '')} " + ", ".join(f"{r.suite} {r.success25_pct:.1f}%"
                                                                       for r in g.itertuples())
                      for arm, g in t11.groupby("arm", sort=False)),
                  "value": NAN, "ci_lo": NAN, "ci_hi": NAN, "p": None, "p_holm": None, "seeds_holding": None,
                  "met": None, "status": "estimate", "verdict": "estimate",
                  "drive_check": drive_check(cells, "v5 T11", list(t11.arm + " | " + t11.suite)),
                  "source": "v5 04_flights (arms rl_legacy_*); T11 part evaluation", "caveats": cav_all})
    return {"entries": E, "criteria": t05.assign(study="v5"), "cells": cells, "v5_final": fs,
            "details": {"v5_T04": t04, "v5_T06": t06, "v5_T07": t07, "v5_T07b": t07b, "v5_T08_all": orb.get("score"),
                        "v5_T08b": orb.get("sens_table"), "v5_T13": t13, "v5_T13b": t13b, "v5_T14": t14,
                        "v5_T14b": t14b, "v5_T11_eval": t11}}


def _pass_txt(v) -> str:
    return "pass" if v is True else ("FAIL" if v is False else "pending")


# ============================================================================
# v3 (analyze_v3 at f0094aa6)
# ============================================================================
V3_LEARNED = ("v1", "v2", "v2single")                                                # study_v3.LEARNED
V3_COMPARISONS = [("v2", "v1"), ("v2", "classical"), ("v2", "v2single"), ("v1", "classical")]
V3_BRIDGE_REF_MEDIAN_KM = {"nominal": 0.90, "mismatch": 1.29, "mismatch_high": 1.89, "out_of_range": 2.42}
V3_CLAIMS = {
    "C1": ("test", "v2 beats v1 at an equal planning budget (success@5km at 4.5 g)", 1),
    "C2": ("test", "v2 beats the classical controller at 4.5 g (success@5km)", 1),
    "C3": ("check", "The comparison is load-matched (v2 − classical mean peak g ≤ +0.5 g in every atmosphere)", 1),
    "C4": ("check", "v2 reaches ≥ 90% success@5km on the feasible conditions of every atmosphere", 1),
    "C5": ("check", "v2 is no worse on heating (median paired peak heat-rate and heat-load ratios ≤ 1.10)", 1),
    "C6": ("check", "v2 is stable across seeds (success@5km range ≤ 10 pp in every atmosphere)", 1),
    "C7": ("test", "The ensemble matters: v2's 5 members beat a single member (secondary)", 1),
    "Bridge": ("check", "v3 reproduces v2's first run (v2 at 8 g, seed 0, the 16 bridge cases: median miss within 1 km "
                        "of v2's in every atmosphere)", 1),
}


def same_frame(a: Optional[pd.DataFrame], b: Optional[pd.DataFrame]) -> bool:
    """Two tables with the same columns, rows and values (numbers to 1e-12 relative)."""
    if a is None or b is None or list(a.columns) != list(b.columns) or len(a) != len(b):
        return False
    try:
        pd.testing.assert_frame_equal(a.reset_index(drop=True), b.reset_index(drop=True), check_dtype=False,
                                      rtol=1e-12, atol=0.0)
        return True
    except AssertionError:
        return False


def v3_flights(f3: Path, testset: pd.DataFrame, atms: Sequence[str]) -> pd.DataFrame:
    """analyze_v3.load_flights: v3's flights (S.collect_flights = the result JSONs = flights.csv read with the
    round-trip parser) joined with the frozen test set's feasibility flags."""
    df = pd.read_csv(f3, low_memory=False, float_precision="round_trip")
    feas = testset.melt(id_vars=["case"], value_vars=[f"feasible_{t}" for t in atms], var_name="atmosphere",
                        value_name="feasible")
    feas["atmosphere"] = feas.atmosphere.str.replace("feasible_", "", regex=False)
    df = df.merge(feas, on=["case", "atmosphere"], how="left")
    df["seed"] = df.seed.fillna(-1).astype(int)
    df["mppi_rep"] = df.mppi_rep.fillna(-1).astype(int)
    return df


def v3_cube(df, ctrl, col, seeds, cases, atms, load) -> np.ndarray:
    """analyze_v3.cube: learned arms at the load, MPPI repetition 0, [S, A, C]; others their seed -1 flights [1, A, C]."""
    d = df[df.controller == ctrl]
    det = ctrl not in V3_LEARNED
    d = d[d.seed == -1] if det else d[(d.load == load) & (d.mppi_rep == 0)]
    return ST.cube_from_rows(d, col, seeds, atms, cases, deterministic=det)


def v3_criteria(cfg, df, P, t03, t04, atms) -> pd.DataFrame:
    """analyze_v3.criteria (C1-C7, Bridge) and analyze's Holm over C1, C2, C7, line for line."""
    out = []

    def row(id_, q, measured, met, p=None):
        out.append({"id": id_, "question": q, "measured": measured, "met": bool(met), "p": p, "p_holm": None})

    def get(a, b, metric, atm="all"):
        r = t03[(t03.a == a) & (t03.b == b) & (t03.metric == metric) & (t03.atmosphere == atm)]
        return r.iloc[0] if len(r) else None

    def seeds_holding(a, b):
        d = t04[(t04.a == a) & (t04.b == b)]
        return int((d.success5_diff_pp > 0).sum()), len(d)

    for id_, a, b, q in (("C1", "v2", "v1", "Is v2 better than v1 at an equal budget?"),
                         ("C2", "v2", "classical", "Does v2 beat the classical controller?")):
        r = get(a, b, "success5")
        if r is None:
            row(id_, q, "not run", False)
            continue
        k, n = seeds_holding(a, b)
        met = r["diff"] > 0 and r["ci_lo"] > 0 and k >= max(1, n - 1)
        extra = ""
        if id_ == "C2":
            worse = [t for t in atms if (rr := get(a, b, "success5", t)) is not None and rr["ci_hi"] < 0]
            met = met and not worse
            extra = f"; classical significantly better in: {', '.join(worse) if worse else 'none'}"
        row(id_, q, f"success@5km {r['diff']:+.1f} pp [{r['ci_lo']:+.1f}, {r['ci_hi']:+.1f}], holds in {k}/{n} seeds"
            + extra, met, r["p_boot"])
    g = P.groupby(["controller", "atmosphere"]).peak_g.mean()
    if "v2" in g.index.get_level_values(0) and "classical" in g.index.get_level_values(0):
        gaps = {t: g["v2"].get(t, np.nan) - g["classical"].get(t, np.nan) for t in atms}
        row("C3", "Is the comparison really load-matched?",
            "v2 − classical mean peak g: " + ", ".join(f"{ATM_LAB[t]} {v:+.2f}" for t, v in gaps.items()),
            all(np.isfinite(v) and v <= 0.5 for v in gaps.values()))
    fe = P[P.feasible.astype(bool) & (P.controller == "v2")]
    if len(fe):
        s5 = fe.groupby("atmosphere").success_5km.mean() * 100
        row("C4", "Does v2 reach the goal (≥ 90% within 5 km, feasible conditions)?",
            ", ".join(f"{ATM_LAB[t]} {s5.get(t, np.nan):.1f}%" for t in atms), all(s5.get(t, 0) >= 90 for t in atms))
    v2 = P[P.controller == "v2"].set_index(["seed", "case", "atmosphere"])
    cl = P[P.controller == "classical"].set_index(["case", "atmosphere"])
    if len(v2) and len(cl):
        j = v2.join(cl[["peak_qdot_MWm2", "heat_load_MJm2"]], on=["case", "atmosphere"], rsuffix="_cl")
        rq = float((j.peak_qdot_MWm2 / j.peak_qdot_MWm2_cl).median())
        rl = float((j.heat_load_MJm2 / j.heat_load_MJm2_cl).median())
        row("C5", "Is v2 no worse on heating (median paired ratio ≤ 1.10)?",
            f"peak heat rate ratio {rq:.3f}, heat load ratio {rl:.3f}", rq <= 1.10 and rl <= 1.10)
    ps = P[P.controller == "v2"].groupby(["atmosphere", "seed"]).success_5km.mean().unstack() * 100
    if len(ps) and ps.shape[1] > 1:
        rng_ = (ps.max(1) - ps.min(1))
        row("C6", "Is v2 stable across seeds (success@5km range ≤ 10 pp)?",
            ", ".join(f"{ATM_LAB[t]} {rng_.get(t, np.nan):.1f} pp" for t in atms), all(rng_.get(t, 99) <= 10 for t in atms))
    r = get("v2", "v2single", "success5")
    if r is not None:
        row("C7", "Does the ensemble matter (secondary)?",
            f"v2 − single member success@5km {r['diff']:+.1f} pp [{r['ci_lo']:+.1f}, {r['ci_hi']:+.1f}]",
            r["diff"] > 0 and r["ci_lo"] > 0, r["p_boot"])
    leg = df[(df.controller == "v2") & (df.load == f"{cfg['g_legacy']:g}g") & (df.seed == 0) & (df.case < 16)]
    if len(leg):
        med = leg.groupby("atmosphere").miss_km.median()
        dev = {t: abs(med.get(t, np.nan) - V3_BRIDGE_REF_MEDIAN_KM[t]) for t in atms}
        row("Bridge", "Does v3 reproduce v2's first run (seed 0, 8 g, 16 bridge cases)?",
            ", ".join(f"{ATM_LAB[t]} {med.get(t, np.nan):.2f} vs {V3_BRIDGE_REF_MEDIAN_KM[t]:.2f} km" for t in atms),
            all(np.isfinite(v) and v <= 1.0 for v in dev.values()))
    tested = [i for i, c in enumerate(out) if c.get("p") is not None and np.isfinite(c["p"])]
    if tested:
        for i, pa in zip(tested, ST.holm([out[i]["p"] for i in tested])):
            out[i]["p_holm"] = pa
            out[i]["met"] = bool(out[i]["met"] and pa < 0.05)
    return pd.DataFrame(out)


def v3_entries(ctx: dict, boot: Boot, log=print) -> dict:
    cfg, mfile, commit = ctx["cfg3"], ctx["mfile"], ctx["commit3"]
    atms = GATE.atmospheres(commit)
    ts_rel = "StochasticEntrySim/" + cfg.get("testset_csv", "configs/v3_testset.csv")
    full = IO.git_csv(commit, ts_rel)
    testset = full if cfg.get("cases") is None else full[full.case.isin(cfg["cases"])].reset_index(drop=True)
    ts_same = same_frame(IO.read_csv(mfile("v3", "01_testset/v3_testset.csv")), full)
    cases = sorted(int(c) for c in testset.case)
    df = v3_flights(mfile("v3", "04_flights/flights.csv"), testset, atms)
    load = f"{cfg['g_primary']:g}g"
    P = df[(df.controller.isin(V3_LEARNED) & (df.load == load) & (df.mppi_rep == 0)) | df.controller.str.startswith("classical")]
    seeds = sorted(int(s) for s in P[P.controller == "v2"].seed.unique() if s >= 0)
    cb = lambda ctrl, col: v3_cube(df, ctrl, col, seeds, cases, atms, load)
    present = set(P.controller)
    rows = []
    for a_, b_ in V3_COMPARISONS:
        if a_ not in present or b_ not in present or not seeds:
            continue
        for metric, col, stat in (("success5", "success_5km", "mean"), ("miss_median", "miss_km", "median"),
                                  ("miss_p90", "miss_km", "p90")):
            XA, XB = cb(a_, col), cb(b_, col)
            rows.append({"a": a_, "b": b_, "metric": metric, "atmosphere": "all",
                         **boot.v3(f"v3|{a_}|{b_}|{metric}", XA, XB, stat, 17)})
            for i, t in enumerate(atms):
                rows.append({"a": a_, "b": b_, "metric": metric, "atmosphere": t,
                             **boot.v3(f"v3|{a_}|{b_}|{metric}", XA, XB, stat, 17 + i + 1, atm=i)})
    t03 = pd.DataFrame(rows)
    if len(t03):
        t03.loc[t03.metric == "success5", ["diff", "ci_lo", "ci_hi"]] *= 100
    rows = []
    for a_, b_ in V3_COMPARISONS:
        if a_ not in present or b_ not in present:
            continue
        SA, SB = cb(a_, "success_5km"), cb(b_, "success_5km")
        MA, MB = cb(a_, "miss_km"), cb(b_, "miss_km")
        for k, s_ in enumerate(seeds):
            ka, kb = (k if SA.shape[0] > 1 else 0), (k if SB.shape[0] > 1 else 0)
            n10, n01, pm = ST.mcnemar_p(SA[ka].ravel(), SB[kb].ravel())
            w, n, ps_ = ST.sign_test(MA[ka].ravel(), MB[kb].ravel())
            with np.errstate(all="ignore"):
                rows.append({"a": a_, "b": b_, "seed": s_,
                             "success5_diff_pp": 100 * (np.nanmean(SA[ka]) - np.nanmean(SB[kb])),
                             "a_only_success": n10, "b_only_success": n01, "mcnemar_p": pm, "miss_wins_a": w,
                             "miss_nonties": n, "sign_p": ps_})
    t04 = pd.DataFrame(rows)
    t05 = v3_criteria(cfg, df, P, t03, t04, atms)
    log(f"  [entries] v3: {len(df):,} flights, seeds {seeds}; T03 {len(t03)} rows, T04 {len(t04)}, T05 {len(t05)}")
    tab = lambda n: pd.read_csv(mfile("v3", f"05_analysis/tables/{n}.csv"))
    cells = pd.concat([compare_rows("v3 T03", t03, tab("T03_paired_differences"), ["a", "b", "metric", "atmosphere"], 4),
                       compare_rows("v3 T04", t04, tab("T04_per_seed_tests"), ["a", "b", "seed"], 4),
                       crit_cells("v3 T05", t05, tab("T05_criteria"), ["question", "measured", "met", "p", "p_holm"],
                                  bool_cols=("met",))], ignore_index=True)

    grid = f"{len(cases)} cases × {len(atms)} atmospheres, seeds {seeds}"
    boot_txt = (f"paired hierarchical bootstrap (seeds, then cases within each atmosphere; {cfg['n_boot']:,} resamples; "
                "random seed 17 pooled, 18-21 per atmosphere)")
    src = (f"v3 04_flights/flights.csv (= the result JSONs); {ts_rel[len('StochasticEntrySim/'):]} at {commit[:8]} "
           f"(feasibility); analyze_v3 at {commit[:8]} (hboot, criteria); Drive tables T03, T04, T05")
    cav_all = ("Learned arms at 4.5 g, MPPI repetition 0; classical flown once per condition and repeated over seeds. "
               "The test set's feasibility flags come from the frozen commit's configs/v3_testset.csv, "
               + ("identical to Drive's 01_testset/v3_testset.csv." if ts_same else
                  "which DIFFERS from Drive's 01_testset/v3_testset.csv (Drive wins; the analysis read the commit's)."))
    crit = {r["id"]: r for r in t05.to_dict("records")}
    E = []
    for c in t05.to_dict("records"):
        i = c["id"]
        kind, claim, sign = V3_CLAIMS.get(i, ("check", "", 1))
        cav = cav_all
        value, lo, hi, holding = NAN, NAN, NAN, None
        if i in ("C1", "C2", "C7"):
            a, b = {"C1": ("v2", "v1"), "C2": ("v2", "classical"), "C7": ("v2", "v2single")}[i]
            r = t03[(t03.a == a) & (t03.b == b) & (t03.metric == "success5") & (t03.atmosphere == "all")].iloc[0]
            value, lo, hi = r["diff"], r.ci_lo, r.ci_hi
            rule = ("met: > 0 with the 95% interval above 0" + (", holds in ≥ n−1 seeds (per-seed McNemar)"
                                                                 if i != "C7" else "")
                    + (", classical not significantly better in any atmosphere" if i == "C2" else "")
                    + ", Holm p < 0.05 over C1, C2, C7")
            design = f"{a} − {b}, success@5km (pp) at 4.5 g, {grid}; {boot_txt}; {rule}"
            n_a, n_b = int(np.isfinite(cb(a, "success_5km")).sum()), int(np.isfinite(cb(b, "success_5km")).sum())
            data = f"{n_a:,} flights of {a}, {n_b:,} of {b}"
            diffs = t04[(t04.a == a) & (t04.b == b)].success5_diff_pp.tolist()
            holding = f"{sum(d > 0 for d in diffs)}/{len(diffs)}" if i != "C7" else None
            cav += seed_t_text(ST.seed_t(diffs), (lo, hi)).replace("v5 audit A1", "the v5 audit's A1, not v3's plan")
            for metric, lab in (("miss_median", "median miss"), ("miss_p90", "p90 miss")):
                m = t03[(t03.a == a) & (t03.b == b) & (t03.metric == metric) & (t03.atmosphere == "all")]
                if len(m):
                    m = m.iloc[0]
                    cav += f" {lab.capitalize()} {m['diff']:+.2f} km [{m.ci_lo:+.2f}, {m.ci_hi:+.2f}]."
            if i == "C2" and "C3" in crit and not crit["C3"]["met"]:
                gpk = P.groupby(["controller", "atmosphere"]).peak_g.mean()
                over = [f"{ATM_LAB[t]} {gpk[('v2', t)] - gpk[('classical', t)]:+.2f} g" for t in atms
                        if ("v2", t) in gpk.index and ("classical", t) in gpk.index
                        and not gpk[("v2", t)] - gpk[("classical", t)] <= 0.5]
                cav += (" C3 is not met: v2's mean peak g exceeds classical's by more than the 0.5 g allowed in "
                        + (", ".join(over) or "an atmosphere without both arms")
                        + ", so C2 compares the two at unequal loads; v4's L1 and L2 repeat it at a matched load.")
        elif i == "C3":
            design = "mean peak g of v2 at 4.5 g minus classical's, per atmosphere; met when ≤ +0.5 g in all four"
            data = f"{int((P.controller == 'v2').sum()):,} v2 flights, {int((P.controller == 'classical').sum())} classical"
        elif i == "C4":
            design = ("v2's success@5km on the conditions whose target is inside the conservative 4.5 g footprint "
                      "(feasible_<atmosphere> in the frozen test set), per atmosphere, pooled over seeds; met when ≥ 90% "
                      "in all four")
            fe = P[P.feasible.astype(bool) & (P.controller == "v2")]
            data = f"{len(fe):,} feasible v2 flights of {int((P.controller == 'v2').sum()):,}"
        elif i == "C5":
            design = ("median over v2's flights of the paired ratios v2 / classical (same case and atmosphere) of peak "
                      "heat rate and of heat load; met when both ≤ 1.10")
            data = f"{int((P.controller == 'v2').sum()):,} v2 flights paired with classical's"
        elif i == "C6":
            design = "per atmosphere, the range over seeds of v2's success@5km; met when ≤ 10 pp in all four"
            data = f"v2, {len(seeds)} seeds"
        elif i == "Bridge":
            br = sorted(int(c) for c in testset[testset["set"] == "bridge"].case) if "set" in testset else []
            design = ("v2 at 8 g, seed 0, cases 0-15 ("
                      + ("the frozen test set's 'bridge' set, v2's 16 cases" if br == list(range(16)) else
                         f"the frozen test set's 'bridge' set is {len(br)} cases, not exactly cases 0-15")
                      + "): median miss per atmosphere against v2's first run ("
                      + ", ".join(f"{ATM_LAB[t]} {v:.2f}" for t, v in V3_BRIDGE_REF_MEDIAN_KM.items())
                      + " km, analyze_v3.BRIDGE_REF_MEDIAN_KM); met when within 1.0 km in all four")
            leg = df[(df.controller == "v2") & (df.load == f"{cfg['g_legacy']:g}g") & (df.seed == 0) & (df.case < 16)]
            data = f"{len(leg)} v2 flights at 8 g"
            cav += " The reference medians are typed into analyze_v3; " + _bridge_refs(mfile) + "."
        else:
            design, data = "", ""
        st = status_of(c["met"])
        E.append({"study": "v3", "id": i, "experiment": "v3 confirmatory study", "family": "v3 section 8.2",
                  "question": c["question"], "claim": claim, "design": design, "data": data, "result": c["measured"],
                  "value": value, "ci_lo": lo, "ci_hi": hi, "p": c["p"], "p_holm": c["p_holm"], "seeds_holding": holding,
                  "met": c["met"], "status": st, "verdict": verdict(kind, c["met"], st, (lo, hi), sign),
                  "drive_check": drive_check(cells, "v3 T05", [i]) + ("; " + drive_check(
                      cells, "v3 T03", [f"{a} | {b} | success5 | all"]) if i in ("C1", "C2", "C7") else ""),
                  "source": src, "caveats": cav})
    return {"entries": E, "criteria": t05.assign(study="v3"), "cells": cells,
            "details": {"v3_T03": t03, "v3_T04": t04}}


def _bridge_refs(mfile) -> str:
    """analyze_v3's typed-in bridge medians against v2's own closed_loop_summary.csv (v2 rows)."""
    s = IO.read_csv(mfile("v2", "full/closed_loop_summary.csv"))
    if s is None:
        return "v2's closed_loop_summary.csv was not found to check them against"
    s = s[s.controller == "v2"].set_index("tag").miss_med_km
    bad = [f"{ATM_LAB.get(t, t)} typed {v:.2f}, v2 {s[t]:.2f}" if t in s.index else f"{ATM_LAB.get(t, t)} not in v2"
           for t, v in V3_BRIDGE_REF_MEDIAN_KM.items() if t not in s.index or abs(s[t] - v) > 5e-3]
    return ("all four equal v2's closed_loop_summary.csv (v2 rows, 2 decimals)" if not bad else
            "they DIFFER from v2's closed_loop_summary.csv: " + "; ".join(bad))


# ============================================================================
# Before pre-registration: v1 (the executed notebook), v2 (Drive CSVs); the legacy RL training-era evaluations
# ============================================================================
V1_NOTEBOOK = ("origin/jepa-variant", "StochasticEntrySim/jepa_runs/full/ReEntryAI_JEPA_full_executed.ipynb")
V1_BUILDER = ("origin/jepa-variant", "StochasticEntrySim/jepa/build_notebook.py")     # quotes the legacy results
V2_CRITERIA_SRC = "jepa/build_notebook_v2.py section 9 (rules fixed before the full run, PLAN.md section 11.5)"


def v1_printed_table() -> Tuple[pd.DataFrame, str]:
    """The closed-loop summary the v1 notebook printed (pandas' repr of a frame indexed by tag and controller)."""
    b = IO.git_show(*V1_NOTEBOOK)
    if b is None:
        return pd.DataFrame(), "notebook not found"
    nb = json.loads(b.decode("utf-8"))
    for c in [c for c in nb["cells"] if c["cell_type"] == "code"]:
        out = "\n\n".join("".join(o["text"]) if "text" in o else "".join(o.get("data", {}).get("text/plain", ""))
                          for o in c.get("outputs", []))
        if "success_%" not in out or "closed loop:" not in out:
            continue
        rows, tag, blocks = {}, None, out.split("\n\n")
        for blk in blocks:
            lines = [l.rstrip("\\ ").rstrip() for l in blk.splitlines() if l.strip()]
            if not lines or "controller" not in "".join(lines[:3]):
                continue
            head = lines[0].split()
            for l in lines[2:]:
                parts = l.split()
                if len(parts) == len(head) + 2:
                    tag = parts[0]
                    parts = parts[1:]
                elif len(parts) != len(head) + 1:
                    continue
                ctrl, vals = parts[0], parts[1:]
                rows.setdefault((tag, ctrl), {}).update(
                    {h: (float(v) if v != "NaN" else NAN) for h, v in zip(head, vals)})
        t = pd.DataFrame([{"tag": k[0], "controller": k[1], **v} for k, v in rows.items()])
        m = re.search(r"closed loop: (\d+) episodes", out)
        return t, (m.group(0) if m else "")
    return pd.DataFrame(), "no closed-loop summary in the notebook's outputs"


def early_entries(ctx: dict, log=print) -> dict:
    mfile = ctx["mfile"]
    E, cells = [], []
    # ---- v1 ----
    t1, note = v1_printed_table()
    if len(t1):
        s2 = IO.read_csv(mfile("v2", "full/closed_loop_summary.csv"))
        same = []
        if s2 is not None:
            for tag in sorted(t1.tag.unique()):
                a = t1[(t1.tag == tag) & (t1.controller == "classical")]
                b = s2[(s2.tag == tag) & (s2.controller == "classical")]
                if len(a) and len(b):
                    cols = [c for c in t1.columns if c in s2.columns and c not in ("tag", "controller")]
                    same.append(all((pd.isna(a.iloc[0][c]) and pd.isna(b.iloc[0][c]))
                                    or abs(float(a.iloc[0][c]) - float(b.iloc[0][c])) < 5e-3 for c in cols))
        k1 = t1.set_index(["controller", "tag"])
        tags = sorted(t1.tag.unique())
        pair = lambda a, b: " / ".join(
            f"{t} {k1.at[(a, t), 'success_%']:.2f}% vs {k1.at[(b, t), 'success_%']:.2f}%, median "
            f"{k1.at[(a, t), 'miss_med_km']:.2f} vs {k1.at[(b, t), 'miss_med_km']:.2f} km, p90 "
            f"{k1.at[(a, t), 'miss_p90_km']:.2f} vs {k1.at[(b, t), 'miss_p90_km']:.2f} km"
            for t in tags if (a, t) in k1.index and (b, t) in k1.index)
        res = (f"v1 (jepa) vs classical, success within 25 km, median and p90 miss: {pair('jepa', 'classical')}; "
               f"the prediction-only planner (pred) vs classical: {pair('pred', 'classical')}")
        head1 = "v1 vs classical within 25 km: " + ", ".join(
            f"{t} {k1.at[('jepa', t), 'success_%']:.1f}% vs {k1.at[('classical', t), 'success_%']:.1f}%" for t in tags
            if ("jepa", t) in k1.index and ("classical", t) in k1.index)
        E.append({"study": "v1", "id": "v1", "experiment": "v1 closed loop", "family": "exploratory",
                  "question": "How does v1 (JEPA world model + MPPI) fly against the classical controller and the "
                              "prediction-only planner? (no pre-registered criterion)",
                  "claim": "v1 flies as well as the classical controller (descriptive; no pre-registered criterion)",
                  "design": f"the executed notebook (git {V1_NOTEBOOK[0]}): {int(t1.n.iloc[0])} held-out cases × "
                            f"{t1.tag.nunique()} conditions ({', '.join(sorted(t1.tag.unique()))}), 1 seed; success = "
                            "the simulator's 25 km radius; summary statistics only (no intervals)",
                  "data": f"printed summary only ({note}); no per-flight records were saved for the learned arms",
                  "result": res, "headline": head1, "value": NAN, "ci_lo": NAN, "ci_hi": NAN, "p": None, "p_holm": None,
                  "seeds_holding": None, "met": None, "status": "no records", "verdict": "open",
                  "drive_check": (f"v1's printed classical rows equal v2's closed_loop_summary.csv classical rows in "
                                  f"every column on {len(same)} conditions (the same classical flights)"
                                  if same and all(same) else
                                  "v1's printed classical rows DIFFER from v2's closed_loop_summary.csv" if same else
                                  "no classical row to compare"),
                  "source": f"git {V1_NOTEBOOK[0]}:{V1_NOTEBOOK[1]} (cell outputs)",
                  "caveats": "Not recomputable: the notebook saved no per-flight records for v1 or pred, so the "
                             "numbers cannot be checked or given intervals. 16 cases and 1 seed. Success is at 25 km, "
                             "not the 5 km used from v3 on. The v1 arms in v2's and v3's folders are those studies' own "
                             "re-runs of a v1 model."})
    # ---- v2 ----
    cl = IO.read_csv(mfile("v2", "full/closed_loop.csv"))
    dc = IO.read_csv(mfile("v2", "full/decision_criteria.csv"))
    fp = IO.read_csv(mfile("v2", "full/footprint_wide_test.csv"))
    sm = IO.read_csv(mfile("v2", "full/closed_loop_summary.csv"))
    if cl is not None:
        cl = cl.assign(success=cl.success.astype(str).str.lower() == "true")
        s_max = cl[cl.success].miss_km.max()
        f_min = cl[~cl.success & (cl.outcome == "drogue")].miss_km.min()
        # closed_loop_summary.csv recomputed from closed_loop.csv
        if sm is not None:
            g = cl.groupby(["tag", "controller"])
            mine = pd.DataFrame({"n": g.size(), "success_%": 100.0 * g.success.mean(), "miss_med_km": g.miss_km.median(),
                                 "miss_p90_km": g.miss_km.quantile(0.9), "peak_g_mean": g.peak_g.mean(),
                                 "rcs_fuel_kg": g.rcs_fuel_kg.mean(), "reversals": g.n_reversals.mean(),
                                 "plan_ms": g.plan_ms_mean.mean(), "wall_s": g.wall_s.mean()}).reset_index()
            cells.append(compare_rows("v2 closed_loop_summary", mine, sm, ["tag", "controller"], 2))
    rec = {} if dc is None else {str(r.criterion).split(" ")[0]: r for r in dc.itertuples(index=False)}
    m_at = lambda model, ttg: (float(fp[(fp.model == model) & (fp.ttg_s == ttg)].err_km.median())
                               if fp is not None and ((fp.model == model) & (fp.ttg_s == ttg)).any() else NAN)
    p_ = lambda ctrl, tag, fn: (float(fn(cl[(cl.controller == ctrl) & (cl.tag == tag)].miss_km))
                                if cl is not None and ((cl.controller == ctrl) & (cl.tag == tag)).any() else NAN)
    conds = sorted(cl.tag.unique()) if cl is not None else []
    v2_items = []
    v2a, v2b = m_at("v2", 200), m_at("v2", 300)
    wa, wb = m_at("v1-wide", 200), m_at("v1-wide", 300)
    na, nb = m_at("physics-nominal", 200), m_at("physics-nominal", 300)
    v2_items.append(("1", "Did the codes stay healthy? (no collapse: every member's effective rank > 16 of 64)",
                     "The JEPA codes do not collapse", None, None, "the effective ranks (model health) were not saved"))
    v2_items.append(("2", "Is it the model, not just the data? (v2's median footprint error < v1-wide's at 200 and 300 s "
                          "to go, wide test set)", "v2's gain comes from the model, not the wider data",
                     f"v2 {v2a:.1f}/{v2b:.1f} km vs v1-wide {wa:.1f}/{wb:.1f} km (200/300 s)",
                     bool(v2a < wa and v2b < wb), None))
    v2_items.append(("3", "Does v2 beat the classical predictor's model? (v2 < physics-nominal at 200 and 300 s)",
                     "v2 predicts the footprint better than the nominal physics model",
                     f"v2 {v2a:.1f}/{v2b:.1f} km vs {na:.1f}/{nb:.1f} km", bool(v2a < na and v2b < nb), None))
    v2_items.append(("4", "Is the dense-air bias gone? (truth density/mass > 1.15: |mean along-track error| at 200 s "
                          "< 2 km and < v1's)", "v2 removes v1's dense-air bias", None, None,
                     "the per-point along-track errors were not saved"))
    succ = [100 * cl[(cl.controller == "v2") & (cl.tag == t)].success.mean() for t in conds] if cl is not None else []
    mh_v2, mh_cl = p_("v2", "mismatch_high", np.median), p_("classical", "mismatch_high", np.median)
    v2_items.append(("5", "Is the closed loop robust? (v2 success ≥ 95% under all four truths, and median miss ≤ "
                          "classical's under mismatch_high)", "v2 is robust in closed loop",
                     f"v2 success {min(succ):.0f}% (worst truth); mismatch_high median v2 {mh_v2:.2f} vs classical "
                     f"{mh_cl:.2f} km" if succ else None,
                     bool(min(succ) >= 95 and mh_v2 <= mh_cl) if succ else None, None))
    wins = sum(p_("v2", t, lambda s: s.quantile(0.9)) <= p_("v2 (no unc.)", t, lambda s: s.quantile(0.9)) for t in conds)
    v2_items.append(("6", "Is the uncertainty informative? (spread-error Spearman ρ > 0.4 at 200 s, and v2's p90 miss ≤ "
                          "v2 without uncertainty's under ≥ 3 of 4 truths)", "The ensemble's uncertainty is informative",
                     f"p90 no worse than no-unc. in {wins}/4 truths (recomputed); ρ as recorded", None,
                     "the spread-error calibration was not saved: ρ is taken from decision_criteria.csv"))
    for num, q, claim, measured, met, missing in v2_items:
        r = rec.get(num)
        rec_txt = f"recorded: {r.measured} (met {r.met})" if r is not None else "not in decision_criteria.csv"
        if missing is None and measured is not None:
            same = r is not None and str(r.measured) == measured and _bool(r.met) == met
            status = "met" if met else "not met"
            result = measured + ("" if same else f" — DIFFERS from the {rec_txt}")
            vd = "supported" if met else "contradicted"
            check = ("equal to decision_criteria.csv (text and verdict)" if same else
                     "DIFFERS from decision_criteria.csv" if r is not None else "no row in decision_criteria.csv")
        else:
            status, result, vd = "no records", rec_txt, "open"
            check = "decision_criteria.csv only (nothing to recompute from)"
            if num == "6" and r is not None:
                rho = re.search(r"rho ([\d.]+)", str(r.measured))
                rec_w = re.search(r"in (\d)/4 truths", str(r.measured))
                result = (f"{rec_txt}; recomputed: p90 no worse than no-unc. in {wins}/4 truths"
                          + ("" if rho is None else f" (the ρ half, {rho.group(1)}, cannot be checked)"))
                check = (f"p90 half: {wins}/4 recomputed, "
                         + (f"equal to decision_criteria.csv's {rec_w.group(1)}/4" if rec_w and int(rec_w.group(1)) == wins
                            else f"DIFFERS from decision_criteria.csv's {rec_w.group(1) if rec_w else '?'}/4")
                         + "; ρ half: decision_criteria.csv only")
        cav = ["No interval: 16 cases and 1 seed; v2 is exploratory (before pre-registration)."]
        if cl is not None and num in ("5", "6"):
            cav.append(f"Success is the 25 km radius (the data bracket it: largest successful miss {s_max:.2f} km, "
                       f"smallest failed miss {f_min:.2f} km).")
        if missing:
            cav.append(f"Not recomputable: {missing}.")
        if num == "5":
            cav.append("v3 asked the closed-loop question again at scale, with seeds and intervals, at a 4.5 g load "
                       "(entries v3 C2, C3); v4 decomposed the gap to classical (entries v4 P1-P6).")
        E.append({"study": "v2", "id": f"v2-{num}", "experiment": "v2 decision criteria", "family": "v2 PLAN 11.5",
                  "question": q, "claim": claim,
                  "design": (f"{V2_CRITERIA_SRC}; closed loop: {cl.case.nunique() if cl is not None else '?'} cases × "
                             f"{len(conds)} truths, 1 seed, success = 25 km radius" if num in ("5", "6") else
                             f"{V2_CRITERIA_SRC}; open loop: median footprint error on the wide test set by time to go"
                             if num in ("2", "3") else V2_CRITERIA_SRC),
                  "data": ("full/closed_loop.csv" if num in ("5", "6") else "full/footprint_wide_test.csv"
                           if num in ("2", "3") else f"none on Drive ({missing})"),
                  "result": result, "value": NAN, "ci_lo": NAN, "ci_hi": NAN, "p": None, "p_holm": None,
                  "seeds_holding": None, "met": met if missing is None else (None if r is None else _bool(r.met)),
                  "status": status, "verdict": vd, "drive_check": check,
                  "source": f"{INV.FOLDERS['v2']}/full/" + ("closed_loop.csv" if num in ("5", "6") else
                                                            "footprint_wide_test.csv" if num in ("2", "3") else
                                                            "decision_criteria.csv") + "; " + V2_CRITERIA_SRC,
                  "caveats": " ".join(cav)})
    # ---- legacy RL, training-era evaluations ----
    rows = []
    for f, what in (("baseline_metrics", "classical predictor-corrector (baseline)"),
                    ("bc_policy_metrics", "behaviour clone"), ("ft_policy_metrics", "PPO fine-tuned from the clone"),
                    ("policy_metrics", "PPO with the safety shield")):
        d = IO.read_csv(mfile("legacy_rl", f"data/{f}.csv"))
        if d is None:
            continue
        ok = d.success.astype(int) == 1
        lo, hi = ST.clopper_pearson(int(ok.sum()), len(d))
        s5 = ok & (d.miss_km < 5)
        bracket = (f"{d[ok].miss_km.max():.2f}" if ok.any() else "none", f"{d[~ok].miss_km.min():.2f}" if (~ok).any()
                   else "none")
        rows.append({"file": f, "what": what, "n": len(d), "success_%": 100 * ok.mean(), "lo": 100 * lo, "hi": 100 * hi,
                     "success5_%": 100 * s5.mean(), "median": d.miss_km.median(), "bracket": bracket,
                     "k": int(ok.sum())})
    if rows:
        by = {r["file"]: r for r in rows}
        src = IO.git_show(*V1_BUILDER)
        txt = re.sub(r"\s+", " ", src.decode("utf-8")) if src else ""
        checks = []
        q = re.search(r"\*\*([\d.]+) km median miss, ([\d.]+)% success\*\*", txt)
        if q and "baseline_metrics" in by:
            b = by["baseline_metrics"]
            ok_ = f"{b['median']:.2f}" == q.group(1) and f"{b['success_%']:.1f}" == q.group(2)
            checks.append(f"baseline_metrics.csv median miss {b['median']:.2f} km, {b['success_%']:.1f}% success: "
                          + ("equal to" if ok_ else "DIFFERS from") + f" the quoted {q.group(1)} km, {q.group(2)}%")
        q = re.search(r"behavior clone stalls at a ~(\d+) km median miss", txt)
        if q and "bc_policy_metrics" in by:
            b = by["bc_policy_metrics"]
            ok_ = round(b["median"]) == int(q.group(1))
            checks.append(f"bc_policy_metrics.csv median miss {b['median']:.1f} km: "
                          + ("matches" if ok_ else "DIFFERS from") + f" the quoted ~{q.group(1)} km")
        q = re.search(r"PPO from scratch never found the reversal schedule \(~(\d+)% success\)", txt)
        if q:
            ppo = [by[f] for f in ("ft_policy_metrics", "policy_metrics") if f in by]
            ok_ = any(round(b["success_%"]) == int(q.group(1)) for b in ppo)
            checks.append(f"the quoted ~{q.group(1)}% success of PPO from scratch "
                          + ("matches " if ok_ else "matches neither PPO file (")
                          + ", ".join(f"{b['file']}.csv {b['k']} of {b['n']}" for b in ppo) + ("" if ok_ else ")"))
        legacy_check = (f"against git {V1_BUILDER[0]}:{V1_BUILDER[1]}: " + "; ".join(checks)) if checks else \
            "no quoted figures found"
        E.append({"study": "legacy RL", "id": "legacy-eval", "experiment": "legacy RL (training era)",
                  "family": "descriptive",
                  "question": "How did the legacy RL policies do in their own evaluations? (descriptive)",
                  "claim": "The legacy RL policies are far behind the classical baseline (descriptive)",
                  "design": "the training-era evaluation files (ReEntryAI/data/*.csv): one row per test case, the "
                            "simulator's success flag; 95% Clopper-Pearson intervals added here",
                  "data": "; ".join(f"{r['file']}.csv {r['n']} rows" for r in rows),
                  "result": "; ".join(f"{r['what']}: {r['success_%']:.1f}% [{r['lo']:.1f}, {r['hi']:.1f}] within "
                                      f"25 km, {r['success5_%']:.1f}% within 5 km, median miss {r['median']:.1f} km"
                                      for r in rows),
                  "headline": "within 25 km: " + ", ".join(f"{r['what'].split(' (')[0]} {r['success_%']:.1f}%"
                                                           for r in rows),
                  "value": NAN, "ci_lo": NAN, "ci_hi": NAN, "p": None, "p_holm": None, "seeds_holding": None,
                  "met": None, "status": "estimate", "verdict": "estimate", "drive_check": legacy_check,
                  "source": f"{INV.FOLDERS['legacy_rl']}/data/*.csv",
                  "caveats": "The files do not state the success rule; the data bracket a 25 km radius (largest "
                             "successful / smallest failed miss: " + "; ".join(
                                 f"{r['file']} {r['bracket'][0]} / {r['bracket'][1]} km" for r in rows)
                             + "). The policy labels are read from the file names and columns (policy_metrics.csv "
                             "carries the shield's columns, interval_violations and shield_intervention_rate); the "
                             "files name no policy. The test set and simulator version of these runs are not recorded "
                             "in the files. v5 re-flew the final models in its own simulator (entry v5 legacy)."})
    cells = pd.concat([c for c in cells if len(c)], ignore_index=True) if cells else pd.DataFrame()
    return {"entries": E, "cells": cells, "details": {"v1_printed": t1}}


# ============================================================================
# Everything
# ============================================================================
def run(ctx: dict, cache_dir: Path, log=print) -> dict:
    """ctx: mfile, docs (each study's study_config.json), gate (ledger_gate.run's result), scans (the Drive
    listings). Returns {"entries", "criteria", "cells", "details", "boot"}."""
    docs, g, mfile = ctx["docs"], ctx["gate"], ctx["mfile"]
    fr = g["frames"]
    boot = Boot(Path(cache_dir) / "boot_entries.pkl", docs["v5"]["config"]["n_boot"])
    bt = boot.at
    parts = []
    c3 = docs["v3"]
    parts.append(v3_entries({"cfg3": c3["config"], "commit3": c3["git_commit"], "mfile": mfile}, bt(c3["config"]["n_boot"]),
                            log))
    c4 = docs["v4"]
    parts.append(v4_entries({"df4": fr["df4"], "cfg4": c4["config"], "seeds4": fr["seeds4"], "atm4": fr["atm4"],
                             "cases4": fr["cases4"], "t06": g["t06"], "mech": g["mechanism"], "mfile": mfile,
                             "commit4": c4["git_commit"]}, bt(c4["config"]["n_boot"]), log))
    c5 = docs["v5"]
    scan5 = ctx["scans"].get("v5")
    parts.append(v5_entries({"cfg5": c5["config"], "mfile": mfile, "commit5": c5["git_commit"], "atm5": fr["atm5"],
                             "cases5": fr["cases5"], "e0b_failed": fr["e0b_failed"],
                             "rels5": set(scan5.rel) if scan5 is not None and len(scan5) else set(), "scan5": scan5},
                            bt(c5["config"]["n_boot"]), log))
    parts.append(early_entries({"mfile": mfile}, log))
    v6 = ctx.get("v6")
    if v6 is not None:
        parts.append({"entries": V6.entries(v6["v6_meta"], v6["v6_currency"], v6["v6"], v6["v6_gates"],
                                            v6["v6_stops"])})
    boot.save()
    order = {"v1": 0, "v2": 1, "v3": 2, "v4": 3, "v5": 4, "v6": 5, "legacy RL": 6}
    E = pd.DataFrame([e for p in parts for e in p["entries"]]).reindex(columns=ENTRY_COLS)
    res = E.result.fillna("").astype(str)                                   # a short result whole, else its first clause
    first = res.where(res.str.len() <= 200, res.str.split("; ").str[0])
    E["headline"] = E.headline.where(E.headline.notna() & (E.headline.astype(str) != ""), first)
    E["order"] = E.study.map(order).fillna(9)
    E = E.sort_values("order", kind="stable").drop(columns="order").reset_index(drop=True)
    crit = pd.concat([p["criteria"] for p in parts if "criteria" in p], ignore_index=True)
    cells = pd.concat([p["cells"] for p in parts if len(p.get("cells", []))], ignore_index=True)
    details = {k: v for p in parts for k, v in p.get("details", {}).items() if v is not None and len(v)}
    v5f = next((p["v5_final"] for p in parts if "v5_final" in p), {"final": False})
    return {"entries": E, "criteria": crit, "cells": cells, "details": details, "v5_final": v5f,
            "boot": {"computed": boot.computed, "reused": boot.reused}}
