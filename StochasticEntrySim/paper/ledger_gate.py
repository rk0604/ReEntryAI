"""
paper/ledger_gate.py

The reproduction gate (the ledger's step 2). Before the ledger reports a number of its own, it recomputes the
studies' published headline numbers from the per-flight records with the pre-registered statistics, and compares
them with
    (a) the tables the studies' own analyses wrote to Drive, cell by cell, at the precision each table was written;
    (b) the sentence in the published report, at the precision it was published.
A mismatch is reported with its likely cause; nothing is adjusted to fit.

    v4_flights / v4_t06 / v4_mechanism     analyze_v4 at 25658086: load_flights_v4, T06, mechanism (M)
    v5_flights / v5_compare / v5_rates     analyze_v5 (identical for A256 at f4503a7 and at 4c4b011, the code the
                                           provisional analysis ran): load_flights_v5, Comparer, T01's success@5km
    verify_flights_csv                     each flights.csv row against its result JSON (the columns used here)
    run                                    everything: {"targets", "cells", "t06", "mechanism", "g1", "rates",
                                           "inputs", "ceiling"}

The inputs are each study's 04_flights/flights.csv (Drive copies), read the way each analysis read its inputs: an
earlier study's table with pandas' default float parser (pd.read_csv), a study's own flights with the round-trip
parser, because its analysis took them from the result JSONs (collect_flights) and the CSV's text holds exactly
those values.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from paper import ledger_io as IO
from paper import ledger_stats as ST

G, OWN = "4.5g", "own"
V4_DET = ("classical", "classical_oracle", "classical_E0a")                     # analyze_v4.DETERMINISTIC
V5_NON_RESULT_STAGES = ("gates", "tuning", "timing", "E4_curve")                 # analyze_v5.NON_RESULT_STAGES
V5_NON_TABLE_PREFIX = ("gate_", "tune_", "E0_", "diag_case10", "classical_E0a", "E0c")


# ============================================================================
# Frozen inputs
# ============================================================================
def atmospheres(commit: str) -> List[str]:
    """jepa/testset_v3.ATMOSPHERES at a commit, in its order: the atmosphere axis of every cube."""
    src = IO.git_show(commit, "StochasticEntrySim/jepa/testset_v3.py").decode("utf-8")
    block = re.search(r"^ATMOSPHERES = \{(.*?)^\}", src, re.S | re.M).group(1)
    return re.findall(r'^\s*"(\w+)":', block, re.M)


def testset_cases(commit: str, cfg: dict) -> List[int]:
    """The A256 entry cases (study_v4.load_testset: configs/v3_testset.csv, cfg['cases'] if set)."""
    t = IO.git_csv(commit, "StochasticEntrySim/" + cfg.get("testset_csv", "configs/v3_testset.csv"))
    if cfg.get("cases") is not None:
        t = t[t.case.isin(cfg["cases"])]
    return sorted(int(c) for c in t.case)


# ============================================================================
# v4 (analyze_v4 at 25658086)
# ============================================================================
def v4_flights(f3: Path, f4: Path, cfg: dict, cases: Sequence[int], e0b_failed: bool) -> pd.DataFrame:
    """analyze_v4.load_flights_v4: v3's flights.csv, read as the analysis read it (pandas' default float parser),
    and v4's flights as S4.collect_flights returned them from the result JSONs: v4's flights.csv read with the
    round-trip parser, which gives the JSONs' values exactly (verify_flights_csv)."""
    d3 = pd.read_csv(f3)
    d3["source"] = "v3"
    d4 = pd.read_csv(f4, float_precision="round_trip")
    d4["source"] = "v4"
    df = pd.concat([d3, d4], ignore_index=True)
    df["arm"] = df.controller
    if e0b_failed:
        df = df[~((df.source == "v3") & df.arm.isin(["v1", "v2", "v2single"]) & (df.load == G))]
        df["arm"] = df.arm.replace({"v1_v4run": "v1", "v2_v4run": "v2", "v2single_v4run": "v2single"})
    df["seed"] = pd.to_numeric(df.seed, errors="coerce").fillna(-1).astype(int)
    df["mppi_rep"] = pd.to_numeric(df.mppi_rep, errors="coerce").fillna(-1).astype(int)
    df["load"] = df.load.astype(str)
    df["case"] = df.case.astype(int)
    df["success_5km"] = df.success_5km.astype(str).str.lower().isin(["true", "1", "1.0"])
    df["success_2km"] = (df.outcome == "drogue") & (df.miss_km < cfg["success2_km"])
    df["log_miss"] = np.log(df.miss_km.clip(lower=cfg["log_miss_floor_km"]))
    return df[df.case.isin(list(cases))].reset_index(drop=True)


def _cube4(df, al, col, seeds, atms, cases) -> np.ndarray:
    """analyze_v4.cube: arm and load, MPPI repetition <= 0; deterministic arms [1, A, C]."""
    d = df[(df.arm == al[0]) & (df.load == al[1]) & (df.mppi_rep <= 0)]
    return ST.cube_from_rows(d, col, seeds, atms, cases, deterministic=al[0] in V4_DET)


def _present(df, al) -> bool:
    return bool(((df.arm == al[0]) & (df.load == al[1])).any())


def v4_t06(df: pd.DataFrame, seeds, atms, cases, n_boot: int) -> pd.DataFrame:
    """analyze_v4's T06: the classical -> v2 gap split into planner and model, one resample stream per load and
    metric (gap|<load>|<metric>), pooled and per atmosphere."""
    CL, MN, MNm, MT = ("classical", OWN), ("mppi_nominal", G), ("mppi_nominal", "matched"), ("mppi_truth", G)
    V2, V2m = ("v2", G), ("v2", "matched")
    cb = lambda al, col: _cube4(df, al, col, seeds, atms, cases)
    rows = []
    for load, (v2_, mn_) in ((G, (V2, MN)), ("matched", (V2m, MNm))):
        if not all(_present(df, x) for x in (v2_, mn_, CL)):
            continue
        for metric, col in (("success5", "success_5km"), ("log_miss", "log_miss")):
            Xv, Xm, Xc = cb(v2_, col), cb(mn_, col), cb(CL, col)
            sc = 100.0 if metric == "success5" else 1.0
            st = f"gap|{load}|{metric}"
            for i, t in [(None, "all")] + list(enumerate(atms)):
                seed = ST.stream_seed(st, i)
                B = lambda cubes, fn: ST.hboot(cubes, fn, n_boot, seed, atm=i)
                tot, pl, mo = B([Xv, Xc], "diff_mean"), B([Xm, Xc], "diff_mean"), B([Xv, Xm], "diff_mean")
                psh, msh = B([Xm, Xc, Xv, Xc], "share"), B([Xv, Xm, Xv, Xc], "share")
                ceil = B([cb(MT, col), Xv], "diff_mean") if load == G and _present(df, MT) else None
                with np.errstate(all="ignore"):
                    cl = float(np.nanmean(Xc[:, i] if i is not None else Xc)) * sc
                rows.append({"load": load, "metric": metric, "atmosphere": t, "classical": cl,
                             "total": tot["diff"] * sc, "total_ci_lo": tot["ci_lo"] * sc, "total_ci_hi": tot["ci_hi"] * sc,
                             "planner": pl["diff"] * sc, "planner_ci_lo": pl["ci_lo"] * sc,
                             "planner_ci_hi": pl["ci_hi"] * sc, "model": mo["diff"] * sc,
                             "model_ci_lo": mo["ci_lo"] * sc, "model_ci_hi": mo["ci_hi"] * sc,
                             "planner_share": psh["diff"], "planner_share_ci_lo": psh["ci_lo"],
                             "planner_share_ci_hi": psh["ci_hi"], "model_share": msh["diff"],
                             "model_share_ci_lo": msh["ci_lo"], "model_share_ci_hi": msh["ci_hi"],
                             "ceiling_truth_minus_v2": ceil["diff"] * sc if ceil else np.nan})
    return pd.DataFrame(rows)


def open_loop_table(files: Sequence[Path]) -> pd.DataFrame:
    """analyze_v4.open_loop_table: median and p90 footprint error per model, seed, split and time-to-go."""
    fp = pd.concat([pd.read_csv(f) for f in sorted(files)], ignore_index=True)
    return fp.groupby(["model", "seed", "split", "ttg_s"]).agg(
        err_median_km=("err_km", "median"), err_p90_km=("err_km", lambda s: s.quantile(0.9)),
        n=("err_km", "size")).reset_index()


def v4_mechanism(df: pd.DataFrame, ol: pd.DataFrame, cfg: dict, seeds) -> dict:
    """analyze_v4.mechanism: Spearman rho across R0, the A and B variants and v1 between the open-loop median error
    (test split, mechanism_ttg_s to go) and the closed-loop mean log miss, CI by resampling seeds."""
    x = ol[(ol.split == "test") & (ol.ttg_s == cfg["mechanism_ttg_s"])]
    rows = []
    for m in list(cfg["variants"]) + ["v1"]:
        for s in seeds:
            xo = x[(x.model == m) & (x.seed == s)].err_median_km
            d = df[(df.arm == m) & (df.load == G) & (df.seed == s)]
            if len(xo) and len(d):
                rows.append({"model": m, "seed": s, "ol_err_km": float(xo.iloc[0]), "log_miss": float(d.log_miss.mean())})
    tab = pd.DataFrame(rows)
    piv_x = tab.pivot_table(index="model", columns="seed", values="ol_err_km")
    piv_y = tab.pivot_table(index="model", columns="seed", values="log_miss")
    return {**ST.mechanism_rho(piv_x, piv_y, cfg["n_boot"]), "table": tab}


# ============================================================================
# v5 (analyze_v5: the A256 path is the same at f4503a7 and at 4c4b011)
# ============================================================================
def v5_flights(f3: Path, f4: Path, f5: Path, cfg: dict, a256: set, e0b_failed: bool) -> pd.DataFrame:
    """analyze_v5.load_flights_v5, the A256 part: v3's and v4's flights.csv as the analysis read them (default float
    parser), v5's flights as S5.collect_flights returned them (v5's flights.csv, round-trip parser = the JSONs)."""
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
    landed = df.outcome == "drogue"
    df["success_2km"] = landed & (df.miss_km < 2.0)
    df["success_5km"] = landed & (df.miss_km < 5.0)
    df["success_10km"] = landed & (df.miss_km <= 10.0)
    df["success_25km"] = landed & (df.miss_km < 25.0)
    df["log_miss"] = np.log(df.miss_km.clip(lower=cfg["log_miss_floor_km"]))
    df["key"] = [a if l in (G, OWN) else f"{a}@{l}" for a, l in zip(df.arm, df.load)]
    is_a = df.suite == "A256"
    keep = is_a & np.array([(c, a) in a256 for c, a in zip(df.case, df.atmosphere)])
    return df[keep].reset_index(drop=True)


def v5_main(df: pd.DataFrame) -> pd.DataFrame:
    """analyze_v5.main_flights: no gate, tuning, timing or learning-curve flights; one MPPI repetition."""
    m = ~df.stage.isin(V5_NON_RESULT_STAGES) & (df.mppi_rep <= 0) & ~df.arm.str.startswith(V5_NON_TABLE_PREFIX)
    return df[m]


def _cube5(df, al, col, seeds, atms, cases) -> np.ndarray:
    """analyze_v5.cube: A256 only; an arm whose every flight has no seed is deterministic [1, A, C]."""
    d = df[(df.arm == al[0]) & (df.load == al[1]) & (df.suite == "A256")]
    det = len(d) > 0 and bool((d.seed < 0).all())
    return ST.cube_from_rows(d, col, seeds, atms, cases, deterministic=det)


def _n_pairs(XA, XB, atm=None) -> Tuple[int, int]:
    S_ = max(XA.shape[0], XB.shape[0])
    A_, B_ = np.broadcast_to(XA, (S_,) + XA.shape[1:]), np.broadcast_to(XB, (S_,) + XB.shape[1:])
    if atm is not None:
        A_, B_ = A_[:, atm], B_[:, atm]
    ok = np.isfinite(A_) & np.isfinite(B_)
    return int(ok.sum()), int(ok.size)


def v5_compare(main: pd.DataFrame, name: str, a: tuple, b: tuple, metric: str, seeds, atms, cases,
               n_boot: int) -> List[dict]:
    """analyze_v5.Comparer: A - B pooled and per atmosphere (stream 'v5|name|a|b|metric|seeds'), the clustered
    interval and the seed-level t-test on the pooled row."""
    col, fn, scale = {"success5": ("success_5km", "diff_mean", 100.0), "success2": ("success_2km", "diff_mean", 100.0),
                      "log_miss": ("log_miss", "paired_mean", 1.0)}[metric]
    XA, XB = _cube5(main, a, col, seeds, atms, cases), _cube5(main, b, col, seeds, atms, cases)
    ps = ST.per_seed_tests(XA, XB, list(seeds), "success" if metric.startswith("success") else "logmiss")
    key = f"v5|{name}|{a}|{b}|{metric}|{list(seeds)}"
    rows = []
    for i, t in [(None, "all")] + list(enumerate(atms)):
        r = ST.hboot([XA, XB], fn, n_boot, ST.stream_seed(key, i), atm=i)
        r = {k: (v * scale if k in ("diff", "ci_lo", "ci_hi", "ci90_lo", "ci90_hi") else v) for k, v in r.items()}
        have, want = _n_pairs(XA, XB, i)
        row = {"id": name, "a_key": a[0] if a[1] in (G, OWN) else f"{a[0]}@{a[1]}",
               "b_key": b[0] if b[1] in (G, OWN) else f"{b[0]}@{b[1]}", "metric": metric, "atmosphere": t, **r,
               "n_pairs": have, "n_expected": want, "complete": bool(have == want)}
        if t == "all":
            rc = ST.hboot([XA, XB], fn, n_boot, ST.stream_seed(key + "|clustered", None), clustered=True)
            row.update({"ci_lo_clustered": rc["ci_lo"] * scale, "ci_hi_clustered": rc["ci_hi"] * scale,
                        "p_boot_clustered": rc["p_boot"]})
            k, n = ST.holds(ps, np.sign(r["diff"]) if np.isfinite(r["diff"]) and r["diff"] != 0 else 1.0)
            row.update({"seeds_holding": k, "n_seeds": n,
                        "per_seed": json.dumps([round(float(p["diff"]), 4) for p in ps]),
                        **ST.seed_t([p["diff"] for p in ps])})
        rows.append(row)
    return rows


def v5_rates(main: pd.DataFrame, keys: Sequence[str], atms) -> pd.DataFrame:
    """T01's success@5km on A256 (benchmark_v5.score: pooled over seeds; group all and per atmosphere)."""
    rows = []
    for k in keys:
        d = main[(main.suite == "A256") & (main.key == k)]
        for grp, g in [("all", d)] + [(a, d[d.atmosphere == a]) for a in atms]:
            rows.append({"suite": "A256", "arm": k, "group": grp, "n": len(g), "success_5km": float(g.success_5km.mean())})
    return pd.DataFrame(rows)


# ============================================================================
# flights.csv against the result JSONs
# ============================================================================
VERIFY_COLS = ("controller", "load", "seed", "mppi_rep", "case", "atmosphere", "outcome", "miss_km", "success_5km",
               "peak_g")


def _same_value(a, b) -> bool:
    na, nb = a is None or (isinstance(a, float) and np.isnan(a)), b is None or (isinstance(b, float) and np.isnan(b))
    if na or nb:
        return na and nb
    if isinstance(a, (bool, np.bool_)) or isinstance(b, (bool, np.bool_)):
        truthy = lambda x: str(x).strip().lower() in ("true", "1", "1.0")
        return truthy(a) == truthy(b)
    try:
        return float(a) == float(b)
    except (TypeError, ValueError):
        return str(a) == str(b)


def verify_flights_csv(flights_csv: Path, cache_pkl: Path, cols: Sequence[str] = VERIFY_COLS) -> dict:
    """Every row of a flights.csv against its result JSON in the ledger's cache (paper/ledger_io.read_results), on
    the columns the gate uses. Read with the round-trip float parser the CSV's text must give the JSONs' values
    exactly. Also counts the float values pandas' default parser (what the studies' analyses used) reads differently
    from the JSONs: those differ by about one unit in the last place."""
    if not cache_pkl.exists():
        return {"rows": 0, "checked": 0, "mismatches": 0, "missing_json": None, "examples": [], "ulp_reads": None}
    d = pd.read_csv(flights_csv, low_memory=False, float_precision="round_trip")
    fast = pd.read_csv(flights_csv, low_memory=False, usecols=["flight_id", "miss_km", "peak_g"])
    cache = pd.read_pickle(cache_pkl)
    rec = {r[:-5]: v[2] for r, v in cache.items()}
    cols = [c for c in cols if c in d.columns]
    checked = bad = missing = 0
    ex = []
    for row in d[["flight_id"] + cols].itertuples(index=False):
        j = rec.get(row.flight_id)
        if j is None:
            missing += 1
            continue
        checked += 1
        for c, v in zip(cols, row[1:]):
            if not _same_value(v, j.get(c)):
                bad += 1
                if len(ex) < 5:
                    ex.append(f"{row.flight_id}: {c} csv={v!r} json={j.get(c)!r}")
                break
    ulp = flips = 0
    for row in fast.itertuples(index=False):
        j = rec.get(row.flight_id)
        if j is None:
            continue
        ulp += sum(not _same_value(getattr(row, c), j.get(c)) for c in ("miss_km", "peak_g"))
        m, mj = row.miss_km, j.get("miss_km")
        if mj is not None and m == m and any((m < t) != (mj < t) or (m <= t) != (mj <= t) for t in SUCCESS_KM):
            flips += 1
    return {"rows": len(d), "checked": checked, "mismatches": bad, "missing_json": missing, "examples": ex,
            "ulp_reads": ulp, "ulp_of": 2 * checked, "ulp_flips": flips}


SUCCESS_KM = (2.0, 5.0, 10.0, 25.0)     # the success thresholds the v3-v5 analyses apply to miss_km


# ============================================================================
# Comparison
# ============================================================================
def same_at(ledger, drive, decimals: Optional[int]) -> bool:
    """Equal at a table's precision (decimals None: written unrounded, compared to 1e-9 relative)."""
    if isinstance(drive, str) or isinstance(ledger, str):
        return str(ledger) == str(drive)
    la, da = ledger is None or pd.isna(ledger), drive is None or pd.isna(drive)
    if la or da:
        return la and da
    ledger, drive = float(ledger), float(drive)
    if decimals is None:
        return abs(ledger - drive) <= 1e-9 * max(1.0, abs(drive))
    return abs(round(ledger, decimals) - drive) <= 1e-12 or abs(ledger - drive) <= 0.5 * 10 ** -decimals * (1 + 1e-9)


def compare_cells(table: str, mine: pd.DataFrame, drive: pd.DataFrame, keys: List[str], cols: List[str],
                  decimals: Optional[int]) -> pd.DataFrame:
    """One row per (row key, column): the Drive value, the ledger's value, equal at the table's precision."""
    m, d = mine.set_index(keys), drive.set_index(keys)
    out = []
    for idx in d.index:
        for c in cols:
            dv = d.at[idx, c] if c in d.columns else np.nan
            lv = m.at[idx, c] if (idx in m.index and c in m.columns) else np.nan
            if isinstance(dv, (pd.Series, np.ndarray)) or isinstance(lv, (pd.Series, np.ndarray)):
                raise ValueError(f"{table}: duplicate key {idx}")
            out.append({"table": table, "row": " | ".join(map(str, idx if isinstance(idx, tuple) else (idx,))),
                        "column": c, "drive": dv, "ledger": lv, "equal": same_at(lv, dv, decimals)})
    for idx in m.index.difference(d.index):
        out.append({"table": table, "row": " | ".join(map(str, idx if isinstance(idx, tuple) else (idx,))),
                    "column": "(row)", "drive": "(absent)", "ledger": "(present)", "equal": False})
    return pd.DataFrame(out)


def report_number(text: str, pattern: str, group: int = 1) -> Optional[str]:
    """The number a report sentence prints (Unicode minus read as '-'), or None when the sentence is not found."""
    m = re.search(pattern, text, re.S)
    return None if m is None else m.group(group).replace("−", "-")


def report_rates(text: str, label: str, n: int = 4) -> Optional[List[float]]:
    """The n per-atmosphere rates (%) a report's summary line prints after '<label>, success@5km:' (the line may
    wrap), in the report's order, or None when the line is not found."""
    m = re.search(rf"{re.escape(label)}, success@5km:((?:[^%]*?\d+\.\d%){{{n}}})", text, re.S)
    return None if m is None else [float(x) for x in re.findall(r"(\d+\.\d)%", m.group(1))]


# ============================================================================
# The gate
# ============================================================================
def run(mfile: Callable[[str, str], Path], docs: Dict[str, dict], reports: Dict[str, str], cache_dir: Path,
        log=print) -> dict:
    """mfile(study, rel): the mirrored Drive file; docs: each study's study_config.json; reports: report text."""
    c4, c5 = docs["v4"], docs["v5"]
    cfg4, cfg5 = c4["config"], c5["config"]
    f3, f4, f5 = (mfile(s, "04_flights/flights.csv") for s in ("v3", "v4", "v5"))
    e0b = IO.read_json(mfile("v4", "01_checks/E0b_summary.json")) or {}
    e0b_failed = e0b.get("pass") is False
    inputs = {s: {"file": "04_flights/flights.csv", "rows": None, "mtime": f.stat().st_mtime}
              for s, f in (("v3", f3), ("v4", f4), ("v5", f5))}

    # ---- v4 ----
    atm4, cases4 = atmospheres(c4["git_commit"]), testset_cases(c4["git_commit"], cfg4)
    df4 = v4_flights(f3, f4, cfg4, cases4, e0b_failed)
    seeds4 = [s for s in cfg4["seeds"] if ((df4.arm == "v2") & (df4.load == G) & (df4.seed == s)).any()] or list(cfg4["seeds"])
    log(f"  [gate] v4: {len(df4)} flights, seeds {seeds4}, {len(cases4)} cases x {len(atm4)} atmospheres, "
        f"{cfg4['n_boot']} resamples")
    t06 = v4_t06(df4, seeds4, atm4, cases4, cfg4["n_boot"])
    ol = open_loop_table([p for p in mfile("v4", "03_open_loop").glob("footprint_*_seed*.csv")])
    mech = v4_mechanism(df4, ol, cfg4, seeds4)
    log(f"  [gate] v4: T06 {len(t06)} rows; mechanism rho {mech['rho']:+.4f} over {mech['n_models']} models")

    # ---- v5 ----
    atm5, cases5 = atmospheres(c5["git_commit"]), testset_cases(c5["git_commit"], cfg5)
    a256 = {(c, a) for c in cases5 for a in cfg5["atmospheres"]}
    df5 = v5_flights(f3, f4, f5, cfg5, a256, e0b_failed)
    main5 = v5_main(df5)
    seeds5 = list(cfg5["seeds"])
    g1 = pd.DataFrame([r for m in ("success5", "log_miss") for r in
                       v5_compare(main5, "G1", ("v2single", G), ("fnpeg", OWN), m, seeds5, atm5, cases5, cfg5["n_boot"])])
    rates = v5_rates(main5, ["fnpeg", "v2single"], atm5)
    log(f"  [gate] v5: {len(main5)} A256 result flights; G1 success5 {g1.iloc[0]['diff']:+.5f}")

    # ---- cell-by-cell against Drive ----
    tab = lambda s, n: pd.read_csv(mfile(s, f"05_analysis/tables/{n}.csv"))
    d06 = tab("v4", "T06_gap_decomposition")
    cols06 = [c for c in d06.columns if c not in ("load", "metric", "atmosphere")]
    cells = [compare_cells("v4 T06_gap_decomposition", t06, d06, ["load", "metric", "atmosphere"], cols06, 4)]
    d10 = tab("v4", "T10_open_loop_by_variant")
    cells.append(compare_cells("v4 T10_open_loop_by_variant (mechanism input)", ol, d10,
                               ["model", "seed", "split", "ttg_s"], ["err_median_km", "err_p90_km", "n"], 4))
    d05 = tab("v4", "T05_criteria")
    m_row = d05[d05.id == "M"].iloc[0]
    mine_m = pd.DataFrame([{"id": "M", "value": mech["rho"], "ci_lo": mech["ci_lo"], "ci_hi": mech["ci_hi"]}])
    cells.append(compare_cells("v4 T05_criteria (M)", mine_m, d05[d05.id == "M"], ["id"], ["value", "ci_lo", "ci_hi"],
                               None))
    d04 = tab("v5", "T04_rq1_paired_differences")
    d04 = d04[d04.id == "G1"]
    cols04 = [c for c in d04.columns if c not in ("id", "a", "b", "a_key", "b_key", "metric", "atmosphere")]
    cells.append(compare_cells("v5 T04_rq1_paired_differences (G1)", g1, d04, ["id", "metric", "atmosphere"],
                               cols04, 5))
    d01 = tab("v5", "T01_metrics_by_arm")
    d01 = d01[(d01.suite == "A256") & d01.arm.isin(["fnpeg", "v2single"])]
    cells.append(compare_cells("v5 T01_metrics_by_arm (success@5km)", rates, d01, ["suite", "arm", "group"],
                               ["n", "success_5km"], 5))
    cells = pd.concat(cells, ignore_index=True)

    # ---- the headlines ----
    def t06v(load, metric, atm, col):
        r = t06[(t06.load == load) & (t06.metric == metric) & (t06.atmosphere == atm)]
        return float(r.iloc[0][col])

    def d06v(load, metric, atm, col):
        r = d06[(d06.load == load) & (d06.metric == metric) & (d06.atmosphere == atm)]
        return float(r.iloc[0][col])

    ceil_l = [t06v(G, "success5", a, "ceiling_truth_minus_v2") for a in atm4]
    ceil_d = [d06v(G, "success5", a, "ceiling_truth_minus_v2") for a in atm4]
    g1r = g1[(g1.metric == "success5") & (g1.atmosphere == "all")].iloc[0]
    d1r = d04[(d04.metric == "success5") & (d04.atmosphere == "all")].iloc[0]
    rate = lambda t, k: float(t[(t.arm == k) & (t.group == "all")].iloc[0].success_5km)
    r4, r5 = reports.get("v4", ""), reports.get("v5", "")
    num = r"([+\-\u2212]?\d+\.\d+)"
    gap = (r"Gap classical\s*\u2192\s*v2 at 4\.5 g:\s*" + num + r"\s*pp\s*=\s*planner\s*" + num + r"\s*\+\s*model\s*"
           + num)
    rho = r"Spearman rho\s*" + num + r"\s*\[" + num + r",\s*" + num + r"\]\s*over\s*(\d+)"
    g1p = (r"G1\s+Does v2 beat FNPEG\?.*?success@5km\s*" + num + r"\s*pp\s*\[" + num + r",\s*" + num
           + r"\],\s*holds in\s*(\d)/(\d)")
    fnp = r"fnpeg \(A256, pooled\):\s*success@5km\s*(\d+\.\d)%"
    v2p = r"v2single \(A256, pooled\):\s*success@5km\s*(\d+\.\d)%"
    # The v4 report prints MPPI + true physics' and v2's rate per atmosphere (1 decimal each), not the ceiling: its
    # ceiling is the largest difference of those printed rates (each rounded, so it is good to about 0.1 pp).
    rt, rv = report_rates(r4, "MPPI + true physics"), report_rates(r4, "v2 (learned model)")
    rep_ceil = (f"{max(abs(a - b) for a, b in zip(rt, rv)):.1f}"
                if rt and rv and len(rt) == len(rv) == len(atm4) else None)
    # (target, what, ledger, Drive table, tolerance = half a unit of the table's last written digit, format of the
    # report, the report's number, sources). T06 / T10 are written to 4 decimals, v5's T01 / T04 to 5, T05 unrounded.
    T = [
        ("v4 gap: total", "classical -> v2 at 4.5 g, success@5km (pp)", t06v(G, "success5", "all", "total"),
         d06v(G, "success5", "all", "total"), 5e-5, "{:+.1f}", report_number(r4, gap, 1), "v4 report p.1; T06"),
        ("v4 gap: planner", "MPPI + nominal physics - classical (pp)", t06v(G, "success5", "all", "planner"),
         d06v(G, "success5", "all", "planner"), 5e-5, "{:+.1f}", report_number(r4, gap, 2), "v4 report p.1; T06"),
        ("v4 gap: model", "v2 - MPPI + nominal physics (pp)", t06v(G, "success5", "all", "model"),
         d06v(G, "success5", "all", "model"), 5e-5, "{:+.1f}", report_number(r4, gap, 3), "v4 report p.1; T06"),
        ("v4 ceiling", "largest |MPPI + true physics - v2| over the 4 atmospheres (pp)",
         max(abs(v) for v in ceil_l), max(abs(v) for v in ceil_d), 5e-5, "{:.1f}", rep_ceil,
         "v4 report p.1 (both arms' printed rates per atmosphere, differenced); T06"),
        ("v4 mechanism", "Spearman rho, open-loop error vs closed-loop log miss", mech["rho"], float(m_row.value),
         1e-12, "{:+.2f}", report_number(r4, rho, 1), "v4 report (criteria table, M); T05"),
        ("v4 mechanism CI low", "95% interval, low end", mech["ci_lo"], float(m_row.ci_lo), 1e-12, "{:+.2f}",
         report_number(r4, rho, 2), "v4 report; T05"),
        ("v4 mechanism CI high", "95% interval, high end", mech["ci_hi"], float(m_row.ci_hi), 1e-12, "{:+.2f}",
         report_number(r4, rho, 3), "v4 report; T05"),
        ("v5 FNPEG rate", "FNPEG success@5km on A256 (%)", 100 * rate(rates, "fnpeg"), 100 * rate(d01, "fnpeg"),
         5e-4, "{:.1f}", report_number(r5, fnp), "v5 report p.1; T01"),
        ("v5 v2single rate", "v2single success@5km on A256 (%)", 100 * rate(rates, "v2single"),
         100 * rate(d01, "v2single"), 5e-4, "{:.1f}", report_number(r5, v2p), "v5 report p.1; T01"),
        ("v5 G1", "v2single - FNPEG, success@5km (pp)", float(g1r["diff"]), float(d1r["diff"]), 5e-6, "{:+.1f}",
         report_number(r5, g1p, 1), "v5 report (criteria table, G1); T04"),
        ("v5 G1 CI low", "95% interval, low end", float(g1r.ci_lo), float(d1r.ci_lo), 5e-6, "{:+.1f}",
         report_number(r5, g1p, 2), "v5 report; T04"),
        ("v5 G1 CI high", "95% interval, high end", float(g1r.ci_hi), float(d1r.ci_hi), 5e-6, "{:+.1f}",
         report_number(r5, g1p, 3), "v5 report; T04"),
        ("v5 G1 seeds", "seeds (of 5) where the pooled sign holds", float(g1r.seeds_holding),
         float(d1r.seeds_holding), 0.0, "{:.0f}", report_number(r5, g1p, 4), "v5 report; T04"),
    ]
    rows = []
    for tid, what, mine, drive, tol, fmt, rep, src in T:
        shown = fmt.format(mine)
        ok_table = abs(mine - drive) <= tol * (1 + 1e-9)
        ok_rep = None if rep is None else shown == fmt.format(float(rep))
        status = "reproduced" if ok_table and ok_rep is not False else "MISMATCH"
        rows.append({"target": tid, "what": what, "ledger": mine, "ledger_shown": shown, "drive_table": drive,
                     "table_equal": ok_table, "report_shows": rep if rep is not None else "(not stated)",
                     "report_equal": "" if ok_rep is None else ok_rep, "status": status, "sources": src})
    targets = pd.DataFrame(rows)
    for s, d in (("v3", df4[df4.source == "v3"]), ("v4", df4[df4.source == "v4"])):
        inputs[s]["rows"] = int(len(d))
    inputs["v5"]["rows"] = int((df5.source == "v5").sum())
    for s in ("v3", "v4", "v5"):
        inputs[s]["json_check"] = verify_flights_csv(mfile(s, "04_flights/flights.csv"), cache_dir / f"results_{s}.pkl")
    return {"targets": targets, "cells": cells, "t06": t06, "mechanism": mech, "g1": g1, "rates": rates,
            "inputs": inputs, "ceiling": dict(zip(atm4, ceil_l)),
            "frames": {"df4": df4, "atm4": atm4, "cases4": cases4, "seeds4": seeds4, "ol": ol,
                       "atm5": atm5, "cases5": cases5, "seeds5": seeds5, "e0b_failed": e0b_failed}}
