"""
paper/ledger_inventory.py

What is on Drive against what each study's frozen code says it should hold (the ledger's step 1). Works from file
listings only (paper/ledger_io.scan_tree): no flight file is opened here.

    parse_fid            a flight id (04_flights/results/<id>.json) -> suite, arm, load, seed, mppi rep, condition
    expected_v3/v4/v5    every flight id the frozen job builders produce from the study's frozen config
                         (study_v3.build_jobs at f0094aa6, study_v4.build_jobs at 25658086, study_v5's jobs_* at
                         f4503a7), with the stage each belongs to
    flight_inventory     per study, stage, suite, arm, load and seed: expected, result files, telemetry files, status
    artifact_inventory   models, policies, tuning, gates, tables, figures and reports, against what is expected
    folder_summary       the folders without a job list (v2, the data set, legacy RL, cost probes)

Status words: complete (every expected flight has its result and telemetry), partial, missing (none), extra
(present, not in the frozen job list), not_a_result (gate, tuning, learning-curve flights).
"""

from __future__ import annotations

import io
from typing import Dict, Iterable, List, Optional, Sequence

import numpy as np
import pandas as pd

from paper import ledger_io as IO

FOLDERS = {"v2": "ReEntryAI_jepa_v2", "v3": "ReEntryAI_jepa_v3", "v4": "ReEntryAI_jepa_v4", "v5": "ReEntryAI_jepa_v5",
           "data": "ReEntryAI_jepa_data", "legacy_rl": "ReEntryAI", "v5_gpu_cost": "ReEntryAI_v5_gpu_cost",
           "v5_rl_cost": "ReEntryAI_v5_rl_cost", "rl_v5": "ReEntryAI_rl_v5", "orb1_diag": "ReEntryAI_orb1_diag",
           "v6": "ReEntryAI_jepa_v6"}
FLIGHT_STUDIES = ("v3", "v4", "v5")
RES, TEL = "04_flights/results/", "04_flights/telemetry/"
SKIP_PREFIX = ("02_models/", "02_policies/", "03_tuning/", "05_analysis/cache/")   # listed, never opened

# v5 constants as frozen at f4503a7 (jepa/study_v5.py); the config gives seeds, arms and suites
V5_RL_TIER1 = ("dagger_fnpeg", "bcppo_fnpeg", "ppo_hist")
V5_RL_TIER2 = ("sac_hist", "ppo_matched")
V5_ORB1_ARMS = ("classical", "fnpeg", "predguid", "mppi_filtered", "v2single")
V5_EXPLORE_ARMS = ("fnpeg_180", "predguid_180", "fnpeg_oracle", "fnpeg_norelief")
V5_DET = ("classical", "fnpeg", "predguid", "fnpeg_180", "predguid_180", "fnpeg_oracle", "fnpeg_norelief")
V5_MPPI = ("mppi_filtered", "v2single", "mppi_truth")


# ============================================================================
# Flight ids
# ============================================================================
def parse_fid(fid: str, suite_prefix: bool) -> dict:
    """Inverse of fly_v3.flight_id (v3, v4) and fly_v5.flight_id_v5 (v5). seed / rep are -1 where absent."""
    t = fid.split("/")
    suite = t.pop(0) if suite_prefix else "A256"
    arm, rest = t[0], t[1:]
    if len(rest) == 1:
        load, seed, rep, cond = "own", -1, -1, rest[0]
    elif len(rest) == 2 and rest[0].startswith("seed"):
        load, seed, rep, cond = "own", int(rest[0][4:]), -1, rest[1]
    elif len(rest) == 4 and rest[1].startswith("seed") and rest[2].startswith("mppi"):
        load, seed, rep, cond = rest[0], int(rest[1][4:]), int(rest[2][4:]), rest[3]
    else:
        load, seed, rep, cond = "?", -1, -1, "/".join(rest)
    return {"suite": suite, "arm": arm, "load": load, "seed": seed, "rep": rep, "cond": cond}


def _ck(atm: str, case: int) -> str:
    return f"{atm}_case{int(case):02d}"


def _row(study, stage, suite, arm, load, seed, rep, cond, prefix_suite: bool) -> dict:
    if seed < 0:
        fid = f"{arm}/{cond}"
    elif rep < 0:
        fid = f"{arm}/seed{seed}/{cond}"
    else:
        fid = f"{arm}/{load}/seed{seed}/mppi{rep}/{cond}"
    if prefix_suite:
        fid = f"{suite}/{fid}"
    return {"study": study, "stage": stage, "suite": suite, "arm": arm, "load": load, "seed": seed, "rep": rep,
            "cond": cond, "fid": fid}


def testset_cases(commit: str, cfg: dict) -> List[int]:
    """The A256 entry cases of a study: configs/v3_testset.csv at its frozen commit, restricted to cfg['cases']."""
    t = IO.git_csv(commit, "StochasticEntrySim/" + cfg.get("testset_csv", "configs/v3_testset.csv"), comment="#")
    cases = sorted(int(c) for c in t["case"])
    if cfg.get("cases") is not None:
        cases = [c for c in cases if c in set(cfg["cases"])]
    return cases


def expected_v3(cfg: dict, cases: Sequence[int]) -> pd.DataFrame:
    """study_v3.build_jobs (f0094aa6): classical, the oracle if run_oracle, v1/v2/v2single per seed at g_primary,
    v1/v2 at g_legacy for legacy_seeds, v2 noise repetitions for noise_seed."""
    atms = cfg["atmospheres"]
    conds = [(c, a) for c in cases for a in atms]
    gp, gl = f"{cfg['g_primary']:g}g", f"{cfg['g_legacy']:g}g"
    R = []
    R += [_row("v3", "classical", "A256", "classical", "own", -1, -1, _ck(a, c), False) for c, a in conds]
    if cfg.get("run_oracle"):
        R += [_row("v3", "oracle", "A256", "classical_oracle", "own", -1, -1, _ck(a, c), False)
              for c, a in conds if a != "nominal"]
    for s in cfg["seeds"]:
        for arm in ("v1", "v2", "v2single"):
            R += [_row("v3", f"learned @{gp}", "A256", arm, gp, s, 0, _ck(a, c), False) for c, a in conds]
        if s in cfg.get("legacy_seeds", []):
            for arm in ("v1", "v2"):
                R += [_row("v3", f"legacy @{gl}", "A256", arm, gl, s, 0, _ck(a, c), False) for c, a in conds]
        if s == cfg.get("noise_seed"):
            for rep in cfg.get("noise_reps", []):
                R += [_row("v3", "planner-noise repeats", "A256", "v2", gp, s, rep, _ck(a, c), False) for c, a in conds]
    return pd.DataFrame(R)


def expected_v4(cfg: dict, cases: Sequence[int], e0b_failed: bool) -> pd.DataFrame:
    """study_v4.build_jobs (25658086): E0 (classical re-fly, E0b pairs or the full re-fly), E1 (oracle; MPPI with
    nominal/true/prior physics), E2 (v2 load curve), E4 (case-10 diagnosis), E3 (R0 + ablation variants)."""
    atms = cfg["atmospheres"]
    conds = [(c, a) for c in cases for a in atms]
    gp = f"{cfg['g_primary']:g}g"
    R = []
    R += [_row("v4", "E0", "A256", "classical_E0a", "own", -1, -1, _ck(a, k), False)
          for k in cfg["e0a_cases"] if k in cases for a in atms]
    for s in cfg["seeds"]:
        pairs = [(a3, a4) for a3, a4 in cfg["e0b_pairs"] if s == cfg["e0b_seed"]]
        if e0b_failed:
            pairs = [(a3, f"{a3}_v4run") for a3 in ("v1", "v2", "v2single")]
        for _a3, a4 in pairs:
            R += [_row("v4", "E0", "A256", a4, gp, s, 0, _ck(a, c), False) for c, a in conds]
    R += [_row("v4", "E1", "A256", "classical_oracle", "own", -1, -1, _ck(a, c), False) for c, a in conds]
    for s in cfg["seeds"]:
        for arm, load in (("mppi_nominal", gp), ("mppi_nominal", "matched"), ("mppi_truth", gp), ("mppi_prior", gp)):
            R += [_row("v4", "E1", "A256", arm, load, s, 0, _ck(a, c), False) for c, a in conds]
    for s in cfg["seeds"]:
        for load in [f"{g:g}g" for g in cfg["g_extra"]] + ["matched"]:
            R += [_row("v4", "E2", "A256", "v2", load, s, 0, _ck(a, c), False) for c, a in conds]
    if cfg["diag_case"] in cases:
        for s in cfg["seeds"]:
            for arm in ("v2", "v2single"):
                for g in (cfg["g_primary"], cfg["g_legacy"]):
                    for a in cfg["diag_atmospheres"]:
                        R.append(_row("v4", "E4", "A256", "diag_case10", f"{arm}_{g:g}g", s, 0, _ck(a, cfg["diag_case"]),
                                      False))
    for s in cfg["seeds"]:
        for name in cfg["variants"]:
            R += [_row("v4", "E3", "A256", name, gp, s, 0, _ck(a, c), False) for c, a in conds]
    return pd.DataFrame(R)


def v5_conditions(commit: str, cfg: dict, cases: Sequence[int]) -> Dict[str, list]:
    """(case, condition key, train seed) per suite, from configs/benchmark_v5 at the frozen commit."""
    out = {"A256": [(c, _ck(a, c), c) for c in cases for a in cfg["atmospheres"]],
           "DS1": [(c, _ck(a, c), c) for c in cases for a in cfg["ds1_atmospheres"]],
           "AS1": [(c, _ck(v, c), c) for c in cases for v in cfg["as1_vehicles"]]}
    orb = IO.git_csv(commit, "StochasticEntrySim/configs/benchmark_v5/ORB1.csv", comment="#")
    if cfg.get("orb1_per_block") is not None:
        per = len(orb) // orb.block.nunique()
        orb = orb[orb.case % per < cfg["orb1_per_block"]]
    out["ORB1"] = [(int(r.case), f"case{int(r.case):04d}", int(r.train_seed), int(r.block))
                   for r in orb.itertuples(index=False)]
    held = IO.git_csv(commit, "StochasticEntrySim/configs/heldout_testset.csv", comment="#")
    out["HELD256"] = [(int(i), _ck("nominal", int(i)), int(i)) for i in held["idx"] if int(i) < cfg["legacy_heldout_n"]]
    return out


def _v5_arm_rows(stage, suite, arm, conds, cfg, seed=None) -> List[dict]:
    """study_v5.arm_job's flight id for one arm on a list of conditions (seed None: the case-mod-5 rule)."""
    R = []
    for cond in conds:
        c, key, ts = cond[0], cond[1], cond[2]
        if arm in V5_DET or arm.startswith("rl_legacy_"):
            R.append(_row("v5", stage, suite, arm, "own", -1, -1, key, True))
        elif arm in V5_RL_TIER1 + V5_RL_TIER2:
            s = seed if seed is not None else int(cfg["rl_seeds"][ts % len(cfg["rl_seeds"])])
            R.append(_row("v5", stage, suite, arm, "own", s, -1, key, True))
        else:                                         # MPPI arms (E2 physics, v2single, the E3 models)
            s = seed if seed is not None else int(cfg["seeds"][ts % len(cfg["seeds"])])
            R.append(_row("v5", stage, suite, arm, f"{cfg['g_primary']:g}g", s, 0, key, True))
    return R


def legacy_arms(inv: Optional[pd.DataFrame]) -> List[str]:
    """The legacy RL arms v5 flies: one per final model in 00_study/legacy_rl_inventory.csv, named as
    study_v5.legacy_policies names them ("rl_legacy_" + the file stem, non-word characters -> "_")."""
    import re
    from pathlib import PurePosixPath
    if inv is None or not len(inv) or "kind" not in inv:
        return []
    fin = inv[inv["kind"].astype(str) == "final model"]
    return sorted({"rl_legacy_" + re.sub(r"[^A-Za-z0-9_]+", "_", PurePosixPath(str(p)).stem) for p in fin["path"]})


R0_ARM = "R0"          # study_v5.R0_ARM (f41340e): v4's R0, flown from v4's checkpoints on AS1 and DS1


def expected_v5(cfg: dict, conds: Dict[str, list], legacy_arms: Sequence[str], needed: bool = True) -> pd.DataFrame:
    """study_v5.all_stage_jobs (f4503a7) for the config's tier, without the learning-curve flights (their number
    is known only once the policies' snapshots exist). needed: also the flights plan_jepa_needed_v5.md section 2.2b
    adds (study_v5.jobs_robust at f41340e): R0 and each E3 arm on AS1 then DS1, stage E3_robust, one flight per
    condition, training seed = case mod 5. The needed notebook's other blocks are frozen-design flights."""
    R = []
    A = conds["A256"]
    R += _v5_arm_rows("A256", "A256", "fnpeg", A, cfg) + _v5_arm_rows("A256", "A256", "predguid", A, cfg)
    for s in cfg["seeds"]:
        R += _v5_arm_rows("A256", "A256", "mppi_filtered", A, cfg, s)
    for s in cfg["seeds"]:                             # v2single at FNPEG's realized peak g (G4)
        R += [_row("v5", "A256", "A256", "v2single", "fnpeg_matched", s, 0, key, True) for _c, key, _t in A]
    b1 = [c for c in conds["ORB1"] if c[3] == 0]
    for arm in V5_ORB1_ARMS:
        R += _v5_arm_rows("ORB1_block1", "ORB1", arm, b1, cfg)
    for arm in cfg["e3_arms"]:
        for s in cfg["seeds"]:
            R += _v5_arm_rows("E3", "A256", arm, A, cfg, s)
    rl = list(V5_RL_TIER1) + (list(V5_RL_TIER2) if cfg.get("tier", 1) >= 2 else [])
    for arm in rl:
        for s in cfg["rl_seeds"]:
            R += _v5_arm_rows("E4", "A256", arm, A, cfg, s)
    for arm in V5_EXPLORE_ARMS:
        R += _v5_arm_rows("explore", "A256", arm, A, cfg)
    for arm in cfg["ds1_arms"]:
        R += _v5_arm_rows("DS1", "DS1", arm, conds["DS1"], cfg)
    for arm in cfg["as1_arms"]:
        R += _v5_arm_rows("AS1", "AS1", arm, conds["AS1"], cfg)
    for arm in legacy_arms:
        R += _v5_arm_rows("legacy", "HELD256", arm, conds["HELD256"], cfg)
        R += _v5_arm_rows("legacy", "A256", arm, A, cfg)
    if needed:
        for arm in [R0_ARM] + [a for a in ("r0_nojepa", "gru_direct", "mlp_direct", "gru_pi") if a in cfg["e3_arms"]]:
            for suite in ("AS1", "DS1"):
                R += _v5_arm_rows("E3_robust", suite, arm, conds[suite], cfg)
    return pd.DataFrame(R)


def v5_non_result_stage(arm: str, suite: str = "") -> Optional[str]:
    """Flights that are not results (analyze_v5.NON_RESULT_STAGES / NON_TABLE_PREFIX): their stage, else None.
    DEV48 is the tuning and gate suite (v5_plan.md section 4.5): its classical flights set FNPEG's final speed."""
    if arm.startswith("gate_"):
        return "gates"
    if arm.startswith("tune_") or suite == "DEV48":
        return "tuning"
    if "@" in arm:
        return "E4_curve"
    if arm.startswith(("E0_", "timing_")):
        return "checks"
    return None


# ============================================================================
# The flight inventory
# ============================================================================
def present_flights(scan: pd.DataFrame, study: str) -> pd.DataFrame:
    """Result and telemetry files of one study's listing, by flight id."""
    pre = study == "v5"
    r = scan[scan.rel.str.startswith(RES) & scan.rel.str.endswith(".json")]
    t = scan[scan.rel.str.startswith(TEL) & scan.rel.str.endswith(".npz")]
    rid = r.rel.str.slice(len(RES), -len(".json"))
    tid = set(t.rel.str.slice(len(TEL), -len(".npz")))
    out = pd.DataFrame([parse_fid(f, pre) for f in rid], index=r.index)
    out["fid"], out["mtime"], out["size"] = rid.to_numpy(), r.mtime.to_numpy(), r["size"].to_numpy()
    out["has_telemetry"] = [f in tid for f in rid]
    out["study"] = study
    return out.reset_index(drop=True)


def flight_inventory(expected: pd.DataFrame, present: pd.DataFrame, study: str) -> pd.DataFrame:
    """One row per (stage, suite, arm, load, seed): expected, results, telemetry, status; plus rows for flights
    present but not expected (gates, tuning, learning curves: not_a_result; anything else: extra)."""
    keys = ["stage", "suite", "arm", "load", "seed"]
    pres = present.set_index("fid")
    e = expected.copy()
    e["has_result"] = e.fid.isin(pres.index)
    e["has_telemetry"] = [bool(pres.at[f, "has_telemetry"]) if f in pres.index else False for f in e.fid]
    e["mtime"] = [float(pres.at[f, "mtime"]) if f in pres.index else np.nan for f in e.fid]
    g = e.groupby(keys, dropna=False, sort=False).agg(          # in the frozen job list's order
        expected=("fid", "size"), results=("has_result", "sum"), telemetry=("has_telemetry", "sum"),
        newest=("mtime", "max")).reset_index()
    g["status"] = np.select([g.results == 0, (g.results == g.expected) & (g.telemetry == g.expected)],
                            ["missing", "complete"], "partial")
    extra = present[~present.fid.isin(set(expected.fid))].copy()
    if len(extra):
        extra["stage"] = ([v5_non_result_stage(a, s) or "unplanned" for a, s in zip(extra.arm, extra.suite)]
                          if study == "v5" else "unplanned")
        x = extra.groupby(keys, dropna=False).agg(results=("fid", "size"), telemetry=("has_telemetry", "sum"),
                                                  newest=("mtime", "max")).reset_index()
        x["expected"] = 0
        x["status"] = np.where(x.stage == "unplanned", "extra", "not_a_result")
        g = pd.concat([g, x], ignore_index=True)
    g.insert(0, "study", study)
    return g


def summarize(inv: pd.DataFrame) -> pd.DataFrame:
    """inv collapsed over seeds: one row per (study, stage, suite, arm, load), with the seeds and their status."""
    rows = []
    for k, d in inv.groupby(["study", "stage", "suite", "arm", "load"], sort=False, dropna=False):
        st = sorted(set(d.status))
        status = st[0] if len(st) == 1 else ("partial" if "partial" in st or "complete" in st else "/".join(st))
        seeds = sorted(int(s) for s in d.seed if s >= 0)
        rows.append({**dict(zip(["study", "stage", "suite", "arm", "load"], k)),
                     "seeds": ",".join(map(str, seeds)) if seeds else "-",
                     "expected": int(d.expected.sum()), "results": int(d.results.sum()),
                     "telemetry": int(d.telemetry.sum()), "status": status, "newest": d.newest.max()})
    return pd.DataFrame(rows)


# ============================================================================
# Everything else a study folder should hold
# ============================================================================
def _has(scan: pd.DataFrame, rel: str) -> bool:
    return bool((scan.rel == rel).any())


def _mt(scan: pd.DataFrame, rel: str) -> float:
    m = scan[scan.rel == rel]
    return float(m.mtime.max()) if len(m) else np.nan


def artifact_inventory(study: str, scan: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    """Models, policies, tuning, gates/checks, analysis outputs: expected item, present, newest time."""
    R = []

    def add(kind, item, rels: Iterable[str], note=""):
        rels = list(rels)
        n = sum(_has(scan, r) for r in rels)
        R.append({"study": study, "kind": kind, "item": item, "expected": len(rels), "present": n,
                  "status": "complete" if n == len(rels) else ("missing" if n == 0 else "partial"),
                  "newest": max([_mt(scan, r) for r in rels] or [np.nan]), "note": note})

    seeds = cfg.get("seeds", [])
    if study == "v3":
        for kind in ("v1", "v2"):
            add("model", f"02_models/{kind}/seed_k/ckpt.pt", [f"02_models/{kind}/seed_{s}/ckpt.pt" for s in seeds])
        add("open loop", "03_open_loop/*.csv", scan.rel[scan.rel.str.startswith("03_open_loop/")].tolist() or ["03_open_loop/"])
    elif study == "v4":
        for v in cfg["variants"]:
            add("model", f"02_models/{v}/seed_k/ckpt.pt", [f"02_models/{v}/seed_{s}/ckpt.pt" for s in seeds])
        for f in ("E0a.csv", "E0b.csv", "E0b_summary.json", "E0c.csv", "E0_summary.json", "E0_physics_port.json",
                  "E0_physics_fidelity.csv"):
            add("check", f"01_checks/{f}", [f"01_checks/{f}"])
        add("open loop", "03_open_loop/footprint_<model>_seed<k>.csv",
            [f"03_open_loop/footprint_{v}_seed{s}.csv" for v in list(cfg["variants"]) + ["v1"] for s in seeds],
            "mechanism (M) input")
    elif study == "v5":
        for a in cfg["e3_arms"]:
            add("model (E3)", f"02_models/{a}/seed_k/ckpt.pt", [f"02_models/{a}/seed_{s}/ckpt.pt" for s in seeds])
        rl = list(V5_RL_TIER1) + (list(V5_RL_TIER2) if cfg.get("tier", 1) >= 2 else [])
        for a in rl:
            add("policy (E4)", f"02_policies/{a}/seed_k/policy.pt",
                [f"02_policies/{a}/seed_{s}/policy.pt" for s in cfg["rl_seeds"]])
        for m in ("fnpeg", "predguid"):
            add("tuning", f"03_tuning/{m}/chosen.json", [f"03_tuning/{m}/chosen.json"])
        for a in rl:
            n = int((cfg.get("rl_tune_n") or {}).get(a, 0))
            cfgs = scan.rel[scan.rel.str.match(rf"03_tuning/rl_{a}/config_\d+\.json$")].tolist()
            add("tuning (RL)", f"03_tuning/rl_{a}/config_jj.json ({n} configurations planned)",
                [f"03_tuning/rl_{a}/config_{j:02d}.json" for j in range(n)],
                f"{len(cfgs)} configuration files on Drive")
            add("tuning (RL)", f"03_tuning/rl_{a}/chosen.json", [f"03_tuning/rl_{a}/chosen.json"])
        for gate in ("S0", "V1", "V2", "V3", "V4", "E0"):
            add("gate", f"01_checks/{gate}.json + .done", [f"01_checks/{gate}.json", f"01_checks/{gate}.done"])
        add("check", "01_checks/compute_per_decision.csv (RQ5 timing)", ["01_checks/compute_per_decision.csv"])
        add("study", "00_study/gpu_platform.json", ["00_study/gpu_platform.json"])
        add("study", "00_study/legacy_rl_inventory.csv", ["00_study/legacy_rl_inventory.csv"])
    for kind, pre in (("table", "05_analysis/tables/"), ("figure", "05_analysis/figures/"), ("report", "06_report/")):
        rels = scan.rel[scan.rel.str.startswith(pre)].tolist()
        R.append({"study": study, "kind": kind, "item": pre + "*", "expected": np.nan, "present": len(rels),
                  "status": "present" if rels else "missing",
                  "newest": float(scan[scan.rel.str.startswith(pre)].mtime.max()) if rels else np.nan,
                  "note": ", ".join(sorted(r[len(pre):].split(".")[0] for r in rels if r.endswith((".csv", ".pdf")))
                          [:40]) if kind != "figure" else f"{len(rels)} files"})
    return pd.DataFrame(R)


def folder_summary(name: str, scan: pd.DataFrame) -> pd.DataFrame:
    """File count, size and newest time per first-level subfolder (folders without a frozen job list)."""
    if not len(scan):
        return pd.DataFrame([{"folder": FOLDERS.get(name, name), "sub": "(not found)", "files": 0, "mb": 0.0,
                              "newest": np.nan}])
    sub = scan.rel.map(lambda r: r.split("/")[0] if "/" in r else "(top level)")
    g = scan.assign(sub=sub).groupby("sub").agg(files=("rel", "size"), mb=("size", lambda s: s.clip(lower=0).sum() / 1e6),
                                                newest=("mtime", "max")).reset_index()
    g.insert(0, "folder", FOLDERS.get(name, name))
    return g
