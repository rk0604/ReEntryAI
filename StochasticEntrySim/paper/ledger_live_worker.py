"""
paper/ledger_live_worker.py

Run in a subprocess by paper/ledger_live.py. Imports the study's own analysis code at the pinned commit (an export
of that commit, read only) and runs `analyze_v5.analyze(cfg, L, L3, L4, exclude_e4=True)`, the call the "Is JEPA
needed?" notebook makes, on today's flights, into a local scratch copy of the v5 study folder. Nothing here can write
to Drive: the Drive write guard is installed before any study module is imported, and every layout points at local
folders (the scratch copy, and the ledger's local mirrors of v3 and v4).

Two substitutions, both outside the statistics:
  * study_v5.collect_flights(L) would scan L's 04_flights/results (and writes 05_analysis/cache/flights_index.pkl
    even with write=False). Here it returns the same records (every result JSON on Drive, parsed by the ledger's
    cache) and writes nothing. Its signature and return value are unchanged.
  * analyze_v5.figures is skipped (the figures read ORB-1 telemetry and draw PNGs; no table depends on them).

    python paper/ledger_live_worker.py --code <export>/StochasticEntrySim --v5 <scratch v5> --v3 <mirror v3>
           --v4 <mirror v4> --records <records.pkl> --drive "G:\\My Drive" --guard <paper/ledger_guard.py> --out <json>
"""

from __future__ import annotations

import argparse
import dataclasses
import importlib.util
import json
import os
import sys
import time
import traceback
from pathlib import Path


EXTRA_PAIRS = (   # (id, suite, ORB-1 block or None, a, b, column, scale): numbers no study table reports
    ("x.DS1.v2single-mppi_filtered.log_miss", "DS1", None, "v2single", "mppi_filtered", "log_miss", 1.0),
    ("x.AS1.v2single-mppi_filtered.log_miss", "AS1", None, "v2single", "mppi_filtered", "log_miss", 1.0),
    ("x.ORB1b1.v2single-mppi_filtered.success_5km", "ORB1", 0, "v2single", "mppi_filtered", "success_5km", 100.0),
    ("x.ORB1b1.v2single-mppi_filtered.log_miss", "ORB1", 0, "v2single", "mppi_filtered", "log_miss", 1.0),
)


def extras(cfg, L, tel_path, main, A5, np, pd) -> list:
    """Ledger computations with the study's own functions, for numbers quoted in chat that no study table reports.
    Paired comparisons use analyze_v5.orb_paired exactly as T13/T14 (DS1, AS1: a case's conditions averaged, cases
    as units) and T08b (ORB-1 block 1: paired by case) call it, keys prefixed "ledger|" so they never meet the
    study's own cache entries. ORB-1 target 0: per-arm descriptives, and the landing error split into downrange and
    crossrange by analyze_v5.orb1_telemetry (telemetry read from Drive, read only)."""
    rows = []
    for id_, suite, block, a, b, col, sc in EXTRA_PAIRS:
        d = main[main.suite == suite]
        if block is not None:
            d = d[d.block == block]
        idx = ["case"] if suite == "ORB1" else ["case", "atmosphere"]
        piv = d.pivot_table(index=idx, columns="key", values=col, aggfunc="first") if len(d) else pd.DataFrame()
        base = {"id": id_, "suite": suite, "a": a, "b": b, "metric": col, "scale": sc}
        if a not in piv or b not in piv:
            rows.append({**base, "status": "not run", "n": 0})
            continue
        p = piv[[a, b]].astype(float).dropna()
        cm = p.groupby(level="case").mean() if suite != "ORB1" else p
        r = A5.orb_paired(L, "ledger|" + id_, cm[a].to_numpy(), cm[b].to_numpy(),
                          cm.index.to_numpy() % len(cfg.seeds), cfg.n_boot)
        rows.append({**base, "status": "estimate", "n_pairs": int(len(p)), "n": r["n"], "n_seeds": r["n_seeds"],
                     "a_value": sc * float(p[a].mean()), "b_value": sc * float(p[b].mean()),
                     "diff": sc * r["diff"], "ci_lo": sc * r["ci_lo"], "ci_hi": sc * r["ci_hi"],
                     "p_boot": r["p_boot"], "seed_diffs": json.dumps([round(sc * x, 6) for x in r["seed_diffs"]]),
                     **{k: (sc * r[k] if k in ("t_lo", "t_hi", "t_diff") else r[k]) for k in ("t_diff", "t_lo", "t_hi", "t_p")
                        if k in r},
                     "computation": "analyze_v5.orb_paired (two-stage bootstrap: training seeds, then cases within a "
                                    "seed; strata case mod 5)" + ("; a case's conditions averaged" if suite != "ORB1"
                                                                   else "; paired by case")})
    # ORB-1 block 1, target 0: what the chat quoted (success, load, median miss and peak g, downrange vs crossrange)
    o = main[(main.suite == "ORB1") & (main.block == 0) & (main.target_index == 0)]
    if len(o) and tel_path is not None:
        tel = {}
        try:
            class TelL:                                       # cache in the scratch copy, telemetry from Drive
                def __getattr__(self, k):
                    return getattr(L, k)

                def telemetry_path(self, fid):
                    return tel_path(fid)
            sel = o[o.key.isin(["v2single", "mppi_filtered", "fnpeg", "predguid", "classical"])]
            t = A5.orb1_telemetry(TelL(), sel)
            tel = {r.flight_id: (r.dr_err_km, r.cr_err_km) for r in t.itertuples(index=False)}
        except Exception as e:                                # report, never fail the run for it
            rows.append({"id": "x.ORB1b1.target0.telemetry", "status": "error", "note": f"{type(e).__name__}: {e}"})
        for arm, g in o.groupby("key"):
            dc = np.array([tel.get(f, (np.nan, np.nan)) for f in g.flight_id], float)
            ok = np.isfinite(dc).all(1)
            share = (dc[ok, 1] ** 2 / (dc[ok, 0] ** 2 + dc[ok, 1] ** 2)) if ok.any() else np.array([])
            pre = f"x.ORB1b1.target0.{arm}"
            vals = {"n": len(g), "success_5km_pct": 100 * float(g.success_5km.mean()),
                    "success_5km_load_pct": 100 * float(g.success_5km_load.mean()),
                    "n_peak_g_le_4.5": int((g.peak_g <= 4.5).sum()),
                    "n_success_5km_and_peak_g_le_4.5": int((g.success_5km & (g.peak_g <= 4.5)).sum()),
                    "median_miss_km": float(g.miss_km.median()), "median_peak_g": float(g.peak_g.median()),
                    "n_telemetry": int(ok.sum()),
                    "median_abs_crossrange_km": float(np.median(np.abs(dc[ok, 1]))) if ok.any() else np.nan,
                    "median_abs_downrange_km": float(np.median(np.abs(dc[ok, 0]))) if ok.any() else np.nan,
                    "median_crossrange_share_of_miss2": float(np.median(share)) if len(share) else np.nan,
                    "frac_crossrange_dominant": float((share > 0.5).mean()) if len(share) else np.nan}
            for k, v in vals.items():
                rows.append({"id": f"{pre}.{k}", "suite": "ORB1", "a": arm, "metric": k, "status": "estimate",
                             "n": len(g), "value": v,
                             "computation": "flight records (block 1, target_index 0)" + (
                                 "; landing error split by analyze_v5.orb1_telemetry (entry frame of the nominal "
                                 "ORB-1 state): crossrange share = cr^2 / (dr^2 + cr^2)" if "range" in k else "")})
    return rows


def main() -> int:
    ap = argparse.ArgumentParser()
    for k in ("code", "v5", "v3", "v4", "records", "drive", "guard", "out", "beat", "drive_v5", "extras_out"):
        ap.add_argument(f"--{k}", required=k not in ("beat", "drive_v5", "extras_out"))
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    out: dict = {"ok": False, "started": time.time()}
    try:
        spec = importlib.util.spec_from_file_location("ledger_guard", a.guard)
        GU = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(GU)
        GU.install(a.drive)                                   # before any study module is imported
        retries = [0]
        _replace = os.replace

        def replace_retry(src, dst, *x, **k):
            """Windows only: a virus scanner or the indexer can hold a file the analysis has just written for a
            moment, and os.replace onto it then fails with WinError 5. Retry those; a Drive refusal is raised."""
            for i in range(60):
                try:
                    return _replace(src, dst, *x, **k)
                except PermissionError as e:
                    if isinstance(e, GU.DriveWriteRefused) or i == 59:
                        raise
                    retries[0] += 1
                    time.sleep(min(0.05 * (i + 1), 1.0))
        os.replace = replace_retry
        os.environ["JEPA_V5_BEAT_DIR"] = a.beat or str(Path(a.v5).parent / "beat")
        code = Path(a.code)
        sys.path.insert(0, str(code))
        os.chdir(str(code))
        import numpy as np
        import pandas as pd
        from jepa import analyze_v5 as A5
        from jepa import study_v4 as S4
        from jepa import study_v5 as S5

        recs = pd.read_pickle(a.records)
        df5 = pd.DataFrame(recs)
        log_lines = []

        def log(*x):
            m = " ".join(str(v) for v in x)
            log_lines.append(m)
            print(m, flush=True)

        def collect_flights(L, write: bool = True):          # same records, nothing written (see the docstring)
            return df5.copy()

        S5.collect_flights = collect_flights
        A5.figures = lambda *x, **k: {}
        cfg = S5.StudyConfigV5()
        L3 = S4.v3_layout(a.v3)
        L4 = S5.v4_layout(a.v4)
        L = S5.LayoutV5(a.v5, read_only=[a.v3, a.v4]).make()
        # the study's own check (study_v5.freeze_config_v5): every setting but RUNTIME_KEYS must equal the frozen one
        frozen = json.loads((L.study / "study_config.json").read_text())
        mine = json.loads(json.dumps(dataclasses.asdict(cfg), default=str))
        diff = {k: (frozen["config"].get(k), v) for k, v in mine.items() if frozen["config"].get(k) != v}
        out["config_differs_from_frozen"] = {k: v for k, v in diff.items() if k not in S5.RUNTIME_KEYS}
        out["config_runtime_keys_differ"] = sorted(k for k in diff if k in S5.RUNTIME_KEYS)
        out["config_amendments"] = [x.get("key") for x in frozen.get("amendments", []) if isinstance(x, dict)]
        t = time.time()
        R = A5.analyze(cfg, L, L3, L4, log=log, force=a.force, exclude_e4=True)
        out.update({"ok": True, "seconds": time.time() - t, "skipped": bool(R.get("skipped")),
                    "n_flights": int(R.get("n_flights", 0)), "n_v5_flights": int(R.get("n_v5_flights", 0) or 0),
                    "log": log_lines[-40:],
                    "boot": {"computed": getattr(R.get("boot"), "computed", None),
                             "reused": getattr(R.get("boot"), "reused", None)}})
        if "T15" in R:
            out["needed_answer"] = A5.needed_answer(R["T15"])
        if a.extras_out:
            t = time.time()
            df = A5.load_flights_v5(cfg, L, L3, L4)            # the same flights the analysis read
            main_ = A5.main_flights(df)
            # telemetry from Drive: the scratch layout's path, re-rooted (no Drive layout object; the guard is on)
            tel = None
            if a.drive_v5:
                tel = lambda fid: Path(a.drive_v5) / Path(L.telemetry_path(fid)).relative_to(Path(L.root))
            xs = extras(cfg, L, tel, main_, A5, np, pd)
            Path(a.extras_out).write_text(json.dumps(xs, indent=1, default=str), encoding="utf-8")
            out["extras"] = {"rows": len(xs), "seconds": round(time.time() - t, 1)}
    except Exception as e:
        out["error"] = f"{type(e).__name__}: {e}"
        out["traceback"] = traceback.format_exc()
    out["replace_retries"] = retries[0] if "retries" in locals() else None
    out["refused_writes"] = len(GU.refusals()) if "GU" in locals() else None   # analysis and extras together
    out["finished"] = time.time()
    Path(a.out).write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")
    return 0 if out.get("ok") else 1


if __name__ == "__main__":
    sys.exit(main())
