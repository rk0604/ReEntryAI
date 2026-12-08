"""
paper/ledger.py

The SpaceJEPA results ledger: what every experiment (v1-v6) has on Drive, and what its raw per-flight files say,
recomputed with the pre-registered statistics. Every number in paper/LEDGER.md and paper/ledger/*.csv is written by
this script from the files it names; nothing is typed by hand.

    python -m paper.ledger                     # from StochasticEntrySim/: inventory, reproduction gate, entries
    python -m paper.ledger --inventory-only    # step 1 only
    python -m paper.ledger --gate-only         # steps 1 and 2
    python -m paper.ledger --drive "G:\\My Drive"

Sources, in the order they win (a lower one never overrides a higher one; a disagreement is reported):
    1. the study folders on Google Drive (read-only: nothing is ever written there)
    2. the code of each study's frozen commit (00_study/study_config.json git_commit), read with git show
    3. the published reports and tables (cross-checks only)

Outputs (all stamped with the snapshot time; the v5 GPU pass may still be writing):
    paper/ledger/inventory_flights.csv     per study, stage, suite, arm, load, seed: expected / present / status
    paper/ledger/inventory_summary.csv     the same over seeds
    paper/ledger/inventory_artifacts.csv   models, policies, tuning, gates, tables, figures, reports
    paper/ledger/inventory_early.csv       v1 (notebook), v2 (closed_loop.csv), the legacy RL models and metrics
    paper/ledger/inventory_folders.csv     file counts of the folders without a frozen job list
    paper/ledger/inventory_commits.csv     which git commit flew which v5 arm (from the flight records)
    paper/ledger/inventory_local.csv       the project's local results folder against Drive (cross-check only)
    paper/ledger/inventory_changes.csv     what changed since the previous run of this script
    paper/ledger/gate_*.csv                the reproduction gate: headline numbers and the cells behind them (step 2)
    paper/ledger/entries.csv               one row per experiment entry: question, claim, design, data, result with
                                           its interval, status, verdict, Drive check, source, caveats (step 3)
    paper/ledger/entries_criteria.csv      every study's criteria table (T05) as the ledger recomputed it
    paper/ledger/entries_cells.csv         every recomputed cell against the study's own table on Drive
    paper/ledger/entries_<table>.csv       the recomputed comparison tables behind the entries (v3 T03, T04, ...)
    paper/LEDGER.md                        the readable ledger
    paper/LEDGER.pdf                       the same as a PDF, drawn from LEDGER.md (paper/ledger_pdf.py)
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional

SIM_DIR = Path(__file__).resolve().parents[1]
if str(SIM_DIR) not in sys.path:
    sys.path.insert(0, str(SIM_DIR))

import numpy as np
import pandas as pd

from paper import ledger_entries as ENT
from paper import ledger_gate as GATE
from paper import ledger_inventory as INV
from paper import ledger_io as IO
from paper import ledger_v6 as V6

OUT = SIM_DIR / "paper" / "ledger"
CACHE = OUT / ".cache"
MIRROR = CACHE / "mirror"
LEDGER_MD = SIM_DIR / "paper" / "LEDGER.md"
V1_NOTEBOOK = ENT.V1_NOTEBOOK
# where v1 ran, and the project's local results folder (cross-checks only; absent on another machine is fine)
LOCAL_CHECKOUT = Path(os.environ.get("SPACEJEPA_LOCAL_CHECKOUT", str(Path.home() / "Desktop" / "ReEntryAI")))
LOCAL_RESULTS = Path(os.environ.get("SPACEJEPA_LOCAL_RESULTS", str(Path.home() / "Desktop" / "SpaceJEPA" / "results")))

# small files mirrored from each study folder (never checkpoints, telemetry or per-flight results)
SMALL = (r"^(00_study/[^/]+\.(json|csv|md|txt)|00_study/logs/.*|00_study/kaggle/.*\.json"
         r"|00_study/stopped_history/[^/]+\.json|01_checks/.*\.(json|csv|done|txt)"
         r"|01_testset/.*\.(csv|json)|01_benchmark/.*|03_open_loop/.*\.csv|03_tuning/.*\.(json|csv)"
         r"|02_models/.*\.(json|csv)|02_policies/.*\.(json|csv)|04_flights/flights\.csv"
         r"|05_analysis/(tables/.*|captions\.json|inputs\.json|[^/]+\.md)|06_report/[^/]+\.pdf|full/[^/]+\.csv"
         r"|data/[^/]+\.csv|[^/]+\.(json|txt|md|csv))$")
SMALL_EXCLUDE = ("00_study/manifest.csv",)


def log(msg: str) -> None:
    print(msg, flush=True)


def fmt_time(t: float) -> str:
    return "" if t is None or not np.isfinite(t) else time.strftime("%Y-%m-%d %H:%M", time.localtime(t))


def repo_head() -> str:
    """The commit of the ledger's own code (paper/*.py), and whether that code has uncommitted changes."""
    r = subprocess.run(["git", "-C", str(SIM_DIR), "rev-parse", "--short", "HEAD"], capture_output=True, text=True)
    dirty = subprocess.run(["git", "-C", str(SIM_DIR), "status", "--porcelain", "--untracked-files=all", "--",
                            "paper/*.py"], capture_output=True, text=True).stdout.strip()
    return r.stdout.strip() + (" + uncommitted changes to paper/*.py" if dirty else "")


# ============================================================================
# Step 1: listings, small files, inventory
# ============================================================================
def scan_all(drive: Path) -> Dict[str, pd.DataFrame]:
    out = {}
    for name, folder in INV.FOLDERS.items():
        root = drive / folder
        t = time.time()
        df = IO.scan_tree(root, log=log)
        out[name] = df
        log(f"  [scan] {folder}: {len(df)} files, {df['size'].clip(lower=0).sum() / 1e9:.2f} GB, "
            f"{len(df.attrs.get('errors', []))} listing errors, {time.time() - t:.0f} s"
            if root.is_dir() else f"  [scan] {folder}: not found")
        df.to_pickle(CACHE / f"listing_{name}.pkl")
    return out


def mirror_small(drive: Path, scans: Dict[str, pd.DataFrame]) -> None:
    for name, folder in INV.FOLDERS.items():
        s = scans[name]
        if not len(s):
            continue
        want = [r for r in s.rel[s.rel.str.match(SMALL)] if r not in SMALL_EXCLUDE]
        t = time.time()
        got = IO.mirror(drive / folder, want, MIRROR / folder, log=log)
        log(f"  [mirror] {folder}: {len(got)} of {len(want)} small files, {time.time() - t:.0f} s")


def mfile(name: str, rel: str) -> Path:
    return MIRROR / INV.FOLDERS[name] / rel


def study_doc(name: str) -> Optional[dict]:
    return IO.read_json(mfile(name, "00_study/study_config.json"))


def early_inventory(scans: Dict[str, pd.DataFrame]) -> pd.DataFrame:
    """The studies without a frozen job list: v1 (the executed notebook, in git), v2 (closed_loop.csv on Drive), the
    legacy RL folder (models and training metrics). One row per arm or item: the grid it should span, what is there."""
    import re
    R = []
    src = "git " + ":".join(V1_NOTEBOOK)
    b = IO.git_show(*V1_NOTEBOOK)
    if b is None:
        R.append({"study": "v1", "arm": "(notebook not found)", "source": src, "status": "missing"})
    else:
        nb = json.loads(b.decode("utf-8"))
        code = [c for c in nb["cells"] if c["cell_type"] == "code"]
        out = "".join("".join(o.get("text", "")) for c in code for o in c.get("outputs", []))
        cl = next(("".join(c["source"]) for c in code if "CONDITIONS = {" in "".join(c["source"])), "")
        n_cases = re.search(r"'n_cases': (\d+)", out)
        conds = re.search(r"CONDITIONS = \{(.*?)\}\n", cl, re.S)
        conds = re.findall(r'"(\w+)":\s*(?:dict\(|\{)', conds.group(1)) if conds else []
        learned = re.search(r"for ctrl in \(([^)]*)\)", cl)             # the closed-loop jobs cell: classical
        learned = re.findall(r'"(\w+)"', learned.group(1)) if learned else []   # (unless cached) + these
        flown = re.search(r"closed loop: (\d+) episodes", out)
        n = int(n_cases.group(1)) if n_cases else 0
        grid = f"{n} held-out cases x {len(conds)} conditions ({', '.join(conds)}), 1 seed"
        n_cl = (int(flown.group(1)) - n * len(conds) * len(learned)) if flown else None
        for ctrl in ["classical"] + learned:
            R.append({"study": "v1", "arm": ctrl, "grid": grid, "expected": n * len(conds), "present": 0,
                      "status": "summary only", "source": src,
                      "note": ("flown in the notebook" if ctrl != "classical" else
                               f"{n_cl} flown in the notebook, {n * len(conds) - n_cl} from its local cache"
                               if n_cl is not None else "flown or cached") +
                              "; printed summary tables only, no per-flight records saved"})
    p = mfile("v2", "full/closed_loop.csv")
    d = IO.read_csv(p)
    if d is None:
        R.append({"study": "v2", "arm": "(closed_loop.csv not found)", "status": "missing"})
    else:
        tags, cases = sorted(d.tag.unique()), sorted(d.case.unique())
        for ctrl, g in d.groupby("controller", sort=False):
            cells = g.groupby(["tag", "case"]).size()
            ok = len(cells) == len(tags) * len(cases) and (cells == 1).all()
            R.append({"study": "v2", "arm": ctrl, "grid": f"{len(cases)} cases x {len(tags)} atmospheres "
                      f"({', '.join(tags)}), 1 seed", "expected": len(tags) * len(cases), "present": len(g),
                      "status": "complete" if ok else "partial", "source": f"{INV.FOLDERS['v2']}/full/closed_loop.csv",
                      "note": "success is defined at 25 km in this file"})
    # v1's other files: the classical flights' cache (the notebook re-used it) and the checkpoint, in git and in the
    # local checkout that ran the notebook; figure images in the local results folder. No v1 folder on Drive.
    for rel, what in (("StochasticEntrySim/jepa_runs/classical_cache.pkl", "classical flights (the cache the "
                       "notebook loaded and re-saved; the only per-flight v1 records; re-saved after the full run of "
                       "2026-10-01, so whether it holds that run's flights is checked in the v1 entry)"),
                      ("StochasticEntrySim/jepa_runs/full/jepa_ckpt.pt", "v1 model checkpoint")):
        blob = IO.git_show(V1_NOTEBOOK[0], rel)
        loc = LOCAL_CHECKOUT / rel
        note = what
        if loc.exists():
            same = blob is not None and blob == loc.read_bytes()
            note += (f"; local copy {'identical to git' if same else 'differs from git'}, last written "
                     f"{fmt_time(loc.stat().st_mtime)}")
        R.append({"study": "v1", "arm": Path(rel).name, "grid": "", "expected": np.nan,
                  "present": 1 if blob is not None else 0, "status": "present" if blob is not None else "missing",
                  "source": f"git {V1_NOTEBOOK[0]}:{rel}", "note": note})
    figs = LOCAL_RESULTS / "initial_runs_results_with_reentryAI"
    if figs.is_dir():
        n = len([p for p in figs.iterdir() if p.suffix.lower() == ".png"])
        R.append({"study": "v1", "arm": "figures", "grid": "", "expected": np.nan, "present": n, "status": "present",
                  "source": "local SpaceJEPA/results/initial_runs_results_with_reentryAI",
                  "note": "PNG images of the notebook's plots (e.g. training-episode bank profiles); no data files"})
    R.append({"study": "v1", "arm": "(Drive)", "grid": "", "expected": np.nan, "present": 0, "status": "none on Drive",
              "source": "study folders listed in 1.5", "note": "no v1 folder; the v1 arms inside v2's and v3's "
              "folders are those studies' own re-runs of a v1 model, not the v1 study"})
    s = scans.get("legacy_rl", pd.DataFrame(columns=["rel", "size", "mtime"]))
    for r in s.rel[s.rel.str.match(r"models/[^/]+\.zip$")]:
        R.append({"study": "legacy RL", "arm": r[len("models/"):-4], "grid": "final model", "expected": 1, "present": 1,
                  "status": "complete", "source": f"{INV.FOLDERS['legacy_rl']}/{r}",
                  "note": "re-flown by v5 (stage legacy: HELD256 and A256)"})
    for r in s.rel[s.rel.str.match(r"data/[^/]+\.csv$")]:
        d = IO.read_csv(mfile("legacy_rl", r))
        R.append({"study": "legacy RL", "arm": r[len("data/"):-4], "grid": "training-era evaluation",
                  "expected": np.nan, "present": np.nan if d is None else len(d), "status": "present",
                  "source": f"{INV.FOLDERS['legacy_rl']}/{r}", "note": "rows"})
    for name in ("v5_gpu_cost", "v5_rl_cost"):                     # cost probes: projections, not results
        sc = scans.get(name, pd.DataFrame(columns=["rel"]))
        for rel in sc.rel[sc.rel.str.endswith(".txt")]:
            txt = (mfile(name, rel).read_text(encoding="utf-8", errors="replace")
                   if mfile(name, rel).exists() else "")
            lines = [l.strip() for l in txt.splitlines() if l.strip()]
            head = lines[0] if lines else ""
            total = next((l for l in lines if l.startswith("ALL ")), "")
            R.append({"study": "v5 cost probe", "arm": rel[:-4], "grid": head, "expected": np.nan, "present": 1,
                      "status": "not a result", "source": f"{INV.FOLDERS[name]}/{rel}",
                      "note": f"time and Colab-unit projection: {total}"})
    cols = ["study", "arm", "grid", "expected", "present", "status", "source", "note"]
    return pd.DataFrame(R).reindex(columns=cols)


def local_copies() -> pd.DataFrame:
    """The local results folder (cross-check only): each CSV/JSON there against the Drive copy of the same name."""
    import hashlib
    norm = lambda p: hashlib.sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()   # line endings aside
    R = []
    for run, name in (("v2run", "v2"), ("v3 run", "v3"), ("V4 run", "v4")):
        d = LOCAL_RESULTS / run
        if not d.is_dir():
            continue
        mir: Dict[str, list] = {}
        for p in (MIRROR / INV.FOLDERS[name]).rglob("*"):
            if p.is_file():
                mir.setdefault(p.name, []).append(p)
        data = [p for p in d.rglob("*") if p.is_file() and p.suffix.lower() in (".csv", ".json")]
        same = [p for p in data if any(norm(p) == norm(c) for c in mir.get(p.name, []))]
        differ = [p for p in data if p.name in mir and p not in same]
        other = [p for p in d.rglob("*") if p.is_file() and p not in data]
        R.append({"folder": f"SpaceJEPA/results/{run}", "drive_folder": INV.FOLDERS[name], "data_files": len(data),
                  "identical_to_drive": len(same), "differ": len(differ),
                  "no_drive_copy": len(data) - len(same) - len(differ),
                  "other_files": f"{len(other)} ({', '.join(sorted({p.suffix.lower() for p in other}))})",
                  "differing": "; ".join(str(p.relative_to(d)) for p in differ)})
    return pd.DataFrame(R)


def flight_table_check(study: str, present: pd.DataFrame) -> pd.DataFrame:
    """04_flights/flights.csv (the table the study's own analysis read) against the result files on Drive."""
    p = mfile(study, "04_flights/flights.csv")
    row = {"study": study, "kind": "flight table", "item": "04_flights/flights.csv (rows vs result files)",
           "expected": len(present), "present": 0, "status": "missing", "newest": np.nan, "note": ""}
    d = IO.read_csv(p, usecols=["flight_id"]) if p.exists() else None
    if d is not None:
        ids, files = set(d.flight_id.astype(str)), set(present.fid)
        only_files, only_csv = sorted(files - ids), sorted(ids - files)
        pf = present.set_index("fid")
        non_res = [f for f in only_files if study == "v5" and INV.v5_non_result_stage(pf.at[f, "arm"], pf.at[f, "suite"])]
        row.update(present=len(d), newest=p.stat().st_mtime,
                   status="complete" if not only_files and not only_csv and len(d) == len(ids) else
                          ("complete for results" if len(non_res) == len(only_files) and not only_csv else "stale"),
                   note=(f"{len(only_files)} result files not in it ({len(non_res)} of them gate/tuning flights"
                         + (f", e.g. {only_files[0]}" if only_files else "") + f"); {len(only_csv)} rows without a "
                         f"result file; {len(d) - len(ids)} duplicate ids"))
    return pd.DataFrame([row])


def inventory(scans: Dict[str, pd.DataFrame], snap: IO.Snapshot) -> Dict[str, pd.DataFrame]:
    docs = {v: study_doc(v) for v in INV.FLIGHT_STUDIES}
    exp, pres = {}, {}
    for v, doc in docs.items():
        if doc is None:
            log(f"  [inventory] {v}: no study_config.json on Drive")
            continue
        cfg, commit = doc["config"], doc["git_commit"]
        cases = INV.testset_cases(commit, cfg)
        if v == "v3":
            exp[v] = INV.expected_v3(cfg, cases)
        elif v == "v4":
            e0b = IO.read_json(mfile("v4", "01_checks/E0b_summary.json")) or {}
            exp[v] = INV.expected_v4(cfg, cases, e0b_failed=(e0b.get("pass") is False))
        else:
            legacy = INV.legacy_arms(IO.read_csv(mfile("v5", "00_study/legacy_rl_inventory.csv")))
            if not legacy:                                    # older sessions listed them in status.json
                st = IO.read_json(mfile("v5", "00_study/status.json")) or {}
                legacy = sorted({a["arm"] for a in st.get("arms", []) if a.get("stage") == "legacy"})
            exp[v] = INV.expected_v5(cfg, INV.v5_conditions(commit, cfg, cases), legacy)
        pres[v] = INV.present_flights(scans[v], v)
    flights = pd.concat([INV.flight_inventory(exp[v], pres[v], v) for v in exp], ignore_index=True)
    summary = INV.summarize(flights)
    arts = pd.concat([INV.artifact_inventory(v, scans[v], docs[v]["config"]) for v in exp]
                     + [flight_table_check(v, pres[v]) for v in exp], ignore_index=True)
    early = early_inventory(scans)
    local = local_copies()
    folders = pd.concat([INV.folder_summary(n, scans[n]) for n in INV.FOLDERS
                         if n not in INV.FLIGHT_STUDIES and n != "v6"],
                        ignore_index=True)
    # v5's own accounting (00_study/status.json) against this inventory
    st = IO.read_json(mfile("v5", "00_study/status.json")) or {}
    if st.get("arms"):
        # on (suite, arm, load): the stage labels are the notebook's own ("legacy", or "v2single AS1" since the
        # needed notebook); status.json is written when a session starts, so it may count fewer done flights
        k = ["suite", "arm", "load"]
        s = pd.DataFrame(st["arms"]).groupby(k, as_index=False)[["done", "total"]].sum()
        res = summary[(summary.study == "v5") & ~summary.status.isin(["not_a_result", "extra"])]
        mine = res.groupby(k, as_index=False)[["expected", "results"]].sum()
        chk = s.merge(mine, on=k, how="left")
        bad = chk[(chk.total != chk.expected) | (chk.done > chk.results)]
        summary.attrs["v5_status_check"] = {
            "status_time_utc": st.get("time"), "runtime": st.get("runtime"), "rows": len(chk), "disagree": len(bad),
            "disagree_rows": bad.to_dict("records"),
            "flights_done": st.get("flights_done"), "flights_total": st.get("flights_total"),
            "trainings_done": st.get("trainings_done"), "trainings_total": st.get("trainings_total")}
    # which commit flew which v5 arm (flight records; flights.csv until the per-flight cache is complete)
    commits = pd.DataFrame()
    f5 = mfile("v5", "04_flights/flights.csv")
    if f5.exists():
        d = pd.read_csv(f5, low_memory=False, usecols=lambda c: c in ("arm", "suite", "stage", "git_commit"))
        d = d[~d.arm.astype(str).str.startswith(("tune_", "gate_"))]
        commits = (d.assign(commit=d.git_commit.astype(str).str[:7]).groupby(["stage", "suite", "arm", "commit"])
                   .size().rename("flights").reset_index())
        frozen = docs["v5"]["git_commit"][:7] if docs.get("v5") else ""
        commits["is_frozen_commit"] = commits.commit == frozen
        commits["commit_info"] = [IO.git_describe(c) for c in commits.commit]
        commits.attrs["source"] = f"{INV.FOLDERS['v5']}/04_flights/flights.csv ({fmt_time(f5.stat().st_mtime)})"
    # v6 (paper/ledger_v6.py): its own flights against its job list, the gates, the provisional layer's currency
    v6 = V6.inventory(scans.get("v6"), mfile)
    v6_gates, v6_stops = V6.gates(mfile, scans.get("v6")), V6.stops(scans.get("v6"), mfile)
    v6_meta = V6.meta()
    v6_cur = V6.currency(scans.get("v6"), v6_meta)
    for t in (flights, summary, arts, early, folders, commits, local, v6):
        t.insert(0, "snapshot_utc", snap.utc) if len(t) else None
    return {"flights": flights, "summary": summary, "artifacts": arts, "early": early, "folders": folders,
            "commits": commits, "local": local, "docs": docs, "v6": v6, "v6_gates": v6_gates,
            "v6_stops": v6_stops, "v6_meta": v6_meta, "v6_currency": v6_cur}


def changes(new: pd.DataFrame) -> pd.DataFrame:
    """Rows of inventory_summary.csv whose counts or status differ from the previous run's file."""
    p = OUT / "inventory_summary.csv"
    keys = ["study", "stage", "suite", "arm", "load"]
    if not p.exists():
        return pd.DataFrame(columns=keys + ["field", "before", "after", "previous_snapshot_utc"])
    old = pd.read_csv(p, dtype={"seeds": str})
    prev = (str(old.snapshot_utc.dropna().iloc[0])
            if "snapshot_utc" in old and old.snapshot_utc.notna().any() else None)   # one snapshot per file
    m = new.merge(old, on=keys, how="outer", suffixes=("", "_old"), indicator=True)
    rows = []
    for r in m.itertuples(index=False):
        r = r._asdict()
        for f in ("expected", "results", "telemetry", "status"):
            a, b = r.get(f"{f}_old"), r.get(f)
            if (pd.isna(a) and pd.isna(b)) or a == b:
                continue
            rows.append({**{k: r[k] for k in keys}, "field": f, "before": a, "after": b,
                         "previous_snapshot_utc": prev})
    return pd.DataFrame(rows, columns=keys + ["field", "before", "after", "previous_snapshot_utc"])


# ============================================================================
# Markdown
# ============================================================================
def md_table(df: pd.DataFrame, cols: List[str], heads: Optional[List[str]] = None) -> str:
    heads = heads or cols
    out = ["| " + " | ".join(heads) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for r in df[cols].itertuples(index=False):
        out.append("| " + " | ".join("" if (isinstance(v, float) and np.isnan(v)) else str(v).replace("|", "\\|")
                                     for v in r) + " |")
    return "\n".join(out)


def render(inv: Dict[str, pd.DataFrame], ch: pd.DataFrame, snap: IO.Snapshot, drive: Path) -> str:
    S, A, F, C = inv["summary"], inv["artifacts"], inv["folders"], inv["commits"]
    docs = inv["docs"]
    L = ["# SpaceJEPA results ledger", "",
         f"Snapshot **{snap.local}** ({snap.utc}). Drive `{drive}` (read only). Written by `python -m paper.ledger` "
         f"(StochasticEntrySim/, repo {repo_head()}). Every number here is computed by `paper/ledger*.py` from the files "
         "it names; " + ("v5 is finished and Drive's v5 tables are current, so v5's entries report the study's final "
                         "tables as written (section 3)." if (inv.get("entries") or {}).get("v5_final", {}).get("final")
                         else "the v5 GPU pass may still be writing, so a v5 number is as of the snapshot."), "",
         "Frozen commits: " + ", ".join(f"{v} `{d['git_commit'][:10]}` ({d['created']})" for v, d in docs.items() if d)
         + ".", "", "## 1. Inventory", ""]
    tot = (S[S.status != "not_a_result"].groupby("study")[["expected", "results", "telemetry"]].sum())
    L += ["Flights per study (result flights; gate and tuning flights counted separately):", "",
          md_table(tot.reset_index().assign(complete=lambda d: np.where(d.results == d.expected, "yes", "no")),
                   ["study", "expected", "results", "telemetry", "complete"]), ""]
    nr = S[S.status == "not_a_result"].groupby(["study", "stage"]).results.sum()
    if len(nr):
        L += ["Not results (gates, tuning, learning curves): " + ", ".join(f"{s} {g} {n}" for (s, g), n in nr.items())
              + " flights.", ""]
    chk = S.attrs.get("v5_status_check")
    if chk:
        L += [f"v5's own accounting (`00_study/status.json`, {chk['status_time_utc']} UTC, runtime {chk['runtime']}): "
              f"{chk['flights_done']} of {chk['flights_total']} flights, {chk['trainings_done']} of "
              f"{chk['trainings_total']} trainings; {chk['disagree']} of {chk['rows']} arm rows (suite, arm, load) "
              "disagree with this inventory (planned total differs, or more flights done than are on Drive)"
              + ("" if not chk.get("disagree_rows") else ": " + "; ".join(
                  f"{r['suite']} {r['arm']} {r['load']}: status.json {r['done']} of {r['total']}, Drive "
                  f"{_md(r.get('results'))} of {_md(r.get('expected'))}" for r in chk["disagree_rows"])) + ".", ""]
    L += ["### 1.1 Flights by stage and arm", "",
          "status: complete = every expected flight has its result and telemetry; partial; missing = none yet.", ""]
    S2 = S[S.status != "not_a_result"].assign(newest=lambda d: d.newest.map(fmt_time))
    L += [md_table(S2, ["study", "stage", "suite", "arm", "load", "seeds", "expected", "results", "telemetry", "status",
                        "newest"]), ""]
    L += ["### 1.2 Models, policies, tuning, gates, analysis outputs", "",
          md_table(A.assign(newest=lambda d: d.newest.map(fmt_time),
                            expected=lambda d: d.expected.map(lambda x: "" if pd.isna(x) else int(x))),
                   ["study", "kind", "item", "expected", "present", "status", "newest", "note"]), ""]
    if len(C):
        L += ["### 1.3 Which code flew the v5 flights", "",
              f"From the flight records' `git_commit` ({C.attrs.get('source', '')}). The study is frozen at "
              f"`{docs['v5']['git_commit'][:7]}`; later commits must not change a flight (checked in the entries).", "",
              md_table(C, ["stage", "suite", "arm", "commit", "flights", "is_frozen_commit"]), "",
              "Commits: " + "; ".join(sorted({f"`{c}` {i.split(' ', 1)[1] if ' ' in i else i}"
                                              for c, i in zip(C.commit, C.commit_info)})), ""]
    E = inv["early"]
    L += ["### 1.4 Before pre-registration (v1, v2), the legacy RL folder, the cost probes", "",
          "No frozen job list: the grid is the one the study's own file or notebook spans.", "",
          md_table(E.assign(expected=lambda d: d.expected.map(lambda x: "" if pd.isna(x) else int(x)),
                            present=lambda d: d.present.map(lambda x: "" if pd.isna(x) else int(x))),
                   ["study", "arm", "grid", "expected", "present", "status", "source", "note"]), ""]
    L += ["### 1.5 Other folders (file counts only; nothing opened)", "",
          md_table(F.assign(newest=lambda d: d.newest.map(fmt_time), mb=lambda d: d.mb.round(2)),
                   ["folder", "sub", "files", "mb", "newest"]), ""]
    LC = inv["local"]
    if len(LC):
        L += ["### 1.6 Local copies (cross-check only)", "",
              "Each CSV/JSON in the project's local results folder against the Drive file of the same name (line "
              "endings aside). Drive wins wherever they differ.", "",
              md_table(LC, ["folder", "drive_folder", "data_files", "identical_to_drive", "differ", "no_drive_copy",
                            "other_files"]), ""]
    if inv.get("v6") is not None:
        L += V6.render(inv["v6"], inv["v6_gates"], inv["v6_stops"], inv["v6_meta"], inv["v6_currency"], md_table)
    if len(ch):
        L += ["### 1.7 Changes since the previous run", "",
              md_table(ch, ["study", "stage", "suite", "arm", "load", "field", "before", "after",
                            "previous_snapshot_utc"]), ""]
    if inv.get("gate") is not None:
        L += render_gate(inv["gate"], docs)
    if inv.get("entries") is not None:
        L += render_entries(inv["entries"])
    return "\n".join(L) + "\n"


def render_gate(g: dict, docs: dict) -> List[str]:
    T, C, I = g["targets"], g["cells"], g["inputs"]
    ok, cok = int((T.status == "reproduced").sum()), int(C.equal.sum())
    L = ["## 2. Reproduction gate", "",
         f"**{ok} of {len(T)} headline numbers reproduced; {cok:,} of {len(C):,} cells of the source tables equal.**",
         "",
         "The ledger recomputed each number from the per-flight records with the pre-registered statistics, replaying "
         "the frozen code's random streams, and compared it with the study's own table on Drive (at the precision the "
         "table was written) and with the published report (at the precision it prints). Nothing was adjusted.", ""]
    L += ["Inputs, each study's `04_flights/flights.csv`, read the way each analysis read its inputs: a study's own "
          "flights with pandas' round-trip float parser (its analysis took them from the result JSONs, which these "
          "values equal exactly, below), an earlier study's table with pandas' default parser: " + "; ".join(
        f"{s} {I[s]['rows']:,} {'A256 ' if s == 'v5' else ''}result rows used ({fmt_time(I[s]['mtime'])})"
        for s in ("v3", "v4", "v5")) + ".", ""]
    jc = []
    for s in ("v3", "v4", "v5"):
        j = I[s]["json_check"]
        if not j["rows"]:
            jc.append(f"{s}: not checked yet (result JSONs still being read)")
        else:
            jc.append(f"{s}: {j['checked']:,} of {j['rows']:,} rows checked, {j['mismatches']:,} differ"
                      + (f", {j['missing_json']:,} JSONs not read yet" if j["missing_json"] else ""))
    L += ["flights.csv against the result JSONs, on the columns used here (" + ", ".join(GATE.VERIFY_COLS) + "), "
          "read with pandas' round-trip float parser: " + "; ".join(jc) + ".", ""]
    ulp = [(s, I[s]["json_check"]) for s in ("v3", "v4") if I[s]["json_check"].get("ulp_reads") is not None]
    if ulp:
        fl = sum(j["ulp_flips"] for _, j in ulp)
        L += ["Caveat, immaterial at the published precision: `analyze_v4` and `analyze_v5` read v3's flights.csv, "
              "and `analyze_v5` read v4's, with pandas' default float parser, which reads some values one unit in the "
              "last place off the stored text: "
              + "; ".join(f"{s} {j['ulp_reads']:,} of {j['ulp_of']:,} miss_km and peak_g values" for s, j in ulp)
              + ". " + ("No flight moves across the 2, 5, 10 or 25 km success thresholds. " if fl == 0 else
                        f"**{fl} flights move across a success threshold (2, 5, 10 or 25 km).** ")
              + "The gate reads these files as the analyses did, so it reproduces the misreads rather than correcting "
              "them.", ""]
    L += ["Code: v4 numbers by `analyze_v4` as frozen at `" + docs["v4"]["git_commit"][:7] + "`; v5 numbers by "
          "`analyze_v5`'s A256 path, which is the same at the frozen `" + docs["v5"]["git_commit"][:7] + "` and at "
          "`4c4b011`, the code the provisional analysis ran. On this path the later commit 7311be7 only added "
          "seed-level t columns to the comparisons, which no number here uses; its ORB-1 changes are outside the "
          "gate.", ""]
    show = T.assign(drive_table=T.drive_table.map(lambda v: f"{v:.6g}"),
                    table_equal=T.table_equal.map(lambda v: "yes" if v else "NO"),
                    report_equal=T.report_equal.map(lambda v: "" if v == "" else ("yes" if v else "NO")))
    L += [md_table(show, ["target", "what", "ledger_shown", "drive_table", "table_equal", "report_shows",
                          "report_equal", "status"],
                   ["target", "what", "ledger", "Drive table", "equal", "report", "equal", "status"]), ""]
    rows = []
    for t, d in C.groupby("table", sort=False):
        bad = d[~d.equal]
        rows.append({"table": t, "cells": len(d), "equal": int(d.equal.sum()),
                     "first differences": "; ".join(f"{r.row} {r.column}: Drive {r.drive} ledger {r.ledger}"
                                                    for r in bad.head(3).itertuples())})
    L += ["Cell by cell (every cell of the rows the headlines come from):", "",
          md_table(pd.DataFrame(rows), ["table", "cells", "equal", "first differences"]), ""]
    ce = g["ceiling"]
    L += ["The ceiling per atmosphere (MPPI + true physics − v2, success@5km, pp): "
          + ", ".join(f"{a} {v:+.4f}" for a, v in ce.items()) + ".", ""]
    bad = T[T.status != "reproduced"]
    if len(bad):
        L += ["Mismatches: " + "; ".join(f"{r.target} (ledger {r.ledger_shown}, table {r.drive_table:.6g}, report "
                                         f"{r.report_shows})" for r in bad.itertuples()) + ".", ""]
    return L


VERDICT_MEANING = {
    "supported": "the pre-registered criterion is met (for a check: the property holds)",
    "contradicted": "the data point the other way: a check fails, or a test's 95% interval lies wholly on the side "
                    "opposite to the claim",
    "not supported": "decided on complete data: the criterion is not met, and nothing points the other way",
    "open": "cannot be decided yet: flights not run or still pending, or no per-flight record to recompute from",
    "estimate": "a pre-registered estimate or a descriptive result: no pass/fail claim",
}
STUDIES = ("v1", "v2", "v3", "v4", "v5", "v6", "legacy RL")


def _md(v) -> str:
    """Free text for Markdown: a '<' that could open an HTML tag or autolink ('<id>', '<a>') as an entity."""
    return "" if v is None or (isinstance(v, float) and np.isnan(v)) else re.sub(r"<(?=[A-Za-z/!?])", "&lt;", str(v))


def _num(v, fmt: str = "{:.3g}") -> str:
    try:
        return fmt.format(float(v)) if v is not None and np.isfinite(float(v)) else ""
    except (TypeError, ValueError):
        return ""


def render_entries(ent: dict) -> List[str]:
    E, C = ent["entries"], ent["cells"]
    vs = list(ENT.VERDICTS)
    L = ["## 3. Ledger entries", "",
         f"**{len(E)} entries; {int(C.equal.sum()):,} of {len(C):,} recomputed cells equal the studies' own tables on "
         "Drive.**", "",
         "One entry per pre-registered criterion, estimate or descriptive result, v1 to v6 and the legacy RL policies. "
         "Each number is recomputed from the per-flight records with the frozen analysis's statistics and random "
         "streams (section 2 shows this reproduces the headlines), then compared cell by cell with the study's own "
         "table on Drive."
         + (" v5 is finished: its entries report Drive's final tables as written (T05, T15, T16, lr_choice.json), and "
            "the ledger's own recomputation at the frozen commit is kept in each entry as a check."
            if ent.get("v5_final", {}).get("final") else "")
         + " v6's entries are the study's own analysis notebook, unchanged, run by the ledger on the flights on Drive"
           " (provisional: v6's analysis has not written to Drive; section 1.8 and paper/ledger_v6.py)."
         + " Each verdict is on the claim the entry names:", "",
         md_table(pd.DataFrame({"verdict": vs, "meaning": [VERDICT_MEANING[v] for v in vs]}), ["verdict", "meaning"]),
         ""]
    cnt = (E.groupby(["study", "verdict"]).size().unstack(fill_value=0).reindex(columns=vs, fill_value=0)
           .reindex([s for s in STUDIES if s in set(E.study)]).fillna(0).astype(int))
    cnt["entries"] = cnt.sum(axis=1)
    L += ["### 3.1 Verdicts by study", "", md_table(cnt.reset_index(), ["study"] + vs + ["entries"]), ""]
    rows = []
    for t, d in C.groupby("table", sort=False):
        bad = d[~d.equal]
        rows.append({"table": t, "cells": len(d), "equal": int(d.equal.sum()),
                     "first differences": _md("; ".join(f"{r.row} {r.column}: Drive {r.drive}, ledger {r.ledger}"
                                                        for r in bad.head(3).itertuples()))})
    L += ["### 3.2 Recomputed cells against Drive", "",
          "Each recomputed cell next to the study's own table, at the precision the table was written (criteria text "
          "exactly; v5's measured text without the seed-level t clause 4c4b011 appends, whose columns are compared):",
          "", md_table(pd.DataFrame(rows), ["table", "cells", "equal", "first differences"]), ""]
    G = E.assign(claim=[_md(c if isinstance(c, str) and c else q) for c, q in zip(E.claim, E.question)],
                 headline=E.headline.map(_md))
    L += ["### 3.3 Claims at a glance", "",
          "The result column is each entry's first clause; the entry below gives the rest.", "",
          md_table(G, ["study", "id", "claim", "headline", "verdict"], ["study", "id", "claim", "result", "verdict"]),
          ""]
    L += ["### 3.4 Entries", ""]
    for s in STUDIES:
        d = E[E.study == s]
        if not len(d):
            continue
        L += [f"#### {s}", ""]
        for r in d.itertuples(index=False):
            stats = ", ".join(x for x in (
                f"p = {_num(r.p)}" if _num(r.p) else "", f"Holm p = {_num(r.p_holm)}" if _num(r.p_holm) else "",
                f"seeds holding {r.seeds_holding}" if isinstance(r.seeds_holding, str) and r.seeds_holding else "")
                if x)
            title = r.claim if isinstance(r.claim, str) and r.claim else r.question
            label = str(r.id) if str(r.id).startswith(s) else f"{s} {r.id}"
            exp = r.experiment if isinstance(r.experiment, str) else ""
            fam = r.family if isinstance(r.family, str) and r.family and r.family not in exp else ""
            L += [f"**{_md(label)}: {_md(title)}**", "",
                  f"Verdict **{r.verdict}** (status: {_md(r.status)}). Experiment: {_md(exp)}"
                  + (f" ({_md(fam)})" if fam else "") + ".", ""]
            for k, v in (("Question", r.question), ("Design", r.design), ("Data on Drive", r.data),
                         ("Result", (r.result if isinstance(r.result, str) else "") + (f" ({stats})" if stats else "")),
                         ("Checked against Drive", r.drive_check), ("Source", r.source), ("Caveats", r.caveats)):
                if isinstance(v, str) and v.strip():
                    L.append(f"- {k}: {_md(v.strip())}")
            L.append("")
    return L


# ============================================================================
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--drive", help="the folder holding the study folders (default: G:\\My Drive, or SPACEJEPA_DRIVE)")
    ap.add_argument("--inventory-only", action="store_true", help="step 1 only (no reproduction gate)")
    ap.add_argument("--gate-only", action="store_true", help="steps 1 and 2 (no entries)")
    a = ap.parse_args(argv)
    drive = IO.find_drive(a.drive)
    if drive is None:
        log("Google Drive not found (tried --drive, SPACEJEPA_DRIVE, " + ", ".join(IO.DRIVE_CANDIDATES) + ").")
        return 2
    run(drive, inventory_only=a.inventory_only, gate_only=a.gate_only)
    return 0


def run(drive: Path, inventory_only: bool = False, gate_only: bool = False,
        snap: Optional[IO.Snapshot] = None) -> dict:
    """The ledger's steps on `drive` (what `python -m paper.ledger` runs). Returns the snapshot, the listings, the
    inventory (with the gate and the entries when they ran) and the inventory changes, for paper/refresh.py."""
    OUT.mkdir(parents=True, exist_ok=True)
    CACHE.mkdir(parents=True, exist_ok=True)
    snap = snap or IO.Snapshot()
    log(f"[ledger] snapshot {snap.local} ({snap.utc}), drive {drive}")
    scans = scan_all(drive)
    mirror_small(drive, scans)
    inv = inventory(scans, snap)
    ch = changes(inv["summary"])
    for k in ("flights", "summary", "artifacts", "early", "folders", "commits", "local", "v6"):
        inv[k].to_csv(OUT / f"inventory_{k}.csv", index=False)
    ch.to_csv(OUT / "inventory_changes.csv", index=False)
    if not inventory_only:
        reports = {}
        for v in ("v4", "v5"):
            pdfs = sorted((MIRROR / INV.FOLDERS[v] / "06_report").glob("*.pdf"))
            reports[v] = IO.pdf_text(pdfs[0]) if pdfs else ""
        t = time.time()
        g = GATE.run(mfile, inv["docs"], reports, CACHE, log=log)
        log(f"  [gate] {time.time() - t:.0f} s")
        stamp = lambda d: d.assign(snapshot_utc=snap.utc)
        stamp(g["targets"]).to_csv(OUT / "gate_targets.csv", index=False)
        stamp(g["cells"]).to_csv(OUT / "gate_cells.csv", index=False)
        stamp(g["t06"]).to_csv(OUT / "gate_v4_T06.csv", index=False)
        stamp(g["mechanism"]["table"]).to_csv(OUT / "gate_v4_mechanism.csv", index=False)
        stamp(g["g1"]).to_csv(OUT / "gate_v5_G1.csv", index=False)
        inv["gate"] = g
        if not gate_only:
            t = time.time()
            ent = ENT.run({"docs": inv["docs"], "gate": g, "mfile": mfile, "scans": scans,
                           "v6": {k: inv[k] for k in ("v6", "v6_gates", "v6_stops", "v6_meta", "v6_currency")}},
                          CACHE, log=log)
            log(f"  [entries] {time.time() - t:.0f} s; bootstrap {ent['boot']['computed']} computed, "
                f"{ent['boot']['reused']} reused from the cache")
            written = {"entries.csv", "entries_criteria.csv", "entries_cells.csv"}
            stamp(ent["entries"]).to_csv(OUT / "entries.csv", index=False)
            stamp(ent["criteria"]).to_csv(OUT / "entries_criteria.csv", index=False)
            stamp(ent["cells"]).to_csv(OUT / "entries_cells.csv", index=False)
            for k, d in ent["details"].items():
                stamp(d).to_csv(OUT / f"entries_{k}.csv", index=False)
                written.add(f"entries_{k}.csv")
            for p in OUT.glob("entries_*.csv"):                 # a table this run no longer has (this script's own)
                if p.name not in written:
                    p.unlink()
            inv["entries"] = ent
    LEDGER_MD.write_text(render(inv, ch, snap, drive), encoding="utf-8")
    log(f"[ledger] wrote {LEDGER_MD.relative_to(SIM_DIR)} and {OUT.relative_to(SIM_DIR)}/inventory_*.csv"
        + ("" if inventory_only else ", gate_*.csv") + ("" if inventory_only or gate_only else ", entries*.csv"))
    pdf = write_pdf()
    log(f"[ledger] {pdf}")
    return {"snap": snap, "scans": scans, "inv": inv, "changes": ch, "pdf": pdf}


def write_pdf() -> str:
    """paper/LEDGER.pdf from the LEDGER.md just written. The PDF is a reading copy: if it cannot be drawn the
    ledger still succeeds, and a PDF left from an earlier run is removed so it never disagrees with LEDGER.md."""
    pdf = SIM_DIR / "paper" / "LEDGER.pdf"
    try:
        from paper import ledger_pdf as PDF
        rep = PDF.build(LEDGER_MD, pdf)
        return f"wrote {pdf.relative_to(SIM_DIR)}: {PDF.summary(rep)}" + ("" if rep["ok"] else " (CHECK FAILED)")
    except Exception as e:
        if pdf.exists():
            pdf.unlink()
        return f"{pdf.relative_to(SIM_DIR)} not written ({type(e).__name__}: {e})"


if __name__ == "__main__":
    sys.exit(main())
