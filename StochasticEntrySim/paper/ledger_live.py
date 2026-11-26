"""
paper/ledger_live.py

The ledger's provisional layer: v5 numbers on today's flights, computed by the study's own analysis code at the
commit that will produce the official numbers, because Drive's 05_analysis/tables are older than the flights.

    pinned_commit   the commit of the latest "Is JEPA needed?" session (00_study/RUN_SUMMARY.txt "git:"), which is
                    the code the notebook's analysis pass will run; every new flight record carries it too
    export_code     that commit's StochasticEntrySim/ (no notebooks), exported once with `git archive` into the
                    ledger's cache and used read only (no worktree, nothing to commit to)
    raw_records     every v5 result JSON on Drive, parsed, through a local cache keyed by path, size and mtime
                    (a refresh reads only new or changed files; files younger than 5 min are left for the next run)
    sync_scratch    a local scratch copy of the v5 study folder's small inputs (config, checks, tuning, open loop,
                    model and policy metadata; zero-byte stand-ins where the analysis only tests that a checkpoint
                    exists), so the study code can run without touching Drive
    run             the worker subprocess (paper/ledger_live_worker.py): analyze_v5.analyze(..., exclude_e4=True)
                    into the scratch folder; its tables are copied to paper/ledger/provisional/v5/ with meta.json

Nothing here writes to Drive: Drive is only listed and read (the guard in paper/ledger_guard.py refuses writes in
this process and in the worker).
"""

from __future__ import annotations

import io
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple

import pandas as pd

from paper import ledger_inventory as INV
from paper import ledger_io as IO

PAPER = Path(__file__).resolve().parent
CACHE = PAPER / "ledger" / ".cache"
LIVE = CACHE / "live"
CODE = CACHE / "code"
RAW = CACHE / "raw_v5.pkl"
OUT_DIR = PAPER / "ledger" / "provisional" / "v5"
WORKER = PAPER / "ledger_live_worker.py"
GUARD = PAPER / "ledger_guard.py"

INPUTS = re.compile(r"^(00_study/(study_config\.json|legacy_rl_inventory\.csv)|01_checks/.*|01_benchmark/.*"
                    r"|03_tuning/.*\.(json|csv)|03_open_loop/.*\.csv|02_models/.*\.(json|csv)"
                    r"|02_policies/.*\.(json|csv))$")
EXISTS_ONLY = re.compile(r"^(02_models|02_policies)/.*/(ckpt\.pt|train_state\.pt|policy\.pt)$")


# ============================================================================
# Which code
# ============================================================================
def pinned_commit(mfile: Callable[[str, str], Path]) -> Tuple[Optional[str], str]:
    """(full commit, where it was read). RUN_SUMMARY.txt is rewritten after every stage of the latest session."""
    p = mfile("v5", "00_study/RUN_SUMMARY.txt")
    if p.exists():
        txt = p.read_text(encoding="utf-8", errors="replace")
        m = re.search(r"^git:\s*([0-9a-f]{7,40})", txt, re.M)
        nb = re.search(r"^notebook:\s*(\S+)", txt, re.M)
        if m:
            full = IO.git_full(m.group(1))
            return full, (f"00_study/RUN_SUMMARY.txt (notebook {nb.group(1) if nb else '?'}, git {m.group(1)})"
                          + ("" if full else "; commit not in the local repository"))
    return None, "00_study/RUN_SUMMARY.txt has no git line"


def export_code(commit: str, log=print) -> Path:
    """CACHE/code/<commit>/StochasticEntrySim: `git archive <commit> StochasticEntrySim` without notebooks."""
    dest = CODE / commit[:10]
    done = dest / ".complete"
    if done.exists() and done.read_text().strip() == commit:
        return dest / "StochasticEntrySim"
    if dest.exists():
        shutil.rmtree(dest)
    dest.mkdir(parents=True)
    r = subprocess.run(["git", "-C", str(IO.REPO), "archive", "--format=tar", commit, "StochasticEntrySim"],
                       capture_output=True)
    if r.returncode != 0:
        raise RuntimeError(f"git archive {commit}: {r.stderr.decode(errors='replace')}")
    n = 0
    with tarfile.open(fileobj=io.BytesIO(r.stdout)) as tf:
        members = [m for m in tf.getmembers() if not m.name.endswith(".ipynb")]
        tf.extractall(dest, members=members, filter="data")
        n = len(members)
    done.write_text(commit)
    log(f"  [live] exported {commit[:10]} ({n} files) to {dest.relative_to(PAPER.parent)}")
    return dest / "StochasticEntrySim"


# ============================================================================
# Today's flights (raw records, cached)
# ============================================================================
def _unflatten(rec: dict) -> dict:
    """paper/ledger_io._flatten stored lists and dicts as compact JSON text; flight records have no string field
    that starts with '[' or '{' (ids, arms, outcomes, atmospheres, commits)."""
    out = {}
    for k, v in rec.items():
        if isinstance(v, str) and v[:1] in "[{":
            try:
                v = json.loads(v)
            except ValueError:
                pass
        out[k] = v
    return out


def _walk(root: Path, tries: int = 4) -> List[Tuple[str, str]]:
    """(rel, path) of every file under root, retrying folders that vanish mid-sync (Drive for desktop)."""
    out, stack = [], [str(root)]
    while stack:
        d = stack.pop()
        for k in range(tries):
            try:
                with os.scandir(d) as it:
                    for e in it:
                        if e.is_dir(follow_symlinks=False):
                            stack.append(e.path)
                        else:
                            out.append((os.path.relpath(e.path, root).replace("\\", "/"), e.path))
                break
            except FileNotFoundError:
                time.sleep(0.5 * 2 ** k)
    return out


def raw_records(drive: Path, snap: IO.Snapshot, threads: int = 8, log=print) -> Tuple[List[dict], pd.DataFrame, dict]:
    root = Path(drive) / INV.FOLDERS["v5"] / "04_flights" / "results"
    cache: Dict[str, tuple] = {}
    if RAW.exists():
        try:
            cache = pd.read_pickle(RAW)
        except Exception:
            cache = {}
    seeded = 0
    if not cache and (CACHE / "results_v5.pkl").exists():      # one-time seed from the ledger's flattened cache
        try:
            for rel, (size, mtime, rec) in pd.read_pickle(CACHE / "results_v5.pkl").items():
                cache[rel] = (size, mtime, _unflatten(rec))
            seeded = len(cache)
        except Exception:
            cache = {}
    files, problems = [], []
    for rel, p in _walk(root):
        if p.endswith(".tmp") or os.path.basename(p).startswith("."):
            problems.append({"rel": rel, "reason": "tmp (being written)"})
            continue
        if not p.endswith(".json"):
            continue
        try:
            st = os.stat(p)
        except OSError:
            problems.append({"rel": rel, "reason": "vanished during the scan"})
            continue
        if snap.t0 - st.st_mtime < IO.SETTLE_S:
            problems.append({"rel": rel, "reason": f"modified {snap.t0 - st.st_mtime:.0f} s before the snapshot "
                                                  f"(< {IO.SETTLE_S:.0f} s: may still be syncing); read next run"})
            continue
        files.append((rel, p, st.st_size, st.st_mtime))
    todo = [f for f in files if not (f[0] in cache and cache[f[0]][0] == f[2] and cache[f[0]][1] == f[3])]

    def load(f):
        rel, p, size, mtime = f
        err = None
        for k in range(IO.RETRIES):
            try:
                with open(p, "rb") as fh:
                    return rel, size, mtime, json.loads(fh.read().decode("utf-8")), None
            except OSError as e:
                err = e
                time.sleep(0.5 * 2 ** k)
            except (ValueError, UnicodeDecodeError) as e:
                return rel, size, mtime, None, f"unreadable ({type(e).__name__})"
        return rel, size, mtime, None, f"unreadable after {IO.RETRIES} tries ({type(err).__name__}: {err})"

    t0 = time.time()
    if todo:
        log(f"  [live] reading {len(todo)} of {len(files)} v5 result files ({len(files) - len(todo)} cached) ...")
        with ThreadPoolExecutor(max_workers=threads) as ex:
            for i, (rel, size, mtime, rec, err) in enumerate(ex.map(load, todo), 1):
                if rec is None:
                    problems.append({"rel": rel, "reason": err})
                    cache.pop(rel, None)
                else:
                    cache[rel] = (size, mtime, rec)
                if i % 5000 == 0:
                    log(f"    {i}/{len(todo)} in {time.time() - t0:.0f} s")
                    pd.to_pickle(cache, RAW)
    keep = {f[0] for f in files}
    for rel in [r for r in cache if r not in keep]:              # deleted on Drive (or deferred as too new)
        del cache[rel]
    pd.to_pickle(cache, RAW)
    recs = [cache[r][2] for r in sorted(keep) if r in cache]
    newest = max((cache[r][1] for r in keep if r in cache), default=float("nan"))
    stats = {"files": len(files), "read_now": len(todo), "seeded_from_ledger_cache": seeded, "records": len(recs),
             "deferred": len(problems), "seconds": round(time.time() - t0, 1), "newest_result_mtime": newest}
    return recs, pd.DataFrame(problems, columns=["rel", "reason"]), stats


# ============================================================================
# The scratch study folder
# ============================================================================
def sync_scratch(scan_v5: pd.DataFrame, mirror_v5: Path, scratch: Path) -> dict:
    """Copy the analysis's small inputs from the ledger's mirror (mtimes kept), zero-byte stand-ins for checkpoints
    the analysis only tests for, and remove inputs that are gone from Drive. Outputs (05_analysis) are kept."""
    want = set(scan_v5.rel[scan_v5.rel.str.match(INPUTS)])
    stub = set(scan_v5.rel[scan_v5.rel.str.match(EXISTS_ONLY)])
    copied = stubs = removed = 0
    for rel in sorted(want):
        src, dst = mirror_v5 / rel, scratch / rel
        if not src.exists():
            continue
        st = src.stat()
        if dst.exists() and dst.stat().st_size == st.st_size and abs(dst.stat().st_mtime - st.st_mtime) < 1:
            continue
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, dst)
        os.utime(dst, (st.st_mtime, st.st_mtime))
        copied += 1
    for rel in sorted(stub):
        dst = scratch / rel
        if not dst.exists():
            dst.parent.mkdir(parents=True, exist_ok=True)
            dst.write_bytes(b"")
            stubs += 1
    for top in ("00_study", "01_checks", "01_benchmark", "02_models", "02_policies", "03_open_loop", "03_tuning"):
        d = scratch / top
        if not d.exists():
            continue
        for p in [p for p in d.rglob("*") if p.is_file()]:
            rel = p.relative_to(scratch).as_posix()
            if rel not in want and rel not in stub and not rel.startswith("00_study/logs/"):
                p.unlink()
                removed += 1
    (scratch / "README.txt").write_text(
        "Local scratch copy of MyDrive/ReEntryAI_jepa_v5 for the ledger's provisional analysis (paper/ledger_live.py).\n"
        "Inputs are copies of the Drive files (mtimes kept). Zero-byte ckpt.pt / train_state.pt / policy.pt files stand\n"
        "in for checkpoints whose existence the analysis tests; it never loads them. 05_analysis/ holds the outputs.\n",
        encoding="utf-8")
    return {"inputs": len(want), "copied": copied, "stubs": len(stub), "new_stubs": stubs, "removed": removed}


def _arm_counts(recs: List[dict]) -> pd.DataFrame:
    d = pd.DataFrame([{k: r.get(k) for k in ("suite", "stage", "arm", "controller", "load", "seed")} for r in recs])
    if not len(d):
        return d
    d["arm"] = d.arm.where(d.arm.notna(), d.controller)
    d["load"] = d.load.fillna("own")
    return d.groupby(["suite", "stage", "arm", "load"], dropna=False).size().rename("flights").reset_index()


def run(drive: Path, scans: Dict[str, pd.DataFrame], snap: IO.Snapshot, mfile: Callable[[str, str], Path],
        log=print, force: bool = False) -> dict:
    t0 = time.time()
    commit, where = pinned_commit(mfile)
    meta = {"snapshot_utc": snap.utc, "snapshot_local": snap.local, "pinned_commit": commit, "pinned_from": where}
    if not commit:
        meta["error"] = "no pinned commit"
        return meta
    code = export_code(commit, log=log)
    recs, problems, stats = raw_records(drive, snap, log=log)
    meta["records"] = stats
    LIVE.mkdir(parents=True, exist_ok=True)
    rp = LIVE / "records_v5.pkl"
    pd.to_pickle(recs, rp)
    scratch = LIVE / commit[:10] / INV.FOLDERS["v5"]
    meta["scratch"] = sync_scratch(scans["v5"], CACHE / "mirror" / INV.FOLDERS["v5"], scratch)
    outj = LIVE / "worker_out.json"
    for f in (outj, LIVE / "extras.json"):
        if f.exists():
            f.unlink()
    cmd = [sys.executable, str(WORKER), "--code", str(code), "--v5", str(scratch),
           "--v3", str(CACHE / "mirror" / INV.FOLDERS["v3"]), "--v4", str(CACHE / "mirror" / INV.FOLDERS["v4"]),
           "--records", str(rp), "--drive", str(drive), "--guard", str(GUARD), "--out", str(outj),
           "--beat", str(LIVE / "beat"), "--drive_v5", str(drive / INV.FOLDERS["v5"]),
           "--extras_out", str(LIVE / "extras.json")] + (["--force"] if force else [])
    log(f"  [live] analyze_v5 at {commit[:10]} on {len(recs)} v5 records (worker subprocess) ...")
    r = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
    (LIVE / "worker_stdout.txt").write_text(r.stdout + "\n--- stderr ---\n" + r.stderr, encoding="utf-8")
    w = json.loads(outj.read_text(encoding="utf-8")) if outj.exists() else {"ok": False, "error": r.stderr[-2000:]}
    meta["worker"] = {k: w.get(k) for k in ("ok", "seconds", "n_flights", "n_v5_flights", "refused_writes", "boot",
                                            "needed_answer", "config_differs_from_frozen",
                                            "config_runtime_keys_differ", "config_amendments", "replace_retries",
                                            "extras",
                                            "error", "traceback")}
    if not w.get("ok"):
        log(f"  [live] worker failed: {w.get('error')}")
        return meta
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for p in OUT_DIR.glob("T*.csv"):
        p.unlink()
    tabs = sorted((scratch / "05_analysis" / "tables").glob("T*.csv"))
    for p in tabs:
        shutil.copyfile(p, OUT_DIR / p.name)
    for name in ("captions.json", "inputs.json"):            # the analysis' captions and its own input record
        f = scratch / "05_analysis" / name
        if f.exists():
            shutil.copyfile(f, OUT_DIR / name)
    xj, xc = LIVE / "extras.json", OUT_DIR / "extras.csv"
    if xc.exists():
        xc.unlink()
    if xj.exists():                                           # ledger computations with the study's functions
        pd.DataFrame(json.loads(xj.read_text(encoding="utf-8"))).to_csv(xc, index=False)
    counts = _arm_counts(recs)
    counts.to_csv(OUT_DIR / "flights_by_arm.csv", index=False)
    problems.to_csv(OUT_DIR / "deferred_files.csv", index=False)
    meta.update({"tables": [p.name for p in tabs], "seconds": round(time.time() - t0, 1)})
    (OUT_DIR / "meta.json").write_text(json.dumps(meta, indent=1, default=str), encoding="utf-8")
    if w.get("error"):                                       # the analysis ran; the ledger computations did not
        log(f"  [live] ledger computations (extras) failed: {w.get('error')}")
    log(f"  [live] {len(tabs)} provisional tables in {OUT_DIR.relative_to(PAPER.parent)} "
        f"({w.get('n_flights')} flights; worker {w.get('seconds', 0):.0f} s; needed: {w.get('needed_answer')})")
    return meta
