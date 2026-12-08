"""
paper/refresh.py

The one command that refreshes SpaceJEPA's source of truth (the rules for using it: paper/SOURCE_OF_TRUTH.md).
Run from StochasticEntrySim/:

    python -m paper.refresh                     a full refresh (below). About 15 min on a warm cache, longer when
                                                many flights have landed since the last one: run it in the background
    python -m paper.refresh --check             freshness only (under a minute): is anything on Drive newer than what
                                                the current snapshot read? Exit 0 fresh, 1 stale, 2 Drive not found
    python -m paper.refresh --commit            a full refresh, then commit the snapshot on the current branch
                                                (refused on main and the study and other sessions' branches; never
                                                pushes)
    python -m paper.refresh --skip-provisional  reuse paper/ledger/provisional/v5 instead of re-running v5's analysis
    python -m paper.refresh --commit --label "snapshot 6 (v5 final)"
                                                name the snapshot (snapshot.json and the commit's subject)

A full refresh, in order:
  0. installs the Drive write guard (paper/ledger_guard.py) before anything reads Drive: from then on any write under
     the Drive root raises, and every refusal is counted
  1. Drive snapshot before: the size and mtime of every file in the study folders (listings only)
  2. the ledger (paper/ledger.py): listings, small-file mirror, inventory, reproduction gate, verified entries,
     LEDGER.md and LEDGER.pdf
  3. the provisional layer (paper/ledger_live.py): v5's own analysis at the commit of the notebook now writing the
     folder, on every flight on Drive, in a local scratch copy; plus the ledger computations (extras.csv)
  4. the numbers registry (paper/ledger_numbers.py): paper/ledger/numbers.csv
  5. the documents (paper/ledger_docs.py): EXPERIMENTS.md, RUNS.md, RECONCILIATION.md, CHANGES.md, numbers.tex
  6. Drive snapshot after; every difference, and who made it (paper/ledger/drive_check.csv)
  7. paper/ledger/snapshot.json: what this snapshot read, for the next --check

Local cache (git-ignored): paper/ledger/.cache/ holds the listings, the mirror of small files, the parsed flight
records keyed by path + size + mtime, the export of the pinned commit, and the provisional scratch copy with its
bootstrap and telemetry caches, so a rerun reads only what changed.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from pathlib import Path
from typing import Dict, Optional

import numpy as np
import pandas as pd

from paper import ledger_guard as GU
from paper import ledger_io as IO
from paper import ledger_inventory as INV

PAPER = Path(__file__).resolve().parent
SIM = PAPER.parent
LEDGER_DIR = PAPER / "ledger"
SNAP_JSON = LEDGER_DIR / "snapshot.json"
DRIVE_CHECK = LEDGER_DIR / "drive_check.csv"
DOCS_OUT = {"experiments": PAPER / "EXPERIMENTS.md", "runs": PAPER / "RUNS.md", "changes": PAPER / "CHANGES.md",
            "reconciliation": PAPER / "RECONCILIATION.md", "tex": PAPER / "numbers.tex"}
COMMIT_PATHS = ["paper/ledger", "paper/LEDGER.md", "paper/LEDGER.pdf", "paper/EXPERIMENTS.md", "paper/RUNS.md",
                "paper/CHANGES.md", "paper/RECONCILIATION.md", "paper/numbers.tex"]
PROTECTED = ("main", "master", "jepa-v3", "space-jepa4", "claude/nostalgic-chaum-5ece81",
             "claude/great-pascal-3a6496", "claude/strange-borg-dd1b94", "claude/adoring-morse-3ce10f")
IGNORE = ("04_flights/telemetry/", "05_analysis/cache/", "05_analysis/figures/")


def log(msg: str) -> None:
    print(msg, flush=True)


# ============================================================================
# Freshness
# ============================================================================
def kind(rel: str) -> Optional[str]:
    """What a Drive file is to the ledger: 'flight' (a flight result JSON), 'result' (models' records, tables, checks,
    reports: anything else a number can come from), 'log' (00_study: status, logs, run summaries) or None
    (telemetry, checkpoints, figures, caches: never a number on their own)."""
    if rel.startswith(IGNORE) or rel.endswith((".pt", ".zip", ".png", ".tmp")) or (
            rel.startswith("02_models/") and rel.endswith(".pdf")):
        return None
    if rel.startswith("00_study/"):
        return "log"
    return "flight" if rel.startswith(INV.RES) else "result"


def drive_state(snap_df: pd.DataFrame, horizon: float, t0: float) -> dict:
    """Per kind ('result' = flights + other results, 'log'): files, the newest one the snapshot read, and the files
    newer than what it read. A flight result younger than the settle window at the snapshot (mtime > horizon) waits
    for the next one; every other file is read as it is at the snapshot (mtime > t0 is newer)."""
    k = snap_df.rel.map(kind)
    out = {}
    for name, kinds in (("result", ("flight", "result")), ("log", ("log",))):
        d = snap_df[k.isin(kinds)]
        cut = np.where(k[d.index] == "flight", horizon, t0) if len(d) else np.array([])
        new_m = d.mtime.to_numpy(float) > cut if len(d) else np.array([], bool)
        old, new = d[~new_m], d[new_m]
        out[name] = {"files": int(len(d)), "newest_read_utc": IO_utc(old.mtime.max()) if len(old) else "",
                     "newer": int(len(new)), "newest_utc": IO_utc(d.mtime.max()) if len(d) else "",
                     "newer_by_folder": new.groupby("folder").size().to_dict(),
                     "newer_examples": new.sort_values("mtime").rel.tail(5).tolist()}
    return out


def IO_utc(t) -> str:
    return time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime(float(t))) if t is not None and np.isfinite(t) else ""


def check(drive: Path) -> int:
    """Is anything on Drive newer than the current snapshot read? 0 fresh, 1 stale."""
    try:
        s = json.loads(SNAP_JSON.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        log("[check] no snapshot yet (paper/ledger/snapshot.json): run python -m paper.refresh")
        return 1
    t = time.time()
    now = GU.snapshot(drive, list(INV.FOLDERS.values()))
    st = drive_state(now, float(s["horizon_t"]), float(s["snapshot_t"]))
    res, lg = st["result"], st["log"]
    log(f"[check] snapshot {s['snapshot_local']} ({s['snapshot_utc']}); it read Drive files up to "
        f"{s['horizon_utc']} UTC (files younger than {int(IO.SETTLE_S)} s at the snapshot wait for the next one)")
    log(f"[check] now ({IO_utc(time.time())} UTC, {len(now):,} files listed in {time.time() - t:.0f} s): "
        f"{res['newer']:,} result files newer than the snapshot" + (f" (newest {res['newest_utc']} UTC; "
        + ", ".join(f"{k} {v:,}" for k, v in res["newer_by_folder"].items()) + "; e.g. "
        + ", ".join(res["newer_examples"][-3:]) + ")" if res["newer"] else "")
        + f"; {lg['newer']:,} status/log files newer" + (f" (newest {lg['newest_utc']} UTC)" if lg["newer"] else ""))
    if res["newer"]:
        log("[check] STALE: refresh before quoting numbers (python -m paper.refresh)")
        return 1
    if lg["newer"]:
        log("[check] fresh for results; only status and log files moved (a running session's progress). The "
            "log-derived training numbers (v5.train.<arm>.seed<k>.active_h / last_val) may be behind: refresh "
            "before quoting those.")
    else:
        log("[check] fresh: nothing on Drive is newer than the snapshot")
    return 0


# ============================================================================
# The full refresh
# ============================================================================
def git(*a: str) -> subprocess.CompletedProcess:
    return subprocess.run(["git", "-C", str(SIM), *a], capture_output=True, text=True, encoding="utf-8",
                          errors="replace")


def branch() -> str:
    return git("rev-parse", "--abbrev-ref", "HEAD").stdout.strip()


def refresh(drive: Path, skip_provisional: bool = False, force: bool = False, commit: bool = False,
            label: str = "") -> int:
    t_all = time.time()
    GU.install(drive)                                         # 0. before anything reads Drive
    from paper import ledger as LED                           # imported after the guard
    from paper import ledger_docs as DOCS
    from paper import ledger_live as LIVE
    from paper import ledger_numbers as NUM
    folders = list(INV.FOLDERS.values())
    t = time.time()
    before = GU.snapshot(drive, folders)                      # 1.
    log(f"[refresh] Drive before: {len(before):,} files in {len(set(before.folder))} folders, "
        f"{time.time() - t:.0f} s, {len(before.attrs['errors'])} listing errors")
    snap = IO.Snapshot()
    horizon = snap.t0 - IO.SETTLE_S
    # the previous snapshot is the last committed registry (an uncommitted trial refresh does not count), else the
    # working copy
    old_numbers = DOCS.git_csv_head(DOCS.REL_NUMBERS)
    if old_numbers is None and NUM.OUT.exists():
        old_numbers = pd.read_csv(NUM.OUT, low_memory=False)
    old_entries = DOCS.git_csv_head(DOCS.REL_ENTRIES)
    res = LED.run(drive, snap=snap)                           # 2.
    scans, inv = res["scans"], res["inv"]
    g = inv.get("gate") or {}
    T, C = g.get("targets", pd.DataFrame()), g.get("cells", pd.DataFrame())
    gate = {"targets_reproduced": int((T.status == "reproduced").sum()) if len(T) else 0, "targets": int(len(T)),
            "cells_equal": int(C.equal.sum()) if len(C) else 0, "cells": int(len(C))}
    gate["passed"] = bool(gate["targets"] and gate["targets_reproduced"] == gate["targets"]
                          and gate["cells_equal"] == gate["cells"])
    if skip_provisional:                                      # 3.
        meta = NUM.prov_meta()
        log(f"[refresh] provisional layer skipped: reusing the tables of {meta.get('snapshot_utc')}")
    else:
        t = time.time()
        meta = LIVE.run(drive, scans, snap, LED.mfile, log=log, force=force)
        log(f"[refresh] provisional layer {time.time() - t:.0f} s")
    entries = pd.read_csv(LED.OUT / "entries.csv")
    numbers, info = NUM.build(scans, snap, LED.mfile, entries, log=log)   # 4.
    NUM.write(numbers)
    numbers = pd.read_csv(NUM.OUT, low_memory=False)          # as written (what the documents and git see)
    st_now = drive_state(before, horizon, snap.t0)
    newest = st_now["result"]["newest_read_utc"]
    DOCS_OUT["experiments"].write_text(DOCS.experiments(numbers, inv["summary"], scans, snap), encoding="utf-8")  # 5.
    runs_md, runs_df = DOCS.runs(scans, LED.mfile, snap, log=log)
    DOCS_OUT["runs"].write_text(runs_md, encoding="utf-8")
    rec_md, rec = DOCS.reconciliation(numbers, snap)
    DOCS_OUT["reconciliation"].write_text(rec_md, encoding="utf-8")
    ch = DOCS.changes(numbers, old_numbers, old_entries, res["changes"], snap, newest, DOCS_OUT["changes"])
    n_tex = DOCS.numbers_tex(numbers, snap, DOCS_OUT["tex"])
    t = time.time()
    after = GU.snapshot(drive, folders)                       # 6.
    s = GU.summary(before, after)
    s["diff"].to_csv(DRIVE_CHECK, index=False)
    untouched = s["unexpected"] == 0 and s["refused_writes"] == 0
    log(f"[refresh] Drive after: {len(after):,} files ({time.time() - t:.0f} s); {s['changed']} changed during the "
        f"refresh ({s['by_colab']} by the running Colab session, {s['unexpected']} unexpected); "
        f"{s['refused_writes']} writes refused in this process")
    cur = info["currency"]
    out = {"label": label, "snapshot_utc": snap.utc, "snapshot_local": snap.local, "snapshot_t": snap.t0,
           "horizon_t": horizon,
           "horizon_utc": IO_utc(horizon), "drive": st_now, "gate": gate,
           "drive_check": {k: s[k] for k in ("files_before", "files_after", "changed", "by_colab", "unexpected",
                                             "refused_writes")} | {"untouched": untouched},
           "numbers": {"total": int(len(numbers)), **numbers.status.value_counts().to_dict()},
           "tex_macros": n_tex, "currency": cur, "v5_status": info.get("v5_status"), "v5_done": info.get("v5_done"),
           "v5_repro": info.get("v5_repro"), "v5_open_loop_check": info.get("v5_open_loop_check"),
           "v5_compute_check": info.get("v5_compute_check"), "v5_report_answer": info.get("v5_report_answer"),
           "v6": info.get("v6"),
           "provisional": {k: meta.get(k) for k in ("snapshot_utc", "pinned_commit", "pinned_from")}
           | {"worker_ok": (meta.get("worker") or {}).get("ok"),
              "worker_error": (meta.get("worker") or {}).get("error"),
              "n_flights": (meta.get("worker") or {}).get("n_flights"),
              "refused_writes": (meta.get("worker") or {}).get("refused_writes"),
              "needed_answer": (meta.get("worker") or {}).get("needed_answer")},
           "reconciliation": rec.verdict.value_counts().to_dict(), "changes": ch,
           "runs": int(len(runs_df)), "code_head": LED.repo_head(), "seconds": round(time.time() - t_all, 1)}
    SNAP_JSON.write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")   # 7.
    log("[refresh] " + report(out))
    ok = gate["passed"] and untouched and (skip_provisional or bool(out["provisional"]["worker_ok"]))
    if commit:
        if not ok:
            log("[refresh] not committing: " + ("the gate failed; " if not gate["passed"] else "")
                + ("Drive changed unexpectedly or a write was refused; " if not untouched else "")
                + ("the provisional analysis failed" if not out["provisional"]["worker_ok"] else ""))
            return 1
        return commit_snapshot(out)
    return 0 if ok else 1


def report(out: dict) -> str:
    g, d, n = out["gate"], out["drive_check"], out["numbers"]
    cur = out["currency"]
    return (f"snapshot {out['snapshot_local']}: {n['total']:,} numbers ("
            + ", ".join(f"{k} {n[k]:,}" for k in ("final", "official", "provisional", "pending") if k in n) + "); "
            f"gate {g['targets_reproduced']} of {g['targets']} headline numbers, {g['cells_equal']:,} of "
            f"{g['cells']:,} cells ({'passed' if g['passed'] else 'FAILED'}); Drive "
            + ("untouched" if d["untouched"] else "CHANGED UNEXPECTEDLY") + f" ({d['changed']} files changed by the "
            f"running Colab session, {d['unexpected']} unexpected, {d['refused_writes']} writes refused); v5 tables "
            + ({"final": "current and the study finished (final)", "official": "current (official)"}.get(
                str(out.get("v5_status")), "not current (v5 numbers provisional)"))
            + v5_checks(out)
            + f"; reconciliation " + ", ".join(f"{k} {v}" for k, v in out["reconciliation"].items())
            + f"; {out['seconds'] / 60:.1f} min")


def v5_checks(out: dict) -> str:
    """The v5 cross-checks of this refresh, one clause each (empty when they did not run)."""
    s = []
    r, o, c = out.get("v5_repro") or {}, out.get("v5_open_loop_check") or {}, out.get("v5_compute_check") or {}
    if r.get("compared_with"):
        s.append(f"the ledger's run ({r['compared_with']}) gives the same value and interval for {r['same']:,} rows, "
                 f"{r['n_differ']} differ, {r['missing']} not in its tables")
    if o.get("files"):
        s.append(f"T06b from the {o['files']} footprint files: {o['same']:,} cells the same, {o['n_differ']} differ, "
                 f"{o['missing']} missing")
    if c.get("rows"):
        s.append(f"T09 against compute_per_decision.csv: {c['same']} the same, {c['n_differ']} differ")
    return "".join(f"; {x}" for x in s)


def commit_snapshot(out: dict) -> int:
    b = branch()
    if b in PROTECTED or b.startswith("space-jepa") or b == "HEAD":
        log(f"[refresh] not committing on {b!r}: snapshots go on a session's own branch")
        return 1
    r = git("add", "--", *COMMIT_PATHS)
    if r.returncode:
        log(f"[refresh] git add failed: {r.stderr.strip()}")
        return 1
    if not git("diff", "--cached", "--quiet").returncode:
        log("[refresh] nothing to commit (the snapshot equals the last one)")
        return 0
    n, g = out["numbers"], out["gate"]
    msg = (f"paper: ledger snapshot {out['snapshot_local']}" + (f" ({out['label']})" if out.get("label") else "")
           + "\n\n"
           f"python -m paper.refresh --commit. {n['total']:,} numbers: "
           + ", ".join(f"{k} {n[k]:,}" for k in ("final", "official", "provisional", "pending") if k in n) + ". "
           f"Reproduction gate {g['targets_reproduced']} of {g['targets']}, {g['cells_equal']:,} of {g['cells']:,} "
           f"cells. Drive untouched: {out['drive_check']['changed']} files changed during the refresh, all by the "
           f"running Colab session; {out['drive_check']['refused_writes']} writes refused. Provisional v5 analysis "
           f"at {str(out['provisional'].get('pinned_commit'))[:10]} on {out['provisional'].get('n_flights')} "
           f"flights.\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n")
    r = subprocess.run(["git", "-C", str(SIM), "commit", "-q", "-F", "-"], input=msg, capture_output=True, text=True,
                       encoding="utf-8")
    if r.returncode:
        log(f"[refresh] git commit failed: {r.stderr.strip() or r.stdout.strip()}")
        return 1
    log(f"[refresh] committed {git('rev-parse', '--short', 'HEAD').stdout.strip()} on {b} (not pushed)")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[1].strip())
    ap.add_argument("--drive", help="the folder holding the study folders (default: G:\\My Drive, or SPACEJEPA_DRIVE)")
    ap.add_argument("--check", action="store_true", help="freshness only: is Drive newer than the snapshot?")
    ap.add_argument("--commit", action="store_true", help="commit the snapshot on the current branch (never pushes)")
    ap.add_argument("--skip-provisional", action="store_true", help="reuse paper/ledger/provisional/v5")
    ap.add_argument("--force", action="store_true", help="recompute the provisional analysis' bootstrap caches")
    ap.add_argument("--label", default="", help='a name for the snapshot, e.g. "snapshot 6 (v5 final)"')
    a = ap.parse_args(argv)
    drive = IO.find_drive(a.drive)
    if drive is None:
        log("Google Drive not found (tried --drive, SPACEJEPA_DRIVE, " + ", ".join(IO.DRIVE_CANDIDATES) + ").")
        return 2
    if a.check:
        GU.install(drive)
        return check(drive)
    return refresh(drive, skip_provisional=a.skip_provisional, force=a.force, commit=a.commit, label=a.label)


if __name__ == "__main__":
    sys.exit(main())
