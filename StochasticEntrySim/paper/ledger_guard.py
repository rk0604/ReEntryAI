"""
paper/ledger_guard.py

Drive stays read-only, enforced in code, and shown to be untouched.

    install(drive)       from now on, in this process, any attempt to open a file under the Drive root for writing,
                         or to create, rename, replace, delete or re-time anything there, raises DriveWriteRefused.
                         Covers builtins.open / io.open (pandas, pickle, numpy, json all go through it), os.open with
                         write flags, os.replace / rename / remove / unlink / mkdir / makedirs / rmdir / utime /
                         truncate, shutil's copy, move and rmtree. Every refusal is counted (refusals()).
    snapshot(drive, folders)   every file under each folder: path, size, mtime (directory listings only, no file
                         is opened), with retries for Drive for desktop's streaming quirk (a folder that was just
                         listed can vanish mid-sync).
    diff(before, after)  files added, removed or changed (size or mtime) between two snapshots.
    explain(diff_df)     who changed each file: the running Colab session writes 00_study, 02_models, 02_policies,
                         03_open_loop, 03_tuning, 04_flights, 05_analysis/cache of the v5 folder; anything else is
                         flagged.

The ledger never needs to write to Drive; this module makes that a property of the process, not a promise.
"""

from __future__ import annotations

import builtins
import io
import os
import shutil
import time
from pathlib import Path
from typing import Dict, Iterable, List, Optional

import pandas as pd

_STATE = {"root": None, "refused": [], "installed": False}


class DriveWriteRefused(PermissionError):
    pass


def _norm(p) -> Optional[str]:
    try:
        return os.path.normcase(os.path.abspath(os.fspath(p)))
    except TypeError:
        return None                                           # a file descriptor or an object without a path


def _under(p) -> bool:
    root = _STATE["root"]
    n = _norm(p)
    return bool(root and n and (n == root or n.startswith(root + os.sep)))


def _refuse(what: str, p) -> None:
    _STATE["refused"].append((time.time(), what, str(p)))
    raise DriveWriteRefused(f"ledger_guard: refused {what} under the read-only Drive: {p}")


def install(drive) -> None:
    """Refuse every write under `drive` for the rest of this process (idempotent)."""
    _STATE["root"] = _norm(drive)
    if _STATE["installed"]:
        return
    _STATE["installed"] = True
    W = os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_APPEND | os.O_TRUNC

    o_open, o_io_open, o_os_open = builtins.open, io.open, os.open

    def g_open(file, mode="r", *a, **k):
        if isinstance(mode, str) and any(c in mode for c in "wax+") and _under(file):
            _refuse(f"open(mode={mode!r})", file)
        return o_open(file, mode, *a, **k)

    def g_io_open(file, mode="r", *a, **k):
        if isinstance(mode, str) and any(c in mode for c in "wax+") and _under(file):
            _refuse(f"io.open(mode={mode!r})", file)
        return o_io_open(file, mode, *a, **k)

    def g_os_open(path, flags, *a, **k):
        if flags & W and _under(path):
            _refuse("os.open(write flags)", path)
        return o_os_open(path, flags, *a, **k)

    builtins.open, io.open, os.open = g_open, g_io_open, g_os_open

    def wrap1(mod, name):
        f = getattr(mod, name)

        def g(path, *a, **k):
            if _under(path):
                _refuse(f"{mod.__name__}.{name}", path)
            return f(path, *a, **k)
        setattr(mod, name, g)

    def wrap2(mod, name):                                     # (src, dst): refuse when the destination is on Drive,
        f = getattr(mod, name)                                # or when a move/rename would take the source away

        def g(src, dst, *a, **k):
            if _under(dst) or (name in ("rename", "replace", "move", "renames") and _under(src)):
                _refuse(f"{mod.__name__}.{name}", f"{src} -> {dst}")
            return f(src, dst, *a, **k)
        setattr(mod, name, g)

    for n in ("remove", "unlink", "mkdir", "makedirs", "rmdir", "utime", "truncate", "removedirs"):
        if hasattr(os, n):
            wrap1(os, n)
    for n in ("rename", "replace", "renames", "link", "symlink"):
        if hasattr(os, n):
            wrap2(os, n)
    for n in ("copyfile", "copy", "copy2", "copytree", "move"):
        wrap2(shutil, n)
    wrap1(shutil, "rmtree")


def refusals() -> List[tuple]:
    return list(_STATE["refused"])


# ============================================================================
# Snapshots
# ============================================================================
def _list(d: str, tries: int = 4):
    err = None
    for k in range(tries):
        try:
            out, sub = [], []
            with os.scandir(d) as it:
                for e in it:
                    try:
                        if e.is_dir(follow_symlinks=False):
                            sub.append(e.path)
                        else:
                            st = e.stat(follow_symlinks=False)
                            out.append((e.path, st.st_size, st.st_mtime))
                    except OSError:
                        out.append((e.path, -1, float("nan")))
            return out, sub, None
        except FileNotFoundError as ex:                       # Drive for desktop: listed, then gone mid-sync
            err = ex
            time.sleep(0.5 * 2 ** k)
        except OSError as ex:
            err = ex
            time.sleep(0.5 * 2 ** k)
    return [], [], f"{d}: {type(err).__name__}: {err}"


def snapshot(drive, folders: Iterable[str], threads: int = 16) -> pd.DataFrame:
    """folder, rel, size, mtime of every file under drive/<folder> for each folder (missing folders: no rows)."""
    from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
    drive = Path(drive)
    rows, errs = [], []
    t0 = time.time()
    for folder in folders:
        root = drive / folder
        if not root.is_dir():
            continue
        with ThreadPoolExecutor(threads) as ex:
            pend = {ex.submit(_list, str(root))}
            while pend:
                done, pend = wait(pend, return_when=FIRST_COMPLETED)
                for f in done:
                    files, sub, err = f.result()
                    if err:
                        errs.append(err)
                    rows += [(folder, os.path.relpath(p, root).replace("\\", "/"), s, m) for p, s, m in files]
                    pend |= {ex.submit(_list, d) for d in sub}
    df = pd.DataFrame(rows, columns=["folder", "rel", "size", "mtime"]).sort_values(["folder", "rel"])
    df = df.reset_index(drop=True)
    df.attrs.update({"errors": errs, "seconds": time.time() - t0, "t": t0})
    return df


def diff(before: pd.DataFrame, after: pd.DataFrame) -> pd.DataFrame:
    m = before.merge(after, on=["folder", "rel"], how="outer", suffixes=("_before", "_after"), indicator=True)
    add = m[m._merge == "right_only"].assign(change="added")
    rem = m[m._merge == "left_only"].assign(change="removed")
    both = m[m._merge == "both"]
    chg = both[(both.size_before != both.size_after) | (both.mtime_before != both.mtime_after)].assign(change="changed")
    out = pd.concat([add, rem, chg], ignore_index=True)
    return out.drop(columns="_merge")[["folder", "rel", "change", "size_before", "size_after", "mtime_before",
                                       "mtime_after"]]


COLAB_WRITES = ("00_study/", "02_models/", "02_policies/", "03_open_loop/", "03_tuning/", "04_flights/",
                "05_analysis/cache/")


def explain(d: pd.DataFrame, live_folders: Iterable[str] = ("ReEntryAI_jepa_v5",)) -> pd.DataFrame:
    """Adds 'who': 'running Colab session' for the paths the v5 notebook writes while it runs, 'UNEXPECTED' else."""
    live = set(live_folders)
    who = ["running Colab session" if (f in live and r.startswith(COLAB_WRITES)) else "UNEXPECTED"
           for f, r in zip(d.folder, d.rel)]
    return d.assign(who=who)


def summary(before: pd.DataFrame, after: pd.DataFrame) -> Dict[str, object]:
    d = explain(diff(before, after))
    return {"files_before": int(len(before)), "files_after": int(len(after)), "changed": int(len(d)),
            "by_colab": int((d.who != "UNEXPECTED").sum()), "unexpected": int((d.who == "UNEXPECTED").sum()),
            "refused_writes": len(refusals()), "diff": d}
