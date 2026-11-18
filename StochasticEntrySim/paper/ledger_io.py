"""
paper/ledger_io.py

Read-only access to the study folders on Google Drive and to the frozen code in git, for paper/ledger.py.

    find_drive       the Drive root (G:\\My Drive by default); None if it is not mounted
    Snapshot         when the ledger looked: every output carries it, so a number read while the v5 GPU pass was
                     still writing says when it was read
    scan_tree        every file of a study folder (path, size, modification time); no file is opened
    mirror           small files (tables, checks, configs) copied once into the ledger's cache, re-read when changed
    read_results     every 04_flights/results/**/*.json as one table, through a local cache keyed by path, size and
                     modification time (a re-run reads only new or changed files). Skips *.tmp files and files
                     modified within SETTLE_S of the snapshot (possibly still being written), and records every
                     file it could not parse instead of guessing
    read_json, read_csv          single files, None when missing or unreadable
    git_show, git_has            the frozen code and configuration files of a commit, read with `git show`

Nothing here writes outside the ledger's own output and cache folders: the Drive is opened read-only.
"""

from __future__ import annotations

import io
import json
import os
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
SETTLE_S = 300.0                 # files younger than this at the snapshot are left for the next run
RETRIES = 4                      # reads of one file before it is recorded as unreadable
DRIVE_CANDIDATES = (r"G:\My Drive", r"G:\Meine Ablage", r"H:\My Drive", str(Path.home() / "Google Drive" / "My Drive"),
                    str(Path.home() / "My Drive"))


# ============================================================================
# Where and when
# ============================================================================
def find_drive(arg: Optional[str] = None) -> Optional[Path]:
    """The folder that holds the study folders (MyDrive), or None."""
    cands = ([arg] if arg else []) + [os.environ.get("SPACEJEPA_DRIVE", "")] + list(DRIVE_CANDIDATES)
    for c in cands:
        if c and Path(c).is_dir():
            return Path(c)
    return None


@dataclass
class Snapshot:
    t0: float = field(default_factory=time.time)

    @property
    def local(self) -> str:
        return time.strftime("%Y-%m-%d %H:%M:%S %Z", time.localtime(self.t0))

    @property
    def utc(self) -> str:
        return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(self.t0))


# ============================================================================
# Listing (metadata only)
# ============================================================================
def _list_dir(d: str):
    files, dirs = [], []
    try:
        with os.scandir(d) as it:
            for e in it:
                try:
                    if e.is_dir(follow_symlinks=False):
                        dirs.append(e.path)
                    else:                                  # DirEntry.stat on Windows: from the directory listing,
                        st = e.stat(follow_symlinks=False)  # no file is opened (Drive does not stream it)
                        files.append((e.path, st.st_size, st.st_mtime))
                except OSError:
                    files.append((e.path, -1, float("nan")))
    except OSError as ex:
        return files, dirs, f"{d}: {type(ex).__name__}: {ex}"
    return files, dirs, None


def scan_tree(root: Path, threads: int = 16, log=None) -> pd.DataFrame:
    """Every file under root: rel (forward slashes), size, mtime, from directory listings only (no file is opened).
    Directories are listed in parallel (Drive for desktop answers each listing over the network). attrs: errors,
    seconds."""
    from concurrent.futures import FIRST_COMPLETED, wait
    root = Path(root)
    cols = ["rel", "size", "mtime"]
    if not root.is_dir():
        return pd.DataFrame(columns=cols)
    t0, rows, errs = time.time(), [], []
    with ThreadPoolExecutor(threads) as ex:
        pend = {ex.submit(_list_dir, str(root))}
        last = 0
        while pend:
            done, pend = wait(pend, return_when=FIRST_COMPLETED)
            for f in done:
                files, dirs, err = f.result()
                if err:
                    errs.append(err)
                rows.extend(files)
                pend |= {ex.submit(_list_dir, d) for d in dirs}
            if log and len(rows) - last >= 20000:
                last = len(rows)
                log(f"    {root.name}: {len(rows)} files listed, {time.time() - t0:.0f} s")
    df = pd.DataFrame(rows, columns=["path", "size", "mtime"])
    df["rel"] = [os.path.relpath(p, root).replace("\\", "/") for p in df.path]
    df = df[cols].sort_values("rel").reset_index(drop=True)
    df.attrs.update({"errors": errs, "seconds": time.time() - t0})
    return df


def _walk_files(d: Path) -> Iterable[str]:
    for dirpath, _dirs, files in os.walk(d):
        for f in files:
            yield os.path.join(dirpath, f)


# ============================================================================
# Flight results (cached)
# ============================================================================
SCALAR = (str, int, float, bool, type(None))


def _flatten(rec: dict) -> dict:
    """Scalar fields as they are; lists and dicts as compact JSON strings (phase sequences, g points)."""
    out = {}
    for k, v in rec.items():
        out[k] = v if isinstance(v, SCALAR) else json.dumps(v, separators=(",", ":"), default=str)
    return out


def _save_cache(cache: dict, cache_path: Path) -> None:
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = cache_path.with_suffix(".tmp")
    pd.to_pickle(cache, tmp)
    os.replace(tmp, cache_path)


def read_results(study_root: Path, cache_path: Path, snap: Snapshot, threads: int = 8,
                 log=print) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    (flights, problems). flights: one row per result JSON (its fields, plus _rel, _size, _mtime). problems: every
    file skipped, with the reason (tmp, too_new, unreadable). The cache (a pickle next to the ledger's outputs) maps
    rel -> (size, mtime, record); a file whose size and mtime are unchanged is not opened again.
    """
    res_root = Path(study_root) / "04_flights" / "results"
    if not res_root.is_dir():
        return pd.DataFrame(), pd.DataFrame(columns=["rel", "reason"])
    cache: Dict[str, tuple] = {}
    if cache_path.exists():
        try:
            cache = pd.read_pickle(cache_path)
        except Exception:                                   # a torn cache is rebuilt, never trusted
            cache = {}
    files = []
    problems = []
    for p in _walk_files(res_root):
        rel = os.path.relpath(p, res_root).replace("\\", "/")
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
        if snap.t0 - st.st_mtime < SETTLE_S:
            age = snap.t0 - st.st_mtime
            when = (f"modified {age:.0f} s before the snapshot (< {SETTLE_S:.0f} s: may still be syncing)" if age >= 0
                    else f"modified {-age:.0f} s after the snapshot (written during this read)")
            problems.append({"rel": rel, "reason": when + "; read on the next run"})
            continue
        files.append((rel, p, st.st_size, st.st_mtime))
    todo = [f for f in files if not (f[0] in cache and cache[f[0]][0] == f[2] and cache[f[0]][1] == f[3])]
    t0 = time.time()

    def load(f):
        rel, p, size, mtime = f
        err = None
        for k in range(RETRIES):                  # Drive for desktop streams files on demand: transient OSErrors
            try:                                  # (e.g. WinError 1450) are retried before a file counts as unreadable
                with open(p, "rb") as fh:
                    return rel, size, mtime, json.loads(fh.read().decode("utf-8")), None
            except OSError as e:
                err = e
                time.sleep(0.5 * 2 ** k)
            except (ValueError, UnicodeDecodeError) as e:
                return rel, size, mtime, None, f"unreadable ({type(e).__name__})"
        return rel, size, mtime, None, f"unreadable after {RETRIES} tries ({type(err).__name__}: {err})"

    if todo:
        log(f"  reading {len(todo)} of {len(files)} result files ({len(files) - len(todo)} cached) ...")
        n = 0
        with ThreadPoolExecutor(max_workers=threads) as ex:
            for rel, size, mtime, rec, err in ex.map(load, todo):
                n += 1
                if rec is None:
                    problems.append({"rel": rel, "reason": err})
                    cache.pop(rel, None)
                else:
                    cache[rel] = (size, mtime, _flatten(rec))
                if n % 5000 == 0:
                    log(f"    {n}/{len(todo)} in {time.time() - t0:.0f} s")
                    _save_cache(cache, cache_path)          # an interrupted read keeps what it has read
        _save_cache(cache, cache_path)
    keep = {f[0] for f in files}
    rows = [{**cache[r][2], "_rel": r, "_size": cache[r][0], "_mtime": cache[r][1]} for r in sorted(keep) if r in cache]
    return pd.DataFrame(rows), pd.DataFrame(problems, columns=["rel", "reason"])


# ============================================================================
# A local mirror of small Drive files (tables, CSVs, JSON): read once, re-read only when changed
# ============================================================================
def mirror(src_root: Path, rels: Iterable[str], dest_root: Path, threads: int = 8, log=print) -> Dict[str, Path]:
    """Copy (read-only on the source) each src_root/rel to dest_root/rel unless the copy already has the source's
    size and its mtime is not older; returns rel -> local path for every file that exists on the source."""
    src_root, dest_root = Path(src_root), Path(dest_root)
    out: Dict[str, Path] = {}

    def one(rel: str):
        s, d = src_root / rel, dest_root / rel
        try:
            st = os.stat(s)
        except OSError:
            return rel, None, "missing"
        if d.exists():
            dt = os.stat(d)
            if dt.st_size == st.st_size and dt.st_mtime >= st.st_mtime - 1:
                return rel, d, None
        err = None
        for k in range(RETRIES):
            try:
                with open(s, "rb") as fh:
                    b = fh.read()
                d.parent.mkdir(parents=True, exist_ok=True)
                tmp = d.with_name(d.name + ".part")
                with open(tmp, "wb") as fo:
                    fo.write(b)
                os.utime(tmp, (st.st_mtime, st.st_mtime))
                os.replace(tmp, d)
                return rel, d, None
            except OSError as e:
                err = e
                time.sleep(0.5 * 2 ** k)
        return rel, None, f"{type(err).__name__}: {err}"

    rels = list(rels)
    with ThreadPoolExecutor(max_workers=threads) as ex:
        for rel, p, err in ex.map(one, rels):
            if p is not None:
                out[rel] = p
            elif err != "missing":
                log(f"  [mirror] {rel}: {err}")
    return out


# ============================================================================
# Single files
# ============================================================================
def read_json(p: Path) -> Optional[dict]:
    try:
        return json.loads(Path(p).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def read_csv(p: Path, **kw) -> Optional[pd.DataFrame]:
    try:
        return pd.read_csv(p, **kw)
    except (OSError, ValueError, pd.errors.EmptyDataError):
        return None


def pdf_text(pdf: Path) -> str:
    """A PDF's text (PyMuPDF, else pypdf), one '===== PAGE n =====' header per page; cached as <name>.txt beside the
    (mirrored) PDF and extracted again when the PDF's size or modification time changes."""
    pdf = Path(pdf)
    if not pdf.exists():
        return ""
    txt, stamp = pdf.with_name(pdf.name + ".txt"), pdf.with_name(pdf.name + ".txt.stamp")
    st = os.stat(pdf)
    key = f"{st.st_size} {st.st_mtime}"
    if txt.exists() and stamp.exists() and stamp.read_text() == key:
        return txt.read_text(encoding="utf-8")
    try:
        import fitz                                   # PyMuPDF
        with fitz.open(str(pdf)) as doc:
            pages = [p.get_text() for p in doc]
    except ImportError:
        from pypdf import PdfReader
        pages = [p.extract_text() or "" for p in PdfReader(str(pdf)).pages]
    out = "".join(f"===== PAGE {i + 1} =====\n{t}\n" for i, t in enumerate(pages))
    txt.write_text(out, encoding="utf-8")
    stamp.write_text(key)
    return out


# ============================================================================
# The frozen code (git)
# ============================================================================
def git_has(commit: str) -> bool:
    r = subprocess.run(["git", "-C", str(REPO), "cat-file", "-e", f"{commit}^{{commit}}"], capture_output=True)
    return r.returncode == 0


def git_show(commit: str, path: str) -> Optional[bytes]:
    r = subprocess.run(["git", "-C", str(REPO), "show", f"{commit}:{path}"], capture_output=True)
    return r.stdout if r.returncode == 0 else None


def git_csv(commit: str, path: str, **kw) -> Optional[pd.DataFrame]:
    b = git_show(commit, path)
    return None if b is None else pd.read_csv(io.BytesIO(b), **kw)


def git_json(commit: str, path: str) -> Optional[dict]:
    b = git_show(commit, path)
    return None if b is None else json.loads(b.decode("utf-8"))


def git_full(commit: str) -> Optional[str]:
    r = subprocess.run(["git", "-C", str(REPO), "rev-parse", f"{commit}^{{commit}}"], capture_output=True, text=True)
    return r.stdout.strip() if r.returncode == 0 else None


def git_describe(commit: str) -> str:
    r = subprocess.run(["git", "-C", str(REPO), "log", "-1", "--format=%h %ad %s", "--date=short", commit],
                       capture_output=True, text=True)
    return r.stdout.strip() if r.returncode == 0 else "?"
