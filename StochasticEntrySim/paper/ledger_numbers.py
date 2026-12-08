"""
paper/ledger_numbers.py

The numbers registry, paper/ledger/numbers.csv: every number the ledger can source from Drive, one row per number,
keyed by a stable ledger ID (paper/SOURCE_OF_TRUTH.md has the rules for using it). Each row carries the value, a CI
where there is one, the unit, display strings, the verdict, one status, the origin, the source (Drive file, row
filter, computation, code commit), the source file's time and the time it was read.

Status:
  final        v5 only: an official number (below) from the finished study, whose flights are all flown. The study
               is finished when 00_study/status.json has every flight and training done (flights_done ==
               flights_total, trainings_done == trainings_total, done == total for every stage) and its analysis saw
               every flight on Drive (currency below). A row whose own table reports fewer flights than its design
               (n_pairs < n_expected, complete False, "N of M cases flown") stays provisional, with the count in its
               note. Ledger computations stay provisional (x.* from the study's functions, the log parses), except
               exact arithmetic on two final numbers (x.A256.feasible.*), which takes their status. It will not change.
  official     a study's own output on Drive, read as written: a 05_analysis table whose analysis saw today's
               flights (see currency below), or a finished stage's record that the study never rewrites (model.json,
               failed.json, lr_choice.json, a cost-probe JSON)
  provisional  computed by the ledger: the study's own analysis code, at the commit that will produce the official
               number, run on today's flights (paper/ledger_live.py) because the official analysis has not seen them;
               or a ledger computation (the study's functions, or arithmetic on study outputs) for a number that no
               study table reports; or a v5 row whose flights are incomplete (see final). It may change.
  pending      the flights, models or folder it needs are not on Drive yet

Currency of a Drive table: v5's analysis writes 05_analysis/inputs.json with the number of flights it read; its
tables are current when that number equals what the same code reads today (the provisional run's count) and no flight
result is newer than it. v3 and v4 (closed, no inputs.json): no flight result is newer than the newest table. The RL
study (ReEntryAI_rl_v5): no file under its folder other than 05_analysis is newer than its analysis.

ID families (every family is listed in SOURCE_OF_TRUTH.md):
  <study>.<criterion>                          pre-registered criteria and estimates (v3.C1, v4.P2, v5.G5, v5.J-equiv)
  <study>.<criterion>.clustered | .t           the same comparison's clustered CI / seed-level t interval
  <study>.<table>.<key...>.<metric>            a table cell (v5.T04.G5.log_miss.all, v5.T01.A256.v2single.all.success_5km)
  v5.train.<arm>.<...>                         E3 training records (model.json, lr_choice.json, failed.json, logs)
  rl5.<...>, cost.gpu.<...>, cost.rl.<...>     the RL study and the two cost probes
  v5x.staged.<...>, v6.<part>.<...>             v6 (paper/ledger_v6.py): part A under the plan's v5x.staged namespace,
                                               v6.gsweep, v6.heat, v6.horizon, v6.openloop, v6.power, v6.gate, v6.flights
  x.<...>                                      ledger computations for numbers no study table reports (provisional)
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path
from typing import Callable, Dict, Iterable, List, Optional, Tuple

import numpy as np
import pandas as pd

from paper import ledger_io as IO
from paper import ledger_inventory as INV
from paper import ledger_v6 as V6

PAPER = Path(__file__).resolve().parent
LEDGER_DIR = PAPER / "ledger"
OUT = LEDGER_DIR / "numbers.csv"
PROV = LEDGER_DIR / "provisional" / "v5"
CACHE = LEDGER_DIR / ".cache"

COLS = ["id", "label", "study", "experiment", "quantity", "unit", "value", "ci_lo", "ci_hi", "ci_level", "ci_method",
        "p", "p_holm", "n", "verdict", "status", "origin", "display", "display_ci", "source_file", "source_filter",
        "computation", "code_commit", "source_time_utc", "read_utc", "note", "tex"]
FROZEN = {"v3": "f0094aa6ca", "v4": "25658086fa", "v5": "f4503a7224"}
DECIMALS = {"pp": 2, "%": 2, "log": 3, "km": 2, "g": 2, "ms": 0, "s": 1, "h": 2, "min": 1, "rho": 2, "MJ/m2": 1,
            "MW/m2": 3, "kg": 1, "count": 0, "prob": 3, "loss": 4, "x": 2, "decisions/s": 0, "units/M": 4, "": 3,
            "lr": 5, "params": 0, "steps": 0, "mean": 2, "units": 1, "ratio": 4}
TEXT = "text"


# ============================================================================
# Helpers
# ============================================================================
def num(x) -> float:
    try:
        v = float(x)
    except (TypeError, ValueError):
        return np.nan
    return v if math.isfinite(v) else np.nan


def slug(s) -> str:
    s = str(s).replace("−", "-").replace("×", "x").replace("≤", "le").replace("<=", "le").replace("≥", "ge")
    return re.sub(r"[^A-Za-z0-9_.@+-]+", "_", s).strip("_")


def fmt(v, unit: str, signed: bool = False) -> str:
    if isinstance(v, (bool, np.bool_)):
        return "yes" if v else "no"
    x = num(v)
    if not np.isfinite(x):
        return "" if v is None or (isinstance(v, float) and not np.isfinite(v)) else str(v)
    d = DECIMALS.get(unit, 3)
    s = f"{x:+.{d}f}" if signed else f"{x:.{d}f}"
    if float(s) == 0:                                         # no "-0.0"
        s = ("+" if signed else "") + s.lstrip("+-")
    return s


def utc(t: float) -> str:
    return pd.Timestamp(t, unit="s", tz="UTC").strftime("%Y-%m-%d %H:%M:%S") if np.isfinite(num(t)) else ""


def unit_of(metric: str) -> Tuple[str, float]:
    """(unit, scale) from a metric or column name."""
    m = str(metric).lower()
    if m.startswith("success") and (m.endswith("_%") or "pct" in m):
        return "%", 1.0
    if m in ("success5", "success25", "success2") or m.endswith("_pp") or m == "diff_pp":
        return "pp", 1.0
    if "log_miss" in m or m == "log":
        return "log", 1.0
    if m.endswith("_km") or "miss_km" in m:
        return "km", 1.0
    if "peak_g" in m or m.endswith("_g"):
        return "g", 1.0
    if m.endswith("_ms") or "plan_ms" in m or m.startswith("ms_"):
        return "ms", 1.0
    if m.endswith("_%") or m.endswith("pct"):
        return "%", 1.0
    if m.endswith("_s") or m == "s":
        return "s", 1.0
    if m.endswith("_h") or "hours" in m:
        return "h", 1.0
    return "", 1.0


class Reg:
    """Collects registry rows; IDs are unique (a clash gets a numbered suffix and is reported)."""

    def __init__(self, read_utc: str):
        self.rows: List[dict] = []
        self.read_utc = read_utc
        self.ids: Dict[str, int] = {}
        self.clashes: List[str] = []

    def add(self, row: dict) -> None:
        rid = slug(row["id"])
        if rid in self.ids:
            self.ids[rid] += 1
            self.clashes.append(rid)
            rid = f"{rid}.{self.ids[rid]}"
        else:
            self.ids[rid] = 1
        r = {c: row.get(c, np.nan if c in ("value", "ci_lo", "ci_hi", "ci_level", "p", "p_holm", "n") else "")
             for c in COLS}
        r["id"] = rid
        r["read_utc"] = r["read_utc"] or self.read_utc
        unit, signed = r["unit"], bool(row.get("signed", False))
        r["display"] = fmt(r["value"], unit, signed) if unit != TEXT else str(r["value"])
        lo, hi = num(r["ci_lo"]), num(r["ci_hi"])
        r["display_ci"] = f"[{fmt(lo, unit, signed)}, {fmt(hi, unit, signed)}]" if np.isfinite(lo) and np.isfinite(hi) \
            else ""
        r["tex"] = bool(row.get("tex", True))
        self.rows.append(r)

    def frame(self) -> pd.DataFrame:
        return pd.DataFrame(self.rows, columns=COLS)


# ============================================================================
# Sources: which table version each study's numbers come from, and its status
# ============================================================================
def _read_table(p: Path) -> pd.DataFrame:
    try:
        return pd.read_csv(p, low_memory=False)
    except (pd.errors.EmptyDataError, FileNotFoundError, OSError):
        return pd.DataFrame()


def _scan_time(scan: pd.DataFrame, rel: str) -> float:
    m = scan[scan.rel == rel] if len(scan) else scan
    return float(m.mtime.max()) if len(m) else np.nan


def _results_newest(scan: pd.DataFrame) -> Tuple[int, float]:
    r = scan[scan.rel.str.startswith(INV.RES) & scan.rel.str.endswith(".json")] if len(scan) else scan
    return len(r), (float(r.mtime.max()) if len(r) else np.nan)


def prov_meta() -> dict:
    try:
        return json.loads((PROV / "meta.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def drive_table_commit_v5(analysis_utc: str) -> str:
    """The session commit at the time of v5's Drive analysis: git_commit of the newest flight result written before
    it (the analysis itself records no commit; RUNS.md has the sessions)."""
    try:
        raw = pd.read_pickle(CACHE / "raw_v5.pkl")
        t = pd.Timestamp(analysis_utc, tz="UTC").timestamp()
        best = max(((m, r) for _rel, (s, m, r) in raw.items() if m <= t), key=lambda x: x[0], default=None)
        return str(best[1].get("git_commit", ""))[:10] if best else ""
    except Exception:
        return ""


def currency(scans: Dict[str, pd.DataFrame], mfile: Callable[[str, str], Path], meta: dict) -> Dict[str, dict]:
    out = {}
    for s in ("v3", "v4"):
        sc = scans.get(s, pd.DataFrame(columns=["rel", "size", "mtime"]))
        tabs = sc[sc.rel.str.startswith("05_analysis/tables/")] if len(sc) else sc
        tt = float(tabs.mtime.max()) if len(tabs) else np.nan
        n, newest = _results_newest(sc)
        cur = bool(np.isfinite(tt) and (not np.isfinite(newest) or newest <= tt))
        out[s] = {"current": cur, "tables_utc": utc(tt), "commit": FROZEN[s],
                  "basis": f"{n} flight results, newest {utc(newest)} UTC; newest table {utc(tt)} UTC"
                           + ("" if cur else " (a flight is newer than the tables)"),
                  "commit_note": f"the frozen analysis at {FROZEN[s]}, reproduced cell by cell by the gate"}
    sc = scans.get("v5", pd.DataFrame(columns=["rel", "size", "mtime"]))
    inp = IO.read_json(mfile("v5", "05_analysis/inputs.json")) or {}
    n_now = (meta.get("worker") or {}).get("n_flights")
    n_res, newest = _results_newest(sc)
    t_an = inp.get("time")
    t_an_ts = pd.Timestamp(t_an, tz="UTC").timestamp() if t_an else np.nan
    cur = bool(inp and n_now is not None and int(inp.get("n_flights", -1)) == int(n_now)
               and np.isfinite(t_an_ts) and newest <= t_an_ts)
    out["v5"] = {"current": cur, "tables_utc": t_an or "", "commit": drive_table_commit_v5(t_an) if t_an else "",
                 "basis": f"Drive analysis {t_an} UTC read {inp.get('n_flights')} flights; the same code reads "
                          f"{n_now} today; newest flight result {utc(newest)} UTC",
                 "commit_note": "session commit inferred from the newest flight written before the analysis"}
    rl = scans.get("rl_v5", pd.DataFrame(columns=["rel", "size", "mtime"]))
    if len(rl):
        an = rl[rl.rel.str.startswith("05_analysis/")]
        other = rl[~rl.rel.str.startswith(("05_analysis/", "00_study/"))]
        ta, to = (float(an.mtime.max()) if len(an) else np.nan), (float(other.mtime.max()) if len(other) else np.nan)
        cur = bool(np.isfinite(ta) and (not np.isfinite(to) or to <= ta + 120))   # the analysis stage also writes
        # the pilots' curves under 01_checks in the same seconds; 120 s keeps those inside the analysis
        rs = (IO.read_json(mfile("rl_v5", "00_study/inputs.json")) or {}).get("git_commit", "")
        out["rl_v5"] = {"current": cur, "tables_utc": utc(ta), "commit": str(rs)[:10],
                        "basis": f"analysis {utc(ta)} UTC; newest gate/policy/flight file {utc(to)} UTC",
                        "commit_note": "00_study/inputs.json git_commit (the RL notebook's session)"}
    return out


def v5_done(mfile: Callable[[str, str], Path]) -> dict:
    """Is the v5 study finished? 00_study/status.json (rewritten after every stage) must have every flight and every
    training done; RUN_SUMMARY.txt's failures line is reported alongside."""
    st = IO.read_json(mfile("v5", "00_study/status.json")) or {}
    try:
        summ = mfile("v5", "00_study/RUN_SUMMARY.txt").read_text(encoding="utf-8", errors="replace")
    except OSError:
        summ = ""
    fails = next((ln.split(":", 1)[1].strip() for ln in summ.splitlines() if ln.startswith("failures this session")), "")
    released = next((ln.strip() for ln in summ.splitlines() if ln.startswith("RELEASED")), "")
    stages = st.get("stages", [])
    left = [f"{s.get('stage')} {s.get('done')}/{s.get('total')}" for s in stages if s.get("done") != s.get("total")]
    fd, ft = st.get("flights_done"), st.get("flights_total")
    td, tt = st.get("trainings_done"), st.get("trainings_total")
    ok = bool(st) and bool(stages) and not left and fd is not None and fd == ft and td is not None and td == tt
    return {"complete": ok, "status_time": st.get("time", ""), "flights": f"{fd}/{ft}", "trainings": f"{td}/{tt}",
            "stages": len(stages), "stages_left": left, "failures": fails, "released": released,
            "basis": f"00_study/status.json {st.get('time', '?')} UTC: flights {fd}/{ft}, trainings {td}/{tt}, "
                     f"{len(stages) - len(left)} of {len(stages)} stages done; RUN_SUMMARY.txt: failures "
                     f"{fails or '?'}; {released or 'not released'}"}


# The x10 learning-rate pilot (no Drive record: the user's decision, given to the source-of-truth session)
LR_X10 = {"decided": "2026-11-30", "value": "not run",
          "source": "the user's decision of 2026-11-30 (request for ledger snapshot 6); paper/FRAMING.md 'Tuning "
                    "limitation' and paper/TODO.md on claude/strange-borg-dd1b94 record it for the paper"}


# ============================================================================
# Row builders (each yields row dicts; the caller adds study, status, origin and source)
# ============================================================================
FLOWN = re.compile(r"(\d[\d,]*) of (\d[\d,]*) cases flown")


def incomplete(r: dict) -> str:
    """Why a table row's flights are incomplete by its own design count ('' when they are complete or the row
    carries no count): complete False, n_pairs below n_expected, or "N of M cases flown" with N below M."""
    a, b = num(r.get("n_pairs")), num(r.get("n_expected"))
    if str(r.get("complete")) == "False" or (np.isfinite(a) and np.isfinite(b) and a < b):
        return f"{fmt(a, 'count')} of {fmt(b, 'count')} paired flights"
    m = FLOWN.search(str(r.get("measured", "")))
    if m and int(m[1].replace(",", "")) < int(m[2].replace(",", "")):
        return f"{m[1]} of {m[2]} cases flown"
    return ""


def crit_rows(df: pd.DataFrame, study: str) -> Iterable[dict]:
    """A criteria table (T05): the criterion, its clustered CI and its seed-level t interval."""
    for r in df.to_dict("records"):
        cid, meas = str(r["id"]), str(r.get("measured", ""))
        st = str(r.get("status", "")) if "status" in r and str(r.get("status")) != "nan" else (
            "met" if str(r.get("met")) == "True" else "not met" if str(r.get("met")) == "False" else "estimate")
        v, lo, hi = num(r.get("value")), num(r.get("ci_lo")), num(r.get("ci_hi"))
        if meas.startswith("success@5km") or "pp" in meas[:40]:
            unit, signed = "pp", True
        elif "log miss" in meas or meas.startswith("90% CI"):
            unit, signed = "log", True
        elif "Spearman" in meas or meas.lstrip().startswith("ρ"):
            unit, signed = "rho", True
        elif "compliant" in meas:
            unit, signed, v, lo, hi = "%", False, 100 * v, 100 * lo, 100 * hi
        elif "LCB" in meas:
            unit, signed = "prob", False
        else:
            unit, signed = "", False
        unit_num = unit
        if not np.isfinite(v):                                # text only (or filled from the entries: with_entries)
            unit, signed = TEXT, False
        level = 90 if meas.startswith("90% CI") else (95 if np.isfinite(lo) else np.nan)
        base = {"label": str(r.get("question", "")), "quantity": meas[:300], "experiment": str(r.get("family", "")),
                "verdict": st, "source_filter": f"id == '{cid}'", "p": num(r.get("p")), "p_holm": num(r.get("p_holm")),
                "n": num(r.get("n_pairs")), "signed": signed, "unit_num": unit_num,
                "pending": st in ("not run", "pending", "not in this notebook"),  # flights or models not there
                "incomplete": incomplete(r)}
        yield {**base, "id": f"{study}.{cid}", "unit": unit, "value": v if unit != TEXT else st, "ci_lo": lo,
               "ci_hi": hi, "ci_level": level, "ci_method": "the criterion's own interval (table caption)" if
               np.isfinite(lo) else "", "note": f"seeds holding: {r.get('seeds_holding')}"
               if str(r.get("seeds_holding")) not in ("nan", "None", "") else ""}
        if np.isfinite(num(r.get("ci_lo_clustered"))):
            yield {**base, "id": f"{study}.{cid}.clustered", "unit": unit, "value": v,
                   "ci_lo": num(r["ci_lo_clustered"]), "ci_hi": num(r["ci_hi_clustered"]), "ci_level": 95,
                   "ci_method": "cases clustered across atmospheres", "tex": True}
        if np.isfinite(num(r.get("t_lo"))):
            yield {**base, "id": f"{study}.{cid}.t", "unit": unit, "value": v, "ci_lo": num(r["t_lo"]),
                   "ci_hi": num(r["t_hi"]), "ci_level": level, "p": num(r.get("t_p")),
                   "ci_method": f"seed-level t-test ({fmt(r.get('t_n'), 'count')} seeds)",
                   "note": "bootstrap and t disagree" if str(r.get("boot_t_disagree")) == "True" else ""}


def with_entries(rows: Iterable[dict], study: str, entries: Optional[pd.DataFrame]) -> Iterable[dict]:
    """v3's T05 holds its numbers only in the measured text: take value, CI and p from the ledger's entry for the
    same criterion (recomputed from the flights and checked cell by cell against Drive's tables)."""
    e = {} if entries is None or not len(entries) else {
        f"{r['study']}.{r['id']}": r for r in entries.to_dict("records") if r["study"] == study}
    for r in rows:
        x = e.get(r["id"])
        if x is not None and not np.isfinite(num(r.get("value"))) and np.isfinite(num(x.get("value"))):
            r = {**r, "unit": r.get("unit_num") or "pp", "signed": True,
                 "value": num(x["value"]), "ci_lo": num(x.get("ci_lo")), "ci_hi": num(x.get("ci_hi")),
                 "ci_level": 95, "p": num(x.get("p")), "p_holm": num(x.get("p_holm")),
                 "computation": "value and CI from the ledger's entry (recomputed from the flights at the frozen "
                                "commit; checked against this table: " + str(x.get("drive_check", ""))[:160] + ")"}
        elif x is not None and not np.isfinite(num(r.get("value"))):
            r = {**r, "unit": TEXT, "value": str(r.get("verdict") or x.get("status"))}
        yield r


def paired_rows(df: pd.DataFrame, study: str, table: str) -> Iterable[dict]:
    """Paired differences (v5 T04/T06, v4 T04, v3 T03): 95% CI, plus 90%, clustered and seed-level t variants."""
    for r in df.to_dict("records"):
        key = r["id"] if "id" in r and str(r["id"]) != "nan" else f"{slug(r['a'])}-{slug(r['b'])}"
        a, b = r.get("a_key", r.get("a")), r.get("b_key", r.get("b"))
        unit, _ = unit_of(r["metric"])
        unit = unit or "pp"
        rid = f"{study}.{table}.{key}.{r['metric']}.{r['atmosphere']}"
        base = {"label": f"{a} − {b}, {r['metric']}, {r['atmosphere']}", "quantity": f"paired difference ({a} − {b})",
                "experiment": str(key), "signed": True, "unit": unit, "value": num(r["diff"]),
                "source_filter": (f"id == '{r['id']}' & " if "id" in r else f"a == '{r['a']}' & b == '{r['b']}' & ")
                + f"metric == '{r['metric']}' & atmosphere == '{r['atmosphere']}'",
                "p": num(r.get("p_boot")), "n": num(r.get("n_pairs")), "incomplete": incomplete(r)}
        note = []
        if str(r.get("seeds_holding")) not in ("nan", "None"):
            note.append(f"holds in {fmt(r.get('seeds_holding'), 'count')}/{fmt(r.get('n_seeds'), 'count')} seeds")
        if str(r.get("per_seed")) not in ("nan", "None", ""):
            note.append(f"per seed {r['per_seed']}")
        if "complete" in r and str(r.get("complete")) == "False":
            note.append(f"{fmt(r.get('n_pairs'), 'count')} of {fmt(r.get('n_expected'), 'count')} pairs (incomplete)")
        yield {**base, "id": rid, "ci_lo": num(r["ci_lo"]), "ci_hi": num(r["ci_hi"]), "ci_level": 95,
               "ci_method": "hierarchical bootstrap (table caption)", "note": "; ".join(note)}
        if np.isfinite(num(r.get("ci90_lo"))):
            yield {**base, "id": rid + ".ci90", "ci_lo": num(r["ci90_lo"]), "ci_hi": num(r["ci90_hi"]), "ci_level": 90,
                   "ci_method": "hierarchical bootstrap, 90%", "tex": True}
        if np.isfinite(num(r.get("ci_lo_clustered"))):
            yield {**base, "id": rid + ".clustered", "ci_lo": num(r["ci_lo_clustered"]),
                   "ci_hi": num(r["ci_hi_clustered"]), "ci_level": 95, "p": num(r.get("p_boot_clustered")),
                   "ci_method": "cases clustered across atmospheres"}
        if np.isfinite(num(r.get("t_lo"))):
            yield {**base, "id": rid + ".t", "value": num(r.get("t_diff")), "ci_lo": num(r["t_lo"]),
                   "ci_hi": num(r["t_hi"]), "ci_level": 95, "p": num(r.get("t_p")),
                   "ci_method": f"seed-level t-test ({fmt(r.get('t_n'), 'count')} seeds)"}


def t06_extra_rows(df: pd.DataFrame, study: str) -> Iterable[dict]:
    """T06's model columns (one value per E3 arm, on its log_miss/all row): parameters and open-loop error."""
    for r in df.to_dict("records"):
        if str(r.get("atmosphere")) != "all" or str(r.get("metric")) != "log_miss":
            continue
        k = f"{study}.T06.{r['id']}"
        for side, name in (("a", str(r.get("a_key"))), ("R0", "R0")):
            base = {"experiment": str(r["id"]), "source_filter": f"id == '{r['id']}' & metric == 'log_miss' & "
                    "atmosphere == 'all'"}
            if f"params_{side}" in r:
                yield {**base, "id": f"{k}.params.{side}", "label": f"{name}: parameters", "quantity": "parameters",
                       "unit": "params", "value": num(r[f"params_{side}"])}
            for t in (50, 100, 200, 300, 400):
                c = f"ol_err_{t}s_{side}"
                if c in r:
                    yield {**base, "id": f"{k}.ol_err.ttg{t}.{side}", "label": f"{name}: open-loop error at {t} s to go",
                           "quantity": "open-loop median position error (test split, mean over seeds)", "unit": "km",
                           "value": num(r[c]), "pending": not np.isfinite(num(r[c])),
                           "note": "" if np.isfinite(num(r[c])) else "no open-loop file for this model yet"}


ARM_METRICS = (   # v5 T01/T02/T08: (column, quantity, unit, scale, (lo, hi, method) or None)
    ("n", "flights", "count", 1, None),
    ("success_2km", "success@2km", "%", 100, None),
    ("success_5km", "success@5km", "%", 100, ("success_5km_seed_min", "success_5km_seed_max", "range over seeds")),
    ("success_5km_load", "success@5km within the load limit", "%", 100, None),
    ("success_10km", "success@10km", "%", 100, None),
    ("success_25km", "success@25km", "%", 100, None),
    ("mean_log_miss", "mean log miss", "log", 1, None),
    ("median_miss_km", "median miss", "km", 1, None),
    ("p95_miss_km", "95th-percentile miss", "km", 1, None),
    ("landed_frac", "landed", "%", 100, None),
    ("peak_g_mean", "mean peak g", "g", 1, None),
    ("peak_g_max", "largest peak g", "g", 1, None),
    ("heat_load_MJm2_mean", "mean heat load", "MJ/m2", 1, None),
    ("peak_qdot_MWm2_mean", "mean peak heat rate", "MW/m2", 1, None),
    ("rcs_fuel_kg_mean", "mean RCS fuel", "kg", 1, None),
    ("n_reversals_mean", "mean bank reversals", "mean", 1, None),
    ("plan_ms_median", "median planning time per decision", "ms", 1, None),
    ("plan_ms_p99", "99th-percentile planning time per decision", "ms", 1, None),
    ("n_miss_10km", "flights beyond 10 km", "count", 1, None),
    ("requirement_lcb", "one-sided 90% lower bound on P(miss <= 10 km)", "prob", 1, None),
    ("g_compliant_frac", "g-duration compliant flights", "%", 100, ("g_compliant_lo", "g_compliant_hi", "interval")),
)


def arm_rows(df: pd.DataFrame, study: str, table: str, all_only_tex: bool = True) -> Iterable[dict]:
    for r in df.to_dict("records"):
        for col, q, unit, sc, ci in ARM_METRICS:
            if col not in r or not np.isfinite(num(r[col])):
                continue
            lo = hi = np.nan
            meth = ""
            if ci and ci[0] in r and np.isfinite(num(r.get(ci[0]))):
                lo, hi, meth = sc * num(r[ci[0]]), sc * num(r[ci[1]]), ci[2]
            yield {"id": f"{study}.{table}.{r['suite']}.{r['arm']}.{r['group']}.{col}",
                   "label": f"{r['arm']} on {r['suite']} ({r['group']}): {q}", "quantity": q, "unit": unit,
                   "value": sc * num(r[col]), "ci_lo": lo, "ci_hi": hi, "ci_method": meth, "n": num(r.get("n")),
                   "experiment": str(r["suite"]),
                   "source_filter": f"suite == '{r['suite']}' & arm == '{r['arm']}' & group == '{r['group']}'",
                   "tex": (str(r["group"]) == "all") or not all_only_tex}


V34_METRICS = (("n_flights", "flights", "count"), ("success2_%", "success@2km", "%"), ("success5_%", "success@5km", "%"),
               ("success25_%", "success@25km", "%"), ("miss_median_km", "median miss", "km"),
               ("miss_p90_km", "90th-percentile miss", "km"), ("peak_g_mean", "mean peak g", "g"),
               ("log_miss_mean", "mean log miss", "log"), ("plan_ms_mean", "mean planning time", "ms"),
               ("rcs_fuel_kg_mean", "mean RCS fuel", "kg"), ("heat_load_MJm2_mean", "mean heat load", "MJ/m2"),
               ("peak_qdot_MWm2_mean", "mean peak heat rate", "MW/m2"))


def v34_arm_rows(df: pd.DataFrame, study: str, table: str) -> Iterable[dict]:
    keys = ["arm", "load", "atmosphere"] if "arm" in df else ["controller", "atmosphere"]
    for r in df.to_dict("records"):
        k = ".".join(str(r[c]) for c in keys)
        for col, q, unit in V34_METRICS:
            if col not in r or not np.isfinite(num(r[col])):
                continue
            lo, hi = num(r.get(col + "_min")), num(r.get(col + "_max"))
            yield {"id": f"{study}.{table}.{k}.{col.replace('_%', '')}", "label": f"{k}: {q}", "quantity": q,
                   "unit": unit, "value": num(r[col]), "ci_lo": lo, "ci_hi": hi,
                   "ci_method": "range over seeds" if np.isfinite(lo) else "", "n": num(r.get("n_flights")),
                   "source_filter": " & ".join(f"{c} == '{r[c]}'" for c in keys),
                   "note": f"pooled {fmt(r.get(col + '_pooled'), unit)}" if np.isfinite(num(r.get(col + "_pooled")))
                   else ""}


def open_loop_rows(df: pd.DataFrame, study: str, table: str, per_seed: bool = False) -> Iterable[dict]:
    """Open-loop error by model and time to go: the mean over seeds on the test split (range over seeds as the
    interval), as the paper quotes it. With per_seed (v5's T06b), also the p90's mean over seeds and every cell of the
    table: each model, seed, split and time to go (median, p90, cases)."""
    if not len(df):
        return
    if "split" in df:                                         # long form: model, seed, split, ttg_s, err_median_km
        d = df[df.split == "test"]
        for (m, t), g in d.groupby(["model", "ttg_s"]):
            sds = sorted(g.seed.astype(int).tolist())
            for col, suf, q in (("err_median_km", "", "median"), ("err_p90_km", ".p90", "90th-percentile")):
                if col not in g or (suf and not per_seed):
                    continue
                v = g[col].astype(float)
                yield {"id": f"{study}.{table}.{m}.ttg{int(t)}{suf}",
                       "label": f"{m}: open-loop {q} error at {int(t)} s to go",
                       "quantity": f"open-loop {q} position error, mean over seeds (test split)", "unit": "km",
                       "value": float(v.mean()), "ci_lo": float(v.min()), "ci_hi": float(v.max()),
                       "ci_method": "range over seeds", "n": len(v),
                       "source_filter": f"model == '{m}' & split == 'test' & ttg_s == {t:g}; mean of {col} over seeds "
                                        f"{sds}",
                       "computation": "mean over seeds (ledger arithmetic on the table)"}
        if per_seed:
            for r in df.to_dict("records"):
                t, sd = int(num(r["ttg_s"])), int(num(r["seed"]))
                k = f"{study}.{table}.{r['model']}.seed{sd}.{r['split']}.ttg{t}"
                f = f"model == '{r['model']}' & seed == {sd} & split == '{r['split']}' & ttg_s == {num(r['ttg_s']):g}"
                for col, suf, q, unit in (("err_median_km", "", "median position error", "km"),
                                          ("err_p90_km", ".p90", "90th-percentile position error", "km"),
                                          ("n", ".n", "cases", "count")):
                    if col in r and np.isfinite(num(r[col])):
                        yield {"id": k + suf, "label": f"{r['model']} seed {sd}, {r['split']} split: open-loop {q} at "
                               f"{t} s to go", "quantity": f"open-loop {q} ({r['split']} split, one seed)",
                               "unit": unit, "value": num(r[col]), "n": num(r.get("n")), "source_filter": f,
                               "tex": False, "ol_key": (str(r["model"]), sd, str(r["split"]), num(r["ttg_s"]), col)}
    else:                                                     # wide form (v3 T09): model, ttg_s, 0..4, mean, min, max
        for r in df.to_dict("records"):
            yield {"id": f"{study}.{table}.{r['model']}.ttg{int(num(r['ttg_s']))}",
                   "label": f"{r['model']}: open-loop median error at {int(num(r['ttg_s']))} s to go",
                   "quantity": "open-loop median position error, mean over seeds", "unit": "km",
                   "value": num(r["mean"]), "ci_lo": num(r["min"]), "ci_hi": num(r["max"]),
                   "ci_method": "range over seeds", "source_filter": f"model == '{r['model']}' & ttg_s == {r['ttg_s']}"}


def shift_rows(df: pd.DataFrame, study: str, table: str) -> Iterable[dict]:
    """T13/T14: v2single − X on DS1/AS1 (success@5km, pp), each arm's rate, per atmosphere or vehicle."""
    for r in df.to_dict("records"):
        base = {"experiment": table[:3], "source_filter": f"id == '{r['id']}'", "n": num(r.get("n_cases")),
                "incomplete": incomplete(r)}
        yield {**base, "id": f"{study}.{table}.{r['id']}", "label": f"{r['a']} − {r['b']} on {table[:3]}",
               "quantity": "paired difference in success@5km (cases as units)", "unit": "pp", "signed": True,
               "value": num(r["diff_pp"]), "ci_lo": num(r["ci_lo_pp"]), "ci_hi": num(r["ci_hi_pp"]), "ci_level": 95,
               "p": num(r.get("p_boot")), "ci_method": "two-stage bootstrap (seeds, then cases within a seed)",
               "note": f"{fmt(r.get('n_pairs'), 'count')} of {fmt(r.get('n_expected'), 'count')} paired flights"}
        if np.isfinite(num(r.get("t_lo"))):
            yield {**base, "id": f"{study}.{table}.{r['id']}.t", "label": f"{r['a']} − {r['b']}: seed-level t",
                   "unit": "pp", "signed": True, "value": num(r.get("t_diff")), "ci_lo": num(r["t_lo"]),
                   "ci_hi": num(r["t_hi"]), "ci_level": 95, "p": num(r.get("t_p")), "ci_method": "seed-level t-test"}
        for side, col in (("a", "a_%"), ("b", "b_%")):
            yield {**base, "id": f"{study}.{table}.{r['id']}.{side}", "label": f"{r[side]} success@5km on {table[:3]}",
                   "quantity": "success@5km on the paired conditions", "unit": "%", "value": num(r[col])}
        try:
            per = json.loads(r.get("per_atmosphere_pp") or "{}")
        except (TypeError, ValueError):
            per = {}
        for k, v in per.items():
            yield {**base, "id": f"{study}.{table}.{r['id']}.per.{k}", "label": f"{r['a']} − {r['b']} on {k}",
                   "quantity": "difference in success@5km in one atmosphere or vehicle", "unit": "pp",
                   "signed": True, "value": num(v)}


def q3_rows(df: pd.DataFrame, study: str) -> Iterable[dict]:
    names = {"pooled": "pooled", "load-feasible": "feasible", "within 5 km": "load_ok"}
    for r in df.to_dict("records"):
        sub = str(r["subset"])
        tag = next((v for k, v in names.items() if sub.startswith(k)), slug(sub.replace(" only", "")))
        base = {"experiment": "ORB-1", "source_filter": f"id == '{r['id']}' & subset == '{sub}'", "n": num(r["n"])}
        yield {**base, "id": f"{study}.T08b.{r['id']}.{tag}", "label": f"{r['comparison']} on ORB-1 block 1, {sub}",
               "quantity": f"paired difference ({r['metric']})", "unit": "pp", "signed": True,
               "value": num(r["diff_pp"]), "ci_lo": num(r["ci_lo_pp"]), "ci_hi": num(r["ci_hi_pp"]), "ci_level": 95,
               "p": num(r["p_boot"]), "ci_method": "two-stage bootstrap (seeds, then cases within a seed)"}
        yield {**base, "id": f"{study}.T08b.{r['id']}.{tag}.a", "label": f"v2single on ORB-1 block 1, {sub}",
               "quantity": r["metric"], "unit": "%", "value": num(r["v2single_%"])}
        yield {**base, "id": f"{study}.T08b.{r['id']}.{tag}.b", "label": f"{r['comparison'].split()[-1]} on ORB-1 "
               f"block 1, {sub}", "quantity": r["metric"], "unit": "%", "value": num(r["other_%"])}


def e3robust_rows(df: pd.DataFrame, study: str) -> Iterable[dict]:
    for r in df.to_dict("records"):
        unit = "log" if r["metric"] == "log_miss" else "pp"
        st = str(r.get("status"))
        base = {"experiment": "E3 robustness", "source_filter": f"suite == '{r['suite']}' & arm == '{r['arm']}' & "
                f"metric == '{r['metric']}'", "verdict": st, "n": num(r.get("n_cases")),
                "pending": st in ("not run", "pending"), "incomplete": incomplete(r)}
        yield {**base, "id": f"{study}.T16.{r['suite']}.{r['arm']}.{r['metric']}",
               "label": f"R0 − {r['arm']} on {r['suite']}, {r['metric']}", "quantity": "R0 − arm (paired)",
               "unit": unit, "signed": True, "value": num(r.get("diff")), "ci_lo": num(r.get("ci_lo")),
               "ci_hi": num(r.get("ci_hi")), "ci_level": 95, "p": num(r.get("p_boot")),
               "ci_method": "two-stage bootstrap (seeds, then cases within a seed)",
               "note": ("log miss: negative = R0's misses smaller" if unit == "log" else "positive = R0 better")
               + f"; {fmt(r.get('n_pairs'), 'count')} of {fmt(r.get('n_expected'), 'count')} paired flights"}
        for side, col in (("R0", "R0"), (str(r["arm"]), "arm_value")):
            yield {**base, "id": f"{study}.T16.{r['suite']}.{r['arm']}.{r['metric']}.{'R0' if side == 'R0' else 'arm'}",
                   "label": f"{side} on {r['suite']} ({r['metric']}), paired conditions", "quantity": r["metric"],
                   "unit": "log" if unit == "log" else "%", "value": num(r.get(col))}


def generic_rows(df: pd.DataFrame, study: str, table: str, max_rows: int = 400) -> Iterable[dict]:
    """Every numeric cell of a table without its own builder: ID from its short text columns, then the column."""
    if not len(df) or len(df) > max_rows:
        return
    txt = [c for c in df.columns if df[c].dtype == object and df[c].astype(str).str.len().mean() <= 40][:3]
    numc = [c for c in df.columns if c not in txt and pd.api.types.is_numeric_dtype(df[c])]
    seen = set()
    for i, r in enumerate(df.to_dict("records")):
        key = ".".join(slug(r[c]) for c in txt) or f"row{i}"
        if key in seen:
            key = f"{key}.row{i}"
        seen.add(key)
        for c in numc:
            v = num(r[c])
            if not np.isfinite(v):
                continue
            unit, _ = unit_of(c)
            yield {"id": f"{study}.{table}.{key}.{slug(c)}", "label": f"{table}: {key}, {c}", "quantity": str(c),
                   "unit": unit, "value": v, "source_filter": " & ".join(f"{t} == '{r[t]}'" for t in txt) or f"row {i}",
                   "tex": len(df) <= 60}


# ============================================================================
# The registry
# ============================================================================
SPECIFIC = {  # v5 tables with their own builders (the rest go through generic_rows)
    "T01_metrics_by_arm": lambda d, s: arm_rows(d, s, "T01"),
    "T02_metrics_feasible_only": lambda d, s: arm_rows(d, s, "T02"),
    "T04_rq1_paired_differences": lambda d, s: paired_rows(d, s, "T04"),
    "T05_criteria": crit_rows,
    "T06_rq2_vs_r0": lambda d, s: (x for f in (paired_rows(d, s, "T06"), t06_extra_rows(d, s)) for x in f),
    "T06b_open_loop": lambda d, s: open_loop_rows(d, s, "T06b", per_seed=True),
    "T08_rq4_orb1": lambda d, s: arm_rows(d, s, "T08", all_only_tex=False),
    "T08b_rq4_q3_sensitivity": q3_rows,
    "T13_ds1_density_shear": lambda d, s: shift_rows(d, s, "T13"),
    "T14_as1_aero_sensitivity": lambda d, s: shift_rows(d, s, "T14"),
    "T16_e3_robustness": e3robust_rows,
    "T12_success_vs_threshold": lambda d, s: iter(()),     # 2,450 cells of a figure's data: not registered
}


def v5_table_rows(name: str, df: pd.DataFrame) -> Iterable[dict]:
    short = name.split("_")[0]
    if name in SPECIFIC:
        yield from SPECIFIC[name](df, "v5")
    elif short == "T15":
        # every row as the table states it: question (quantity), conclusion (label), evidence (note), status (value)
        for r in df.to_dict("records"):
            part = str(r.get("part", ""))
            yield {"id": f"v5.T15.{r['id']}", "label": str(r["conclusion"]), "quantity": str(r["question"]),
                   "unit": TEXT, "value": str(r["status"]), "verdict": str(r["status"]),
                   "experiment": "Is JEPA needed?" + (f" ({part})" if part not in ("", "nan") else ""),
                   "source_filter": (f"part == '{part}' & " if part not in ("", "nan") else "") + f"id == '{r['id']}'",
                   "note": str(r.get("evidence", "")), "pending": str(r["status"]) in ("pending", "not run"),
                   "t15_criterion": str(r["id"]) if part == "criterion" else ""}
        # the one-line answer, by the study's own rule (analyze_v5.needed_answer at f41340e8c4): the conclusions of
        # the outcome rows that are met, joined with "; ", then the outcome rows still pending
        o = df[df.part == "outcome"] if "part" in df else df.iloc[0:0]
        met = [str(x.conclusion) for x in o.itertuples() if str(x.status) == "met"]
        pend = [str(x.id) for x in o.itertuples() if str(x.status) == "pending"]
        ans = ("; ".join(met) if met else "no outcome decided yet") + (f" (pending: {', '.join(pend)})" if pend else "")
        yield {"id": "v5.T15.answer", "label": "Is JEPA needed? The pre-registered answer", "unit": TEXT,
               "quantity": "the conclusions of T15's outcome rows that are met, joined (analyze_v5.needed_answer)",
               "value": ans, "verdict": "pending" if pend else "decided", "experiment": "Is JEPA needed? (outcome)",
               "source_filter": "part == 'outcome' & status == 'met': conclusion, joined with '; '",
               "note": "outcomes met: " + (", ".join(str(x.id) for x in o.itertuples() if str(x.status) == "met")
                                           or "none") + "; not met: "
                       + (", ".join(str(x.id) for x in o.itertuples() if str(x.status) == "not met") or "none")
                       + ("; pending: " + ", ".join(pend) if pend else ""),
               "pending": bool(pend) and not met}
    elif short == "T03":
        for r in df.to_dict("records"):
            yield {"id": f"v5.gate.{r['gate']}", "label": f"gate {r['gate']}", "quantity": "gate passed",
                   "unit": TEXT, "value": "pass" if str(r["pass"]) == "True" else "fail",
                   "verdict": "pass" if str(r["pass"]) == "True" else "fail", "source_filter": f"gate == '{r['gate']}'",
                   "note": str(r.get("summary", ""))[:300]}
    elif short == "T10b":
        # One row per training run. A seed retrained at the fallback learning rate (plan_jepa_needed_v5.md §3) has
        # several runs: the seed-level IDs then describe the seed's current run (the one its flights use, else the
        # newest run not stopped), and each run also gets IDs of its own under lr_x<multiplier>.
        runs_by_seed: Dict[Tuple[str, int], List[dict]] = {}
        for r in df.to_dict("records"):
            runs_by_seed.setdefault((str(r["arm"]), int(num(r["seed"]))), []).append(r)

        def run_note(r: dict) -> str:
            return "; ".join(x for x in (f"lr x{fmt(r.get('lr_mult'), 'x')}" if np.isfinite(num(r.get("lr_mult")))
                                         else "", str(r.get("reason")) if str(r.get("reason")) != "nan" else "",
                                         "flies" if str(r.get("flies")) == "True" else "") if x)

        def run_word(r: dict) -> str:
            d = num(r.get("diverged_step"))
            return (f"x{num(r['lr_mult']):g} {r['state']}" + (f" at step {int(d)}" if np.isfinite(d) else "")
                    + (" (flies)" if str(r.get("flies")) == "True" else ""))

        for (arm, sd), runs in runs_by_seed.items():
            k, filt, multi = f"v5.T10b.{arm}.seed{sd}", f"arm == '{arm}' & seed == {sd}", len(runs) > 1
            cur = (next((r for r in runs if str(r.get("flies")) == "True"), None)
                   or next((r for r in reversed(runs) if not str(r["state"]).startswith("stopped")), None) or runs[-1])
            st = str(cur["state"])
            yield {"id": k + ".state", "label": f"{arm} seed {sd}: training state" + (" (current run)" if multi else ""),
                   "quantity": "training state", "unit": TEXT, "value": st, "verdict": st,
                   "experiment": "E3 training", "source_filter": filt,
                   "note": ("runs: " + "; ".join(run_word(r) for r in runs)) if multi else run_note(cur),
                   "pending": st in ("train", "partial")}
            first = next((r for r in runs if np.isfinite(num(r.get("diverged_step")))), None)
            if first is not None:
                yield {"id": k + ".diverged_step",
                       "label": f"{arm} seed {sd}: step of divergence"
                                + (f" (first run that diverged, lr x{num(first['lr_mult']):g})" if multi else ""),
                       "quantity": "training step at which the loss became non-finite", "unit": "steps",
                       "value": num(first["diverged_step"]), "experiment": "E3 training", "source_filter": filt}
            if not multi:
                continue
            for r in runs:
                m = f"x{num(r['lr_mult']):g}"
                rs, rf = str(r["state"]), f"{filt} & lr_mult == {num(r['lr_mult']):g}"
                yield {"id": f"{k}.lr_{m}.state", "label": f"{arm} seed {sd}, run at lr {m}: training state",
                       "quantity": "training state", "unit": TEXT, "value": rs, "verdict": rs,
                       "experiment": "E3 training", "source_filter": rf, "note": run_note(r),
                       "pending": rs in ("train", "partial")}
                if np.isfinite(num(r.get("diverged_step"))):
                    yield {"id": f"{k}.lr_{m}.diverged_step",
                           "label": f"{arm} seed {sd}, run at lr {m}: step of divergence",
                           "quantity": "training step at which the loss became non-finite", "unit": "steps",
                           "value": num(r["diverged_step"]), "experiment": "E3 training", "source_filter": rf}
    elif short in ("T07", "T07b", "T09"):
        yield from generic_rows(df, "v5", short)
    else:
        yield from generic_rows(df, "v5", short)


def _lr_note(arm: str, d: dict, failed: List[dict], fallback: List[str]) -> str:
    """What an arm's lr_choice.json shows, the fallback retrains if its choice diverged, and the x10 decision."""
    pil = sorted(d.get("pilots", []), key=lambda p: num(p.get("lr_mult")))
    grid = [num(p.get("lr_mult")) for p in pil]
    best = min(pil, key=lambda p: num(p.get("val")), default={})
    top = bool(grid) and num(d.get("lr_mult")) == max(grid)
    s = (f"lr_choice.json: {len(pil)} pilots of {d.get('pilot_steps')} steps, criterion {d.get('criterion')}: "
         + ", ".join(f"x{num(p['lr_mult']):g} {num(p['val']):.4f}" for p in pil)
         + f"; chosen x{num(d.get('lr_mult')):g}" + (" (the lowest)" if best and num(best.get("lr_mult")) ==
                                                      num(d.get("lr_mult")) else "")
         + (", the top of the grid" if top else ""))
    if failed:
        steps = sorted(int(num(f.get("step"))) for f in failed if np.isfinite(num(f.get("step"))))
        s += (f". At x{num(failed[0].get('lr_mult')):g} the full training diverged on {len(failed)} seed(s) "
              f"(failed.json, steps {steps[0]:,}–{steps[-1]:,})" if steps else "")
        if fallback:
            s += f"; retrained at the fallback {', '.join(sorted(set(fallback)))} (seed_<k>/lr_x<m>/model.json), " \
                 "the models it flies"
    if top:
        s += (f". A x10 pilot, one step beyond the grid, was not run: the user's decision of {LR_X10['decided']}, "
              "reported as a limitation (v5.train.lr_pilot_x10)")
    return s


def training_rows(mfile: Callable[[str, str], Path], scan: pd.DataFrame, status: str = "official") -> Iterable[dict]:
    """E3 training records (official, or final once v5 is finished: the study's own, never rewritten once the stage
    finishes), including a seed's retrain at the fallback learning rate (seed_<k>/lr_x<m>/), the x10 pilot decision
    (LR_X10), and what the ledger reads off the training logs (provisional: a ledger computation)."""
    fol = INV.FOLDERS["v5"]
    rels = scan.rel[scan.rel.str.match(r"02_models/[^/]+/(seed_\d+/(lr_x[^/]+/)?(model|failed)\.json|lr_choice\.json|"
                                       r"lr_pilot/x[^/]+/model\.json)$")].tolist() if len(scan) else []
    recs = {rel: IO.read_json(mfile("v5", rel)) or {} for rel in sorted(rels)}
    failed_by: Dict[str, List[dict]] = {}
    fallback_by: Dict[str, List[str]] = {}
    for rel, d in recs.items():
        p = rel.split("/")
        if rel.endswith("failed.json") and len(p) == 4:
            failed_by.setdefault(p[1], []).append(d)
        elif rel.endswith("model.json") and len(p) == 5 and p[3].startswith("lr_x"):
            fallback_by.setdefault(p[1], []).append(p[3][3:])
    tops = []
    for rel, d in recs.items():
        t = _scan_time(scan, rel)
        parts = rel.split("/")
        arm = parts[1]
        src = {"source_file": f"{fol}/{rel}", "source_time_utc": utc(t), "status": status, "origin": "record",
               "study": "v5", "experiment": "E3 training", "code_commit": str(d.get("git_commit", ""))[:10]}
        if rel.endswith("lr_choice.json"):
            note = _lr_note(arm, d, failed_by.get(arm, []), fallback_by.get(arm, []))
            if "the top of the grid" in note:
                tops.append(f"{arm} x{num(d.get('lr_mult')):g}")
            yield {**src, "id": f"v5.train.{arm}.lr_chosen", "label": f"{arm}: learning-rate multiplier chosen",
                   "quantity": "learning-rate multiplier", "unit": "x", "value": num(d.get("lr_mult")),
                   "source_filter": "lr_mult", "note": note}
            for p in d.get("pilots", []):
                yield {**src, "id": f"v5.train.{arm}.pilot.x{p['lr_mult']:g}.val",
                       "label": f"{arm}: pilot at lr x{p['lr_mult']:g}, selection value", "unit": "loss",
                       "quantity": str(d.get("criterion")), "value": num(p["val"]),
                       "source_filter": f"pilots[lr_mult == {p['lr_mult']:g}].val"}
        elif "lr_pilot" in rel:
            yield {**src, "id": f"v5.train.{arm}.pilot.{parts[3]}.val_open_loop_T96",
                   "label": f"{arm}: pilot {parts[3]} model.json val_open_loop_T96", "unit": "loss",
                   "quantity": "validation open-loop state loss at T=96 (the pilot's model.json)",
                   "value": num(d.get("val_open_loop_T96")), "source_filter": "val_open_loop_T96"}
        elif rel.endswith("model.json"):
            s = parts[2].replace("_", "") + (f".{parts[3]}" if len(parts) == 5 else "")   # seed0 or seed0.lr_x1
            run = parts[2] + (f", the retrain at lr {parts[3][3:]}" if len(parts) == 5 else "")
            for k, q, unit in (("val_open_loop_T96", "validation open-loop state loss at T=96", "loss"),
                               ("train_s", "training seconds in the session that finished the seed", "s"),
                               ("steps", "training steps", "steps"), ("params", "parameters", "params"),
                               ("r0_params", "R0's parameters, as the study recorded them", "params"),
                               ("lr_mult", "learning-rate multiplier", "x"), ("lr", "learning rate", "lr")):
                if k in d:
                    yield {**src, "id": f"v5.train.{arm}.{s}.{k}", "label": f"{arm} {run}: {q}", "quantity": q,
                           "unit": unit, "value": num(d[k]), "source_filter": k,
                           "note": "covers only the last session's segment when training was resumed (logs: "
                                   "v5.train.<arm>.<seed>.active_h)" if k == "train_s" else
                           (f"{num(d['params']) - num(d['r0_params']):+,.0f} parameters "
                            f"({100 * (num(d['params']) / num(d['r0_params']) - 1):+.4f}%) against R0"
                            if k == "params" and np.isfinite(num(d.get("r0_params"))) else "")}
        elif rel.endswith("failed.json"):
            s = parts[2].replace("_", "") + (f".{parts[3]}" if len(parts) == 5 else "")
            yield {**src, "id": f"v5.train.{arm}.{s}.failed", "label": f"{arm} {parts[2]}: training failed",
                   "quantity": "failure", "unit": TEXT, "value": str(d.get("status")), "verdict": str(d.get("status")),
                   "source_filter": "status, reason", "note": f"{d.get('reason')} (lr x{d.get('lr_mult')}, "
                                                            f"{d.get('time')} UTC)"}
            yield {**src, "id": f"v5.train.{arm}.{s}.failed_step", "label": f"{arm} {parts[2]}: step of failure",
                   "quantity": "training step at which it failed", "unit": "steps", "value": num(d.get("step")),
                   "source_filter": "step"}
    choices = sorted(r for r in recs if r.endswith("lr_choice.json"))
    if choices:
        yield {"id": "v5.train.lr_pilot_x10", "label": "E3 learning rates: the x10 pilot", "unit": TEXT,
               "quantity": "x10 learning-rate pilot (one step beyond the pre-registered grid)", "value": LR_X10["value"],
               "verdict": LR_X10["value"], "study": "v5", "experiment": "E3 training", "status": status,
               "origin": "decision", "source_file": LR_X10["source"], "source_time_utc": f"{LR_X10['decided']}",
               "source_filter": "; ".join(f"{fol}/{r}" for r in choices),
               "computation": "the decision, with what the lr_choice.json files show (v5.train.<arm>.lr_chosen)",
               "note": f"Not run, by the user's decision of {LR_X10['decided']}; the paper reports it as a limitation. "
                       f"{len(tops)} of {len(choices)} arms chose the top of the pre-registered grid "
                       f"{{x0.3, x1, x3}} ({', '.join(tops) or 'none'}), so their best rate may lie above it"
                       + "".join(f"; {a}'s chosen rate diverged in full training on {len(failed_by[a])} seed(s), and "
                                 f"its flown models train at the fallback {', '.join(sorted(set(fallback_by[a])))}"
                                 for a in sorted(failed_by) if fallback_by.get(a))}
    yield from log_rows(mfile, scan)


STEP = re.compile(r"^(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d)\s+\[(\w+) seed (\d+)(?: lr x([\d.]+))?\] step\s+(\d+)/(\d+)"
                  r".*?val=([\d.]+) \((\d+) ms/step")


def log_rows(mfile: Callable[[str, str], Path], scan: pd.DataFrame) -> Iterable[dict]:
    """From 00_study/logs/E3_<arm>.log: each seed's training time (sum of the gaps between consecutive step lines,
    breaks of more than 30 min and resumes left out, plus the first step line's steps at its ms/step), its last
    logged val=, and each learning-rate pilot's last val=. A ledger computation (provisional): no study table
    reports these."""
    rels = scan.rel[scan.rel.str.match(r"00_study/logs/E3_\w+\.log$")].tolist() if len(scan) else []
    for rel in rels:
        arm = rel.rsplit("/", 1)[1][3:-4]
        if arm in ("train", "fly"):
            continue
        p = mfile("v5", rel)
        try:
            lines = p.read_text(encoding="utf-8", errors="replace").splitlines()
        except OSError:
            continue
        seeds: Dict[Tuple[int, str], list] = {}
        for ln in lines:
            m = STEP.match(ln)
            if m and m[2] == arm:
                seeds.setdefault((int(m[3]), m[4] or ""), []).append(
                    (pd.Timestamp(m[1]).timestamp(), int(m[5]), int(m[6]), float(m[7]), int(m[8])))
        src = {"source_file": f"{INV.FOLDERS['v5']}/{rel}", "source_time_utc": utc(_scan_time(scan, rel)),
               "status": "provisional", "origin": "ledger", "study": "v5", "experiment": "E3 training",
               "computation": "parsed from the log's step lines (paper/ledger_numbers.log_rows)"}
        for (s, lr), rows in sorted(seeds.items()):
            last = rows[-1]
            done = last[1] == last[2]
            if lr:
                yield {**src, "id": f"v5.train.{arm}.pilot.x{float(lr):g}.last_val",
                       "label": f"{arm}: pilot lr x{float(lr):g}, val= on its last step line (step {last[1]})",
                       "quantity": "val= printed on the pilot's last step line", "unit": "loss", "value": last[3],
                       "source_filter": f"[{arm} seed {s} lr x{lr}] step lines"}
                continue
            act = rows[0][1] * rows[0][4] / 1000.0
            for a, b in zip(rows, rows[1:]):
                g = b[0] - a[0]
                if g <= 1800 and b[1] > a[1]:
                    act += g
            brk = sum(1 for a, b in zip(rows, rows[1:]) if b[0] - a[0] > 1800 or b[1] <= a[1])
            yield {**src, "id": f"v5.train.{arm}.seed{s}.active_h", "label": f"{arm} seed {s}: training time",
                   "quantity": "training time from the step lines (breaks over 30 min and resumes left out)",
                   "unit": "h", "value": act / 3600.0, "source_filter": f"[{arm} seed {s}] step lines",
                   "note": f"{len(rows)} step lines to step {last[1]}/{last[2]}; {brk} break(s); span "
                           f"{(last[0] - rows[0][0]) / 3600:.2f} h" + ("" if done else "; still training"),
                   "pending": not done}
            yield {**src, "id": f"v5.train.{arm}.seed{s}.last_val", "label": f"{arm} seed {s}: last logged val=",
                   "quantity": f"val= on the last step line (step {last[1]})", "unit": "loss", "value": last[3],
                   "source_filter": f"[{arm} seed {s}] step lines", "pending": not done,
                   "note": "the training loop's printed validation value; the seed's model.json records "
                           "val_open_loop_T96, a separate measure"}


def rl_rows(mfile: Callable[[str, str], Path], scan: pd.DataFrame) -> Iterable[dict]:
    fol = INV.FOLDERS["rl_v5"]
    for name in ("RQ3_criteria", "RQ3_gates", "RQ3_cost", "RQ3_paired_A256", "RQ3_AS1", "RQ3_DS1", "RQ3_ORB1_block1",
                 "RQ3_gap", "RQ3_tuning"):
        rel = f"05_analysis/tables/{name}.csv"
        df = _read_table(mfile("rl_v5", rel))
        src = {"source_file": f"{fol}/{rel}", "source_time_utc": utc(_scan_time(scan, rel)), "study": "rl_v5",
               "experiment": "RQ3 (notebook 2)"}
        if name == "RQ3_criteria":
            for r in df.to_dict("records"):
                st = str(r["status"])
                yield {**src, "id": f"rl5.{r['id']}", "label": str(r["question"]), "quantity": "success@5km difference",
                       "unit": "pp" if np.isfinite(num(r.get("diff_pp"))) else TEXT,
                       "value": num(r.get("diff_pp")) if np.isfinite(num(r.get("diff_pp"))) else st,
                       "ci_lo": num(r.get("ci_lo")), "ci_hi": num(r.get("ci_hi")), "p": num(r.get("p")),
                       "p_holm": num(r.get("p_holm")), "verdict": st, "signed": True,
                       "source_filter": f"id == '{r['id']}'", "pending": st == "not run",
                       "note": f"gate RP passed: {r.get('gate_RP')}"}
        elif name == "RQ3_gates":
            for r in df.to_dict("records"):
                g = slug(str(r["gate"]).split(" ")[0])
                k = f"rl5.gate.{g}.{r['arm']}"
                yield {**src, "id": k, "label": f"gate {r['gate']} for {r['arm']}", "quantity": "gate passed",
                       "unit": TEXT, "value": "pass" if str(r["passed"]) == "True" else "fail",
                       "verdict": "pass" if str(r["passed"]) == "True" else "fail",
                       "source_filter": f"gate == '{r['gate']}' & arm == '{r['arm']}'", "note": str(r["reason"])[:400]}
                for c in ("success_5km_fixed", "fnpeg_success_5km_fixed", "bar"):
                    if np.isfinite(num(r.get(c))):
                        yield {**src, "id": f"{k}.{c}", "label": f"gate {r['gate']} for {r['arm']}: {c}",
                               "quantity": c, "unit": "prob", "value": num(r[c]),
                               "source_filter": f"gate == '{r['gate']}' & arm == '{r['arm']}'"}
        else:
            yield from ({**src, **x} for x in generic_rows(df, "rl5", name))


def cost_rows(mfile: Callable[[str, str], Path], scans: Dict[str, pd.DataFrame]) -> Iterable[dict]:
    """The two cost probes (one JSON per run): every numeric leaf, keyed by its path."""
    for key, tag in (("v5_gpu_cost", "gpu"), ("v5_rl_cost", "rl")):
        sc = scans.get(key, pd.DataFrame(columns=["rel", "size", "mtime"]))
        for rel in sorted(sc.rel[sc.rel.str.endswith(".json")]) if len(sc) else []:
            d = IO.read_json(mfile(key, rel)) or {}
            hw = re.sub(r"^(gpu|rl)_cost_|_\d{8}_\d{4}\.json$", "", rel.rsplit("/", 1)[-1])

            def walk(x, path):
                if isinstance(x, dict):
                    for k, v in x.items():
                        yield from walk(v, path + [str(k)])
                elif isinstance(x, (int, float)) and not isinstance(x, bool):
                    yield path, x
            for path, v in walk(d, []):
                unit, _ = unit_of(path[-1])
                yield {"id": f"cost.{tag}.{hw}.{'.'.join(slug(p) for p in path)}", "label": f"{tag} cost probe "
                       f"({hw}): {' / '.join(path)}", "quantity": path[-1], "unit": unit, "value": float(v),
                       "study": key, "experiment": "cost probe", "status": "official", "origin": "record",
                       "source_file": f"{INV.FOLDERS[key]}/{rel}", "source_filter": ".".join(path),
                       "source_time_utc": utc(_scan_time(sc, rel)), "code_commit": str(d.get("git", ""))[:10],
                       "tex": path[0] in ("measured", "projection")}


def entry_rows(entries: pd.DataFrame) -> Iterable[dict]:
    """v1, v2 and the legacy RL folder (no analysis tables): the ledger's verified entries, where they hold a
    number or a recorded verdict."""
    for r in entries.to_dict("records"):
        if r["study"] not in ("v1", "v2", "legacy RL") or str(r.get("status")) == "no records":
            continue
        v = num(r.get("value"))
        yield {"id": f"{'legacy' if r['study'] == 'legacy RL' else r['study']}.{r['id']}", "label": str(r["question"]),
               "quantity": str(r["headline"])[:300], "unit": "pp" if np.isfinite(v) else TEXT,
               "value": v if np.isfinite(v) else str(r["status"]), "ci_lo": num(r.get("ci_lo")),
               "ci_hi": num(r.get("ci_hi")), "verdict": str(r["verdict"]), "study": r["study"],
               "experiment": str(r["experiment"]), "status": "official", "origin": "record",
               "source_file": str(r["source"])[:300], "source_filter": f"ledger entry {r['id']}",
               "computation": "the ledger's entry (paper/ledger_entries.py), checked against Drive: "
                              + str(r.get("drive_check", ""))[:200]}


def v1_rows() -> Iterable[dict]:
    """v1 has no Drive folder: its numbers are the closed-loop summary the executed notebook printed (in git), as the
    ledger parsed it (paper/ledger/entries_v1_printed.csv, re-parsed on every run)."""
    from paper import ledger_entries as ENT
    d = _read_table(LEDGER_DIR / "entries_v1_printed.csv")
    src = "git " + ":".join(ENT.V1_NOTEBOOK) + " (printed closed-loop table; v1 predates the Drive layout)"
    units = {"n": "count", "reversals": "mean", "rcs_fuel_kg": "kg"}
    for r in d.to_dict("records"):
        for c in [c for c in d.columns if c not in ("tag", "controller", "snapshot_utc")]:
            v = num(r.get(c))
            if not np.isfinite(v):
                continue
            yield {"id": f"v1.printed.{slug(r['tag'])}.{slug(r['controller'])}.{slug(c)}",
                   "label": f"v1 {r['controller']} on {r['tag']}: {c}", "quantity": c,
                   "unit": units.get(c, unit_of(c)[0]), "value": v, "n": num(r.get("n")),
                   "source_file": src, "source_filter": f"tag == '{r['tag']}' & controller == '{r['controller']}'",
                   "computation": "as printed by the notebook (16 held-out cases per condition, 1 seed; success "
                                  "within 25 km)", "tex": True}


def v2_rows(mfile: Callable[[str, str], Path], scan: Optional[pd.DataFrame]) -> Iterable[dict]:
    """v2 (closed; no 05_analysis): the summary tables its notebook wrote to full/ on Drive. Per-flight and
    per-sample files (closed_loop.csv, footprint_*.csv) are not numbers to quote; decision_criteria.csv is in the
    ledger's v2 entries (v2.v2-1 ... v2.v2-6)."""
    if scan is None or not len(scan):
        return
    for rel, key in (("full/closed_loop_summary.csv", None), ("full/lambda_sweep.csv", "lambda")):
        if not (scan.rel == rel).any():
            continue
        df = _read_table(mfile("v2", rel))
        if key and key in df:
            df[key] = df[key].map(lambda x: f"lambda{x:g}")
        name = rel.rsplit("/", 1)[1][:-4]
        for r in generic_rows(df, "v2", name):
            yield {**r, "source_file": f"{INV.FOLDERS['v2']}/{rel}", "source_time_utc": utc(_scan_time(scan, rel)),
                   "computation": "as written by the v2 notebook" + (" (success within 25 km)"
                                                                      if "summary" in name else "")}


def extras_rows(meta: dict) -> Iterable[dict]:
    x = _read_table(PROV / "extras.csv")
    commit = str(meta.get("pinned_commit", ""))[:10]
    for r in x.to_dict("records"):
        if str(r.get("status")) == "error":
            continue
        base = {"study": "v5", "status": "provisional" if str(r.get("status")) != "not run" else "pending",
                "origin": "ledger (study functions)", "code_commit": commit,
                "source_file": "paper/ledger/provisional/v5/extras.csv (flights on Drive, read "
                               f"{meta.get('snapshot_utc', '')})", "computation": str(r.get("computation", "")),
                "experiment": "E2 (ad hoc)", "source_filter": f"id == '{r['id']}'"}
        if np.isfinite(num(r.get("diff"))):
            sc = num(r.get("scale"))
            unit = "pp" if sc == 100 else "log"
            yield {**base, "id": r["id"], "label": f"{r['a']} − {r['b']} on {r['suite']}"
                   + (" block 1" if r["suite"] == "ORB1" else "") + f", {r['metric']}",
                   "quantity": f"paired difference ({r['metric']})", "unit": unit, "signed": True,
                   "value": num(r["diff"]), "ci_lo": num(r["ci_lo"]), "ci_hi": num(r["ci_hi"]), "ci_level": 95,
                   "ci_method": "two-stage bootstrap (seeds, then cases within a seed), 10,000 resamples",
                   "p": num(r.get("p_boot")), "n": num(r.get("n")),
                   "note": f"{fmt(r.get('n_pairs'), 'count')} paired flights; seed-level t "
                           f"[{fmt(r.get('t_lo'), unit, True)}, {fmt(r.get('t_hi'), unit, True)}]"}
            for side in ("a", "b"):
                yield {**base, "id": f"{r['id']}.{side}", "label": f"{r[side]} on {r['suite']}, {r['metric']} "
                       "(paired conditions)", "quantity": str(r["metric"]), "unit": "%" if sc == 100 else "log",
                       "value": num(r[f"{side}_value"])}
        elif np.isfinite(num(r.get("value"))):
            m = str(r["metric"])
            unit = "%" if m.endswith("_pct") else "km" if m.endswith("_km") else "g" if "peak_g" in m and \
                not m.startswith("n_") else "count" if m.startswith("n") else ""
            if "share" in m or m.startswith("frac"):
                unit = "%"
            v = num(r["value"]) * (100 if unit == "%" and ("share" in m or m.startswith("frac")) else 1)
            yield {**base, "id": r["id"], "label": f"{r['a']} on ORB-1 block 1, target 0: {m}", "quantity": m,
                   "unit": unit, "value": v, "n": num(r.get("n"))}


def derived_rows(rows: List[dict]) -> Iterable[dict]:
    """Arithmetic on registered numbers (provisional ledger computations)."""
    by = {r["id"]: r for r in rows}
    a = by.get("v5.T02.A256.v2single.all.success_5km")
    b = by.get("v5.T02.A256.mppi_filtered.all.success_5km")
    if a and b and num(a.get("n")) == num(b.get("n")) and np.isfinite(num(a.get("n"))):
        # T02 stores rates rounded to five decimals of a fraction; the flights behind each are a whole number of
        # successes out of n, so the difference is taken from those counts (exact), not from the rounded rates
        n = num(a["n"])
        ka, kb = round(num(a["value"]) * n / 100), round(num(b["value"]) * n / 100)
        exact = abs(100 * ka / n - num(a["value"])) < 1e-3 and abs(100 * kb / n - num(b["value"])) < 1e-3
        v = 100 * (ka - kb) / n if exact else num(a["value"]) - num(b["value"])
        st = a["status"] if a["status"] == b["status"] and a["status"] in ("official", "final") else "provisional"
        yield {"id": "x.A256.feasible.v2single-mppi_filtered.success_5km", "study": "v5", "experiment": "E2 (ad hoc)",
               "label": "v2single − mppi_filtered on A256's feasible conditions, success@5km",
               "quantity": "difference of the two arms' success@5km on the feasible conditions (T02)", "unit": "pp",
               "signed": True, "value": v, "n": n, "status": st, "origin": "ledger (arithmetic)",
               "code_commit": a.get("code_commit", ""), "source_file": a["source_file"],
               "source_filter": f"{a['source_filter']} minus {b['source_filter']}",
               "computation": (f"T02 v2single − T02 mppi_filtered from the success counts the rates imply ({ka} and "
                               f"{kb} of {n:.0f} flights)" if exact else "T02 v2single − T02 mppi_filtered (rounded "
                               "rates)") + "; same conditions and seeds; no interval computed"}


def build(scans: Dict[str, pd.DataFrame], snap: IO.Snapshot, mfile: Callable[[str, str], Path],
          entries: Optional[pd.DataFrame] = None, log=print) -> Tuple[pd.DataFrame, dict]:
    reg = Reg(snap.utc)
    meta = prov_meta()
    cur = currency(scans, mfile, meta)
    done5 = v5_done(mfile)
    info = {"currency": cur, "v5_done": done5,
            "provisional": {k: meta.get(k) for k in ("snapshot_utc", "pinned_commit", "pinned_from")}}

    def put(rows: Iterable[dict], **base):
        for r in rows:
            r = {**base, **{k: v for k, v in r.items() if v not in (None, "")}}
            inc = r.pop("incomplete", "")
            for k in ("t15_criterion", "ol_key"):
                r.pop(k, None)
            if r.pop("pending", False) or (r.get("unit") != TEXT and not np.isfinite(num(r.get("value")))
                                           and base.get("status") not in ("official", "final")):
                r["status"] = "pending"
            elif inc and r.get("status") == "final":
                r["status"] = "provisional"
                r["note"] = "; ".join(x for x in (r.get("note", ""), f"flights incomplete ({inc}): provisional, not "
                                                                    "final") if x)
            reg.add(r)

    # ---- v3, v4: Drive tables (official when current) and the ledger's verified criteria
    for s in ("v3", "v4"):
        sc = scans.get(s, pd.DataFrame(columns=["rel", "size", "mtime"]))
        c = cur[s]
        st = "official" if c["current"] else "provisional"
        for rel in sorted(sc.rel[sc.rel.str.match(r"05_analysis/tables/T\w+\.csv$")]) if len(sc) else []:
            name = rel.rsplit("/", 1)[1][:-4]
            short = name.split("_")[0]
            df = _read_table(mfile(s, rel))
            base = {"study": s, "status": st, "origin": "table", "source_file": f"{INV.FOLDERS[s]}/{rel}",
                    "source_time_utc": utc(_scan_time(sc, rel)), "code_commit": c["commit"],
                    "computation": f"as written by the study's analysis ({c['commit_note']})"}
            if short == "T05":
                rows = with_entries(crit_rows(df, s), s, entries)
            elif name.startswith(("T03_paired", "T04_rq1")):
                rows = paired_rows(df, s, short)
            elif name.startswith("T01_metrics"):
                rows = v34_arm_rows(df, s, short)
            elif name.startswith(("T09_open_loop", "T10_open_loop")):
                rows = open_loop_rows(df, s, short)
            elif name.startswith(("T11_per_case", "T12_success_vs", "T01b")):
                rows = iter(())
            else:
                rows = generic_rows(df, s, short)
            put(rows, **base)

    # ---- v5: today's provisional tables unless Drive's are current; final once the study is finished
    c5 = cur["v5"]
    final5 = bool(c5["current"] and done5["complete"])
    st5 = "final" if final5 else "official" if c5["current"] else "provisional"
    info["v5_status"] = st5
    sc5 = scans.get("v5", pd.DataFrame(columns=["rel", "size", "mtime"]))
    drive5 = {rel.rsplit("/", 1)[1][:-4]: rel for rel in sc5.rel[sc5.rel.str.match(r"05_analysis/tables/T\w+\.csv$")]} \
        if len(sc5) else {}
    prov5 = {p.stem: p for p in PROV.glob("T*.csv")}
    use_prov = not c5["current"] and bool(prov5)
    drive_vals: Dict[str, dict] = {}
    prov_vals: Dict[str, dict] = {}
    if use_prov:
        for name, rel in drive5.items():                      # the Drive version, for the comparison note
            for r in v5_table_rows(name, _read_table(mfile("v5", rel))):
                drive_vals[slug(r["id"])] = r
    elif prov5 and _ts_utc(meta.get("snapshot_utc")) == _ts_utc(snap.utc):
        # Drive's tables are current and this refresh also ran the same code on the same flights (the provisional
        # layer): the two are compared row by row (a reproduction check of the study's own tables)
        for name, p in prov5.items():
            for r in v5_table_rows(name, _read_table(p)):
                prov_vals[slug(r["id"])] = r
    repro = {"compared_with": f"analyze_v5 at {str(meta.get('pinned_commit', ''))[:10]} on "
                              f"{(meta.get('worker') or {}).get('n_flights')} flights (this refresh)"
             if prov_vals else "", "same": 0, "differ": [], "missing": 0}
    ol_chk, n_fp = _open_loop_check(mfile, scans) if not use_prov else ({}, 0)
    olc = {"files": n_fp, "same": 0, "differ": [], "missing": 0}
    cpd = _compute_check(mfile)
    cpc = {"rows": len(cpd), "same": 0, "differ": []}
    bad5: Dict[str, str] = {}
    names = sorted(prov5) if use_prov else sorted(drive5)
    for name in names:
        df = _read_table(prov5[name]) if use_prov else _read_table(mfile("v5", drive5[name]))
        if use_prov:
            base = {"study": "v5", "status": "provisional", "origin": "study code",
                    "source_file": f"paper/ledger/provisional/v5/{name}.csv", "code_commit": str(meta.get(
                        "pinned_commit", ""))[:10], "source_time_utc": str(meta.get("snapshot_utc", "")).replace(
                        "T", " ").rstrip("Z"),
                    "computation": f"analyze_v5.analyze(exclude_e4=True) at {str(meta.get('pinned_commit', ''))[:10]} "
                                   f"(the commit of the notebook now writing the folder, {meta.get('pinned_from', '')}) "
                                   "on every flight result on Drive at the snapshot; local scratch copy; figures "
                                   "skipped"}
        else:
            base = {"study": "v5", "status": st5, "origin": "table",
                    "source_file": f"{INV.FOLDERS['v5']}/{drive5[name]}", "code_commit": c5["commit"],
                    "source_time_utc": utc(_scan_time(sc5, drive5[name])),
                    "computation": f"as written by the study's analysis ({c5['commit_note']})"}
        rows = []
        for r in v5_table_rows(name, df):
            extra = []
            if use_prov:
                dv = drive_vals.get(slug(r["id"]))
                if dv is None:
                    extra.append(f"not in Drive's {c5['tables_utc'][:10]} tables")
                elif _same(dv.get("value"), r.get("value")) and _same(dv.get("ci_lo"), r.get("ci_lo")) and \
                        _same(dv.get("ci_hi"), r.get("ci_hi")):
                    extra.append(f"same as Drive's {c5['tables_utc'][:10]} table")
                else:
                    extra.append(f"Drive's {c5['tables_utc'][:10]} table: {_disp(dv)}")
            elif prov_vals:
                pv = prov_vals.get(slug(r["id"]))
                if pv is None:
                    repro["missing"] += 1
                elif _same(pv.get("value"), r.get("value")) and _same(pv.get("ci_lo"), r.get("ci_lo")) and \
                        _same(pv.get("ci_hi"), r.get("ci_hi")):
                    repro["same"] += 1
                else:
                    repro["differ"].append(slug(r["id"]))
                    extra.append(f"the ledger's run of the same code on the same flights gives {_disp(pv)}")
            k = r.get("ol_key")
            if k and ol_chk:                                  # a T06b cell against the footprint files
                v = ol_chk.get(k)
                if v is None:
                    olc["missing"] += 1
                    extra.append("no footprint file gives this cell")
                elif abs(v - num(r.get("value"))) <= 1e-9 * max(1.0, abs(v)):
                    olc["same"] += 1
                else:
                    olc["differ"].append(slug(r["id"]))
                    extra.append(f"the footprint files give {v:g}")
            if name.startswith("T09") and cpd:                # T09 against 01_checks/compute_per_decision.csv
                p = str(r["id"]).split(".")
                v = cpd.get(tuple(p[2:5])) if len(p) == 5 else None
                if v is not None and _same(v, r.get("value")):
                    cpc["same"] += 1
                    extra.append("same as 01_checks/compute_per_decision.csv")
                elif v is not None:
                    cpc["differ"].append(slug(r["id"]))
                    extra.append(f"01_checks/compute_per_decision.csv: {v:g}")
            if r["id"] == "v5.T15.answer" and not use_prov:   # the report's own line, against the table's
                rep = _report_answer(mfile)
                info["v5_report_answer"] = rep
                if rep:
                    extra.append("06_report/SpaceJEPA_v5_report.pdf prints the same 'Answer so far'"
                                 if " ".join(str(r["value"]).split()) == rep else f"the report prints: {rep}")
            if name.startswith("T05") and r.get("incomplete") and str(r["id"]).count(".") == 1:
                bad5[str(r["id"]).split(".", 1)[1]] = r["incomplete"]
            if name.startswith("T15") and bad5:               # a T15 row resting on a criterion whose flights are
                named = [c for c in bad5 if c == r.get("t15_criterion")  # incomplete is not final either
                         or re.search(rf"(?<![\w-]){re.escape(c)}:", str(r.get("note", "")))]
                if named:
                    r["incomplete"] = "; ".join(f"{c}: {bad5[c]}" for c in named)
            if extra:
                r["note"] = "; ".join(x for x in [r.get("note", "")] + extra if x)
            rows.append(r)
        put(rows, **base)
    info["v5_repro"] = {**repro, "n_differ": len(repro["differ"]), "differ": repro["differ"][:50]}
    info["v5_open_loop_check"] = {**olc, "n_differ": len(olc["differ"]), "differ": olc["differ"][:50]}
    info["v5_compute_check"] = {**cpc, "n_differ": len(cpc["differ"]), "differ": cpc["differ"][:50]}

    # ---- v5 records and logs, the RL study, the cost probes, v1/v2/legacy, ledger computations
    put(training_rows(mfile, sc5, status="final" if final5 else "official"))
    if "rl_v5" in cur:
        crl = cur["rl_v5"]
        put(rl_rows(mfile, scans["rl_v5"]), status="official" if crl["current"] else "provisional", origin="table",
            code_commit=crl["commit"], computation=f"as written by the RL notebook's analysis ({crl['commit_note']})")
    put(cost_rows(mfile, scans))
    if entries is not None and len(entries):
        put(entry_rows(entries))
    put(v1_rows(), study="v1", experiment="v1 closed loop", status="official", origin="record")
    put(v2_rows(mfile, scans.get("v2")), study="v2", experiment="v2 closed loop and lambda sweep", status="official",
        origin="table", code_commit="")
    put(extras_rows(meta))
    # ---- v6 (paper/ledger_v6.py): the provisional layer, the gates and r0_staged's records, the flight counts
    m6 = V6.meta()
    sc6 = scans.get("v6")
    cur6 = V6.currency(sc6, m6)
    info["v6"] = {"meta": {k: m6.get(k) for k in ("analysis_commit", "run_started_utc", "run_finished_utc",
                                                 "v6_results", "compared_with")}, "currency": cur6}
    if sc6 is not None and len(sc6):
        put(V6.number_rows(m6, cur6, V6.inventory(sc6, mfile), V6.gates(mfile, sc6), V6.stops(sc6, mfile), mfile,
                           sc6))
    put(derived_rows(reg.rows))
    sc_o = scans.get("orb1_diag", pd.DataFrame(columns=["rel"]))
    if not len(sc_o):
        put([{"id": "orb1diag.folder", "label": "ORB-1 target-0 diagnostic (claude/strange-borg-dd1b94)",
              "quantity": "results folder", "unit": TEXT, "value": "not on Drive", "study": "orb1_diag",
              "experiment": "ORB-1 diagnostic", "status": "pending", "origin": "inventory",
              "source_file": INV.FOLDERS["orb1_diag"], "note": "the folder does not exist yet; the diagnostic "
                                                               "has not run"}])
    else:
        put(({**x, "study": "orb1_diag", "status": "official", "origin": "table",
              "source_file": f"{INV.FOLDERS['orb1_diag']}/{rel}"}
             for rel in sorted(sc_o.rel[sc_o.rel.str.endswith(".csv")])
             for x in generic_rows(_read_table(mfile("orb1_diag", rel)), "orb1diag", slug(rel.rsplit('/', 1)[-1][:-4]))))
    df = reg.frame()
    info["clashes"] = reg.clashes
    info["counts"] = df.groupby(["study", "status"]).size().rename("n").reset_index().to_dict("records")
    log(f"  [numbers] {len(df)} numbers: " + ", ".join(f"{k} {v}" for k, v in df.status.value_counts().items())
        + (f"; {len(reg.clashes)} ID clashes" if reg.clashes else ""))
    return df, info


def _ts_utc(s) -> str:
    try:
        return pd.Timestamp(str(s).replace("Z", "")).strftime("%Y-%m-%d %H:%M:%S")
    except (ValueError, TypeError):
        return ""


def _open_loop_check(mfile: Callable[[str, str], Path], scans: Dict[str, pd.DataFrame]) -> Tuple[dict, int]:
    """v5's T06b rebuilt from the footprint files as analyze_v5 builds it (analyze_v4.open_loop_table on v5's
    03_open_loop, then on v4's, concatenated, rounded to 4 decimals; the gate's copy of that function):
    {(model, seed, split, ttg_s, column): value} and the number of files read."""
    from paper import ledger_gate as GATE
    parts, n = [], 0
    for s in ("v5", "v4"):
        sc = scans.get(s, pd.DataFrame(columns=["rel"]))
        fs = [mfile(s, rel) for rel in sorted(sc.rel[sc.rel.str.match(r"03_open_loop/footprint_.+_seed\d+\.csv$")])] \
            if len(sc) else []
        fs = [f for f in fs if f.exists()]
        if fs:
            parts.append(GATE.open_loop_table(fs))
            n += len(fs)
    if not parts:
        return {}, 0
    t = pd.concat(parts, ignore_index=True).round(4)
    return ({(str(r["model"]), int(r["seed"]), str(r["split"]), float(r["ttg_s"]), c): float(r[c])
             for r in t.to_dict("records") for c in ("err_median_km", "err_p90_km", "n")}, n)


def _compute_check(mfile: Callable[[str, str], Path]) -> Dict[Tuple[str, str, str], float]:
    """01_checks/compute_per_decision.csv (the timing stage's own record): {(arm, device, column): value}."""
    d = IO.read_csv(mfile("v5", "01_checks/compute_per_decision.csv"))
    if d is None or not len(d):
        return {}
    return {(slug(r["arm"]), slug(r["device"]), slug(c)): num(r[c]) for r in d.to_dict("records")
            for c in d.columns if c not in ("arm", "device") and np.isfinite(num(r[c]))}


def _report_answer(mfile: Callable[[str, str], Path]) -> str:
    """The 'Answer so far:' line of 06_report/SpaceJEPA_v5_report.pdf (its 'Is JEPA needed?' page), whitespace
    collapsed; '' when the report or the line is missing."""
    txt = IO.pdf_text(mfile("v5", "06_report/SpaceJEPA_v5_report.pdf"))
    m = re.search(r"Answer so far:\s*(.*?)\n(?:#\n|=====)", txt, re.S)
    return " ".join(m[1].split()) if m else ""


def _same(a, b) -> bool:
    x, y = num(a), num(b)
    if not np.isfinite(x) and not np.isfinite(y):
        return str(a) == str(b) or (str(a) in ("nan", "") and str(b) in ("nan", ""))
    return bool(np.isfinite(x) and np.isfinite(y) and abs(x - y) <= 1e-9 * max(1.0, abs(x)))


def _disp(r: dict) -> str:
    unit = r.get("unit", "")
    if unit == TEXT:
        return str(r.get("value"))
    s = fmt(r.get("value"), unit, bool(r.get("signed")))
    if np.isfinite(num(r.get("ci_lo"))):
        s += f" [{fmt(r.get('ci_lo'), unit, bool(r.get('signed')))}, {fmt(r.get('ci_hi'), unit, bool(r.get('signed')))}]"
    return s or "empty"


def write(df: pd.DataFrame) -> Path:
    OUT.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT, index=False)
    return OUT
