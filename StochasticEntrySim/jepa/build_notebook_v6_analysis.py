"""
Build ReEntryAI_JEPA_v6_analysis_local.ipynb: the v6 study's analysis, on the laptop (jepa/plan_v6.md sections 4,
4b, 4c, 4d and the power check of 4d, with the dated changes of section 8). Edit this builder, never the .ipynb:

    python jepa/build_notebook_v6_analysis.py          (from StochasticEntrySim/)

It reads Google Drive for desktop (G:/My Drive) read only: the v6 folder's flights, phase markers and open-loop CSVs,
v5's and v4's stored 4.5 g flights. It writes only to a local output folder (OUT_DIR). No GPU: it opens on a CPU
runtime, and if it is ever opened in Colab it releases that runtime itself (CLAUDE.md). The statistics and decision
rules are jepa/analysis_v6.py's (smoke test 14 runs the same code on planted effects); this notebook only builds the
cubes, calls them and shows the tables.

Smoke mode (jepa/smoke_v6.py): JEPA_V6_MODE=smoke, JEPA_V6_DRIVE (the fake Drive), JEPA_V6_ANALYSIS_OUT.
"""
import os
import sys

import nbformat as nbf

HERE = os.path.dirname(os.path.abspath(__file__))
SIM = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from build_notebooks_v3 import AUTO_DISCONNECT_CODE, DONE, DONE_MD  # noqa: E402

NAME = "ReEntryAI_JEPA_v6_analysis_local.ipynb"
_V3_LINE = "AUTO_DISCONNECT = IN_COLAB      # set to False to keep the runtime (e.g. to explore results by hand)"
assert _V3_LINE in AUTO_DISCONNECT_CODE, "build_notebooks_v3.AUTO_DISCONNECT_CODE changed: update this builder"
AUTO_DISCONNECT_LOCAL = AUTO_DISCONNECT_CODE.replace(
    _V3_LINE, "AUTO_DISCONNECT = AUTO_DISCONNECT   # set in the Settings cell (section 0)")
DONE_MD_LOCAL = DONE_MD.replace("Everything this notebook made is already on Drive.",
                                "Every table this notebook made is already in OUT_DIR (nothing is written to Drive)."
                                ).replace("in the setup cell", "in the Settings cell")
assert DONE_MD_LOCAL != DONE_MD, "build_notebooks_v3.DONE_MD changed: update this builder"

INTRO = """
# ReEntryJEPA v6 · Analysis (local, free)

Runs on your laptop in VS Code (or Jupyter), started in `StochasticEntrySim/`, with **Google Drive for desktop**
running. It reads `G:/My Drive` **read only** (the v6 folder's flights, phase markers and open-loop CSVs, v5's and
v4's stored 4.5 g flights) and writes tables only to a local folder (`OUT_DIR`, default `paper/v6_analysis/<mode>/`).
No GPU and no Colab units. **Run all**; rerunning is cheap (records read once are cached in `OUT_DIR/records.csv`).

What it computes (`jepa/plan_v6.md`: the decision rules were written before any v6 flight, and the dated changes of
2026-11-30 in its section 8, made after the code audit and also before any flight, apply here). The statistics and
rules are `jepa/analysis_v6.py`, the code smoke test 14 checks on planted effects:

- **Power check** (§4d gate 5): from the existing R0 and `r0_nojepa` A256 flights, the smallest change in the JEPA
  edge the 5-seed design can detect, how wide part A's and part D's intervals are likely to be, and whether part D's
  κ is defined at all (it needs the learned models' gain over `mppi_filtered` at full horizon away from 0). Reported,
  not a gate. Run it before the GPU notebook: it needs no v6 flight.
- **Part A** (§4): the share of the R0 / `r0_nojepa` gap that `r0_staged` closes, on A256 (log miss) and AS1
  (landing rate); DS1 and the other metric are reported. Next to it, how each frozen world model's stage 1 was
  trained.
- **Part B** (§4b): Δ(g) at 8, 4.5 and 3.5 g, the interaction Δ(3.5 g) − Δ(8 g), the constraint metrics, the floor
  check on the primary arms.
- **Part C1** (§4c): stagnation heating recomputed under the true air for the v6 flights (`jepa/heat_true_air.py`).
- **Part D** (§4d): Δ(L) at L = 6, 24, 48 and full, each learned model's gain over `mppi_filtered`, and the
  dilution-corrected contrast κ(L) that decides; blind planning per arm and level; planning time.
- **Mechanism:** the open-loop state error at lookahead L (phase 8) against the hybrid's closed-loop log miss at the
  same L.

A comparison whose flights are not all on Drive yet is **pending**, never decided. A phase the GPU notebook marked
invalid (00_study/phases/) is left out and says so; a horizon level invalid for one arm is reported for that arm.

**If opened in Colab, the notebook disconnects itself** when the last cell finishes or a cell fails (it needs no
runtime); `AUTO_DISCONNECT = False` in the Settings cell turns that off.
"""

SETTINGS = r"""
import os, sys
IN_COLAB = "google.colab" in sys.modules
AUTO_DISCONNECT = IN_COLAB      # only matters in Colab: release the runtime when done or when a cell fails
MODE = os.environ.get("JEPA_V6_MODE", "full")      # "smoke": the CPU smoke study (numbers meaningless)
DRIVE = os.environ.get("JEPA_V6_DRIVE") or ("/content/drive/MyDrive" if IN_COLAB else "G:/My Drive")
N_BOOT = 10_000 if MODE == "full" else 200         # the study's bootstrap size
WORKERS = 16                                       # parallel Drive reads
REFRESH = False                                    # True: re-read every record (ignore OUT_DIR/records.csv)
RUN_C1 = True                                      # part C1 (reads every v6 flight's telemetry once; resumable)
# The decision constants (part A's gap split, the floors, the 4-of-5 rule) are fixed in jepa/analysis_v6.py and
# plan_v6 section 8, written before any flight: they are not settings.
"""

SETUP_HEAD = r"""
from pathlib import Path
if IN_COLAB:
    from google.colab import drive
    drive.mount("/content/drive")

def find_repo(start=Path.cwd()):
    # The StochasticEntrySim folder: this notebook's folder or a parent holding it.
    for p in [start, *start.parents]:
        if (p / "jepa" / "study_v6.py").exists():
            return p
        if (p / "StochasticEntrySim" / "jepa" / "study_v6.py").exists():
            return p / "StochasticEntrySim"
    raise FileNotFoundError("open this notebook from the StochasticEntrySim folder")

REPO = find_repo()
os.chdir(REPO)
sys.path.insert(0, str(REPO))
OUT_DIR = Path(os.environ.get("JEPA_V6_ANALYSIS_OUT") or REPO / "paper" / "v6_analysis" / MODE)
"""

SETUP_TAIL = r"""
import json, math, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
from IPython.display import display, Markdown
from jepa import study_v5 as S5, study_v6 as S6, fly_v5 as F5, analysis_v6 as AV

assert Path(DRIVE).exists(), f"{DRIVE} not found: is Google Drive for desktop running?"
OUT_DIR.mkdir(parents=True, exist_ok=True)
CFG = S6.StudyConfigV6.smoke() if MODE == "smoke" else S6.StudyConfigV6()
R = S6.make_run(CFG, DRIVE, make=False)      # read only: nothing is created or written on Drive
K = R.cfg5.horizon()                         # "full": the planner's horizon (188 steps)
SEEDS = list(R.seeds)
CASES = sorted({int(c["case"]) for c in R.a256()})
ATMS = [a for a in S5.ATM if a in {c["atmosphere"] for c in R.a256()}]
ST = AV.Stats(SEEDS, N_BOOT)                 # A256: seeds, then entry cases with all their atmospheres; AS1/DS1:
                                             # training seeds, then cases within a seed (v5's E3_robust scheme)
pd.set_option("display.max_columns", 40); pd.set_option("display.width", 200); pd.set_option("display.max_colwidth", 90)
print(f"drive {DRIVE}; v6 folder {R.L.root} ({'found' if R.L.root.exists() else 'not there yet'}); "
      f"{len(SEEDS)} seeds x {len(ATMS)} atmospheres x {len(CASES)} cases; output {OUT_DIR}")
print(f"decision constants (jepa/analysis_v6.py, plan_v6 §8): part A gap split {AV.GAP_SPLIT}; part B floor "
      f"success@5km <= {AV.FLOOR_SUCCESS:.0%} for every primary arm {S6.GSWEEP_PRIMARY}; part D floor: both primary "
      f"arms' gain over mppi_filtered inside ±{AV.FLOOR_EQUIV_LOG} (90% CI); {AV.NEED_SEEDS} of 5 seeds")

def phase_info(ph):
    d = S6.phase_done(R.L, ph)
    return None if d is None else (d.get("info") or {})

PH = {ph: phase_info(ph) for ph, _ in S6.PHASES}
INVALID_B = (PH["4"] or {}).get("status") == "invalid"
INVALID_LEVELS = {**((PH["5"] or {}).get("criteria") or {}).get("invalid_levels", {}),
                  **((PH["7"] or {}).get("criteria") or {}).get("invalid_levels", {})}
display(pd.DataFrame([{"phase": ph, "name": n, "state": "todo" if PH[ph] is None else PH[ph].get("status"),
                       "note": "" if PH[ph] is None else PH[ph].get("note", "")} for ph, n in S6.PHASES]))

# ---- the flights: every record v6 pairs, by arm, load limit and horizon level ----
L_FILTERED, L_FNPEG = 0, -1                  # mppi_filtered is the hybrid at L = 0; FNPEG has no model
FIELDS = ("outcome", "miss_km", "success_5km", "success_25km", "peak_g", "peak_qdot_MWm2", "heat_load_MJm2",
          "plan_ms_mean", "v6_nocross_rows", "v6_nocross_samples", "v6_nocross_share", "v6_decisions",
          "v6_blind_decisions", "v6_fully_blind_decisions", "v6_decision_share_max", "seed", "train_seed", "case",
          "atmosphere", "suite", "controller", "load", "g_limit")
NUMERIC = ("miss_km", "peak_g", "plan_ms_mean", "v6_nocross_rows", "v6_nocross_samples", "v6_nocross_share",
           "v6_decisions", "v6_blind_decisions", "v6_fully_blind_decisions", "v6_decision_share_max")

def _lvl(arm):
    return L_FILTERED if arm == "mppi_filtered" else (L_FNPEG if arm == "fnpeg" else K)

def items():
    out = []
    def add(arm, g, L, jobs, stored):
        for j in jobs:
            p = S6.stored_paths(R, arm, j)[0] if stored else R.L.result_path(F5.flight_id_v5(j))
            out.append(({"arm": arm, "g": float(g), "L": int(L), "suite": j["suite"]}, str(p)))
    for arm in S6.LEARNED_INPUT + ("mppi_filtered", "fnpeg"):
        add(arm, 4.5, _lvl(arm), S6.stored_jobs_a256(R, arm), True)
    for arm in S6.LEARNED_INPUT:
        add(arm, 4.5, K, S5.jobs_robust(R.cfg5, R.L5, R.L3, R.L4, arm), True)
    add(S6.STAGED, 4.5, K, S6.staged_jobs(R), False)
    for g in CFG.g_limits:
        for arm in S6.GSWEEP_PRIMARY + S6.GSWEEP_SECONDARY:
            add(arm, g, _lvl(arm), S6.gsweep_jobs(R, [arm], g), False)
    for Ls in CFG.horizon_levels:
        for arm in S6.HORIZON_PRIMARY + S6.HORIZON_SECONDARY:
            add(arm, 4.5, Ls, S6.horizon_jobs(R, [arm], Ls), False)
    return out

def _read(path):
    try:
        r = json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return None
    return {"path": path, **{k: r.get(k) for k in FIELDS}}

def load_records():
    its = items()
    cache = OUT_DIR / "records.csv"
    have = pd.read_csv(cache, low_memory=False) if cache.exists() and not REFRESH else pd.DataFrame(columns=["path"])
    if any(c not in have.columns for c in FIELDS):     # a cache written before a field was added: read all again
        have = pd.DataFrame(columns=["path"])
    known = set(have.path.astype(str))
    todo = [p for _, p in its if p not in known and os.path.exists(p)]
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=WORKERS) as ex:
        new = [r for r in ex.map(_read, todo) if r is not None]
    if new:
        have = pd.concat([have, pd.DataFrame(new)], ignore_index=True)
        have.to_csv(cache, index=False)
    print(f"{len(its)} flights paired by v6; {len(new)} records read from Drive now ({time.time() - t0:.0f}s), "
          f"{len(have)} cached")
    for c in ("path",) + FIELDS:
        if c not in have.columns:
            have[c] = np.nan
    have["path"] = have.path.astype(str)
    tags = pd.DataFrame([{**t, "path": p} for t, p in its])
    df = tags.merge(have.drop(columns=[c for c in ("suite",) if c in have.columns]), on="path", how="inner")
    for c in NUMERIC:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df["log_miss"] = np.log(df.miss_km.clip(lower=R.cfg5.log_miss_floor_km))
    df["success_5km"] = df.success_5km.astype(float)
    df["seed"] = pd.to_numeric(df.seed, errors="coerce")
    df["case"] = pd.to_numeric(df.case, errors="coerce").astype(int)
    return df, tags

# ---- cubes [seeds | 1, atmospheres, cases]; the statistics are jepa/analysis_v6.py's ----
def cube(arm, g=4.5, L=None, col="log_miss", suite="A256"):
    L = _lvl(arm) if L is None else L
    d = DF[(DF.arm == arm) & (DF.g == float(g)) & (DF.L == int(L)) & (DF.suite == suite)]
    if suite == "A256":
        atms, cases = ATMS, CASES
    else:
        cs = S5.conditions(R.cfg5, suite)
        atms = sorted({c["atmosphere"] for c in cs})
        cases = sorted({int(c["case"]) for c in cs})
    det = suite != "A256" or arm == "fnpeg"
    X = np.full((1 if det else len(SEEDS), len(atms), len(cases)), np.nan)
    ai, ci = {a: i for i, a in enumerate(atms)}, {c: i for i, c in enumerate(cases)}
    si = {s: i for i, s in enumerate(SEEDS)}
    for r in d.itertuples():
        if r.atmosphere in ai and r.case in ci and (det or r.seed in si):
            X[0 if det else si[r.seed], ai[r.atmosphere], ci[r.case]] = float(getattr(r, col))
    return X

def _train_seeds(suite):
    # AS1 / DS1: case i flown by training seed i mod 5 (the two-stage bootstrap's strata)
    if suite == "A256":
        return None
    cases = sorted({int(c["case"]) for c in S5.conditions(R.cfg5, suite)})
    return np.array([SEEDS[c % len(SEEDS)] for c in cases])

def compare_cubes(name, XA, XB, kind="log_miss", train_seeds=None):
    # A - B, paired: point, 95% / 90% CI, pairs present / expected, seeds holding the sign
    return ST.compare(name, XA, XB, kind, train_seeds)

def compare(name, a, b, kind="log_miss", **kw):
    col = "log_miss" if kind == "log_miss" else "success_5km"
    return compare_cubes(name, cube(*a, col=col, **kw), cube(*b, col=col, **kw), kind,
                         train_seeds=_train_seeds(kw.get("suite", "A256")))

sig, covers, equivalent, fmt = AV.sig, AV.covers, AV.equivalent, AV.fmt

def table(rows, cols=("comparison", "metric", "diff", "ci_lo", "ci_hi", "ci90_lo", "ci90_hi", "seeds_holding",
                      "n_pairs", "n_expected", "status")):
    t = pd.DataFrame(rows)
    return t[[c for c in cols if c in t.columns]] if len(t) else t

def save(name, t):
    t.to_csv(OUT_DIR / f"{name}.csv", index=False)
    return t

def md_table(t):
    try:
        return t.to_markdown(index=False)
    except Exception:                         # tabulate missing
        return t.to_string(index=False)
"""

LOAD = r"""
DF, TAGS = load_records()
have = DF.groupby(["arm", "suite", "g", "L"]).size().rename("records")
want = TAGS.groupby(["arm", "suite", "g", "L"]).size().rename("expected")
INV = pd.concat([have, want], axis=1).fillna(0).astype(int).reset_index()
display(INV)
save("inventory", INV)

def complete(arm, g=4.5, L=None, suite="A256"):
    L = _lvl(arm) if L is None else L
    m = INV[(INV.arm == arm) & (INV.suite == suite) & (INV.g == float(g)) & (INV.L == int(L))]
    return bool(len(m)) and int(m.expected.iloc[0]) > 0 and int(m.records.iloc[0]) == int(m.expected.iloc[0])
"""

POWER = r"""
# ---- §4d gate 5: power from the existing flights (no v6 flight needed) ----
from scipy import stats
EFFECT = AV.EFFECT
D_full = cube("r0_nojepa") - cube("R0")                      # the JEPA edge per (seed, atmosphere, case)
r = compare_cubes("power: r0_nojepa - R0 (stored, 4.5 g)", cube("r0_nojepa"), cube("R0"))
se = (r["ci_hi"] - r["ci_lo"]) / (2 * 1.959964) if np.isfinite(r["ci_hi"]) else np.nan
z = 1.959964 + 0.841621                                      # two-sided 5%, power 80%
seed_means = np.array([np.nanmean(D_full[i]) for i in range(D_full.shape[0])])
sd_seed = float(np.std(seed_means, ddof=1)) if len(seed_means) > 1 else np.nan
n_s = len(seed_means)
tq = float(stats.t.ppf(0.975, n_s - 1) + stats.t.ppf(0.80, n_s - 1)) if n_s > 1 else np.nan
edge = abs(r["diff"]) if np.isfinite(r["diff"]) and r["diff"] != 0 else np.nan
# part D's denominators are stored flights (4.5 g, full horizon), so whether kappa is defined is known now
gb = ST.estimate("power: gbar(full) = mppi_filtered - mean(R0, r0_nojepa) (stored, 4.5 g)",
                 [cube("mppi_filtered"), cube("R0"), cube("r0_nojepa")], AV.st_gbar)
IDENT = AV.identifiable(r, gb)
ident_txt = {True: "yes", False: "NO: part D would be descriptive only (no horizon claim)", None: "pending (flights missing)"}[IDENT]
POWER_T = pd.DataFrame([
    {"quantity": "current edge Δ(full), log miss", "value": r["diff"], "note": f"95% CI [{r['ci_lo']:+.3f}, {r['ci_hi']:+.3f}], {r['n_pairs']}/{r['n_expected']} pairs"},
    {"quantity": "SE of Δ at one level (clustered bootstrap)", "value": se, "note": "seeds, then entry cases"},
    {"quantity": "MDE of Δ at one level (80% power)", "value": z * se, "note": "2.80 x SE"},
    {"quantity": "MDE of Δ(6) - Δ(full) (80% power)", "value": z * se * math.sqrt(2),
     "note": "the two levels taken as independent (conservative). Descriptive since 2026-11-30 (audit M10): under dilution this raw contrast is near -Δ(full) whatever the mechanism, so it decides nothing"},
    {"quantity": "MDE of Δ(6) - Δ(full), seed level (t, 5 seeds)", "value": tq * sd_seed * math.sqrt(2) / math.sqrt(n_s) if n_s > 1 else np.nan,
     "note": f"per-seed SD of Δ {sd_seed:.3f}; the 4-of-5 rule needs the seeds to agree"},
    {"quantity": "gbar(full): the learned arms' mean gain over mppi_filtered (stored, 4.5 g)", "value": gb["diff"],
     "note": f"95% CI [{gb['ci_lo']:+.3f}, {gb['ci_hi']:+.3f}], {gb['n_pairs']}/{gb['n_expected']} pairs; positive: the learned models beat physics alone. sigma's denominator"},
    {"quantity": "part D's kappa identifiable (Δ(full) above 0, gbar(full) away from 0)", "value": float(IDENT) if IDENT is not None else np.nan,
     "note": ident_txt + ". The same stored flights as part D's denominators, so this is the answer part D will get"},
    {"quantity": "rough MDE of kappa(L) (80% power)", "value": z * se * math.sqrt(2) / edge,
     "note": "part D's decision. If Δ(L) were as noisy as Δ(full) and independent of it, with sigma's noise ignored. At a short L both arms share the physics tail, so Δ(L) is likely less noisy; the real interval comes with the flights (partD_kappa)"},
    {"quantity": "part A: likely 95% half-width of the gap closed (A256)", "value": 1.959964 * se / edge,
     "note": f"if r0_staged - R0 is as noisy as r0_nojepa - R0; the rule needs the CI clear of {AV.GAP_SPLIT}, so the point must be at least this far from it"},
    {"quantity": "half the current effect (plan: 0.164 / 2)", "value": EFFECT / 2, "note": "the plan's threshold for the raw contrast"},
])
display(save("power_check", POWER_T))
mde = z * se * math.sqrt(2)
print(f"POWER: the smallest detectable change in the edge between two levels is {mde:.3f} (log miss) "
      + ("BELOW" if mde < EFFECT / 2 else "ABOVE") + f" half the current effect ({EFFECT / 2:.3f}). "
      + ("Reported only: the GPU notebook can run as designed." if mde < EFFECT / 2 else
         "Reported, not a gate: the plan says to tell you before spending L4 time (fewer levels with more seeds is the "
         "plan's alternative; your call).")
      + f" Since 2026-11-30 part D decides on kappa(L), not on this raw contrast (rough MDE of kappa {z * se * math.sqrt(2) / edge:.2f}).")
print(f"PART D IDENTIFIABLE from the stored flights: {ident_txt} (Δ(full) {fmt(r)}; gbar(full) {fmt(gb)})")
"""

PART_A = r"""
# ---- Part A (§4): objective or recipe? The share of the r0_nojepa -> R0 gap that r0_staged closes (audit W3) ----
def part_a(suite, kind):
    col = "log_miss" if kind == "log_miss" else "success_5km"
    tag = suite + ("" if kind == "log_miss" else " landing")
    nj, stg, r0 = (cube(a, col=col, suite=suite) for a in ("r0_nojepa", S6.STAGED, "R0"))
    ts = _train_seeds(suite)
    gap = ST.estimate(f"{tag}: gap closed by r0_staged = (r0_nojepa - r0_staged) / (r0_nojepa - R0)",
                      [nj, stg, r0], AV.st_gap_closed, ts)
    return {"gap": {**gap, "metric": "share of the gap"},
            "edge": compare_cubes(f"{tag}: r0_nojepa - R0 (the edge)", nj, r0, kind, ts),
            "vs_r0": compare_cubes(f"{tag}: r0_staged - R0", stg, r0, kind, ts),
            "vs_nj": compare_cubes(f"{tag}: r0_staged - r0_nojepa", stg, nj, kind, ts)}

PA = {(s, k): part_a(s, k) for s, k in (("A256", "log_miss"), ("AS1", "success"), ("AS1", "log_miss"),
                                         ("DS1", "success"), ("DS1", "log_miss"))}
display(save("partA_comparisons", table([r for d in PA.values() for r in d.values()])))

def stage1_rows():
    # how each frozen world model's stage 1 was trained (r0_staged's model.json, audit W1)
    rows = []
    for s in SEEDS:
        p = R.L.model_dir(S6.STAGED, s) / "model.json"
        if not p.exists():
            continue
        info = json.loads(p.read_text())
        s1 = info.get("stage1") or {}
        nj, r0 = s1.get("r0_nojepa") or {}, s1.get("R0") or {}
        rows.append({"seed": s, "r0_nojepa lr x": nj.get("lr_mult"), "r0_nojepa lr": nj.get("lr"),
                     "r0_nojepa steps": nj.get("steps"), "r0_nojepa run": nj.get("run"),
                     "fallback run": nj.get("fallback_run"), "R0 lr": r0.get("lr"), "R0 steps": r0.get("steps"),
                     "data stats equal R0's": info.get("stats_equal_r0"),
                     "val fell (vs first evaluation)": (info.get("criteria") or {}).get("val_fell")})
    return pd.DataFrame(rows)

S1 = stage1_rows()
display(Markdown("**Stage 1 of each frozen world model** (audit W1). `r0_staged` and R0 differ in the stage-1 "
                 "objective *and its stage-1 training* (`r0_nojepa`'s run: its own learning rate and steps), so "
                 "'the JEPA loss' below means both; 'the schedule' means R0's stage-2 recipe (its prober budget and "
                 "T ≤ 48 curriculum), not freezing alone."))
display(save("partA_stage1", S1))
DA = pd.DataFrame([dict(zip(("question", "result", "reading", "paper wording"), (q,) + AV.reading_part_a(kq, **PA[key])))
                   for q, kq, key in (("A256 precision", "A256", ("A256", "log_miss")),
                                      ("AS1 landing", "AS1", ("AS1", "success")))])
display(Markdown(
    f"**Decision table, part A** (rule of 2026-11-30, plan_v6 §8; audit W3). Gap closed = (r0_nojepa − r0_staged) / "
    f"(r0_nojepa − R0): 1 is R0, 0 is r0_nojepa. **Like R0**: its 95% CI above {AV.GAP_SPLIT} and r0_staged − "
    f"r0_nojepa in R0's direction in at least 4 of 5 seeds. **Like r0_nojepa**: the CI below {AV.GAP_SPLIT} and "
    "r0_staged − R0 in r0_nojepa's direction in 4 of 5 seeds. Otherwise inconclusive, including a CI that covers one "
    "half ('in between'). A row needs an edge to split (r0_nojepa − R0's CI excludes 0). A256: clustered bootstrap "
    "(seeds, then entry cases with their atmospheres); AS1/DS1: two-stage bootstrap (training seeds, then cases within "
    "a seed), v5's E3_robust scheme, with the training-seed groups (case mod 5) as the seeds. Exploratory (added after "
    "the preregistration)."))
display(save("partA_decision", DA))
"""

PART_B = r"""
# ---- Part B (§4b): the g-limit sweep ----
GS = sorted(set(CFG.g_limits) | {4.5}, reverse=True)          # 8, 4.5, 3.5
lo_g, hi_g = min(CFG.g_limits), max(CFG.g_limits)
B = []
for arm in ("r0_nojepa",) + tuple(S6.GSWEEP_SECONDARY):
    for g in GS:
        B.append({**compare(f"Δ({g:g} g): {arm} - R0", (arm, g), ("R0", g)), "arm": arm, "g": g})
display(save("partB_delta", table(B, ("comparison", "diff", "ci_lo", "ci_hi", "seeds_holding", "n_pairs",
                                      "n_expected", "status"))))
INTER = []
for arm in ("r0_nojepa",) + tuple(S6.GSWEEP_SECONDARY):
    D_lo = cube(arm, lo_g) - cube("R0", lo_g)
    D_hi = cube(arm, hi_g) - cube("R0", hi_g)
    INTER.append({**compare_cubes(f"Δ({lo_g:g} g) - Δ({hi_g:g} g): {arm}", D_lo, D_hi), "arm": arm,
                  "primary": arm == "r0_nojepa"})
display(save("partB_interaction", table(INTER)))

def constraint_rows():
    rows = []
    for arm in S6.GSWEEP_PRIMARY + S6.GSWEEP_SECONDARY:
        for g in GS:
            d = DF[(DF.arm == arm) & (DF.g == g) & (DF.L == _lvl(arm)) & (DF.suite == "A256")]
            if d.empty:
                continue
            pk = d.peak_g
            rows.append({"arm": arm, "g": g, "flights": len(d), "complete": complete(arm, g),
                         "success_5km": d.success_5km.mean(), "mean_log_miss": d.log_miss.mean(),
                         "median_miss_km": d.miss_km.median(), "mean_peak_g": pk.mean(),
                         "p95_peak_g": pk.quantile(0.95), "peak_g_missing": int(pk.isna().sum()),
                         "frac_over_limit_0.1g": float((pk > g + 0.1).mean())})
    return pd.DataFrame(rows)

TC = constraint_rows()
display(save("partB_constraints", TC))
succ_lo = {}
if not TC.empty:
    for a in S6.GSWEEP_PRIMARY:
        m = TC[(TC.arm == a) & (TC.g == lo_g)]
        succ_lo[a] = float(m.success_5km.iloc[0]) if len(m) else None
floor = AV.floor_part_b(succ_lo, S6.GSWEEP_PRIMARY, {a: complete(a, lo_g) for a in S6.GSWEEP_PRIMARY})
per_g = {r["g"]: r for r in B if r["arm"] == "r0_nojepa"}
DB = pd.DataFrame([dict(zip(("result", "reading", "paper wording"),
                            AV.reading_part_b(INTER[0], per_g, floor, INVALID_B, lo_g, hi_g)))])
display(Markdown(
    f"**Decision table, part B** (rules of plan_v6 §4b, with §8's changes of 2026-11-30). Primary contrast "
    f"Δ({lo_g:g} g) − Δ({hi_g:g} g) for `r0_nojepa`; Δ(g) = log miss of the no-JEPA arm − R0's (positive: JEPA "
    "better). Shrinks / grows: the contrast's CI excludes 0 and it holds in 4 of 5 seeds. 'Holds across limits': the "
    "contrast's CI covers 0 (absence of evidence, not an equivalence test) and the edge Δ(g) is above 0 (CI and 4 of 5 "
    f"seeds) at every limit (audit W3). Floor: every primary arm ({', '.join(S6.GSWEEP_PRIMARY)}), classical "
    f"included, at success@5km ≤ {AV.FLOOR_SUCCESS:.0%} at {lo_g:g} g; pending until each is complete there (audit "
    "M5). FNPEG keeps its 4.5 g tuning at every limit (audit M1)."))
display(save("partB_decision", DB))
"""

PART_C = r"""
# ---- Part C1 (§4c): heating under the true air, v6 flights (jepa/heat_true_air.py) ----
from jepa import heat_true_air as HT
if not RUN_C1:
    print("RUN_C1 = False: part C1 skipped")
else:
    gl = [f"{g:g}g" for g in CFG.g_limits]
    SELECT = {"v4": {"A256": ["R0"]},
              "v5": {"A256": ["r0_nojepa", "mppi_filtered"], "AS1": ["R0", "r0_nojepa"], "DS1": ["R0", "r0_nojepa"]},
              "v6": {"A256": [S6.STAGED] + [f"{a}/{x}" for a in ("R0", "r0_nojepa", "mppi_filtered") for x in gl],
                     "AS1": [S6.STAGED], "DS1": [S6.STAGED]}}
    HEAT = HT.run(HT.index_flights(Path(DRIVE), SELECT), OUT_DIR / "heating_true_air_v6.csv", workers=WORKERS)
    rows = []
    if not HEAT.empty:
        HEAT["load"] = HEAT["load"].astype(str)
        for metric in ("peak_qdot_true", "heat_load_true"):
            for suite, load, jepa, other in ([("A256", "4.5g", "R0", S6.STAGED), ("A256", "4.5g", "r0_nojepa", S6.STAGED),
                                              ("AS1", "4.5g", "R0", S6.STAGED), ("DS1", "4.5g", "R0", S6.STAGED)]
                                             + [("A256", x, "R0", "r0_nojepa") for x in gl]):
                r = HT.paired(HEAT[HEAT.load == load], suite, jepa, other, metric, n_boot=min(N_BOOT, 2000))
                if r is not None:
                    rows.append({"load": load, **r})
    TH = pd.DataFrame(rows)
    display(Markdown("Ratios other / reference, paired by seed, case and atmosphere (v3's C5 statistic and the "
                     "geometric mean). The table-air recomputation must reproduce the logged heat rate."))
    if not HEAT.empty:
        print(f"recomputation vs logged heat rate: max relative error {HEAT.recompute_max_rel_err.max():.1e}")
    display(save("partC1_heating", TH))
"""

PART_D = r"""
# ---- Part D (§4d): how far the world model must predict, corrected for dilution (audit B1) ----
LV = list(CFG.horizon_levels)
H_ARMS = S6.HORIZON_PRIMARY + S6.HORIZON_SECONDARY
def lvl_name(L):
    return "full" if L == K else str(L)
def valid(arm, L):
    # the GPU notebook's no-blind rule (phases 5 and 7), per arm and level
    return L == K or f"{arm}@L{L}" not in INVALID_LEVELS
def invalid_for(L):
    return [a for a in H_ARMS if not valid(a, L)]

PD = AV.part_d(ST, cube("mppi_filtered"), {L: cube("R0", 4.5, L) for L in LV + [K]},
               {L: cube("r0_nojepa", 4.5, L) for L in LV + [K]}, K, LV, valid)
TD = table([{**PD["delta"][L], "L": lvl_name(L), "invalid for": ", ".join(invalid_for(L)) if L != K else ""}
            for L in LV + [K]], ("comparison", "diff", "ci_lo", "ci_hi", "seeds_holding", "n_pairs", "n_expected",
                                 "status", "invalid for"))
display(save("partD_delta", TD))

FLOOR_COL = f"at the floor (90% CI inside ±{AV.FLOOR_EQUIV_LOG})"
G_ = []
for arm in H_ARMS:
    for L in LV + [K]:
        r = compare(f"gain over mppi_filtered: {arm} at L={lvl_name(L)}", ("mppi_filtered", 4.5, L_FILTERED), (arm, 4.5, L))
        G_.append({**r, "arm": arm, "L": lvl_name(L), "valid level": valid(arm, L),
                   FLOOR_COL: equivalent(r, AV.FLOOR_EQUIV_LOG)})
display(save("partD_gain_over_filtered", table(G_, ("comparison", "diff", "ci_lo", "ci_hi", "ci90_lo", "ci90_hi",
                                                    "seeds_holding", "n_pairs", "n_expected", "status", "valid level",
                                                    FLOOR_COL))))

KT = []
for L in LV:
    ok = valid("R0", L) and valid("r0_nojepa", L)
    for key, lab in (("rho", "rho = Δ(L) / Δ(full)"), ("sigma", "sigma = gbar(L) / gbar(full)"),
                     ("kappa", "kappa = rho - sigma (decides)")):
        r = PD[key][L]
        KT.append({**r, "quantity": lab, "L": L, "valid for both arms": ok,
                   "seeds positive": f"{AV.holds(r, +1)}/{r['n_seeds']}"})
    r = PD[f"raw_{L}"]
    KT.append({**r, "quantity": "raw Δ(L) - Δ(full) (descriptive: below 0 under the null)", "L": L,
               "valid for both arms": ok, "seeds positive": f"{AV.holds(r, +1)}/{r['n_seeds']}"})
for key, lab in (("edge_full", "Δ(full): rho's denominator"), ("gain_full", "gbar(full): sigma's denominator")):
    r = PD["den"][key]
    KT.append({**r, "quantity": lab, "L": "full", "seeds positive": f"{AV.holds(r, +1)}/{r['n_seeds']}"})
if PD.get("slope"):
    r = PD["slope"]
    KT.append({**r, "quantity": "slope of kappa against log L (valid levels; full left out, audit M3)", "L": "slope",
               "seeds positive": f"{AV.holds(r, +1)}/{r['n_seeds']}"})
TK = table(KT, ("quantity", "L", "diff", "ci_lo", "ci_hi", "seeds positive", "n_pairs", "n_expected", "status",
                "valid for both arms"))
display(save("partD_kappa", TK))

HD = DF[(DF.suite == "A256") & (DF.g == 4.5) & (DF.arm.isin(H_ARMS) | (DF.arm == "mppi_filtered"))]
PT = (HD.groupby(["arm", "L"]).agg(flights=("path", "size"), plan_ms_mean=("plan_ms_mean", "mean"),
                                   nocross_rows=("v6_nocross_rows", "sum"), nocross_samples=("v6_nocross_samples", "sum"),
                                   decisions=("v6_decisions", "sum"), blind_decisions=("v6_blind_decisions", "sum"),
                                   fully_blind_decisions=("v6_fully_blind_decisions", "sum"),
                                   flights_with_a_blind_decision=("v6_blind_decisions", lambda x: int((x > 0).sum())),
                                   max_decision_share=("v6_decision_share_max", "max")).reset_index())
if len(PT):
    PT["nocross_share"] = PT.nocross_samples / PT.nocross_rows.replace(0, np.nan)
    PT["blind_decision_share"] = PT.blind_decisions / PT.decisions.replace(0, np.nan)
    PT["GPU notebook"] = [("invalid: " + INVALID_LEVELS[f"{a}@L{L}"]) if f"{a}@L{L}" in INVALID_LEVELS else
                          ("valid" if L in LV else "stored flights") for a, L in zip(PT.arm, PT.L)]
    PT["L"] = PT.L.map(lambda L: "0 (mppi_filtered)" if L == L_FILTERED else lvl_name(L))
L0_REF = (PH["1"] or {}).get("noblind_L0") or {}
display(Markdown(
    "**Blind planning and planning time per arm and level** (audit W2). A sample is 'no-cross' when its predicted "
    "trajectory never reaches the drogue altitude (MPPI's 3,000 km penalty); a decision is blind when at least half of "
    "its samples are. The GPU notebook's rule (phases 5 and 7): paired on G2's L = 0 conditions, a level's no-cross "
    "share and blind-decision share may each exceed L = 0's by at most 1 pp. A level invalid for one arm is left out "
    "of that arm's readings only, and reported: model-caused blindness is a result. The no-cross columns exist for "
    "hybrid flights only."
    + (f" L = 0 reference: no-cross {L0_REF.get('share', float('nan')):.3%}, blind decisions "
       f"{L0_REF.get('blind_share', float('nan')):.3%}, {L0_REF.get('flights', '?')} flights." if L0_REF else "")))
display(save("partD_blind_planning", PT))

DD = pd.DataFrame([dict(zip(("result", "reading", "paper wording"), PD["decision"]))])
display(Markdown(
    "**Decision table, part D** (rule of 2026-11-30, plan_v6 §8; audit B1, W5). Δ(L) = log miss of `r0_nojepa` − "
    "R0's (positive: JEPA better). A hybrid at a short L is mostly the physics planner for both arms, so Δ(L) grows "
    "with L even when the JEPA edge does not depend on how far the model predicts: that rise is the null, and the raw "
    "Δ(6) − Δ(full) decides nothing. The decision uses κ(L) = ρ(L) − σ(L): ρ is the share of the full-horizon edge "
    "reached at L, σ the share of the two learned models' mean gain over `mppi_filtered` reached at L. κ > 0 (CI "
    "excludes 0, 4 of 5 seeds): the edge is front-loaded, plan row 1; κ < 0: back-loaded, row 3; the CI covers 0 and Δ "
    "keeps its sign at every valid L: row 2 (absence of evidence). Primary level: the shortest level that is valid for "
    f"both arms and not at the floor (both arms' gain over `mppi_filtered` inside ±{AV.FLOOR_EQUIV_LOG}, 90% CI); then "
    "24, then 48. Not identifiable unless Δ(full)'s CI is above 0 and gbar(full)'s excludes 0 (either side; the power "
    "check reports it from the same stored flights). Rows 1 and 3 keep the plan's "
    "paper wording; re-read it before quoting (audit B1 d)."))
display(save("partD_decision", DD))
if PD["notes"]:
    print("notes: " + "; ".join(PD["notes"]))
"""

MECH = r"""
# ---- Part D mechanism (audit W6): open-loop state error at lookahead L against the hybrid at L ----
from scipy import stats

def read_csvs(prefix):
    rows = []
    for arm in CFG.open_loop_arms:
        for s in SEEDS:
            p = R.L.open_loop / f"{prefix}_{arm}_seed{s}.csv"
            if p.exists():
                rows.append(pd.read_csv(p).assign(arm=arm, seed=s))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()

LE = read_csvs("lead")
MECH_T, MECH_R = pd.DataFrame(), pd.DataFrame()
if LE.empty:
    print("no lead-error CSV yet (phase 8)")
else:
    ol = (LE.groupby(["arm", "seed", "lead_steps"])
          .agg(starts=("state_km", "size"), median_state_km=("state_km", "median"), median_pos_km=("pos_km", "median"),
               median_h_km=("h_km", "median"), median_V_mps=("V_mps", "median"),
               median_gamma_deg=("gamma_deg", "median")).reset_index())
    cl = (DF[(DF.suite == "A256") & (DF.g == 4.5) & DF.arm.isin(CFG.open_loop_arms) & DF.L.isin(LV)]
          .groupby(["arm", "seed", "L"]).agg(flights=("log_miss", "size"), closed_loop_mean_log_miss=("log_miss", "mean"))
          .reset_index().rename(columns={"L": "lead_steps"}))
    MECH_T = ol.merge(cl, on=["arm", "seed", "lead_steps"], how="left")
    MECH_T["valid level"] = [valid(a, int(L)) for a, L in zip(MECH_T.arm, MECH_T.lead_steps)]
    display(save("partD_mechanism", MECH_T))
    out = []
    for L in sorted(set(MECH_T.lead_steps)):
        m = MECH_T[(MECH_T.lead_steps == L) & MECH_T["valid level"]].dropna(
            subset=["median_state_km", "closed_loop_mean_log_miss"])
        rho = stats.spearmanr(m.median_state_km, m.closed_loop_mean_log_miss).correlation if len(m) >= 3 else np.nan
        out.append({"lead_steps": int(L), "model-seeds": len(m), "spearman_rho": rho})
    MECH_R = pd.DataFrame(out)
    display(Markdown("**Mechanism (descriptive, no test).** Per model and seed: the median open-loop state error at "
                     "lookahead L (position and altitude, km), from a start every "
                     f"{CFG.open_loop_stride} steps of each test episode; it is the state a hybrid at L hands to its "
                     "physics tail. Against it, the hybrid's closed-loop mean log miss at the same L. Spearman's rho "
                     "across model-seeds, per L; invalid levels left out."))
    display(save("partD_mechanism_spearman", MECH_R))

FP = read_csvs("footprint")
if FP.empty:
    print("no footprint CSV yet (phase 8)")
else:
    FP.loc[FP["lead"] == "full", "ttg_s"] = np.nan
    FPT = FP.groupby(["arm", "lead", "ttg_s"], dropna=False).err_km.median().rename("median_err_km").reset_index()
    display(Markdown("**Footprint error by time to go** (phase 8): the drogue-point error predicted from the last "
                     "ttg seconds of descent, and from entry ('full'). A time to go, not a lookahead: not paired with "
                     "the hybrid's L (audit W6)."))
    display(save("open_loop_footprint_ttg", FPT))
"""

SUMMARY = r"""
# ---- one summary file for the paper's ledger (OUT_DIR/v6_summary.md) ----
lines = [f"# ReEntryJEPA v6 analysis ({MODE}), {time.strftime('%Y-%m-%d %H:%M')}", "",
         f"Drive: {DRIVE}; v6 phases: " + ", ".join(f"{ph}={'todo' if PH[ph] is None else PH[ph].get('status')}" for ph, _ in S6.PHASES), "",
         "Rules: jepa/plan_v6.md sections 4, 4b, 4d and the changes of 2026-11-30 (section 8); code jepa/analysis_v6.py.", ""]
for name, t in (("Power check", POWER_T), ("Part A", DA), ("Part A: stage 1 of each frozen world model", S1),
                ("Part B", DB), ("Part D", DD), ("Part D: kappa and its parts", TK)):
    lines += [f"## {name}", "", md_table(t) if len(t) else "(no rows yet)", ""]
if PD["notes"]:
    lines += ["Part D notes: " + "; ".join(PD["notes"]), ""]
(OUT_DIR / "v6_summary.md").write_text("\n".join(lines), encoding="utf-8")
print(f"tables and v6_summary.md in {OUT_DIR}")
"""

CELLS = [
    ("md", INTRO),
    ("md", "## 0. Settings\n\nNothing needs editing. `AUTO_DISCONNECT = False` keeps a Colab runtime (it only matters "
           "in Colab; on the laptop there is nothing to release). The decision constants are not settings: they are "
           "fixed in `jepa/analysis_v6.py` and plan_v6 §8."),
    ("code", SETTINGS),
    ("md", "## 1. Setup\n\nFinds the repository, opens the study folders read only (nothing is created on Drive), and "
           "reads the GPU notebook's phase markers (`00_study/phases/`): an invalid phase or level is left out below."),
    ("code", SETUP_HEAD + AUTO_DISCONNECT_LOCAL + SETUP_TAIL),
    ("md", "## 2. The flights\n\nEvery record v6 pairs, by arm, suite, load limit and horizon level, read once from Drive "
           "(then from `OUT_DIR/records.csv`), against the number expected."),
    ("code", LOAD),
    ("md", "## 3. Power check (§4d, before any v6 flight)\n\nThe smallest change in the JEPA edge between two horizon "
           "levels that the 5-seed design detects with 80% power, from the stored R0 and `r0_nojepa` flights, against half "
           "the current effect, how wide part A's and part D's intervals are likely to be, and whether part D's κ is "
           "defined (from the same stored flights part D divides by). Reported, not a gate: if the detectable change is "
           "above half the effect, or κ is not defined, the plan says to tell you before spending L4 time."),
    ("code", POWER),
    ("md", "## 4. Part A: objective or recipe? (§4)\n\n`r0_staged` (no JEPA loss, R0's two-stage schedule) against R0 "
           "(the stage-1 objective and its training differ) and `r0_nojepa` (only R0's stage-2 recipe differs), read "
           "by the share of the gap between them that `r0_staged` closes."),
    ("code", PART_A),
    ("md", "## 5. Part B: the g-limit sweep (§4b)\n\nΔ(g) per limit, the interaction, and the constraint metrics that "
           "show the limit changed behaviour (mean and 95th-percentile peak g, share of flights over the limit + 0.1 g)."),
    ("code", PART_B),
    ("md", "## 6. Part C1: heating under the true air (§4c)\n\nThe simulator's own heating correlations under each "
           "flight's true density, for `r0_staged` and the g sweep (the 4.5 g flights of v4 and v5 for pairing). "
           "Resumable: flights already in the CSV are skipped."),
    ("code", PART_C),
    ("md", "## 7. Part D: the horizon levels (§4d)\n\nΔ(L) per level, each learned model's gain over physics alone "
           "(`mppi_filtered`), the dilution-corrected contrast κ(L) that decides, blind planning per arm and level, and "
           "planning time."),
    ("code", PART_D),
    ("md", "## 8. Part D mechanism: open loop against closed loop\n\nDoes a model that predicts the state better at "
           "lookahead L also plan better at L? (phase 8's lead-error CSVs; the time-to-go footprint table is shown on "
           "its own.)"),
    ("code", MECH),
    ("md", "## 9. Summary\n\nEvery table is in `OUT_DIR` as CSV; `v6_summary.md` collects the decision tables."),
    ("code", SUMMARY),
    ("md", DONE_MD_LOCAL),
    ("code", DONE),
]


def build() -> str:
    nb = nbf.v4.new_notebook()
    nb["cells"] = [nbf.v4.new_markdown_cell(t.strip("\n")) if k == "md" else nbf.v4.new_code_cell(t.strip("\n"))
                   for k, t in CELLS]
    for i, c in enumerate(nb["cells"]):
        c["id"] = f"v6a-cell-{i:02d}"
    nb["metadata"] = {"kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
                      "language_info": {"name": "python"}, "colab": {"provenance": []}}   # no accelerator: CPU
    path = os.path.join(SIM, NAME)
    nbf.validate(nb)
    nbf.write(nb, path)
    print(f"wrote {path} ({len(CELLS)} cells)")
    return path


if __name__ == "__main__":
    build()
