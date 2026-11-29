"""
Build ReEntryAI_JEPA_v6_analysis_local.ipynb: the v6 study's analysis, on the laptop (jepa/plan_v6.md sections 4,
4b, 4c, 4d and the power check of 4d). Edit this builder, never the .ipynb:

    python jepa/build_notebook_v6_analysis.py          (from StochasticEntrySim/)

It reads Google Drive for desktop (G:/My Drive) read only: the v6 folder's flights and phase markers, v5's and v4's
stored 4.5 g flights. It writes only to a local output folder (OUT_DIR). No GPU: it opens on a CPU runtime, and if it
is ever opened in Colab it releases that runtime itself (CLAUDE.md). The decision rules are the plan's, written before
any v6 flight; where the plan says "≈" or "worse", the notebook's operational reading is stated next to the table.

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
running. It reads `G:/My Drive` **read only** (the v6 folder's flights and phase markers, v5's and v4's stored 4.5 g
flights) and writes tables only to a local folder (`OUT_DIR`, default `paper/v6_analysis/<mode>/`). No GPU and no
Colab units. **Run all**; rerunning is cheap (records read once are cached in `OUT_DIR/records.csv`).

What it computes (`jepa/plan_v6.md`, decision rules written before any v6 flight):

- **Power check** (§4d gate 5): from the existing R0 and `r0_nojepa` A256 flights, the smallest change in the JEPA
  edge the 5-seed design can detect, against half the current effect (log miss 0.164). Reported, not a gate. Run it
  before the GPU notebook: it needs no v6 flight.
- **Part A** (§4): `r0_staged` against R0 and against `r0_nojepa`, on A256 (log miss) and AS1/DS1 (landing rate).
- **Part B** (§4b): Δ(g) at 8, 4.5 and 3.5 g, the interaction Δ(3.5 g) − Δ(8 g), the constraint metrics, the floor
  check.
- **Part C1** (§4c): stagnation heating recomputed under the true air for the v6 flights (`jepa/heat_true_air.py`).
- **Part D** (§4d): Δ(L) at L = 6, 24, 48 and full, Δ(6) − Δ(full), the slope against log L, each learned model's
  gain over `mppi_filtered`, the planning time per level, and the open-loop mechanism table.

A comparison whose flights are not all on Drive yet is **pending**, never decided. A phase the GPU notebook marked
invalid (00_study/phases/) is left out and says so.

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
EFFECT = 0.164                                     # the current JEPA edge (log miss, v5.T15.J-r0_nojepa)
EQUIV_LOG = 0.15                                   # the study's equivalence margin (cfg.equiv_log), reported
FLOOR_SUCCESS = 0.5                                # part B floor: every arm's success@5km at 3.5 g at or below this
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
import json, math, time, zlib
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
from IPython.display import display, Markdown
from jepa import study_v5 as S5, study_v6 as S6, fly_v5 as F5, analyze_v4 as A4, analyze_v5 as A5

assert Path(DRIVE).exists(), f"{DRIVE} not found: is Google Drive for desktop running?"
OUT_DIR.mkdir(parents=True, exist_ok=True)
CFG = S6.StudyConfigV6.smoke() if MODE == "smoke" else S6.StudyConfigV6()
R = S6.make_run(CFG, DRIVE, make=False)      # read only: nothing is created or written on Drive
K = R.cfg5.horizon()                         # "full": the planner's horizon (188 steps)
SEEDS = list(R.seeds)
CASES = sorted({int(c["case"]) for c in R.a256()})
ATMS = [a for a in S5.ATM if a in {c["atmosphere"] for c in R.a256()}]
CB = A5.ClusterBoot(None, N_BOOT)            # seeds, then entry cases with all their atmospheres (study's scheme)
pd.set_option("display.max_columns", 40); pd.set_option("display.width", 200); pd.set_option("display.max_colwidth", 90)
print(f"drive {DRIVE}; v6 folder {R.L.root} ({'found' if R.L.root.exists() else 'not there yet'}); "
      f"{len(SEEDS)} seeds x {len(ATMS)} atmospheres x {len(CASES)} cases; output {OUT_DIR}")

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
          "plan_ms_mean", "v6_nocross_rows", "v6_nocross_samples", "seed", "train_seed", "case", "atmosphere",
          "suite", "controller", "load", "g_limit")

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
    df["log_miss"] = np.log(pd.to_numeric(df.miss_km, errors="coerce").clip(lower=R.cfg5.log_miss_floor_km))
    df["success_5km"] = df.success_5km.astype(float)
    df["seed"] = pd.to_numeric(df.seed, errors="coerce")
    df["case"] = pd.to_numeric(df.case, errors="coerce").astype(int)
    return df, tags

# ---- cubes [seeds | 1, atmospheres, cases] and paired comparisons (the study's statistics) ----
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

def _bc(XA, XB):
    S_ = max(XA.shape[0], XB.shape[0])
    return np.broadcast_to(XA, (S_,) + XA.shape[1:]), np.broadcast_to(XB, (S_,) + XB.shape[1:])

def compare_cubes(name, XA, XB, kind="log_miss", train_seeds=None):
    # A - B, paired: point, 95% / 90% CI (clustered bootstrap), pairs present / expected, seeds holding the sign.
    XA, XB = _bc(XA, XB)
    fn, scale = ("paired_mean", 1.0) if kind == "log_miss" else ("diff_mean", 100.0)
    ok = np.isfinite(XA) & np.isfinite(XB)
    have, want = int(ok.sum()), int(ok.size)
    out = {"comparison": name, "metric": "log miss" if kind == "log_miss" else "success@5km (pp)",
           "n_pairs": have, "n_expected": want, "complete": have == want and want > 0}
    if have == 0:
        return {**out, "diff": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "ci90_lo": np.nan, "ci90_hi": np.nan,
                "seeds_holding": "", "status": "pending"}
    r = CB.run([np.where(ok, XA, np.nan), np.where(ok, XB, np.nan)], fn, None, zlib.crc32(name.encode()) & 0x7FFFFFFF)
    r = {k: (v * scale if k in ("diff", "ci_lo", "ci_hi", "ci90_lo", "ci90_hi") else v) for k, v in r.items()}
    sign = np.sign(r["diff"]) if np.isfinite(r["diff"]) and r["diff"] != 0 else 1.0
    if XA.shape[0] > 1:                                  # per training seed (the 4-of-5 rule)
        ps = A4.per_seed_tests(XA, XB, SEEDS, "logmiss" if kind == "log_miss" else "success")
        k, n = A4._holds(ps, sign)
    elif train_seeds is not None:                        # AS1 / DS1: case i flown by training seed i mod 5
        dd = (XA - XB)[0]
        diffs = [np.nanmean(dd[:, train_seeds == s]) for s in SEEDS if (train_seeds == s).any()]
        k, n = sum(1 for x in diffs if np.isfinite(x) and np.sign(x) == sign and x != 0), len(diffs)
    else:
        k, n = 0, 0
    return {**out, **{x: r[x] for x in ("diff", "ci_lo", "ci_hi", "ci90_lo", "ci90_hi", "p_boot")},
            "seeds_holding": f"{k}/{n}", "k": k, "n_seeds": n, "status": "decided" if have == want else "pending"}

def compare(name, a, b, kind="log_miss", **kw):
    col = "log_miss" if kind == "log_miss" else "success_5km"
    return compare_cubes(name, cube(*a, col=col, **kw), cube(*b, col=col, **kw), kind,
                         train_seeds=_train_seeds(kw.get("suite", "A256")))

def _train_seeds(suite):
    if suite == "A256":
        return None
    cases = sorted({int(c["case"]) for c in S5.conditions(R.cfg5, suite)})
    return np.array([SEEDS[c % len(SEEDS)] for c in cases])

def sig(r, direction):
    # the difference excludes 0 in `direction` (+1 / -1) and holds in at least 4 of 5 seeds (all, if fewer)
    if r["status"] != "decided" or not np.isfinite(r["diff"]):
        return None
    need = 4 if r["n_seeds"] >= 5 else r["n_seeds"]
    lo, hi = r["ci_lo"], r["ci_hi"]
    return bool((lo > 0 if direction > 0 else hi < 0) and r["k"] >= need)

def covers(r):
    if r["status"] != "decided" or not np.isfinite(r["diff"]):
        return None
    return bool(r["ci_lo"] <= 0 <= r["ci_hi"])

def equivalent(r, margin=EQUIV_LOG):
    if r["status"] != "decided" or not np.isfinite(r["ci90_lo"]):
        return None
    return bool(-margin < r["ci90_lo"] and r["ci90_hi"] < margin)

def table(rows, cols=("comparison", "metric", "diff", "ci_lo", "ci_hi", "ci90_lo", "ci90_hi", "seeds_holding",
                      "n_pairs", "n_expected", "status")):
    t = pd.DataFrame(rows)
    return t[[c for c in cols if c in t.columns]] if len(t) else t

def save(name, t):
    t.to_csv(OUT_DIR / f"{name}.csv", index=False)
    return t

# a statistic for the slope of Δ against log L (registered for this session only)
def _slope_fn(xs):
    x = np.log(np.asarray(xs, float))
    def f(a):
        M = np.stack([A4._m(c) for c in a], 1)
        xc = x - x.mean()
        return (M - M.mean(1, keepdims=True)) @ xc / (xc @ xc)
    return f
"""

LOAD = r"""
DF, TAGS = load_records()
have = DF.groupby(["arm", "suite", "g", "L"]).size().rename("records")
want = TAGS.groupby(["arm", "suite", "g", "L"]).size().rename("expected")
INV = pd.concat([have, want], axis=1).fillna(0).astype(int).reset_index()
display(INV)
save("inventory", INV)
"""

POWER = r"""
# ---- §4d gate 5: power from the existing flights (no v6 flight needed) ----
from scipy import stats
D_full = cube("r0_nojepa") - cube("R0")                      # the JEPA edge per (seed, atmosphere, case)
r = compare_cubes("power: r0_nojepa - R0 (stored, 4.5 g)", cube("r0_nojepa"), cube("R0"))
se = (r["ci_hi"] - r["ci_lo"]) / (2 * 1.959964) if np.isfinite(r["ci_hi"]) else np.nan
z = 1.959964 + 0.841621                                      # two-sided 5%, power 80%
seed_means = np.array([np.nanmean(D_full[i]) for i in range(D_full.shape[0])])
sd_seed = float(np.std(seed_means, ddof=1)) if len(seed_means) > 1 else np.nan
n_s = len(seed_means)
tq = float(stats.t.ppf(0.975, n_s - 1) + stats.t.ppf(0.80, n_s - 1)) if n_s > 1 else np.nan
POWER_T = pd.DataFrame([
    {"quantity": "current edge Δ(full), log miss", "value": r["diff"], "note": f"95% CI [{r['ci_lo']:+.3f}, {r['ci_hi']:+.3f}], {r['n_pairs']}/{r['n_expected']} pairs"},
    {"quantity": "SE of Δ at one level (clustered bootstrap)", "value": se, "note": "seeds, then entry cases"},
    {"quantity": "MDE of Δ at one level (80% power)", "value": z * se, "note": "2.80 x SE"},
    {"quantity": "MDE of Δ(6) - Δ(full) (80% power)", "value": z * se * math.sqrt(2), "note": "the two levels taken as independent (conservative)"},
    {"quantity": "MDE of Δ(6) - Δ(full), seed level (t, 5 seeds)", "value": tq * sd_seed * math.sqrt(2) / math.sqrt(n_s) if n_s > 1 else np.nan,
     "note": f"per-seed SD of Δ {sd_seed:.3f}; the 4-of-5 rule needs the seeds to agree"},
    {"quantity": "half the current effect (plan: 0.164 / 2)", "value": EFFECT / 2, "note": "the plan's threshold"},
])
display(save("power_check", POWER_T))
mde = z * se * math.sqrt(2)
print(f"POWER: the smallest detectable change in the edge between two levels is {mde:.3f} (log miss) "
      + ("BELOW" if mde < EFFECT / 2 else "ABOVE") + f" half the current effect ({EFFECT / 2:.3f}). "
      + ("Reported only: the GPU notebook can run as designed." if mde < EFFECT / 2 else
         "Reported, not a gate: the plan says to tell you before spending L4 time (fewer levels with more seeds is the "
         "plan's alternative; your call)."))
"""

PART_A = r"""
# ---- Part A (§4): objective or recipe? r0_staged against R0 and r0_nojepa ----
A = []
A.append(compare("A256: r0_staged - R0", (S6.STAGED,), ("R0",)))
A.append(compare("A256: r0_staged - r0_nojepa", (S6.STAGED,), ("r0_nojepa",)))
A.append(compare("A256: r0_nojepa - R0 (the edge)", ("r0_nojepa",), ("R0",)))
for suite in ("AS1", "DS1"):
    for other in ("R0", "r0_nojepa"):
        A.append(compare(f"{suite}: r0_staged - {other} (landing)", (S6.STAGED,), (other,), "success", suite=suite))
        A.append(compare(f"{suite}: r0_staged - {other}", (S6.STAGED,), (other,), suite=suite))
TA = table(A)
TA["equivalent_±0.15"] = [equivalent(r) if r["metric"] == "log miss" else None for r in A]
display(save("partA_comparisons", TA))

def reading_a256(vs_r0, vs_nj):
    if vs_r0["status"] != "decided" or vs_nj["status"] != "decided":
        return "pending", "flights missing", ""
    if covers(vs_nj) and sig(vs_r0, +1):
        return ("r0_staged ≈ r0_nojepa, worse than R0", "the JEPA loss gives the precision",
                "\"the JEPA objective\" becomes allowed for the precision claim")
    if covers(vs_r0) and sig(vs_nj, -1):
        return ("r0_staged ≈ R0", "freezing and retraining the prober gives the precision, not JEPA",
                "\"the edge comes from two-stage training, not the objective\"")
    return ("in between, or seeds disagree", "inconclusive", "keep \"JEPA training (the objective with its frozen encoder)\"")

def reading_as1(vs_r0, vs_nj):                       # landing rate (success@5km, pp); higher is better
    if vs_r0["status"] != "decided" or vs_nj["status"] != "decided":
        return "pending", "flights missing", ""
    if covers(vs_r0) and sig(vs_nj, -1):
        return ("r0_staged lands like R0 (low)", "the schedule causes the brittleness",
                "\"the frozen-encoder recipe, not the JEPA loss, is brittle\"")
    if covers(vs_nj) and sig(vs_r0, +1):
        return ("r0_staged lands like r0_nojepa (high)", "the JEPA loss causes the brittleness",
                "\"JEPA-trained latents are brittle under aero mismatch\"")
    return ("in between, or seeds disagree", "inconclusive", "keep \"JEPA training (the objective with its frozen encoder)\"")

DA = pd.DataFrame([dict(zip(("question", "result", "reading", "paper wording"), (q,) + f))
                   for q, f in (("A256 precision", reading_a256(A[0], A[1])),
                                ("AS1 landing", reading_as1(A[3], A[5])))])
display(Markdown("**Decision table, part A.** ≈: the 95% CI of the paired difference covers 0. Worse / better: it "
                 "excludes 0 and holds in at least 4 of 5 seeds (AS1/DS1: training-seed groups, case mod 5). A row "
                 "needs both halves; otherwise inconclusive. Exploratory (added after the preregistration)."))
display(save("partA_decision", DA))
"""

PART_B = r"""
# ---- Part B (§4b): the g-limit sweep ----
GS = sorted(set(CFG.g_limits) | {4.5}, reverse=True)          # 8, 4.5, 3.5
B = []
for arm in ("r0_nojepa",) + tuple(a for a in S6.GSWEEP_SECONDARY):
    for g in GS:
        B.append({**compare(f"Δ({g:g} g): {arm} - R0", (arm, g), ("R0", g)), "arm": arm, "g": g})
TB = table(B, ("comparison", "diff", "ci_lo", "ci_hi", "seeds_holding", "n_pairs", "n_expected", "status"))
display(save("partB_delta", TB))
lo_g, hi_g = min(CFG.g_limits), max(CFG.g_limits)
INTER = []
for arm in ("r0_nojepa",) + tuple(S6.GSWEEP_SECONDARY):
    D_lo = cube(arm, lo_g) - cube("R0", lo_g)
    D_hi = cube(arm, hi_g) - cube("R0", hi_g)
    INTER.append({**compare_cubes(f"Δ({lo_g:g} g) - Δ({hi_g:g} g): {arm}", D_lo, D_hi), "arm": arm,
                  "primary": arm == "r0_nojepa"})
TI = table(INTER)
display(save("partB_interaction", TI))

def constraint_rows():
    rows = []
    for arm in S6.GSWEEP_PRIMARY + S6.GSWEEP_SECONDARY:
        for g in GS:
            d = DF[(DF.arm == arm) & (DF.g == g) & (DF.L == _lvl(arm)) & (DF.suite == "A256")]
            if d.empty:
                continue
            pk = pd.to_numeric(d.peak_g, errors="coerce")
            rows.append({"arm": arm, "g": g, "flights": len(d), "success_5km": d.success_5km.mean(),
                         "mean_log_miss": d.log_miss.mean(), "median_miss_km": pd.to_numeric(d.miss_km).median(),
                         "mean_peak_g": pk.mean(), "p95_peak_g": pk.quantile(0.95),
                         "frac_over_limit_0.1g": float((pk > g + 0.1).mean())})
    return pd.DataFrame(rows)

TC = constraint_rows()
display(save("partB_constraints", TC))
prim = INTER[0]
per_g = {r["g"]: r for r in B if r["arm"] == "r0_nojepa"}
floor = (not TC.empty and set(S6.GSWEEP_PRIMARY + S6.GSWEEP_SECONDARY) <= set(TC[TC.g == lo_g].arm)
         and bool((TC[TC.g == lo_g].success_5km <= FLOOR_SUCCESS).all()))
signs = {g: np.sign(r["diff"]) for g, r in per_g.items() if np.isfinite(r["diff"])}
if INVALID_B:
    rb = ("phase 4 invalid", "the limit does not act on mppi_filtered (design failure)", "left out of the analysis")
elif prim["status"] != "decided" or any(r["status"] != "decided" for r in per_g.values()):
    rb = ("pending", "flights missing", "")
elif floor:
    rb = (f"every arm, classical included, collapses at {lo_g:g} g", "floor effect",
          f"report {lo_g:g} g as infeasible for this suite; use 4.5 and {hi_g:g} g only")
elif sig(prim, -1):
    rb = ("Δ shrinks as the limit tightens (CI excludes 0)", "the tighter the constraint, the less the JEPA objective matters",
          "\"under tighter load limits, the JEPA objective's edge shrinks\" (exploratory)")
elif sig(prim, +1):
    rb = ("Δ grows as the limit tightens", "the opposite of the framing", "report it plainly; drop any \"restrictive\" language")
elif covers(prim) and len(set(signs.values())) == 1:
    rb = ("the interaction's CI covers 0, and Δ keeps its sign at every limit", "the JEPA result does not depend on the limit",
          f"\"the result holds across g limits from {lo_g:g} to {hi_g:g} g\" (a robustness line, not a claim about restrictiveness)")
else:
    rb = ("the interaction is not decided and Δ changes sign", "inconclusive", "report Δ per limit without a claim")
DB = pd.DataFrame([dict(zip(("result", "reading", "paper wording"), rb))])
display(Markdown(f"**Decision table, part B.** Primary contrast Δ({lo_g:g} g) − Δ({hi_g:g} g) for `r0_nojepa`; Δ(g) = "
                 "log miss of the no-JEPA arm − R0's (positive: JEPA better). Shrinks / grows: the contrast's CI "
                 f"excludes 0 and it holds in 4 of 5 seeds. Floor: every arm's success@5km at {lo_g:g} g ≤ "
                 f"{FLOOR_SUCCESS:.0%} (this notebook's reading of \"collapses\")."))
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
# ---- Part D (§4d): how far the world model must predict ----
LV = list(CFG.horizon_levels) + [K]
def lvl_name(L):
    return "full" if L == K else str(L)
def valid(arm, L):
    return L == K or f"{arm}@L{L}" not in INVALID_LEVELS

D_ = []
for L in LV:
    ok = valid("R0", L) and valid("r0_nojepa", L)
    r = compare(f"Δ(L={lvl_name(L)}): r0_nojepa - R0", ("r0_nojepa", 4.5, L), ("R0", 4.5, L))
    D_.append({**r, "L": L, "valid": ok, **({} if ok else {"status": "invalid level"})})
TD = table(D_, ("comparison", "diff", "ci_lo", "ci_hi", "seeds_holding", "n_pairs", "n_expected", "status"))
display(save("partD_delta", TD))
L0 = min(CFG.horizon_levels)
D_short = cube("r0_nojepa", 4.5, L0) - cube("R0", 4.5, L0)
D_long = cube("r0_nojepa", 4.5, K) - cube("R0", 4.5, K)
prim_d = compare_cubes(f"Δ({L0}) - Δ(full)", D_short, D_long)
okL = [L for L in LV if valid("R0", L) and valid("r0_nojepa", L)]
A4.FNS["v6_slope"] = _slope_fn(okL)
cubes = [cube("r0_nojepa", 4.5, L) - cube("R0", 4.5, L) for L in okL]
complete = all(np.isfinite(c).all() for c in cubes)
sl = CB.run(cubes, "v6_slope", None, 7) if len(okL) >= 2 else {"diff": np.nan, "ci_lo": np.nan, "ci_hi": np.nan}
display(save("partD_primary", pd.DataFrame([{**{k: prim_d[k] for k in ("comparison", "diff", "ci_lo", "ci_hi", "seeds_holding", "status")}},
                                            {"comparison": f"slope of Δ against log L (L = {okL})", "diff": sl["diff"],
                                             "ci_lo": sl["ci_lo"], "ci_hi": sl["ci_hi"], "seeds_holding": "",
                                             "status": "decided" if complete else "pending"}])))
G_ = []
for arm in S6.HORIZON_PRIMARY + S6.HORIZON_SECONDARY:
    for L in LV:
        r = compare(f"gain over mppi_filtered: {arm} at L={lvl_name(L)}", ("mppi_filtered", 4.5, L_FILTERED), (arm, 4.5, L))
        G_.append({**r, "arm": arm, "L": L, "valid": valid(arm, L)})
TG = table(G_)
TG["equivalent_±0.15"] = [equivalent(r) for r in G_]
display(save("partD_gain_over_filtered", TG))
PT = (DF[(DF.suite == "A256") & (DF.g == 4.5) & DF.arm.isin(S6.HORIZON_PRIMARY + S6.HORIZON_SECONDARY + ("mppi_filtered",))]
      .groupby(["arm", "L"]).agg(flights=("path", "size"), plan_ms_mean=("plan_ms_mean", "mean"),
                                 nocross_rows=("v6_nocross_rows", "sum"), nocross_samples=("v6_nocross_samples", "sum"))
      .reset_index())
PT["nocross_share"] = PT.nocross_samples / PT.nocross_rows.replace(0, np.nan)
display(save("partD_planning_time", PT))
floor_d = [r for r in G_ if r["L"] == L0]
if prim_d["status"] != "decided":
    rd = ("pending", "flights missing", "")
elif not (valid("R0", L0) and valid("r0_nojepa", L0)):
    rd = (f"L = {L0} invalid (blind planning)", "the design failed at that level", "the level is dropped")
elif floor_d and all(equivalent(r) for r in floor_d):
    rd = (f"every hybrid ≈ mppi_filtered at L = {L0}", f"{L0 * 5} s of learned prediction carries no signal (floor)",
          f"use L ≥ {sorted(CFG.horizon_levels)[1]} only")
elif sig(prim_d, +1):
    rd = (f"Δ({L0}) > Δ(full), CI excludes 0", "JEPA's edge is a short-lookahead one that shrinks as the model predicts further",
          "\"long-horizon\" is earned: \"the JEPA objective's edge shrinks as the prediction horizon grows\"")
elif sig(prim_d, -1):
    rd = (f"Δ(full) > Δ({L0}), CI excludes 0", "JEPA helps more the further it predicts", "contradicts the framing: report it and reframe")
elif covers(prim_d) and len({np.sign(r["diff"]) for r in D_ if r["valid"] and np.isfinite(r["diff"])}) == 1:
    rd = ("CI covers 0, and Δ keeps its sign at every L", "the edge does not depend on horizon",
          "keep \"long-horizon\" only as a description of the task, never as an explanation")
else:
    rd = ("not decided and Δ changes sign", "inconclusive", "report Δ(L) without a claim")
DD = pd.DataFrame([dict(zip(("result", "reading", "paper wording"), rd))])
display(Markdown(f"**Decision table, part D.** Δ(L) = log miss of `r0_nojepa` − R0's at each L (positive: JEPA better); "
                 f"primary contrast Δ({L0}) − Δ(full), CI excluding 0 and 4 of 5 seeds. Floor: every hybrid's gain "
                 f"over `mppi_filtered` at L = {L0} equivalent to 0 (90% CI inside ±{EQUIV_LOG}). Levels marked invalid "
                 "by the GPU notebook (blind planning) are left out."))
display(save("partD_decision", DD))
"""

MECH = r"""
# ---- Part D mechanism: open-loop footprint error at each lead time vs closed-loop log miss at that L ----
from scipy import stats
rows = []
for arm in CFG.open_loop_arms:
    for s in SEEDS:
        p = R.L.open_loop / f"footprint_{arm}_seed{s}.csv"
        if p.exists():
            f = pd.read_csv(p)
            f["arm"], f["seed"] = arm, s
            rows.append(f)
OL = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
if OL.empty:
    print("no open-loop CSV yet (phase 8)")
else:
    ol = (OL.assign(lead=np.where(OL["lead"] == "full", "full", (OL.ttg_s / 5).round().astype(int).astype(str)))
          .groupby(["arm", "lead"]).err_km.median().rename("open_loop_median_err_km").reset_index())
    cl = (DF[(DF.suite == "A256") & (DF.g == 4.5) & DF.arm.isin(CFG.open_loop_arms)].assign(lead=lambda d: d.L.map(lvl_name))
          .groupby(["arm", "lead"]).log_miss.mean().rename("closed_loop_mean_log_miss").reset_index())
    M = ol.merge(cl, on=["arm", "lead"], how="left")
    display(save("partD_mechanism", M))
    for lead in sorted(set(M.lead)):
        m = M[(M.lead == lead)].dropna()
        if len(m) >= 3:
            rho = stats.spearmanr(m.open_loop_median_err_km, m.closed_loop_mean_log_miss).correlation
            print(f"lead {lead}: Spearman rho = {rho:+.2f} across {len(m)} models")
"""

SUMMARY = r"""
# ---- one summary file for the paper's ledger (OUT_DIR/v6_summary.md) ----
lines = [f"# ReEntryJEPA v6 analysis ({MODE}), {time.strftime('%Y-%m-%d %H:%M')}", "",
         f"Drive: {DRIVE}; v6 phases: " + ", ".join(f"{ph}={'todo' if PH[ph] is None else PH[ph].get('status')}" for ph, _ in S6.PHASES), ""]
for name, t in (("Power check", POWER_T), ("Part A", DA), ("Part B", DB), ("Part D", DD)):
    lines += [f"## {name}", "", t.to_markdown(index=False) if hasattr(t, "to_markdown") else t.to_string(), ""]
try:
    txt = "\n".join(lines)
except Exception as e:
    txt = f"summary failed: {e}"
(OUT_DIR / "v6_summary.md").write_text(txt, encoding="utf-8")
print(f"tables and v6_summary.md in {OUT_DIR}")
"""

CELLS = [
    ("md", INTRO),
    ("md", "## 0. Settings\n\nNothing needs editing. `AUTO_DISCONNECT = False` keeps a Colab runtime (it only matters "
           "in Colab; on the laptop there is nothing to release)."),
    ("code", SETTINGS),
    ("md", "## 1. Setup\n\nFinds the repository, opens the study folders read only (nothing is created on Drive), and "
           "reads the GPU notebook's phase markers (`00_study/phases/`): an invalid phase or level is left out below."),
    ("code", SETUP_HEAD + AUTO_DISCONNECT_LOCAL + SETUP_TAIL),
    ("md", "## 2. The flights\n\nEvery record v6 pairs, by arm, suite, load limit and horizon level, read once from Drive "
           "(then from `OUT_DIR/records.csv`), against the number expected."),
    ("code", LOAD),
    ("md", "## 3. Power check (§4d, before any v6 flight)\n\nThe smallest change in the JEPA edge between two horizon "
           "levels that the 5-seed design detects with 80% power, from the stored R0 and `r0_nojepa` flights, against half "
           "the current effect. Reported, not a gate: if it is above, the plan says to tell you before spending L4 time."),
    ("code", POWER),
    ("md", "## 4. Part A: objective or recipe? (§4)\n\n`r0_staged` (no JEPA loss, R0's two-stage schedule) against R0 "
           "(only the stage-1 loss differs) and `r0_nojepa` (only the freeze-and-retrain step differs)."),
    ("code", PART_A),
    ("md", "## 5. Part B: the g-limit sweep (§4b)\n\nΔ(g) per limit, the interaction, and the constraint metrics that "
           "show the limit changed behaviour (mean and 95th-percentile peak g, share of flights over the limit + 0.1 g)."),
    ("code", PART_B),
    ("md", "## 6. Part C1: heating under the true air (§4c)\n\nThe simulator's own heating correlations under each "
           "flight's true density, for `r0_staged` and the g sweep (the 4.5 g flights of v4 and v5 for pairing). "
           "Resumable: flights already in the CSV are skipped."),
    ("code", PART_C),
    ("md", "## 7. Part D: the horizon levels (§4d)\n\nΔ(L), the primary contrast, the slope against log L, each learned "
           "model's gain over physics alone, and the planning time and no-cross share per level."),
    ("code", PART_D),
    ("md", "## 8. Part D mechanism: open loop against closed loop\n\nDoes a model that predicts better at lead time L "
           "also plan better at L? (phase 8's footprint CSVs)."),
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
