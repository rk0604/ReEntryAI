"""
jepa/heat_true_air.py

Stagnation heating recomputed offline under each flight's TRUE air (jepa/plan_v6.md, section 4c, measure C1).

Why. The simulator's heating model reads the atmosphere table only (math_3d.nominal_heating_envelope_from_state).
A256's density scale reaches the forces through the reference area (data.apply_domain), and DS1's profile is
applied inside the aero function, so neither reaches the logged heat rate (simulator_fidelity_audit.md, 4.5). The
logged heat numbers are therefore the heating of each trajectory under the table air, not under the air flown.

What. Every flight's 1 Hz telemetry has altitude and speed. This module recomputes the stagnation heat rate with
the simulator's own correlations (constants.HeatShield: Sutton-Graves convective plus Tauber-Sutton radiative with
Tauber-Wakefield coupling, nose radius constants.HEAT_SHIELD_NOSE_RADIUS_M), once with the table density (which
must reproduce the logged heat rate: the check that the recomputation is the simulator's) and once with the true
density = table density x density_scale x DS1 profile factor(h).

It changes nothing that is flown and imports no simulator code it modifies. It reads flight records from Drive
(read only) and writes only to a local output folder chosen by the caller.

    stagnation_qdot          vectorized constants.HeatShield.qdot_total_stag (W/m^2)
    simulator_qdot           the simulator's own scalar path, for the self-check
    table_density            the flights' atmosphere table (rl_env builds it with these defaults)
    density_factor           true / table density of one flight at each altitude
    flight_heating           one flight's recomputed peak heat rate and heat load, table and true air
    index_flights            the (study, json, npz) triples to process
    run                      process the index, resumable through a local CSV
    paired                   paired no-JEPA / JEPA ratios with the study's seed-then-case bootstrap
"""

from __future__ import annotations

import json
import math
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

import AtmosphereModel
import constants
import math_3d

# ----------------------------------------------------------------------------------------------------------------
# Heating: the simulator's correlations, vectorized
# ----------------------------------------------------------------------------------------------------------------
_FV = np.asarray(constants.TAUBER_SUTTON_FV_EARTH, dtype=np.float64)


def stagnation_qdot(rho, V) -> np.ndarray:
    """Total stagnation heat rate in W/m^2, element-wise: constants.HeatShield's stagnation_qdot (Sutton-Graves)
    plus _radiative_qdot_scalar (Tauber-Sutton with Tauber-Wakefield coupling), for array inputs. f(V) is the same
    clamped linear interpolation as HeatShield._f_of_V (np.interp clamps at both ends exactly as it does)."""
    rho = np.maximum(np.asarray(rho, dtype=np.float64), 0.0)
    V = np.maximum(np.asarray(V, dtype=np.float64), 0.0)
    rn = float(constants.HEAT_SHIELD_NOSE_RADIUS_M)
    conv = constants.SUTTON_GRAVES_K_EARTH * np.sqrt(rho / rn) * V ** 3
    f = np.interp(V, _FV[:, 0], _FV[:, 1])
    q_unc = (constants.TAUBER_SUTTON_C_EARTH * rn ** constants.TAUBER_SUTTON_A_EARTH
             * rho ** constants.TAUBER_SUTTON_B_EARTH * f * constants.TAUBER_SUTTON_WCM2_TO_WM2)
    flux = 0.5 * rho * V ** 3
    ok = (rho > 0.0) & (V > 0.0) & (q_unc > 0.0) & (flux > 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        rad = np.where(ok, q_unc / (1.0 + constants.TAUBER_WAKEFIELD_GAMMA_EARTH * q_unc / np.where(ok, flux, 1.0))
                       ** 0.7, 0.0)
    return conv + rad


_HS = None


def simulator_qdot(rho: float, V: float) -> float:
    """The simulator's own scalar stagnation heat rate (W/m^2), as rl_env logs it (qdot_total_stag.hi)."""
    global _HS
    if _HS is None:
        _HS = math_3d.make_interval_heat_shield()
    return float((_HS.stagnation_qdot(float(rho), float(V)) + _HS.radiative_qdot(float(rho), float(V))).hi)


# ----------------------------------------------------------------------------------------------------------------
# Density
# ----------------------------------------------------------------------------------------------------------------
def _table() -> dict:
    """The flights' atmosphere table. rl_env.OrionEntryEnv builds it with build_atmosphere_table()'s defaults
    (fast_atmosphere=True), so the same call reproduces it."""
    if not AtmosphereModel.atmosphere_table_active():
        AtmosphereModel.build_atmosphere_table()
    return AtmosphereModel._ATM_TABLE


def table_density(h_m) -> np.ndarray:
    """AtmosphereModel.get_atmosphere_state's table density (kg/m^3) at each altitude, vectorized."""
    tbl = _table()
    h = np.minimum(np.maximum(np.asarray(h_m, dtype=np.float64), 0.0), tbl["alt_max"])
    return np.exp(np.interp(h, tbl["alt"], tbl["log_rho"]))


def _num(x) -> Optional[float]:
    """A finite float, or None for a missing, empty or NaN value."""
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def density_factor(rec: dict, h_m) -> np.ndarray:
    """True / table density at each altitude for one flight record: dom_density_scale (A256's atmospheres) times the
    DS1 profile factor (dom_density_profile_id), which math_3d.density_profile_factor applies as a clamped linear
    interpolation in altitude, the same as np.interp."""
    h = np.maximum(np.asarray(h_m, dtype=np.float64), 0.0)
    scale = _num(rec.get("dom_density_scale"))
    f = np.full_like(h, 1.0 if scale is None else scale)
    pid = _num(rec.get("dom_density_profile_id"))
    if pid is not None and pid > 0:
        from jepa.benchmark_v5 import ds1_profile
        prof = ds1_profile(pid)
        f = f * np.interp(h, np.asarray(prof["alt_m"], float), np.asarray(prof["factor"], float))
    return f


# ----------------------------------------------------------------------------------------------------------------
# One flight
# ----------------------------------------------------------------------------------------------------------------
def _load(q: np.ndarray, t: np.ndarray) -> float:
    """Heat load in MJ/m^2 from a MW/m^2 series: fly_v3.flight_summary's trapezoid."""
    return float(((q[1:] + q[:-1]) * 0.5 * np.diff(t)).sum())


KEEP = ("flight_id", "controller", "arm", "suite", "stage", "seed", "train_seed", "case", "atmosphere", "outcome",
        "miss_km", "success_5km", "peak_g", "peak_qdot_MWm2", "heat_load_MJm2", "dom_density_scale",
        "dom_density_profile_id", "dom_aero_schedule_id", "dom_lift_scale",
        "load", "g_limit", "v6_horizon_L")             # v6 (plan_v6 5): the g-limit sweep and the horizon levels


def flight_heating(rec: dict, tel) -> dict:
    """Recomputed heating of one flight. tel: a mapping with t_s, h_m, V_mps and qdot_MWm2 (1 Hz telemetry)."""
    t = np.asarray(tel["t_s"], np.float64)
    h = np.asarray(tel["h_m"], np.float64)
    V = np.asarray(tel["V_mps"], np.float64)
    logged = np.asarray(tel["qdot_MWm2"], np.float64)
    rho_tab = table_density(h)
    fac = density_factor(rec, h)
    q_tab = stagnation_qdot(rho_tab, V) / 1e6
    q_true = stagnation_qdot(rho_tab * fac, V) / 1e6
    peak_logged = float(logged.max()) if logged.size else float("nan")
    err = float(np.abs(q_tab - logged).max() / peak_logged) if logged.size and peak_logged > 0 else float("nan")
    out = {k: rec.get(k) for k in KEEP}
    out.update({
        "peak_qdot_table": float(q_tab.max()), "heat_load_table": _load(q_tab, t),
        "peak_qdot_true": float(q_true.max()), "heat_load_true": _load(q_true, t),
        "peak_qdot_tel": peak_logged, "heat_load_tel": _load(logged, t),
        "recompute_max_rel_err": err,
        "density_factor_at_peak": float(fac[int(np.argmax(q_true))]) if q_true.size else float("nan"),
        "telemetry_rows": int(t.size),
    })
    return out


# ----------------------------------------------------------------------------------------------------------------
# Index and run
# ----------------------------------------------------------------------------------------------------------------
def index_flights(drive: Path, select: Dict[str, Dict[str, Sequence[str]]], limit_per_arm: Optional[int] = None,
                  log: Callable = print) -> List[Tuple[str, str, Path, Path]]:
    """(study, suite, json, npz) for every selected flight.

    select: {study: {suite: [arm folder, ...]}} with study "v5" (ReEntryAI_jepa_v5/04_flights/results/<suite>/<arm>),
    "v6" (ReEntryAI_jepa_v6/04_flights/results/<suite>/<arm>, the same layout; an arm folder may name a sub-folder,
    e.g. "R0/8g" for one g limit of the sweep) or "v4" (ReEntryAI_jepa_v4/04_flights/results/<arm>, all of it A256).
    A missing folder is reported and skipped, so arms that have not flown yet can stay in the list."""
    roots = {"v5": Path(drive) / "ReEntryAI_jepa_v5" / "04_flights",
             "v6": Path(drive) / "ReEntryAI_jepa_v6" / "04_flights",
             "v4": Path(drive) / "ReEntryAI_jepa_v4" / "04_flights"}
    out = []
    for study, suites in select.items():
        for suite, arms in suites.items():
            for arm in arms:
                d = roots[study] / "results" / (arm if study == "v4" else f"{suite}/{arm}")
                if not d.is_dir():
                    log(f"  skip (not on Drive yet): {study} {suite} {arm}")
                    continue
                files = sorted(d.rglob("*.json"))
                if limit_per_arm:
                    files = files[:int(limit_per_arm)]
                for j in files:
                    rel = j.relative_to(roots[study] / "results")
                    out.append((study, suite, j, roots[study] / "telemetry" / rel.with_suffix(".npz")))
                log(f"  {study:3s} {suite:5s} {arm:16s} {len(files):5d} flights")
    return out


def _one(item) -> Tuple[Optional[dict], Optional[str]]:
    study, suite, j, npz = item
    try:
        rec = json.loads(Path(j).read_text())
    except Exception as e:                                              # noqa: BLE001 (report, never stop)
        return None, f"{j}: unreadable record ({type(e).__name__})"
    if not Path(npz).exists():
        return None, f"{j}: no telemetry"
    try:
        with np.load(npz, allow_pickle=False) as z:
            tel = {k: z[k] for k in ("t_s", "h_m", "V_mps", "qdot_MWm2")}
    except Exception as e:                                              # noqa: BLE001
        return None, f"{npz}: unreadable telemetry ({type(e).__name__})"
    rec.setdefault("suite", suite)
    rec.setdefault("arm", rec.get("controller"))
    row = flight_heating(rec, tel)
    row["study"] = study
    row["suite"] = row.get("suite") or suite
    row["arm"] = row.get("arm") or row.get("controller")
    return row, None


def run(items: List[tuple], out_csv: Path, workers: int = 16, chunk: int = 500, log: Callable = print) -> pd.DataFrame:
    """Process every item not already in out_csv (keyed by study and flight_id), appending in chunks so an
    interrupted run resumes. Reading from Drive dominates, so the work runs on a thread pool."""
    out_csv = Path(out_csv)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    done = set()
    if out_csv.exists():
        prev = pd.read_csv(out_csv, usecols=["study", "flight_id"], low_memory=False)
        done = set(zip(prev.study.astype(str), prev.flight_id.astype(str)))

    def key(item):
        study, suite, j, _ = item
        root = Path(j).parents[0]
        while root.name != "results":
            root = root.parent
        rel = Path(j).relative_to(root).with_suffix("").as_posix()
        return study, rel

    todo = [it for it in items if key(it) not in done]
    log(f"{len(items)} flights selected, {len(items) - len(todo)} already done, {len(todo)} to process")
    problems, buf, n = [], [], 0
    with ThreadPoolExecutor(max_workers=max(1, int(workers))) as ex:
        futs = [ex.submit(_one, it) for it in todo]
        for f in as_completed(futs):
            row, err = f.result()
            n += 1
            if err:
                problems.append(err)
            else:
                buf.append(row)
            if len(buf) >= chunk or (n == len(todo) and buf):
                pd.DataFrame(buf).to_csv(out_csv, mode="a", header=not out_csv.exists(), index=False)
                buf = []
                log(f"  {n}/{len(todo)} processed")
    if problems:
        log(f"{len(problems)} flights skipped; first few:")
        for p in problems[:10]:
            log("   ", p)
    return pd.read_csv(out_csv, low_memory=False) if out_csv.exists() else pd.DataFrame()


# ----------------------------------------------------------------------------------------------------------------
# Paired comparisons
# ----------------------------------------------------------------------------------------------------------------
def _pair_key(df: pd.DataFrame) -> pd.DataFrame:
    d = df.copy()
    d["seed_k"] = pd.to_numeric(d["seed"], errors="coerce")
    d["case_k"] = pd.to_numeric(d["case"], errors="coerce").astype("Int64")
    d["atm_k"] = d["atmosphere"].astype(str)
    return d


def paired(df: pd.DataFrame, suite: str, jepa: str, other: str, metric: str, n_boot: int = 2000,
           rng_seed: int = 0) -> Optional[dict]:
    """other / jepa ratio of a heating metric, paired by training seed, case and atmosphere.

    Reports the median paired ratio (v3's C5 statistic) and the geometric-mean ratio exp(mean log ratio), with a 95%
    bootstrap interval that resamples training seeds, then cases within each seed (all of a case's atmospheres move
    together), as the study's analysis does, and how many seeds agree in direction with the overall
    geometric-mean ratio. None when the pair has no common flights."""
    d = _pair_key(df[df.suite == suite])
    a = d[d.arm == jepa].set_index(["seed_k", "case_k", "atm_k"])[metric]
    b = d[d.arm == other].set_index(["seed_k", "case_k", "atm_k"])[metric]
    j = pd.concat([a.rename("j"), b.rename("o")], axis=1, join="inner").dropna()
    j = j[(j.j > 0) & (j.o > 0)]
    if j.empty:
        return None
    j = j.reset_index()
    j["lr"] = np.log(j.o / j.j)
    seeds = j.seed_k.unique()
    by_seed = {s: {c: g.lr.to_numpy() for c, g in js.groupby("case_k")} for s, js in j.groupby("seed_k")}
    rng = np.random.default_rng(rng_seed)
    gm, med = [], []
    for _ in range(int(n_boot)):
        parts = []
        for s in rng.choice(seeds, size=len(seeds), replace=True):
            cases = list(by_seed[s].keys())
            for c in rng.choice(len(cases), size=len(cases), replace=True):
                parts.append(by_seed[s][cases[c]])
        x = np.concatenate(parts)
        gm.append(math.exp(x.mean()))
        med.append(math.exp(np.median(x)))
    overall = math.exp(j.lr.mean())
    seed_gm = j.groupby("seed_k").lr.mean()
    agree = int(((seed_gm > 0) == (overall > 1)).sum()) if overall != 1 else 0
    return {"suite": suite, "jepa": jepa, "other": other, "metric": metric, "n_pairs": int(len(j)),
            "n_seeds": int(len(seeds)),
            "median_ratio": math.exp(float(np.median(j.lr))), "median_lo": float(np.percentile(med, 2.5)),
            "median_hi": float(np.percentile(med, 97.5)),
            "gm_ratio": overall, "gm_lo": float(np.percentile(gm, 2.5)), "gm_hi": float(np.percentile(gm, 97.5)),
            "seeds_agree": f"{agree}/{len(seeds)}"}
