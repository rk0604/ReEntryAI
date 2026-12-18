"""
jepa/study_v6.py

The v6 "objective-or-recipe" study's plumbing (jepa/plan_v6.md sections 4-6). Everything flown or trained goes
through v5's code unchanged (study_v5's runner, queues, layout and run standard; runguard_v5's release, watchdog
and stop rules); this module only adds v6's configuration, folder, jobs, gates and phase checks.

    StudyConfigV6        v6's settings (limits, horizon levels, gate size, r0_nojepa's checkpoint root, ...); the
                         v5 and v4 settings it flies with come from StudyConfigV5 / StudyConfigV4 (smoke() for the
                         CPU smoke run) and are frozen with it
    LayoutV6             MyDrive/ReEntryAI_jepa_v6/: study_v5.LayoutV5 with the v6 guard (a write outside the v6
                         folder, or under v3, v4, v5 or the data, raises ReadOnlyViolation)
    Run                  one session's context: configs, layouts, device, workers, data loader, log
    check_inputs         phase S: every checkpoint (R0, r0_nojepa, gru_direct, mlp_direct, gru_pi; 5 seeds) loads,
                         every stored 4.5 g flight v6 pairs with is there, FNPEG's tuned settings exist
    freeze_config_v6     00_study/study_config_v6.json on first use (settings, derived settings, input checksums); a
                         later session that differs stops at Setup
    jobs                 r0_staged (part A), the g-limit sweep (part B: g_limit, amax_g for FNPEG), the horizon
                         levels (part D: hybrid model dicts, horizon_v6)
    run_jobs_v6          study_v5.run_jobs for every flight except the hybrid ones, which go through run_mppi_v6
                         (study_v5.run_mppi's queue with horizon_v6's adapter and the per-flight no-cross count)
    gates                phase 1: G1-G5 (01_checks/G<k>.json, .csv, .done)
    phase_*              phases 2-8 of plan 5b, each returning its pass / invalid / incomplete result
    run_phase            the notebook's phase wrapper: skip when done, runguard_v5.stage, .done marker, status
    status_v6            done / total per phase and arm, measured rates, hours and units left (2.33 units per
                         L4-hour); 00_study/status.json and status_history.csv
"""

from __future__ import annotations

import json
import math
import multiprocessing as mp
import os
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
import torch

from jepa import fly_v3 as F
from jepa import fly_v4 as F4
from jepa import fly_v5 as F5
from jepa import horizon_v6 as H
from jepa import models_v5 as M5
from jepa import runguard_v5 as RG
from jepa import staging_v6 as ST
from jepa import study_v3 as S
from jepa import study_v4 as S4
from jepa import study_v5 as S5
from jepa.models_v5 import fail_point

NOTEBOOK_NAME = "ReEntryAI_JEPA_v6_objective_or_recipe.ipynb"
STUDY_DIR = "ReEntryAI_jepa_v6"
BRANCH = "space-jepa6"
G = S5.G                                  # "4.5g": every flight of v5 and v4's R0
G_PRIMARY = 4.5
STAGED = ST.STAGED
E3_INPUT = ("r0_nojepa", "gru_direct", "mlp_direct", "gru_pi")
LEARNED_INPUT = ("R0",) + E3_INPUT
GSWEEP_PRIMARY = ("R0", "r0_nojepa", "mppi_filtered", "fnpeg")
GSWEEP_SECONDARY = ("gru_direct", "mlp_direct", "gru_pi", STAGED)
HORIZON_PRIMARY = ("R0", "r0_nojepa")
HORIZON_SECONDARY = ("gru_direct", STAGED)
STAGE_A, STAGE_G, STAGE_H, STAGE_GATES = "v6_A", "v6_gsweep", "v6_horizon", "v6_gates"
UNITS_PER_HOUR = dict(S5.UNITS_PER_HOUR, L4=2.33)        # the user's measured L4 rate (2026-11-28)
DEFAULT_RATES = {"mppi_v2": 600.0, "mppi_physics": 1200.0, "mppi_e3": 1000.0, "mppi_hybrid": 600.0,
                 "fnpeg": 600.0}                          # flights per L4-hour before a block measures its own
FAULT_ENV = "JEPA_V6_FAULT"               # smoke test only: "hang:<phase>" stalls before that phase (test 12)
PHASES = (("1", "gates G1-G5"), ("2", "train r0_staged"), ("3", "fly r0_staged at 4.5 g"),
          ("4", "g-limit sweep, primary"), ("5", "horizon sweep, primary"), ("6", "g-limit sweep, secondary"),
          ("7", "horizon sweep, secondary"), ("8", "open loop"))


def gname(g: float) -> str:
    return f"{g:g}g"


# ============================================================================
# Configuration
# ============================================================================
@dataclass
class StudyConfigV6:
    """v6's own settings (plan_v6.md 4, 4b, 4d, 5b). Frozen to 00_study/study_config_v6.json on first use."""
    mode: str = "full"                                   # "full" | "smoke" (CPU, tiny, numbers meaningless)
    g_limits: Tuple[float, ...] = (8.0, 3.5)             # part B, on top of the flown 4.5 g
    horizon_levels: Tuple[int, ...] = (6, 24, 48)        # part D, learned steps of 5 s (30 s, 2 min, 4 min)
    a256_cases: Optional[Tuple[int, ...]] = None         # None: v5's A256 cases (all 64)
    atmospheres: Optional[Tuple[str, ...]] = None        # None: v5's four atmospheres
    r0_nojepa_root: str = "ReEntryAI_jepa_v5/02_models/r0_nojepa"   # Drive-relative; stage 1 of r0_staged and the
                                                         # r0_nojepa flights of parts B and D
    gate_n: int = 8                                      # flights per gate and arm (G4; G1 and G3's first ones)
    g13_n: int = 32                                      # G1 and G3's flights per arm (gate_n's 8 first): 8 flights let
                                                         # one chaotic flight decide the CI (2026-12-01's phase 1)
    g2_n: int = 64                                       # G2's flights (a and b), the gate conditions first: the L = 0
                                                         # no-blind reference (audit W2, W4, 2026-11-30)
    gate_n_boot: int = 10_000                            # E0 tolerance (v4's E0b): bootstrap of the paired log miss
    e0b_agree_min: float = 0.98                          # E0b: share of flights with the same outcome
    g2b_material_log: float = 0.05                       # G2b: a 95% CI excluding 0 fails only when the mean shift in
                                                         # log miss is also larger than this (audit W4)
    gate_tol_log: float = 0.1                            # reported for G1-G3: the share of flights within this |d log miss|
    noblind_tol_pp: float = 1.0                          # phases 5/7: paired on G2's conditions, the no-cross share and
                                                         # the blind-decision share <= the L = 0 flights' + 1 pp
    open_loop_arms: Tuple[str, ...] = ("R0", STAGED, "r0_nojepa", "gru_direct")
    open_loop_lead_s: Tuple[int, ...] = (30, 120, 240)   # phase 8's footprint table: times to go (not lookaheads)
    open_loop_stride: int = 10                           # phase 8's lead-L state error: a start every 10 steps (50 s)
    staged_hours_per_seed: float = 1.0                   # the session budget's estimate (MAX_SESSION_UNITS only)
    n_boot: int = 10_000                                 # the local analysis notebook

    @staticmethod
    def smoke() -> "StudyConfigV6":
        return StudyConfigV6(mode="smoke", a256_cases=(0, 16), atmospheres=("nominal", "mismatch_high"),
                             r0_nojepa_root="ReEntryAI_jepa_v5_smoke/02_models/r0_nojepa", gate_n_boot=200, g2_n=8,
                             staged_hours_per_seed=0.01, n_boot=200)

    def cfg5(self) -> S5.StudyConfigV5:
        return S5.StudyConfigV5.smoke() if self.mode == "smoke" else S5.StudyConfigV5()

    def cfg4(self) -> S4.StudyConfigV4:
        return S4.StudyConfigV4.smoke() if self.mode == "smoke" else S4.StudyConfigV4()


# ============================================================================
# Layout
# ============================================================================
class ReadOnlyViolation(S5.ReadOnlyViolation):
    """A v6 write aimed outside the v6 study folder (or into a read-only input)."""


STAGES_V6 = {
    "00_study": "study_config_v6.json, status.json, status_history.csv, RUN_SUMMARY.txt, STOPPED.json, phases/, logs/",
    "01_checks": "gates G1-G5 (<gate>.json, .csv, .done, the gate flights' results), no-blind references",
    "02_models": "r0_staged per seed: ckpt.pt, model.json, train_log.csv, train_state.pt",
    "03_open_loop": "lead_<arm>_seed<k>.csv (state error at part D's lookaheads L, from many start times) and "
                    "footprint_<arm>_seed<k>.csv (drogue-point error from times to go, and from entry)",
    "04_flights": "one JSON + one .npz per flight: A256/r0_staged, AS1, DS1; the g sweep (<arm>/8g, 3.5g, "
                  "fnpeg@8g); the horizon levels (<arm>@L6, L24, L48)",
}


class LayoutV6(S5.LayoutV5):
    """The v6 study folder; every write goes through the v6 guard (the folder must be named ReEntryAI_jepa_v6*)."""

    def __init__(self, root, read_only: Sequence = ()):
        if not Path(root).name.startswith(STUDY_DIR):
            raise ReadOnlyViolation(f"the v6 study folder must be named {STUDY_DIR} (or {STUDY_DIR}_<mode>): {root}")
        super().__init__(root, read_only)
        self.phases = self.study / "phases"

    def make(self) -> "LayoutV6":
        super().make()
        self.guard(self.phases).mkdir(parents=True, exist_ok=True)
        return self

    def guard(self, path) -> Path:
        p = S5._norm(path)
        if not S5._inside_s(p, self._root_s):
            raise ReadOnlyViolation(f"v6 refuses to write outside its study folder: {p} (folder {self.root})")
        for ro in self._ro_s:
            if S5._inside_s(p, ro):
                raise ReadOnlyViolation(f"v6 refuses to write under the read-only input {ro}: {p}")
        return Path(path)


def roots(drive, mode: str) -> Dict[str, str]:
    """The study folders under MyDrive (smoke: the _smoke copies)."""
    sfx = "" if mode == "full" else f"_{mode}"
    d = Path(drive)
    return {"v3": str(d / f"ReEntryAI_jepa_v3{sfx}"), "v4": str(d / f"ReEntryAI_jepa_v4{sfx}"),
            "v5": str(d / f"ReEntryAI_jepa_v5{sfx}"), "v6": str(d / f"{STUDY_DIR}{sfx}"),
            "data": str(d / "ReEntryAI_jepa_data")}


# ============================================================================
# Session context
# ============================================================================
@dataclass
class Run:
    cfg: StudyConfigV6
    drive: str
    L: LayoutV6
    L3: S.Layout
    L4: S4.LayoutV4
    L5: S5.LayoutV5
    device: str = "cpu"
    cpu_workers: int = 1
    gpu_workers: int = 1
    can_gpu: bool = True
    data_fn: Optional[Callable[[], dict]] = None
    cfg5: S5.StudyConfigV5 = None
    cfg4: S4.StudyConfigV4 = None
    beta: float = 0.9
    _a256: Optional[List[dict]] = None

    def __post_init__(self):
        self.cfg5 = self.cfg.cfg5()
        self.cfg4 = self.cfg.cfg4()
        self.beta = S5.fnpeg_filter_beta(self.L5, self.cfg5)

    @property
    def seeds(self) -> Tuple[int, ...]:
        return tuple(self.cfg5.seeds)

    @property
    def nojepa_root(self) -> Path:
        return Path(self.drive) / self.cfg.r0_nojepa_root

    def a256(self) -> List[dict]:
        """The A256 conditions v6 flies: v5's, restricted to the v6 cases and atmospheres (smoke only)."""
        if self._a256 is None:
            cs = S5.conditions(self.cfg5, "A256")
            if self.cfg.a256_cases is not None:
                cs = [c for c in cs if int(c["case"]) in self.cfg.a256_cases]
            if self.cfg.atmospheres is not None:
                cs = [c for c in cs if c["atmosphere"] in self.cfg.atmospheres]
            self._a256 = cs
        return self._a256

    def data(self) -> dict:
        if self.data_fn is None:
            raise RuntimeError("no data loader configured")
        return self.data_fn()


def make_run(cfg: StudyConfigV6, drive, device="cpu", cpu_workers=1, gpu_workers=1, can_gpu=True, data_fn=None,
             data_dirs: Sequence[str] = (), make: bool = True) -> Run:
    rt = roots(drive, cfg.mode)
    L3 = S4.v3_layout(rt["v3"])
    L4 = S5.v4_layout(rt["v4"])
    if L4 is None:
        raise FileNotFoundError(f"no v4 study at {rt['v4']} (R0's checkpoints and flights)")
    L5 = S5.LayoutV5(rt["v5"], read_only=[rt["v3"], rt["v4"]])
    if not (L5.study / "study_config.json").exists():
        raise FileNotFoundError(f"no v5 study at {rt['v5']}")
    L = LayoutV6(rt["v6"], read_only=[rt["v3"], rt["v4"], rt["v5"], rt["data"]] + [d for d in data_dirs if d])
    if make:
        L.make()
    return Run(cfg, str(drive), L, L3, L4, L5, device, int(cpu_workers), int(gpu_workers), bool(can_gpu), data_fn)


# ============================================================================
# Models and jobs
# ============================================================================
def nojepa_ckpt(R: Run, seed: int) -> Optional[Path]:
    return ST.nojepa_ckpt(R.nojepa_root, seed)


def learned_model(R: Run, arm: str, seed: int) -> dict:
    """The model dict an arm flies with (fly_v5.load_adapter_v5's kinds)."""
    if arm == "R0":
        return S5.r0_model(R.L4, seed)
    if arm == "r0_nojepa":
        ck = nojepa_ckpt(R, seed) or (R.nojepa_root / f"seed_{int(seed)}" / "ckpt.pt")
        return {"kind": "v2", "ckpt": str(ck), "members": None}
    if arm == STAGED:
        return {"kind": "v2", "ckpt": str(R.L.ckpt(STAGED, seed)), "members": None}
    if arm in ("gru_direct", "mlp_direct", "gru_pi"):
        return S5.e3_model(R.L5, arm, seed)
    if arm == "mppi_filtered":
        return {"kind": "physics_filtered", "ckpt": None, "members": None, "beta": R.beta}
    raise ValueError(f"unknown arm {arm!r}")


def model_ckpt(R: Run, arm: str, seed: int) -> Optional[Path]:
    if arm == "R0":
        return R.L4.ckpt("R0", seed)
    if arm == "r0_nojepa":
        return nojepa_ckpt(R, seed)
    if arm == STAGED:
        return R.L.ckpt(STAGED, seed)
    return S5.e3_ckpt(R.L5, arm, seed)


def same_ckpt_as_v5(R: Run, arm: str) -> dict:
    """G1: is each seed's checkpoint the file v5 (v4 for R0) flew? v5 recorded no checkpoint hash, so per seed: (1) the
    path v6 loads is the path in the job v5 built for the stored flights (catches a learning-rate fallback run picked
    differently), and (2) the file has not been written since the first stored A256 flight of that seed (its
    modification time is earlier than every stored result file's). The SHA-256 is recorded for later sessions."""
    seeds, bad, notes = {}, [], []
    for s in R.seeds:
        c = R.a256()[0]
        mine = learned_model(R, arm, s).get("ckpt")
        theirs = stored_job(R, arm, c, s)["model"].get("ckpt")
        norm = (lambda x: os.path.normcase(os.path.abspath(str(x))) if x else None)
        same_path = bool(mine) and norm(mine) == norm(theirs)
        exists = bool(mine) and os.path.exists(mine)
        mt = os.path.getmtime(mine) if exists else float("nan")
        firsts = [os.path.getmtime(p) for p in (stored_paths(R, arm, stored_job(R, arm, cc, s))[0] for cc in R.a256())
                  if p.exists()]
        first = min(firsts) if firsts else float("nan")
        unchanged = bool(exists and firsts and mt <= first)
        seeds[int(s)] = {"ckpt": mine, "v5_job_ckpt": theirs, "same_path": same_path, "exists": exists,
                         "ckpt_mtime": time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(mt)) if exists else None,
                         "first_stored_flight": time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(first))
                         if firsts else None, "stored_flights": len(firsts),
                         "unchanged_since_flown": unchanged, "sha256": ST.file_sha256(mine) if exists else None,
                         "pass": bool(same_path and unchanged)}
        if not seeds[int(s)]["pass"]:
            bad.append(int(s))
            notes.append(f"seed {s}: " + ("other path than v5's job" if not same_path else
                                          "missing" if not exists else "written after v5 flew it"))
    return {"pass": not bad, "seeds": seeds, "failed_seeds": bad,
            "note": "; ".join(notes) if notes else f"{len(seeds)} seeds: v5's path, unchanged since v5's first flight"}


def staged_jobs(R: Run) -> List[dict]:
    """Phase 3: r0_staged on A256 (5 seeds, v6's conditions) and AS1/DS1 (training seed case mod 5, E3_robust's)."""
    jobs = [S5.mppi_job(R.cfg5, c, STAGED, G, G_PRIMARY, s, learned_model(R, STAGED, s), STAGE_A)
            for s in R.seeds for c in R.a256()]
    for suite in ("AS1", "DS1"):
        for c in S5.conditions(R.cfg5, suite):
            sd = S5.orb1_seed(R.cfg5, c)
            jobs.append(S5.mppi_job(R.cfg5, c, STAGED, G, G_PRIMARY, sd, learned_model(R, STAGED, sd), STAGE_A))
    return jobs


def job_45(R: Run, cond: dict, arm: str, seed: Optional[int], stage: str) -> dict:
    """The 4.5 g job of an arm as v5 builds it (mppi_filtered and FNPEG through study_v5.arm_job, with its tuned
    settings; the learned arms through study_v5.mppi_job with the model they fly)."""
    if arm in ("fnpeg", "mppi_filtered"):
        return S5.arm_job(R.cfg5, R.L5, R.L3, cond, arm, stage, seed)
    return S5.mppi_job(R.cfg5, cond, arm, G, R.cfg5.g_primary, int(seed), learned_model(R, arm, seed), stage)


def gsweep_job(R: Run, cond: dict, arm: str, g: float, seed: Optional[int] = None, stage: str = STAGE_G) -> dict:
    """One flight of the g-limit sweep: the arm's 4.5 g job with only the load limit changed. MPPI arms: g_limit
    (job and planner settings; the load label names the folder); FNPEG: amax_g of its tuned law (controller
    fnpeg@<g>, since a deterministic flight id has no load). The noise seeds stay the 4.5 g flight's (paired)."""
    j = job_45(R, cond, arm, seed, stage)
    if arm == "fnpeg":
        j["model"] = {**j["model"], "cfg": {**j["model"]["cfg"], "amax_g": float(g)}}
        j["controller"] = f"fnpeg@{gname(g)}"
        return j
    j["load"] = gname(g)
    j["g_limit"] = float(g)
    j["mppi"] = {**j["mppi"], "g_limit": float(g)}
    return j


def gsweep_jobs(R: Run, arms: Sequence[str], g: float) -> List[dict]:
    out = []
    for arm in arms:
        if arm == "fnpeg":
            out += [gsweep_job(R, c, arm, g) for c in R.a256()]
        else:
            out += [gsweep_job(R, c, arm, g, s) for s in R.seeds for c in R.a256()]
    return out


def hybrid_model(R: Run, arm: str, seed: int, L_steps: int) -> dict:
    lm = learned_model(R, arm, seed)
    return {"kind": "hybrid", "ckpt": lm["ckpt"], "members": lm.get("members"), "learned": lm, "L": int(L_steps),
            "beta": R.beta}


def horizon_job(R: Run, cond: dict, arm: str, L_steps: int, seed: int, controller: Optional[str] = None,
                stage: str = STAGE_H) -> dict:
    return S5.mppi_job(R.cfg5, cond, controller or f"{arm}@L{int(L_steps)}", G, G_PRIMARY, int(seed),
                       hybrid_model(R, arm, seed, L_steps), stage)


def horizon_jobs(R: Run, arms: Sequence[str], L_steps: int) -> List[dict]:
    return [horizon_job(R, c, a, L_steps, s) for a in arms for s in R.seeds for c in R.a256()]


def stored_job(R: Run, arm: str, cond: dict, seed: Optional[int]) -> dict:
    """The job of a stored 4.5 g flight as v5 built it (v4's R0: the same fields, its record in v4's folder)."""
    if arm == "R0":
        return S5.mppi_job(R.cfg5, cond, "R0", G, G_PRIMARY, int(seed), S5.r0_model(R.L4, seed), "E3")
    if arm in E3_INPUT:
        return S5.arm_job(R.cfg5, R.L5, R.L3, cond, arm, "E3", seed)
    return S5.arm_job(R.cfg5, R.L5, R.L3, cond, arm, "A256", seed)


def stored_paths(R: Run, arm: str, job: dict) -> Tuple[Path, Path]:
    """(result JSON, telemetry .npz) of a stored A256 flight: v4's folder for R0, v5's for the rest."""
    if arm == "R0" and job.get("suite") == "A256":
        fid = F.flight_id(job)
        return R.L4.result_path(fid), R.L4.telemetry_path(fid)
    fid = F5.flight_id_v5(job)
    return R.L5.result_path(fid), R.L5.telemetry_path(fid)


def read_record(res: Path, tel: Optional[Path] = None) -> Optional[dict]:
    try:
        r = json.loads(Path(res).read_text())
    except (OSError, ValueError):
        return None
    t = {}
    if tel is not None and Path(tel).exists():
        with np.load(tel, allow_pickle=False) as z:
            t = {k: z[k] for k in z.files}
    return {"result": r, "telemetry": t}


# ============================================================================
# Phase S: inputs, frozen config
# ============================================================================
def stored_jobs_a256(R: Run, arm: str) -> List[dict]:
    if arm == "fnpeg":
        return [stored_job(R, arm, c, None) for c in R.a256()]
    return [stored_job(R, arm, c, s) for s in R.seeds for c in R.a256()]


def _count_stored(R: Run, arm: str, jobs: Sequence[dict]) -> int:
    if arm == "R0" and jobs and jobs[0].get("suite") == "A256":
        return sum(stored_paths(R, arm, j)[0].exists() for j in jobs)
    return len(S5.done_ids(R.L5, jobs))


def check_inputs(R: Run, load: bool = True, log=print) -> dict:
    """Phase S's inputs (plan 5b): checkpoints of R0, r0_nojepa, gru_direct, mlp_direct, gru_pi for every seed (each
    must load), their stored 4.5 g flights (A256 on v6's conditions, AS1/DS1), mppi_filtered's and FNPEG's A256
    flights and FNPEG's tuned settings (G2, G5, phase 4)."""
    missing, ckpts, counts = [], {}, {}
    for arm in LEARNED_INPUT:
        for s in R.seeds:
            p = model_ckpt(R, arm, s)
            if p is None or not Path(p).exists():
                missing.append(f"{arm} seed {s}: no checkpoint")
                continue
            if load:
                try:
                    torch.load(p, map_location="cpu", weights_only=False)
                except Exception as e:                                   # noqa: BLE001
                    missing.append(f"{arm} seed {s}: {p} does not load ({type(e).__name__})")
                    continue
            ckpts[f"{arm}/seed_{s}"] = str(p)
    for arm in LEARNED_INPUT + ("mppi_filtered", "fnpeg"):
        js = stored_jobs_a256(R, arm)
        n = _count_stored(R, arm, js)
        counts[f"{arm} A256 4.5g"] = (n, len(js))
        if n < len(js):
            missing.append(f"{arm}: {len(js) - n} of {len(js)} stored A256 4.5 g flights missing")
    for arm in LEARNED_INPUT:
        js = S5.jobs_robust(R.cfg5, R.L5, R.L3, R.L4, arm)
        n = len(S5.done_ids(R.L5, js))
        counts[f"{arm} AS1/DS1 4.5g"] = (n, len(js))
        if not js or n < len(js):
            missing.append(f"{arm}: {len(js) - n} of {len(js)} stored AS1/DS1 flights missing")
    if not S5.is_tuned(R.L5, "fnpeg"):
        missing.append("FNPEG's tuned settings (v5 03_tuning/fnpeg/chosen.json) missing")
    out = {"missing": missing, "ckpts": ckpts, "counts": {k: list(v) for k, v in counts.items()}}
    for k, (n, t) in counts.items():
        log(f"  inputs: {k}: {n}/{t}")
    return out


def derived(R: Run) -> dict:
    """The v5 / v4 settings v6 flies and trains with (frozen with v6's own)."""
    c5, c4 = R.cfg5, R.cfg4
    return {"mppi": c5.mppi(), "horizon": c5.horizon(), "seeds": list(R.seeds), "g_primary": c5.g_primary,
            "a256_conditions": [[int(c["case"]), c["atmosphere"]] for c in R.a256()],
            "as1_vehicles": list(c5.as1_vehicles), "ds1_atmospheres": list(c5.ds1_atmospheres),
            "max_rows": c5.max_rows, "max_rows_physics": c5.max_rows_physics, "v2_chunk": c5.v2_chunk,
            "r0_pi": json.loads(json.dumps(c4.r0_pi)), "r0_arch": dict(c4.r0_arch), "save_every_s": c4.save_every_s,
            "split_seed": c4.split_seed, "n_episodes": c4.n_episodes, "ttg_s": list(c5.ttg_s),
            "fnpeg_tuned": S5.tuned(R.L5, "fnpeg", c5), "fnpeg_filter_beta": R.beta,
            "r0_params": M5.r0_param_count(c4.r0_arch)}


def input_hashes(R: Run, ckpts: Dict[str, str]) -> Dict[str, str]:
    out = {k: ST.file_sha256(p) for k, p in sorted(ckpts.items())}
    ch = R.L5.tuning / "fnpeg" / "chosen.json"
    if ch.exists():
        out["fnpeg/chosen.json"] = ST.file_sha256(ch)
    return out


GATE_ONLY_KEYS = ("g13_n",)   # settings of phase 1's checks only (no study flight depends on them): a folder frozen
                              # before one was added (or changed) keeps going; the gate files record what they used


def freeze_config_v6(R: Run, inputs: dict) -> dict:
    """00_study/study_config_v6.json on first use; a later session with other settings, other derived settings or
    other input checkpoints raises (flights under two sets of settings must not mix)."""
    path = R.L.study / "study_config_v6.json"
    want = {"config": json.loads(json.dumps(asdict(R.cfg), default=S._json_default)),
            "derived": json.loads(json.dumps(derived(R), default=S._json_default)),
            "inputs_sha256": input_hashes(R, inputs["ckpts"])}
    if path.exists():
        have = json.loads(path.read_text())
        diff = {}
        for part in ("config", "derived", "inputs_sha256"):
            a, b = have.get(part, {}), want[part]
            diff.update({f"{part}.{k}": (a.get(k), b.get(k)) for k in set(a) | set(b) if a.get(k) != b.get(k)
                         and not (part == "config" and k in GATE_ONLY_KEYS)})
        if diff:
            raise ValueError(
                f"settings or inputs differ from the frozen {path}: {diff}. This v6 folder was started with git commit "
                f"{str(have.get('git_commit', '?'))[:10]} ({have.get('created', '?')}); results under two sets of "
                "settings must not mix. Continue with those settings, or move the v6 folder away and start a new one.")
        return have
    doc = {**want, "git_commit": S5._GIT.get(), "created": time.strftime("%Y-%m-%d %H:%M:%S"),
           "environment": S.environment_info(), "plan": "jepa/plan_v6.md (approved 2026-11-28, C2 off)",
           "inputs": {"drive": R.drive, "v3": str(R.L3.root), "v4": str(R.L4.root), "v5": str(R.L5.root),
                      "r0_nojepa_root": str(R.nojepa_root), "ckpts": inputs["ckpts"], "counts": inputs["counts"]}}
    R.L.write_json(path, doc)
    return doc


def check_v5_gpu(R: Run, gpu_name: str) -> dict:
    """GPU lock (plan 5): the runtime's GPU must be the one v5's GPU work ran on (v5's 00_study/gpu_platform.json,
    read only), so v6 shares v5's numeric path."""
    p = R.L5.root / S5.GPU_PLATFORM
    if not p.exists():
        raise RuntimeError(f"v5's {S5.GPU_PLATFORM} is missing: v6 cannot check that it runs on v5's GPU type")
    doc = json.loads(p.read_text())
    if doc["gpu"] != gpu_name:
        raise RuntimeError(f"this runtime's GPU is {gpu_name!r}; v5's GPU work ran on {doc['gpu']!r} "
                           f"({S5.GPU_PLATFORM}). Runtime -> Change runtime type -> L4, then Run all.")
    return doc


# ============================================================================
# Phase markers
# ============================================================================
def phase_path(L: LayoutV6, ph: str) -> Path:
    return L.phases / f"phase_{ph}.done"


def phase_done(L: LayoutV6, ph: str) -> Optional[dict]:
    p = phase_path(L, ph)
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text())
    except (OSError, ValueError):
        return None


def phases_left(L: LayoutV6) -> List[str]:
    return [ph for ph, _ in PHASES if phase_done(L, ph) is None]


# ============================================================================
# Queues: v5's run_jobs, and the hybrid flights' copy of run_mppi
# ============================================================================
_COUNT = {"hybrid": 0}


def _hybrid_worker(arg) -> dict:
    """study_v5._mppi_worker with horizon_v6's adapter: each record gets the flight's no-cross count before it is
    written. A shard that raises is retried once on its flights not yet written (with a fresh adapter)."""
    shard, model, device, mppi, max_rows, chunk, root, ro, threads, verbose, prog = arg
    torch.set_num_threads(int(threads))
    L = LayoutV6(root, ro)

    def report(p):
        RG.touch("mppi round")
        if prog:
            try:
                S.atomic_bytes(prog, json.dumps(p).encode())
            except OSError:
                pass

    def fly(js):
        S5._fault(js)
        ad = H.load_hybrid(model, device, chunk)
        write = S5._checked_writer(L)

        def done(rec):
            fid = rec["result"]["v4_flight_id"]
            rec["result"].update(ad.fields(fid))
            rec["telemetry"].update(ad.telemetry(fid))
            write(rec)

        F5.run_mppi_v5(js, ad, mppi, n_sub=int(mppi.get("n_sub", 2)), max_rows=max_rows, on_done=done,
                       verbose=verbose, progress=report)

    try:
        fly(shard)
        return {"n": len(shard), "errors": []}
    except Exception:
        if device == "cuda":
            torch.cuda.empty_cache()
        rest = S5._not_done(L, shard)
        try:
            fly(rest)
            return {"n": len(shard), "errors": []}
        except Exception as e:
            left = S5._not_done(L, shard)
            return {"n": len(shard) - len(left), "errors": [S5._err(j, e) for j in left]}


def run_mppi_v6(cfg5: S5.StudyConfigV5, jobs: Sequence[dict], L: LayoutV6, device: str = "cuda", workers: int = 1,
                log=print, label: str = "hybrid", report_every_s: float = 300.0) -> int:
    """study_v5.run_mppi (same grouping, shards, error rule and MPPI stop rule) for the hybrid flights."""
    jobs = [j for j in jobs if j["model"]["kind"] == "hybrid"]
    done = S5.done_ids(L, jobs)
    gs: Dict[tuple, List[dict]] = {}
    for j in jobs:
        m = j["model"]
        gs.setdefault((j["suite"], j["controller"], j["load"], j["seed"], m["kind"], m.get("ckpt"), m["L"]),
                      []).append(j)
    ready = [(k, g) for k, g in gs.items() if g[0]["model"].get("ckpt") is None or os.path.exists(g[0]["model"]["ckpt"])]
    n_all = sum(len(g) for _, g in ready)
    n_done0 = sum(F5.flight_id_v5(j) in done for _, g in ready for j in g)
    log(f"[{label}] {n_done0}/{n_all} done in {len(ready)} model runs ({len(gs) - len(ready)} wait for training); "
        f"{workers} worker(s) on {device}")
    mppi = cfg5.mppi()
    pool, t_all, n_flown = None, time.time(), 0
    ro = [str(p) for p in L.read_only]
    errs = S5._FlightErrors(L, label, log)
    lim = S5.SESSION["limit"]
    stopped = False
    arm_n: Dict[str, List[int]] = {}
    try:
        for key, g in ready:
            todo = [j for j in g if F5.flight_id_v5(j) not in done]
            if not todo:
                continue
            if lim is not None and not lim.may_start(0.0, log, f"{label} {key[1]} seed {key[3]}"):
                break
            if pool is None and workers > 1:
                pool = mp.get_context("spawn").Pool(int(workers))
            suite, arm, load, seed = key[:4]
            t0 = time.time()
            shards = [sh for sh in (todo[i::max(1, workers)] for i in range(max(1, workers))) if sh]
            S4.PROGRESS_DIR.mkdir(parents=True, exist_ok=True)
            progs = [S4.PROGRESS_DIR / f"v6_worker{i}.json" for i in range(len(shards))]
            for f in progs:
                f.unlink(missing_ok=True)
            threads = 1 if workers > 1 or device == "cuda" else max(1, (os.cpu_count() or 2) // 2)
            args = [(sh, g[0]["model"], device, mppi, cfg5.max_rows, cfg5.v2_chunk, str(L.root), ro, threads,
                     pool is None, str(pf) if pool is not None else None) for sh, pf in zip(shards, progs)]
            if pool is None:
                outs = [_hybrid_worker(a) for a in args]
            else:
                res = pool.map_async(_hybrid_worker, args)
                while True:
                    try:
                        outs = res.get(timeout=report_every_s)
                        break
                    except mp.TimeoutError:
                        RG.quiet(log)(f"    ... {suite} {arm} seed {seed}: {(time.time() - t0) / 60:.0f} min, "
                                      f"{S._progress_line(progs, len(todo))}")
            for o in outs:
                errs.add(o)
            if RG.STATE.get("stop_rules"):
                why = S5._mppi_arm_rule(arm_n, arm, outs)
                if why:
                    stopped = True
                    errs.close(finished=False, stage_rule=False)
                    RG.record_failure(L, L.checks / f"mppi_arm_{S5._safe(arm)}_{S5._safe(load)}_failed.json",
                                      {"arm": arm, "load": load, "suite": suite, "reason": why,
                                       "errors": errs.errors[:50], "git_commit": S5._GIT.get()}, "MPPI arm",
                                      f"{arm} {load}", log)
                    RG.stop_run(L, f"mppi_arm_failing:{S5._safe(arm)}", why, log)
            if errs.too_many():
                stopped = True
                break
            n_flown += len(todo)
            _COUNT["hybrid"] += 1
            fail_point("v6_hybrid_flights", _COUNT["hybrid"])
            el = time.time() - t_all
            left = n_all - n_done0 - n_flown
            log(f"  [{label}] {suite} {arm} seed {seed}: {len(todo)} flights in {(time.time() - t0) / 60:.1f} min; "
                f"{left} left in this call (~{el / n_flown * left / 60:.0f} min)")
    finally:
        if pool is not None:
            if stopped:
                pool.terminate()
            else:
                pool.close()
            pool.join()
    errs.close(finished=True)
    return n_flown


def run_jobs_v6(R: Run, jobs: Sequence[dict], log, label: str) -> int:
    """Hybrid flights through run_mppi_v6; every other flight through study_v5.run_jobs unchanged (FNPEG on this
    runtime's CPUs: v6 has no separate CPU pass)."""
    hyb = [j for j in jobs if j["model"]["kind"] == "hybrid"]
    rest = [j for j in jobs if j["model"]["kind"] != "hybrid"]
    n = 0
    if rest:
        n += S5.run_jobs(R.cfg5, rest, R.L, R.device, R.cpu_workers, R.gpu_workers, R.can_gpu, log, label,
                         can_cpu=True)
    if hyb:
        if R.can_gpu:
            n += run_mppi_v6(R.cfg5, hyb, R.L, R.device, R.gpu_workers, log, label)
        else:
            log(f"[{label}] {len(hyb) - len(S5.done_ids(R.L, hyb))} hybrid flights wait for a GPU runtime")
    return n


def results(L: LayoutV6, jobs: Sequence[dict]) -> List[dict]:
    out = []
    for j in jobs:
        d = S5._read_json(L.result_path(F5.flight_id_v5(j)))
        if d is not None:
            out.append(d)
    return out


def records_check(R: Run, jobs: Sequence[dict], label: str, log) -> dict:
    """All records present? Missing ones (not explained by the session budget) give one failure record."""
    done = S5.done_ids(R.L, jobs)
    missing = [F5.flight_id_v5(j) for j in jobs if F5.flight_id_v5(j) not in done]
    errs = [f for f in missing if (R.L.flights / "errors" / f"{f}.json").exists()]
    out = {"records": len(done), "total": len(jobs), "missing": len(missing), "errors": len(errs)}
    if not missing:
        return {"status": "pass", **out}
    if RG.budget_stopped() or RG.STATE.get("stopped"):
        return {"status": "incomplete", "note": f"{len(missing)} flights left (session budget)", **out}
    # flights that failed after their retry already have a failure record (study_v5._FlightErrors); one more record
    # only for records missing without an error (e.g. a model that was not there)
    unexplained = [f for f in missing if f not in set(errs)]
    already = any(f["what"] == label for f in RG.SUMMARY.failures)
    if unexplained and not already:
        RG.record_failure(R.L, R.L.checks / f"records_missing_{S5._safe(label)}.json",
                          {"phase": label, "reason": f"{len(missing)} of {len(jobs)} records missing after the "
                           f"flights ({len(errs)} with an error record)", "examples": missing[:20],
                           "git_commit": S5._GIT.get()}, "flights", label, log)
    return {"status": "incomplete", "note": f"{len(missing)} of {len(jobs)} records missing", **out}


# ============================================================================
# Phase 1: gates
# ============================================================================
LABEL_SKIP = tuple(S5._SKIP) + ("set", "model_id")


def gate_conditions(R: Run, n: Optional[int] = None) -> List[Tuple[int, dict]]:
    """cfg.gate_n (seed, condition) pairs spread over seeds, cases and atmospheres, deterministic. With n > gate_n
    (G2's cfg.g2_n): those first, then further distinct pairs in a fixed shuffled order, so G2's flights contain
    G1's, G3's and G4's conditions."""
    conds, seeds, n_g = R.a256(), list(R.seeds), int(R.cfg.gate_n)
    n_c, n_atm = len(conds), len({c["atmosphere"] for c in conds})
    out: List[Tuple[int, dict]] = []
    for i in range(n_g):
        if n_c >= n_g:
            c = conds[min(n_c - 1, (i * n_c) // n_g + (i % max(1, n_atm)))]
            s = seeds[i % len(seeds)]
        else:
            c = conds[i % n_c]
            s = seeds[(i // n_c) % len(seeds)]
        if (s, int(c["case"]), c["atmosphere"]) not in {(a, int(b["case"]), b["atmosphere"]) for a, b in out}:
            out.append((s, c))
    want = n_g if n is None else int(n)
    if want <= len(out):
        return out[:want]
    have = {cond_key(s, c) for s, c in out}
    every = [(s, c) for s in seeds for c in conds]
    for k in np.random.default_rng(6).permutation(len(every)):
        s, c = every[int(k)]
        if cond_key(s, c) not in have:
            out.append((s, c))
            have.add(cond_key(s, c))
        if len(out) >= want:
            break
    return out


def cond_key(seed, cond: dict) -> str:
    """'<seed>|<case>|<atmosphere>' of a flight (a job's condition, or a result record: same field names)."""
    return f"{int(seed)}|{int(cond['case'])}|{cond['atmosphere']}"


def compare(new: dict, stored: dict, check: str) -> dict:
    """study_v5._same with label fields skipped (v4's and v5's records label the same flight differently)."""
    ra, rb = new["result"], stored["result"]
    keys = [k for k in ra if k in rb and k not in LABEL_SKIP and not k.startswith("v6_")]
    diff = [k for k in keys if not (ra[k] == rb[k] or (isinstance(ra[k], float) and isinstance(rb[k], float)
                                                     and math.isnan(ra[k]) and math.isnan(rb[k])))]
    ta, tb = new["telemetry"], stored["telemetry"]
    tdiff = [k for k in ta if k in tb and not np.array_equal(ta[k], tb[k], equal_nan=True)]
    return {"check": check, "case": ra.get("case"), "atmosphere": ra.get("atmosphere"), "seed": ra.get("seed"),
            "outcome_new": ra.get("outcome"), "outcome_stored": rb.get("outcome"),
            "miss_new_km": ra.get("miss_km"), "miss_stored_km": rb.get("miss_km"),
            "identical": not diff and not tdiff and bool(tb), "telemetry_compared": bool(tb),
            "diff_fields": ";".join(diff + tdiff)}


def e0_rule(rows: Sequence[dict], n_boot: int, agree_min: float, seed: int = 0, material: Optional[float] = None,
            tol_log: float = 0.1) -> dict:
    """v5's E0 rule: bit-identical; else v4's E0b tolerance (same outcome in >= agree_min of the flights and the 95%
    bootstrap CI of the paired log-miss difference covering 0), for GPU batches that differ from the stored runs'.
    material (G2b at 64 flights, audit W4): a CI that excludes 0 still passes when the mean shift is at most this
    (a last-bit difference then drifts by chance in a few flights; smoke: one of 8 re-flown mppi_filtered flights
    moved by 0.68 in log miss, so a per-flight tolerance cannot be a gate). Reported, not gated: the identical share
    and the share of flights within tol_log."""
    ident = bool(rows) and all(r["identical"] for r in rows)
    same = [r["outcome_new"] == r["outcome_stored"] for r in rows]
    agree = float(np.mean(same)) if rows else 0.0
    d = np.array([math.log(max(float(r["miss_new_km"]), 0.01)) - math.log(max(float(r["miss_stored_km"]), 0.01))
                  for r in rows if r["miss_new_km"] is not None and r["miss_stored_km"] is not None
                  and np.isfinite(r["miss_new_km"]) and np.isfinite(r["miss_stored_km"])])
    lo = hi = float("nan")
    covers = False
    mean = float(d.mean()) if len(d) else float("nan")
    if len(d):
        rng = np.random.default_rng(seed)
        bs = d[rng.integers(0, len(d), (int(n_boot), len(d)))].mean(1)
        lo, hi = float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))
        covers = bool(lo <= 0.0 <= hi)
    small = bool(material is not None and len(d) and abs(mean) <= float(material))
    e0b = bool(rows) and agree >= agree_min and (covers or small)
    return {"pass": bool(ident or e0b), "identical": ident, "e0b_pass": e0b, "agree": agree,
            "d_log_miss_mean": mean, "ci": [lo, hi], "ci_covers_0": covers, "material": material,
            "within_material": small, "n": len(rows),
            "identical_share": float(np.mean([bool(r["identical"]) for r in rows])) if rows else float("nan"),
            "within_tol_share": float(np.mean(np.abs(d) <= tol_log)) if len(d) else float("nan"), "tol_log": tol_log,
            "d_log_miss_abs_max": float(np.abs(d).max()) if len(d) else float("nan")}


def _fly_inproc(R: Run, jobs: Sequence[dict], adapter_fn: Callable[[dict], object], post=None,
                max_rows: Optional[int] = None) -> List[dict]:
    """Gate flights in this process, one batch per model (seed); never written to the study's flights. max_rows:
    the rows per lockstep chunk (default: v5's, by model kind)."""
    by: Dict[str, List[int]] = {}
    for i, j in enumerate(jobs):
        by.setdefault(json.dumps(j["model"], sort_keys=True, default=str), []).append(i)
    out: List[Optional[dict]] = [None] * len(jobs)
    for key, idx in by.items():
        js = [jobs[i] for i in idx]
        ad = adapter_fn(js[0]["model"])
        recs = F5.run_mppi_v5(js, ad, R.cfg5.mppi(), n_sub=int(R.cfg5.mppi().get("n_sub", 2)),
                              max_rows=int(max_rows) if max_rows is not None else
                              R.cfg5.max_rows_physics if js[0]["model"]["kind"].startswith("physics")
                              else R.cfg5.max_rows, verbose=False, progress=lambda p: RG.touch("gate round"))
        for i, r in zip(idx, recs):
            if post is not None:
                post(ad, r)
            out[i] = r
        RG.touch("gate batch")
    return out  # type: ignore[return-value]


def _plain_adapter(R: Run):
    def fn(model):
        return F5.load_adapter_v5(model["kind"], model.get("ckpt"), R.device, model.get("members"), R.cfg5.v2_chunk,
                                  keep_only=True, **S5.adapter_kw(model))
    return fn


def _hybrid_adapter(R: Run, check: bool = False):
    def fn(model):
        return H.load_hybrid(model, R.device, R.cfg5.v2_chunk, check)
    return fn


def _hybrid_post(ad, rec):
    fid = rec["result"]["v4_flight_id"]
    rec["result"].update(ad.fields(fid))
    rec["telemetry"].update(ad.telemetry(fid))


NOCROSS_KEYS = ("rows", "nocross", "decisions", "blind", "fully_blind")


def nocross_stats(r: dict) -> dict:
    """One hybrid flight's no-cross counts (horizon_v6.HybridAdapter.fields)."""
    return {"rows": int(r.get("v6_nocross_rows") or 0), "nocross": int(r.get("v6_nocross_samples") or 0),
            "decisions": int(r.get("v6_decisions") or 0), "blind": int(r.get("v6_blind_decisions") or 0),
            "fully_blind": int(r.get("v6_fully_blind_decisions") or 0)}


def pool_nocross(stats: Sequence[dict]) -> dict:
    """Pooled counts and shares: samples taking the no-cross penalty, blind and fully blind decisions."""
    tot = {k: int(sum(s[k] for s in stats)) for k in NOCROSS_KEYS}
    nan = float("nan")
    tot.update({"flights": len(stats), "share": tot["nocross"] / tot["rows"] if tot["rows"] else nan,
                "blind_share": tot["blind"] / tot["decisions"] if tot["decisions"] else nan,
                "fully_blind_share": tot["fully_blind"] / tot["decisions"] if tot["decisions"] else nan,
                "flights_with_blind": int(sum(s["blind"] > 0 for s in stats))})
    return tot


def _gate_save(R: Run, gate: str, doc: dict, rows: Sequence[dict] = (), recs: Sequence[dict] = ()) -> dict:
    import pandas as pd
    arts = []
    if rows:
        R.L.write_csv(pd.DataFrame(list(rows)), R.L.checks / f"{gate}.csv")
        arts.append(R.L.checks / f"{gate}.csv")
    for r in recs:
        res = r["result"]
        R.L.write_json(R.L.checks / f"{gate}_flights" / f"{res['flight_id']}.json", res)
    doc = {**doc, "gate": gate, "time": time.strftime("%Y-%m-%d %H:%M:%S"), "git_commit": S5._GIT.get()}
    R.L.write_json(R.L.checks / f"{gate}.json", doc)
    arts.append(R.L.checks / f"{gate}.json")
    if doc.get("pass"):
        R.L.mark_done(R.L.checks / f"{gate}.done", arts, {"pass": True})
    return doc


def _gate_have(R: Run, gate: str) -> Optional[dict]:
    if (R.L.checks / f"{gate}.done").exists() and (R.L.checks / f"{gate}.json").exists():
        return json.loads((R.L.checks / f"{gate}.json").read_text())
    return None


def gate_g5(R: Run, log=print) -> dict:
    """G5: a 3.5 g or 8 g job differs from the 4.5 g job only in g_limit (MPPI) or amax_g (FNPEG)."""
    from jepa.guidance_fnpeg import FNPEGConfig
    have = _gate_have(R, "G5")
    if have:
        return have
    labels = {"controller", "load", "stage"}
    rows = []
    c = R.a256()[0]
    s = R.seeds[0]
    for arm in GSWEEP_PRIMARY + GSWEEP_SECONDARY:
        for g in R.cfg.g_limits:
            new = gsweep_job(R, c, arm, g, s)
            if arm == STAGED:                      # its 4.5 g job is phase 3's
                ref = staged_jobs(R)[R.a256().index(c) + R.seeds.index(s) * len(R.a256())]
            else:                                  # the job v5 (v4 for R0) built for the stored 4.5 g flight
                ref = stored_job(R, arm, c, None if arm == "fnpeg" else s)
            a = {k: v for k, v in new.items() if k not in labels}
            b = {k: v for k, v in ref.items() if k not in labels}
            diffs = []
            for k in sorted(set(a) | set(b)):
                va, vb = a.get(k), b.get(k)
                if k == "model" and arm == "fnpeg":
                    ca, cb = asdict(FNPEGConfig(**va["cfg"])), asdict(FNPEGConfig(**vb["cfg"]))
                    diffs += [f"model.cfg.{x}" for x in ca if ca[x] != cb[x]]
                    diffs += [f"model.{x}" for x in set(va) | set(vb) if x != "cfg" and va.get(x) != vb.get(x)]
                elif k == "model" and va and vb and va.get("ckpt") and vb.get("ckpt"):
                    na = dict(va, ckpt=os.path.normcase(os.path.abspath(va["ckpt"])))
                    nb = dict(vb, ckpt=os.path.normcase(os.path.abspath(vb["ckpt"])))
                    if na != nb:
                        diffs.append("model")
                elif k == "mppi":
                    diffs += [f"mppi.{x}" for x in set(va) | set(vb) if va.get(x) != vb.get(x)]
                elif va != vb:
                    diffs.append(k)
            allowed = {"model.cfg.amax_g"} if arm == "fnpeg" else {"g_limit", "mppi.g_limit"}
            ok = set(diffs) == allowed
            rows.append({"arm": arm, "g": g, "diff": ";".join(sorted(diffs)), "allowed": ";".join(sorted(allowed)),
                         "pass": ok, "limit_new": new.get("g_limit") if arm != "fnpeg" else new["model"]["cfg"]["amax_g"]})
    ok = all(r["pass"] for r in rows)
    log(f"[G5] {sum(r['pass'] for r in rows)}/{len(rows)} sweep jobs differ only in their load limit")
    return _gate_save(R, "G5", {"pass": ok, "n": len(rows)}, rows)


def _gate_learned(R: Run, gate: str, arms: Sequence[str], hybrid_L: Optional[int], log) -> dict:
    """G1 (hybrid_L None: each arm's own adapter) or G3 (the hybrid at L = full): re-fly cfg.g13_n stored A256
    flights per arm (G4's gate_n conditions first) and compare them with the stored ones under v5's E0 rule. G1 also
    checks that each arm's checkpoint is the one v5 flew (same_ckpt_as_v5)."""
    have = _gate_have(R, gate)
    if have:
        return have
    rows, recs, per = [], [], {}
    ck = {} if hybrid_L is not None else {a: same_ckpt_as_v5(R, a) for a in arms}
    for a, v in ck.items():
        log(f"[{gate}] {a}: checkpoints {'same as v5 flew' if v['pass'] else 'NOT the ones v5 flew'} ({v['note']})")
    for arm in arms:
        pairs = gate_conditions(R, R.cfg.g13_n)
        jobs = []
        for s, c in pairs:
            if hybrid_L is None:
                jobs.append(S5.mppi_job(R.cfg5, c, f"{gate}_{arm}", G, G_PRIMARY, s, learned_model(R, arm, s),
                                        STAGE_GATES))
            else:
                jobs.append(horizon_job(R, c, arm, hybrid_L, s, controller=f"{gate}_{arm}", stage=STAGE_GATES))
        fl = _fly_inproc(R, jobs, _plain_adapter(R) if hybrid_L is None else _hybrid_adapter(R),
                         None if hybrid_L is None else _hybrid_post)
        arm_rows = []
        for (s, c), rec in zip(pairs, fl):
            sp = stored_paths(R, arm, stored_job(R, arm, c, s))
            st = read_record(*sp)
            if st is None:
                arm_rows.append({"check": f"{gate} {arm}", "case": c["case"], "atmosphere": c["atmosphere"],
                                 "seed": s, "identical": False, "outcome_new": rec["result"].get("outcome"),
                                 "outcome_stored": None, "miss_new_km": rec["result"].get("miss_km"),
                                 "miss_stored_km": None, "diff_fields": "stored flight missing"})
                continue
            arm_rows.append({"arm": arm, **compare(rec, st, f"{gate} {arm}")})
        rule = e0_rule(arm_rows, R.cfg.gate_n_boot, R.cfg.e0b_agree_min, tol_log=R.cfg.gate_tol_log)
        if arm in ck:
            rule["ckpt"] = ck[arm]
            rule["pass"] = bool(rule["pass"] and ck[arm]["pass"])
        if hybrid_L is not None:
            pooled = pool_nocross([nocross_stats(r["result"]) for r in fl])
            rule["nocross_share"] = pooled["share"]
            rule["nocross_rows"] = pooled["rows"]
            rule["nocross"] = pooled
        per[arm] = rule
        rows += arm_rows
        recs += fl
        log(f"[{gate}] {arm}: {sum(r['identical'] for r in arm_rows)}/{len(arm_rows)} identical; "
            f"{rule['within_tol_share']:.0%} within {R.cfg.gate_tol_log:g} in log miss; E0b agree "
            f"{rule['agree']:.2f}, d_log_miss CI [{rule['ci'][0]:.3g}, {rule['ci'][1]:.3g}] -> "
            f"{'pass' if rule['pass'] else 'FAIL'}")
    ok = all(v["pass"] for v in per.values())
    doc = {"pass": ok, "arms": per, "rule": "bit-identical, else E0b (same outcome >= "
           f"{R.cfg.e0b_agree_min:g}, paired d_log_miss 95% CI covering 0)"}
    if hybrid_L is not None:
        doc["L"] = int(hybrid_L)
        doc["noblind_ref"] = {a: per[a].get("nocross_share") for a in arms}
    return _gate_save(R, gate, doc, rows, recs)


def gate_g2(R: Run, log=print) -> dict:
    """G2: the hybrid at L = 0 is mppi_filtered, on cfg.g2_n flights (64; G1's 8 conditions first).

    (a) bit for bit: the hybrid at L = 0 and mppi_filtered, both flown now in the same batches (one per seed, same
        flights, same order, both in mppi_filtered's chunks of max_rows_physics rows), give identical records and
        telemetry;
    (b) the re-flown mppi_filtered flights match mppi_filtered's stored flights under v5's E0 rule, with the
        materiality floor cfg.g2b_material_log (e0_rule).
    A bit-for-bit match against the stored flights alone cannot be guaranteed: mppi_filtered itself, re-flown in a
    batch other than the one v5 flew it in, can differ in the last float32 bit and then drift (smoke, 2026-11-28:
    case 0, mismatch_high, seed 1), and v5's batches (worker shards, resumed runs) are not recorded.
    The hybrid flights' no-cross counts, per condition, are the L = 0 reference of the no-blind rule (phases 5, 7)."""
    have = _gate_have(R, "G2")
    if have:
        return have
    pairs = gate_conditions(R, R.cfg.g2_n)
    hyb, plain = [None] * len(pairs), [None] * len(pairs)
    for s in sorted({s for s, _ in pairs}):
        idx = [i for i, (si, _) in enumerate(pairs) if si == s]
        hj = [horizon_job(R, pairs[i][1], "R0", 0, s, controller="G2_hybrid_L0", stage=STAGE_GATES) for i in idx]
        pj = [stored_job(R, "mppi_filtered", pairs[i][1], s) for i in idx]
        rows = R.cfg5.max_rows_physics   # both in mppi_filtered's chunks: the hybrid's kind would get 2048 rows, and
        # another chunking changes where rollout_physics' early stop falls, hence the last bits (2026-12-01: 49/64)
        for i, r in zip(idx, _fly_inproc(R, hj, _hybrid_adapter(R), _hybrid_post, max_rows=rows)):
            hyb[i] = r
        for i, r in zip(idx, _fly_inproc(R, pj, _plain_adapter(R), max_rows=rows)):
            plain[i] = r
    rows_a, rows_b = [], []
    for (s, c), rh, rp in zip(pairs, hyb, plain):
        rows_a.append(compare(rh, rp, "G2a hybrid L=0 vs mppi_filtered, same batch"))
        st = read_record(*stored_paths(R, "mppi_filtered", stored_job(R, "mppi_filtered", c, s)))
        rows_b.append(compare(rp, st, "G2b mppi_filtered re-flown vs stored") if st is not None else
                      {"check": "G2b", "case": c["case"], "atmosphere": c["atmosphere"], "seed": s,
                       "identical": False, "outcome_new": rp["result"].get("outcome"), "outcome_stored": None,
                       "miss_new_km": rp["result"].get("miss_km"), "miss_stored_km": None,
                       "diff_fields": "stored flight missing"})
    ok_a = bool(rows_a) and all(r["identical"] for r in rows_a)
    rule_b = e0_rule(rows_b, R.cfg.gate_n_boot, R.cfg.e0b_agree_min, material=R.cfg.g2b_material_log,
                     tol_log=R.cfg.gate_tol_log)
    ok = bool(ok_a and rule_b["pass"] and all(r.get("outcome_stored") is not None for r in rows_b))
    log(f"[G2] a: {sum(r['identical'] for r in rows_a)}/{len(rows_a)} hybrid L=0 flights equal mppi_filtered's "
        f"(same batch) bit for bit; b: re-flown mppi_filtered vs stored {sum(r['identical'] for r in rows_b)}/"
        f"{len(rows_b)} identical ({rule_b['within_tol_share']:.0%} within {R.cfg.gate_tol_log:g} in log miss), "
        f"E0b agree {rule_b['agree']:.2f}, d_log_miss mean {rule_b['d_log_miss_mean']:+.3g}, CI "
        f"[{rule_b['ci'][0]:.3g}, {rule_b['ci'][1]:.3g}] -> {'pass' if ok else 'FAIL'}")
    by_cond = {cond_key(s, c): nocross_stats(r["result"]) for (s, c), r in zip(pairs, hyb)}
    l0 = pool_nocross(list(by_cond.values()))
    doc = {"pass": ok, "n": len(rows_a), "a_bit_identical": ok_a, "b_stored": rule_b,
           "l0_nocross_share": l0["share"], "l0_nocross_rows": l0["rows"], "l0_nocross": l0,
           "l0_by_condition": by_cond, "conditions": [cond_key(s, c) for s, c in pairs],
           "rule": "a: hybrid L=0 == mppi_filtered bit for bit, same batch; b: re-flown mppi_filtered vs stored under "
                   f"v5's E0 rule (bit-identical, else same outcome >= {R.cfg.e0b_agree_min:g} and the paired "
                   f"d_log_miss 95% CI covering 0, or a mean shift within {R.cfg.g2b_material_log:g})"}
    return _gate_save(R, "G2", doc, rows_a + rows_b, hyb + plain)


@torch.no_grad()
def gate_g4(R: Run, log=print, n_samples: int = 16) -> dict:
    """G4: at the hand-off the physics tail's first state equals the learned model's predicted state exactly, and its
    first bank equals the bank rollout_physics reaches after the same L commands. One planning rollout per gate
    condition, arm and level, from the flight's entry state (fly_v4's FlightV4, the runner's own objects)."""
    from jepa import physics_v4 as PH
    from jepa.data import SIGMA_MAX_RAD
    from jepa.mppi_v2 import MPPIConfigV2
    have = _gate_have(R, "G4")
    if have:
        return have
    rows = []
    mppi = R.cfg5.mppi()
    K = R.cfg5.horizon()
    for arm in HORIZON_PRIMARY:
        for i, (s, c) in enumerate(gate_conditions(R)):
            for Ls in R.cfg.horizon_levels:
                job = horizon_job(R, c, arm, Ls, s, controller=f"G4_{arm}", stage=STAGE_GATES)
                ad = H.load_hybrid(job["model"], R.device, R.cfg5.v2_chunk, check=True)
                f = F4.FlightV4(job, ad.rf, MPPIConfigV2(**{**mppi, **job["mppi"]}))
                f.observe()
                ctx = ad.context([f.y_hist], [f.job])
                g = torch.Generator().manual_seed(1000 + 37 * i + Ls)
                u = (torch.rand(n_samples, K, generator=g) * 2.0 - 1.0) * SIGMA_MAX_RAD
                s0 = ctx.repeat_interleave(n_samples, 1)
                y0 = f.y_hist[-1, :6][None].repeat(n_samples, 1)
                uh = f.u_hist[None].repeat(n_samples, 1)
                h_stop = float(f.env.drogue_alt_m)
                y6, gl = ad.rollout(s0, y0, uh, u, 2, h_stop)
                # the bank: rollout_physics's own trace over L + 1 steps from the bank now
                _, s_p, _ = ad._split(s0)
                cp = s_p[0]
                base = ad.phys.base
                trace: list = []
                PH.rollout_physics(y0.to(base.dev), cp[:, 0], u[:, :Ls + 1].to(base.dev), base.area0 * cp[:, 2],
                                   base.mass0 * cp[:, 4], cp[:, 3], h_stop, base.atm, bank_trace=trace)
                bank_ref = trace[len(PH.SUBSTEPS_S) * Ls][1]
                bank_rep = H.replay_bank(cp[:, 0], u[:, :Ls].to(cp.device))
                # no hand-off only when every sample's learned segment crossed the drogue altitude before step L
                # (then the plan is the learned model's alone); a hand-off must be exact
                early = ad.handoff["n"] == 0 and y6.shape[2] - 1 < Ls
                ok_state = (ad.handoff["n"] >= 1 and ad.handoff["max_abs"] == 0.0) or early
                ok_bank = bool(torch.equal(bank_ref, bank_rep))
                ok_shape = y6.shape[2] - 1 == gl.shape[2] and y6.shape[2] - 1 <= K
                rows.append({"arm": arm, "seed": s, "case": c["case"], "atmosphere": c["atmosphere"], "L": Ls,
                             "handoffs": ad.handoff["n"], "max_abs_state_diff": ad.handoff["max_abs"],
                             "crossed_before_L": early, "bank_equal": ok_bank, "steps": int(gl.shape[2]),
                             "shape_ok": ok_shape, "pass": bool(ok_state and ok_bank and ok_shape)})
                RG.touch("G4")
    tested = {a: sum(r["handoffs"] for r in rows if r["arm"] == a) for a in HORIZON_PRIMARY}
    ok = bool(rows) and all(r["pass"] for r in rows) and all(n > 0 for n in tested.values())
    log(f"[G4] {sum(r['pass'] for r in rows)}/{len(rows)} hand-offs exact (state and bank); hand-offs tested per "
        f"arm {tested}")
    return _gate_save(R, "G4", {"pass": ok, "n": len(rows), "handoffs_tested": tested}, rows)


def phase1_gates(R: Run, log=print) -> dict:
    """Phase 1: G5, G4 (no flights), G2, G1, G3; any gate failing stops the run (stop rule)."""
    out = {"G5": gate_g5(R, log), "G4": gate_g4(R, log), "G2": gate_g2(R, log),
           "G1": _gate_learned(R, "G1", HORIZON_PRIMARY, None, log),
           "G3": _gate_learned(R, "G3", HORIZON_PRIMARY, R.cfg5.horizon(), log)}
    bad = [k for k, v in out.items() if not v.get("pass")]
    if bad:
        ev = "; ".join(f"{k}: {json.dumps({x: out[k].get(x) for x in ('arms', 'n')}, default=str)[:600]}"
                       for k in bad)
        RG.stop_run(R.L, "gate_failed:" + "_".join(bad), f"gates {', '.join(bad)} failed (01_checks/): {ev}", log)
    shares = {k: {a: (v.get("arms") or {}).get(a, {}).get("identical_share") for a in HORIZON_PRIMARY}
              for k, v in out.items() if k in ("G1", "G3")}
    shares["G2b"] = (out["G2"].get("b_stored") or {}).get("identical_share")
    return {"status": "pass", "criteria": {k: bool(v.get("pass")) for k, v in out.items()},
            "identical_share": shares, "noblind_full_horizon": out["G3"].get("noblind_ref"),
            "noblind_L0": out["G2"].get("l0_nocross"), "artifacts": [R.L.checks / f"{k}.json" for k in out]}


# ============================================================================
# Phases 2-8
# ============================================================================
def phase2_train(R: Run, log=print) -> dict:
    """Phase 2: r0_staged, 5 seeds (staging_v6); a broken criterion is a stop rule."""
    lim = S5.SESSION["limit"]
    done, crit = [], {}
    for s in R.seeds:
        if R.L.ckpt(STAGED, s).exists():
            info = json.loads((R.L.model_dir(STAGED, s) / "model.json").read_text())
            crit[s] = info.get("criteria")
            done.append(s)
            continue
        if lim is not None and not lim.may_start(R.cfg.staged_hours_per_seed, log, f"r0_staged seed {s}"):
            return {"status": "incomplete", "note": "session budget", "seeds_done": done}
        nj = nojepa_ckpt(R, s)
        try:
            with RG.allow("loading the training data", 60):
                data = R.data()
            info = ST.train_staged_seed(R.cfg4, data, R.L, s, nj, R.L4.ckpt("R0", s), R.device, log)
        except ST.StagingCheckFailed as e:
            RG.stop_run(R.L, f"staged_check:{S5._safe(e.what)}", f"r0_staged seed {s}: {e}", log)
        crit[s] = info.get("criteria")
        done.append(s)
        v1 = info.get("val_first_eval_T_first")
        s1 = info.get("stage1", {}).get("r0_nojepa", {})
        log(f"[phase 2] r0_staged seed {s}: params {info['params']:,}, val (T = first horizon) untrained "
            f"{info['val0_T_first']:.4g}, first evaluation {v1 if v1 is None else format(v1, '.4g')} -> end "
            f"{info['val_end_T_first']:.4g}, world model hash unchanged; stats equal R0's: {info.get('stats_equal_r0')}; "
            f"r0_nojepa's stage 1: lr x{s1.get('lr_mult')}, {s1.get('steps')} steps ({s1.get('run')})")
        if lim is not None:
            lim.done()
    return {"status": "pass", "criteria": crit, "artifacts": [R.L.ckpt(STAGED, s) for s in R.seeds]}


def phase3_fly_staged(R: Run, log=print) -> dict:
    jobs = staged_jobs(R)
    run_jobs_v6(R, jobs, log, "r0_staged 4.5g")
    return records_check(R, jobs, "r0_staged 4.5g", log)


def _mean_peak(rs: Sequence[dict]) -> float:
    v = [float(r["peak_g"]) for r in rs if r.get("peak_g") is not None and np.isfinite(float(r["peak_g"]))]
    return float(np.mean(v)) if v else float("nan")


def _peak_missing(rs: Sequence[dict]) -> int:
    """Records whose peak_g is missing or not a number (left out of _mean_peak; reported, audit M9)."""
    return int(sum(1 for r in rs if r.get("peak_g") is None or not np.isfinite(float(r["peak_g"]))))


def phase_gsweep(R: Run, arms: Sequence[str], log=print, check_acts: bool = False) -> dict:
    """Phases 4 and 6: every arm at every limit; phase 4 also checks that the limit acts on mppi_filtered."""
    all_jobs = []
    for g in R.cfg.g_limits:
        for arm in arms:
            js = gsweep_jobs(R, [arm], g)
            run_jobs_v6(R, js, log, f"{arm} {gname(g)}")
            all_jobs += js
    rc = records_check(R, all_jobs, f"g sweep {'+'.join(arms)}", log)
    if rc["status"] != "pass":
        return rc
    crit = {"records": rc["records"]}
    for arm in arms:
        for g in R.cfg.g_limits:
            rs = results(R.L, gsweep_jobs(R, [arm], g))
            crit[f"{arm} {gname(g)} mean peak g"] = _mean_peak(rs)
            crit[f"{arm} {gname(g)} peak g missing"] = _peak_missing(rs)
    if not check_acts:
        return {"status": "pass", "criteria": crit}
    ref = [S5._read_json(stored_paths(R, "mppi_filtered", j)[0]) for j in stored_jobs_a256(R, "mppi_filtered")]
    ref = [r for r in ref if r is not None]
    pk = {G_PRIMARY: _mean_peak(ref)}
    crit[f"mppi_filtered {gname(G_PRIMARY)} (stored) peak g missing"] = _peak_missing(ref)
    for g in R.cfg.g_limits:
        pk[g] = _mean_peak(results(R.L, gsweep_jobs(R, ["mppi_filtered"], g)))
    hi = [g for g in R.cfg.g_limits if g > G_PRIMARY]
    lo = [g for g in R.cfg.g_limits if g < G_PRIMARY]
    acts = all(pk[g] > pk[G_PRIMARY] for g in hi) and all(pk[g] < pk[G_PRIMARY] for g in lo)
    crit["mppi_filtered mean peak g by limit"] = {gname(k): v for k, v in sorted(pk.items())}
    crit["limit acts"] = bool(acts)
    if acts:
        return {"status": "pass", "criteria": crit}
    return {"status": "invalid", "criteria": crit,
            "note": f"the limit does not act on mppi_filtered (mean peak g {crit['mppi_filtered mean peak g by limit']})"}


def noblind_ref_flights(R: Run, arm: str, log=print, L_steps: Optional[int] = None) -> dict:
    """No-cross counts of hybrid flights flown only for the no-blind rule (01_checks/noblind_ref_<arm>[_L<k>].json):
    at L = full on the gate conditions (a secondary arm's full-horizon share, as G3 measures it for R0 and r0_nojepa;
    reported, it does not set the limit), or at L = 0 on G2's conditions (the fallback for a G2.json written without
    its per-condition counts). Returns {"pooled": pool_nocross, "by_condition": {cond_key: nocross_stats}}."""
    K = R.cfg5.horizon() if L_steps is None else int(L_steps)
    p = R.L.checks / (f"noblind_ref_{arm}.json" if L_steps is None else f"noblind_ref_{arm}_L{K}.json")
    if p.exists():
        d = json.loads(p.read_text())
        if "by_condition" in d:
            return d
    pairs = gate_conditions(R) if L_steps is None else gate_conditions(R, R.cfg.g2_n)
    jobs = [horizon_job(R, c, arm, K, s, controller=f"ref_{arm}_L{K}", stage=STAGE_GATES) for s, c in pairs]
    fl = _fly_inproc(R, jobs, _hybrid_adapter(R), _hybrid_post)
    by_cond = {cond_key(s, c): nocross_stats(r["result"]) for (s, c), r in zip(pairs, fl)}
    pooled = pool_nocross(list(by_cond.values()))
    for r in fl:
        R.L.write_json(R.L.checks / "noblind_ref_flights" / f"{r['result']['flight_id']}.json", r["result"])
    doc = {"arm": arm, "L": K, "nocross_share": pooled["share"], "rows": pooled["rows"], "flights": len(fl),
           "pooled": pooled, "by_condition": by_cond, "git_commit": S5._GIT.get()}
    R.L.write_json(p, doc)
    log(f"[no-blind reference] {arm}: no-cross share {pooled['share']:.4%}, blind decisions "
        f"{pooled['blind_share']:.4%} at L = {'full' if L_steps is None else K} ({len(fl)} flights)")
    return doc


def l0_reference(R: Run, log=print) -> Dict[str, dict]:
    """The L = 0 flights' no-cross counts per condition (physics only, = mppi_filtered): G2's hybrid flights, else
    reference flights on G2's conditions."""
    g2 = _gate_have(R, "G2") or {}
    if g2.get("l0_by_condition"):
        return dict(g2["l0_by_condition"])
    return dict(noblind_ref_flights(R, "R0", log, L_steps=0)["by_condition"])


def noblind_check(R: Run, arm: str, L_steps: int, recs: Sequence[dict], l0: Dict[str, dict],
                  full_share: Optional[float]) -> Tuple[dict, List[str]]:
    """One arm at one level against the L = 0 reference, paired on the reference's conditions: the share of samples
    taking the no-cross penalty and the share of blind decisions (horizon_v6.BLIND_SHARE) may each exceed the L = 0
    flights' by at most cfg.noblind_tol_pp points. Returns (the criteria, the reasons it fails)."""
    tol = R.cfg.noblind_tol_pp / 100.0
    mine = {cond_key(r["seed"], r): nocross_stats(r) for r in recs}
    keys = sorted(set(mine) & set(l0))
    p, q = pool_nocross([mine[k] for k in keys]), pool_nocross([l0[k] for k in keys])
    every = pool_nocross(list(mine.values()))
    crit = {"paired_conditions": len(keys), "share": p["share"], "share_L0": q["share"],
            "share_limit": q["share"] + tol, "blind_share": p["blind_share"], "blind_share_L0": q["blind_share"],
            "blind_limit": q["blind_share"] + tol, "fully_blind_share": p["fully_blind_share"],
            "all_flights": every, "full_horizon_share": full_share}
    bad = []
    if not keys:
        bad.append("no flight on the L = 0 reference's conditions")
    if not (p["share"] <= crit["share_limit"]):
        bad.append(f"no-cross share {p['share']:.4%} > L = 0's {q['share']:.4%} + {R.cfg.noblind_tol_pp:g} pp "
                   f"({len(keys)} paired flights)")
    if not (p["blind_share"] <= crit["blind_limit"]):
        bad.append(f"blind decisions {p['blind_share']:.4%} > L = 0's {q['blind_share']:.4%} + "
                   f"{R.cfg.noblind_tol_pp:g} pp ({len(keys)} paired flights)")
    return crit, bad


def phase_horizon(R: Run, arms: Sequence[str], log=print) -> dict:
    """Phases 5 and 7: every arm at every level, then the no-blind rule (noblind_check): paired on G2's conditions
    (64 flights in full), the level's share of samples taking the no-cross penalty and its share of blind decisions
    may exceed the L = 0 flights' (physics only) by at most noblind_tol_pp points. The arm's full-horizon share is
    reported but no longer raises the limit (audit W2, 2026-11-30: an arm that plans blind at full horizon, gru_direct
    at 94% in smoke, let any level pass under the user's max(full horizon, L = 0) rule of 2026-11-29; for the arms
    that cross at full horizon, 0%, that rule already was the L = 0 share + 1 pp). A level failing the rule is invalid
    for that arm; the analysis reports it rather than dropping it silently."""
    g3 = _gate_have(R, "G3") or {}
    l0 = l0_reference(R, log)
    full = {}
    for a in arms:
        full[a] = (g3.get("noblind_ref") or {}).get(a)
        if full[a] is None:
            full[a] = noblind_ref_flights(R, a, log)["nocross_share"]
    all_jobs, by = [], {}
    for Ls in R.cfg.horizon_levels:
        for a in arms:
            js = horizon_jobs(R, [a], Ls)
            run_jobs_v6(R, js, log, f"{a} L={Ls}")
            all_jobs += js
            by[(a, Ls)] = js
    rc = records_check(R, all_jobs, f"horizon {'+'.join(arms)}", log)
    if rc["status"] != "pass":
        return rc
    l0_pool = pool_nocross(list(l0.values()))
    crit, invalid = {"records": rc["records"], "full_horizon_share": full, "L0_reference": l0_pool,
                     "noblind_rule": f"paired on the L = 0 reference's {len(l0)} conditions: no-cross share and "
                                     f"blind-decision share (>= {H.BLIND_SHARE:g} of a decision's samples) each <= "
                                     f"L = 0's + {R.cfg.noblind_tol_pp:g} pp"}, {}
    for (a, Ls), js in by.items():
        rs = results(R.L, js)
        c, bad = noblind_check(R, a, Ls, rs, l0, full[a])
        c["plan_ms_mean"] = float(np.nanmean([r.get("plan_ms_mean", np.nan) for r in rs]))
        crit[f"{a}@L{Ls}"] = c
        log(f"  [no-blind] {a}@L{Ls}: no-cross {c['share']:.3%} (L = 0 {c['share_L0']:.3%}), blind decisions "
            f"{c['blind_share']:.3%} (L = 0 {c['blind_share_L0']:.3%}) on {c['paired_conditions']} paired flights; "
            f"all flights {c['all_flights']['share']:.3%} / {c['all_flights']['blind_share']:.3%}"
            + (f" -> INVALID: {'; '.join(bad)}" if bad else ""))
        if bad:
            invalid[f"{a}@L{Ls}"] = "; ".join(bad)
    crit["invalid_levels"] = invalid
    if invalid:
        return {"status": "invalid", "criteria": crit, "note": "invalid: " + "; ".join(f"{k}: {v}" for k, v in
                                                                                   invalid.items())}
    return {"status": "pass", "criteria": crit}


def open_loop_ttgs(R: Run) -> List[float]:
    return sorted({float(t) for t in R.cfg5.ttg_s} | {float(t) for t in R.cfg.open_loop_lead_s}, reverse=True)


LEAD_COLS = ("pos_km", "h_km", "V_mps", "gamma_deg", "state_km")


@torch.no_grad()
def lead_error_rows(adapter, name: str, eps: Sequence[dict], leads: Sequence[int], stride: int = 10,
                    n_sub: int = 2, batch: int = 2048) -> List[dict]:
    """Open-loop state error at lookahead L (audit W6): from every stride-th step t of each episode that has at least
    max(leads) steps left, the model predicts max(leads) steps on the episode's own commands (the context from the
    history up to t, as models_v5.footprint_rows builds it); the predicted state at t + L is compared with the logged
    one, for each L. This is the state a hybrid at level L hands to its physics tail. Errors: horizontal position
    (km, as evaluate._error_curves), altitude (km), speed (m/s), flight-path angle (deg), and position with altitude
    (state_km)."""
    from jepa.data import R_EARTH
    P = adapter.rf - 1
    leads = sorted({int(x) for x in leads})
    Lmax = max(leads)
    starts = [(i, t) for i, e in enumerate(eps) if len(e["y"]) > len(e["u"])
              for t in range(0, len(e["u"]) - Lmax + 1, max(1, int(stride)))]
    rows: List[dict] = []
    for b0 in range(0, len(starts), batch):
        chunk = starts[b0:b0 + batch]
        yh, y0, uh, up, yt = [], [], [], [], []
        for i, t in chunk:
            e = eps[i]
            y = torch.from_numpy(e["y"]).float()
            u = torch.from_numpy(e["u"]).float()
            yp = torch.cat([y[:1].repeat(P, 1), y])
            upad = torch.cat([torch.zeros(P), u])
            yh.append(yp[t:t + P + 1])
            y0.append(y[t, :6])
            uh.append(upad[t:t + P])
            up.append(u[t:t + Lmax])
            yt.append(y[[t + L for L in leads], :6])
        ctx = adapter.context(yh)
        y6, _ = adapter.rollout(ctx, torch.stack(y0), torch.stack(uh), torch.stack(up), n_sub, None)
        y6 = y6[:, 0].double()
        Y = torch.stack(yt).double()
        RG.touch(f"open loop {name} lead")
        for j, L in enumerate(leads):
            a, b = y6[:, L], Y[:, j]
            dn = (a[:, 1] - b[:, 1]) * R_EARTH / 1000.0
            de = (a[:, 2] - b[:, 2]) * R_EARTH * torch.cos(b[:, 1]) / 1000.0
            pos = torch.sqrt(dn ** 2 + de ** 2)
            dh = (a[:, 0] - b[:, 0]) / 1000.0
            err = {"pos_km": pos, "h_km": dh.abs(), "V_mps": (a[:, 3] - b[:, 3]).abs(),
                   "gamma_deg": torch.rad2deg(a[:, 4] - b[:, 4]).abs(), "state_km": torch.sqrt(pos ** 2 + dh ** 2)}
            err = {k: v.numpy() for k, v in err.items()}
            for n, (i, t) in enumerate(chunk):
                rows.append({"model": name, "lead_steps": L, "episode": i, "start_step": t,
                             **{k: float(err[k][n]) for k in LEAD_COLS}})
    return rows


def phase8_open_loop(R: Run, log=print) -> dict:
    """Phase 8, for R0, r0_staged, r0_nojepa and gru_direct on the test split:
    - lead_<arm>_seed<k>.csv: the state error at each part-D lookahead L (6, 24, 48 steps) from a start every
      cfg.open_loop_stride steps (lead_error_rows; the analysis pairs it with the hybrid at the same L, audit W6);
    - footprint_<arm>_seed<k>.csv: the drogue-point error from times to go (30, 120, 240 s and stage 9's; ttg, the
      last seconds of descent, not lookaheads) and from entry ("full"), models_v5.footprint_rows.
    A non-finite error marks the phase invalid."""
    import pandas as pd
    ttgs = open_loop_ttgs(R)
    bad, made = [], []
    for arm in R.cfg.open_loop_arms:
        for s in R.seeds:
            path = R.L.open_loop / f"footprint_{arm}_seed{s}.csv"
            lpath = R.L.open_loop / f"lead_{arm}_seed{s}.csv"
            if not (path.exists() and lpath.exists()):
                ck = model_ckpt(R, arm, s)
                if ck is None or not Path(ck).exists():
                    log(f"[open loop] {arm} seed {s}: no checkpoint yet")
                    continue
                with RG.allow("loading the training data", 60):
                    data = R.data()
                m, _, _ = M5.load_e3(str(ck), R.device)
                ad = M5.E3Adapter(m, R.device)
                test = data["test"]
                if not path.exists():
                    rows = [dict(r, lead="ttg") for r in M5.footprint_rows(ad, arm, test, ttgs)]
                    by_len: Dict[int, List[dict]] = {}
                    for e in test:
                        by_len.setdefault(len(e["u"]), []).append(e)
                    for n, eps in sorted(by_len.items()):
                        rows += [dict(r, lead="full") for r in M5.footprint_rows(ad, arm, eps, [n * 5.0])]
                    df = pd.DataFrame(rows)
                    df["split"], df["seed"], df["arm"] = "test", s, arm
                    R.L.write_csv(df, path)
                    log(f"[open loop] {arm} seed {s}: {len(df)} footprint rows")
                if not lpath.exists():
                    dl = pd.DataFrame(lead_error_rows(ad, arm, test, R.cfg.horizon_levels, R.cfg.open_loop_stride))
                    dl["split"], dl["seed"], dl["arm"] = "test", s, arm
                    R.L.write_csv(dl, lpath)
                    log(f"[open loop] {arm} seed {s}: {len(dl)} lead rows (L = {list(R.cfg.horizon_levels)})")
            df, dl = pd.read_csv(path), pd.read_csv(lpath)
            made += [path, lpath]
            if df.empty or not np.isfinite(df["err_km"].to_numpy(dtype=float)).all():
                bad.append(f"{arm} seed {s} (footprint)")
            if dl.empty or not np.isfinite(dl[list(LEAD_COLS)].to_numpy(dtype=float)).all():
                bad.append(f"{arm} seed {s} (lead)")
    want = 2 * len(R.cfg.open_loop_arms) * len(R.seeds)
    if len(made) < want:
        return {"status": "incomplete", "note": f"{len(made) // 2}/{want // 2} model-seeds evaluated"}
    if bad:
        return {"status": "invalid", "note": f"non-finite open-loop error: {', '.join(bad)}",
                "criteria": {"csv": len(made)}}
    return {"status": "pass", "criteria": {"csv": len(made), "ttg_s": ttgs, "full": True,
                                           "lead_steps": list(R.cfg.horizon_levels),
                                           "stride": R.cfg.open_loop_stride}, "artifacts": made}


PHASE_FN = {
    "1": phase1_gates,
    "2": phase2_train,
    "3": phase3_fly_staged,
    "4": lambda R, log=print: phase_gsweep(R, GSWEEP_PRIMARY, log, check_acts=True),
    "5": lambda R, log=print: phase_horizon(R, HORIZON_PRIMARY, log),
    "6": lambda R, log=print: phase_gsweep(R, GSWEEP_SECONDARY, log),
    "7": lambda R, log=print: phase_horizon(R, HORIZON_SECONDARY, log),
    "8": phase8_open_loop,
}


def _simulated_stall(ph: str, log) -> None:
    """Smoke test 12 only (JEPA_V6_FAULT=hang:<phase>): no progress until the watchdog fires and releases."""
    log(f"[fault] simulated stall before phase {ph} ({FAULT_ENV}); no progress from here on")
    wd = RG._WD[0] if RG._WD else None
    t0 = time.time()
    while time.time() - t0 < 300 and (wd is None or wd.fired is None):
        time.sleep(0.5)                                  # no touch(): no progress
    if wd is not None and wd.fired is not None:
        wd.acted.wait(120)
    raise RuntimeError(f"simulated stall before phase {ph}: "
                       + (f"the watchdog fired ({wd.fired})" if wd is not None and wd.fired else
                          "THE WATCHDOG DID NOT FIRE"))


def run_phase(R: Run, ph: str, log=None) -> Optional[dict]:
    """One phase of plan 5b: skipped when its .done marker exists; inside runguard_v5.stage (a raise is a stop rule
    when STOP_RULES is on); pass or invalid writes the marker (invalid listed in RUN_SUMMARY.txt), incomplete leaves
    it for the next session; status files rewritten afterwards."""
    name = dict(PHASES)[ph]
    log = log or R.L.logger(f"phase_{ph}")
    have = phase_done(R.L, ph)
    if have is not None:
        res = (have.get("info") or {}).get("status", "pass")
        log(f"[phase {ph}] {name}: done ({res}) at {have.get('time')}; skipped")
        return have.get("info")
    if RG.budget_stopped() or RG.STATE.get("stopped"):
        log(f"[phase {ph}] {name}: not started (session budget used up or the run stopped)")
        return None
    if os.environ.get(FAULT_ENV, "") == f"hang:{ph}":
        _simulated_stall(ph, log)
    out = None
    with RG.stage(f"phase {ph}: {name}", log) as rec:
        out = PHASE_FN[ph](R, log)
        st = out.get("status")
        arts = [a for a in out.pop("artifacts", []) if Path(a).exists()]
        if st in ("pass", "invalid"):
            R.L.mark_done(phase_path(R.L, ph), arts, json.loads(json.dumps(out, default=str)))
            rec["result"] = "done" if st == "pass" else f"INVALID ({out.get('note', '')})"
        else:
            rec["result"] = f"incomplete ({out.get('note', '')})"
        rec["note"] = out.get("note", "")
    try:
        status_v6(R)
    except Exception as e:                                # noqa: BLE001 (the status never stops a phase)
        log(f"[status] not written: {e}")
    return out


# ============================================================================
# Status
# ============================================================================
def phase_jobs(R: Run) -> Dict[str, List[dict]]:
    """The flights of every flying phase (status and the projection)."""
    return {"3": staged_jobs(R),
            "4": [j for g in R.cfg.g_limits for j in gsweep_jobs(R, GSWEEP_PRIMARY, g)],
            "5": [j for Ls in R.cfg.horizon_levels for j in horizon_jobs(R, HORIZON_PRIMARY, Ls)],
            "6": [j for g in R.cfg.g_limits for j in gsweep_jobs(R, GSWEEP_SECONDARY, g)],
            "7": [j for Ls in R.cfg.horizon_levels for j in horizon_jobs(R, HORIZON_SECONDARY, Ls)]}


def _type(j: dict) -> str:
    k = j["model"]["kind"]
    return {"physics_filtered": "mppi_physics", "e3": "mppi_e3", "v2": "mppi_v2", "hybrid": "mppi_hybrid",
            "fnpeg": "fnpeg"}.get(k, k)


def status_v6(R: Run, runtime: Optional[str] = None, write: bool = True) -> dict:
    """Done / total per phase and arm; flights per hour per arm type from the first 20 flights of a block; hours
    and units left at 2.33 units per L4-hour; r0_staged's seeds; phase markers."""
    runtime = runtime or (torch.cuda.get_device_name(0) if torch.cuda.is_available() else "cpu")
    rows, rate_by_type = [], {}
    for ph, js in phase_jobs(R).items():
        arms: Dict[tuple, List[dict]] = {}
        for j in js:
            arms.setdefault((j["suite"], j["controller"], j.get("load")), []).append(j)
        for (suite, arm, load), g in arms.items():
            t = S5._times(R.L, g)
            first = t[:20]
            rate = (len(first) - 1) / max(first[-1] - first[0], 1.0) * 3600 if len(first) >= 2 else None
            typ = _type(g[0])
            if rate and (typ not in rate_by_type or len(first) > rate_by_type[typ][1]):
                rate_by_type[typ] = (rate, len(first))
            rows.append({"phase": ph, "suite": suite, "arm": arm, "load": load, "type": typ, "done": len(t),
                         "total": len(g), "flights_per_h": round(rate, 1) if rate else None})
    for r in rows:
        rt = r["flights_per_h"] or rate_by_type.get(r["type"], (None,))[0] or DEFAULT_RATES.get(r["type"])
        r["hours_left"] = round((r["total"] - r["done"]) / rt, 2) if rt else None
    phases = []
    for ph, name in PHASES:
        rr = [r for r in rows if r["phase"] == ph]
        d = phase_done(R.L, ph)
        hl = [r["hours_left"] for r in rr if r["hours_left"] is not None]
        phases.append({"phase": ph, "name": name, "state": ((d.get("info") or {}).get("status", "pass") if d else
                                                             "todo"),
                       "done": sum(r["done"] for r in rr), "total": sum(r["total"] for r in rr),
                       "hours_left": round(sum(hl), 2) if hl else None})
    staged = []
    for s in R.seeds:
        d = R.L.model_dir(STAGED, s)
        staged.append({"seed": s, "state": "done" if (d / "ckpt.pt").exists() else
                       ("partial" if (d / "train_state.pt").exists() else "todo")})
    n_left = sum(st["state"] != "done" for st in staged)
    train_h = n_left * R.cfg.staged_hours_per_seed if phase_done(R.L, "2") is None else 0.0
    hours = sum(p["hours_left"] or 0.0 for p in phases) + train_h
    u = UNITS_PER_HOUR["L4"]
    doc = {"time": time.strftime("%Y-%m-%d %H:%M:%S"), "runtime": runtime, "phases": phases, "arms": rows,
           "r0_staged": staged, "rates_by_type": {k: round(v[0], 1) for k, v in rate_by_type.items()},
           "flights_done": int(sum(r["done"] for r in rows)), "flights_total": int(sum(r["total"] for r in rows)),
           "train_hours_left": round(train_h, 2), "hours_left": round(hours, 2), "units_per_hour_L4": u,
           "units_left": round(hours * u, 1), "phases_left": phases_left(R.L)}
    if write:
        import pandas as pd
        R.L.write_json(R.L.study / "status.json", doc)
        hp = R.L.study / "status_history.csv"
        new = pd.DataFrame([{"time": doc["time"], "runtime": runtime, "flights_done": doc["flights_done"],
                             "flights_total": doc["flights_total"], "hours_left": doc["hours_left"],
                             "units_left": doc["units_left"], "phases_left": " ".join(doc["phases_left"]),
                             **{f"phase{p['phase']}_done": p["done"] for p in phases},
                             **{f"phase{p['phase']}_total": p["total"] for p in phases}}])
        old = pd.read_csv(hp) if hp.exists() else None
        R.L.write_csv(pd.concat([old, new], ignore_index=True) if old is not None else new, hp)
    return doc


class SummaryV6(RG.Summary):
    """runguard_v5's RUN_SUMMARY.txt with v6's header and every phase's state from its marker, so a phase marked
    invalid in an earlier session stays listed in every later summary."""

    def text(self) -> str:
        t = super().text().replace("SpaceJEPA v5: summary", "ReEntryJEPA v6 (objective or recipe): summary", 1)
        if not isinstance(self.L, LayoutV6):
            return t
        lines = ["phases (00_study/phases/):"]
        for ph, name in PHASES:
            d = phase_done(self.L, ph)
            if d is None:
                st = "todo"
            else:
                info = d.get("info") or {}
                st = info.get("status", "pass")
                st = "done" if st == "pass" else (f"INVALID ({info.get('note', '')})" if st == "invalid" else st)
            lines.append(f"  {ph}. {name}: {st}")
        i = t.find("\nfailures this session")
        block = "\n".join(lines) + "\n"
        return t[:i + 1] + block + t[i:] if i >= 0 else t + "\n" + block


def use_summary_v6() -> None:
    """Setup: runguard_v5's one summary object writes v6's text (same state, same writer)."""
    RG.SUMMARY.__class__ = SummaryV6


def next_note(R: Run) -> str:
    left = phases_left(R.L)
    if not left:
        return "every phase is done: run the local analysis notebook (ReEntryAI_JEPA_v6_analysis_local.ipynb)"
    return (f"phases left: {', '.join(left)}; Run all again on an L4 runtime to continue (everything resumes from "
            "Drive)")
