"""
jepa/smoke_v6.py: the v6 study's smoke tests (jepa/plan_v6.md 5b), local, CPU, smoke mode.

    python jepa/smoke_v6.py prep        the fixture: a fake Drive with copies of the v3, v4, v5 smoke studies (the
                                        "Is JEPA needed?" smoke run's, JEPA_V6_FIXTURE, default %TEMP%/jepa_v5n_smoke)
                                        and the data; the R0 and E3 AS1/DS1 flights the v5 fixture lacks are flown into
                                        the copy (v6's Setup needs every stored 4.5 g flight it pairs with)
    python jepa/smoke_v6.py decisions   test 14 (the decision rules on planted effects; no Drive, seconds)
    python jepa/smoke_v6.py unit        tests 1-5, 7-9, 11, 13 (module level, a fresh fake Drive)
    python jepa/smoke_v6.py notebook    test 12 (simulated stall), then test 6 (the whole notebook on the smoke study,
                                        resuming after the watchdog's release), then test 10 (static checks and the
                                        nothing-to-do release on a rerun)
    python jepa/smoke_v6.py analysis    the local analysis notebook on the smoke study (after "notebook")
    python jepa/smoke_v6.py all

Work folder: JEPA_V6_SMOKE_WORK (default %TEMP%/jv6smoke). Results: <work>/results_<part>.json, one line per check.
The 14 tests (13 and 14 added after the code audit, 2026-11-30, its W7):
     1 the parameter count equals R0's            8 a g-limit job differs only in g_limit / amax_g
     2 the stage-2 config equals study_v4.r0_pi   9 git diff against space-jepa5-needed: no existing file changed
     3 the frozen world model's hash is unchanged 10 the notebook's release helper, hook, watchdog, nothing-to-do
     4 r0_staged loads and flies (V2 adapter)       release and final release cell
     5 resume is bit exact (training, flights)   11 a write outside ReEntryAI_jepa_v6/ raises
     6 one smoke flight per suite, limit, level  12 the watchdog releases on a simulated stall
     7 hybrid L=0 == mppi_filtered, L=full ==    13 the hybrid stitch with physics as the learned model (exact to L,
       the learned model                            then float32 rounding), four mutants caught, per-decision counts
                                                 14 every decision row of parts A, B, D on planted effects, with B1's
                                                    dilution null
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import List

SIM_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SIM_DIR))
os.chdir(SIM_DIR)

FIXTURE = Path(os.environ.get("JEPA_V6_FIXTURE") or Path(tempfile.gettempdir()) / "jepa_v5n_smoke")
WORK = Path(os.environ.get("JEPA_V6_SMOKE_WORK") or Path(tempfile.gettempdir()) / "jv6smoke")
NB = "ReEntryAI_JEPA_v6_objective_or_recipe.ipynb"
NB_A = "ReEntryAI_JEPA_v6_analysis_local.ipynb"
BASE_BRANCH = "origin/space-jepa5-needed"
RESULTS: List[dict] = []


def check(name: str, ok: bool, detail: str = "") -> bool:
    RESULTS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:2000]})
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}", flush=True)
    return bool(ok)


def section(t: str) -> None:
    print(f"\n==== {t} ====", flush=True)


def save_results(part: str) -> None:
    WORK.mkdir(parents=True, exist_ok=True)
    p = WORK / f"results_{part}.json"
    p.write_text(json.dumps(RESULTS, indent=1))
    n_ok = sum(r["pass"] for r in RESULTS)
    print(f"\n{part}: {n_ok}/{len(RESULTS)} checks passed ({p})", flush=True)


# ============================================================================
# Fixture
# ============================================================================
STUDIES = {"ReEntryAI_jepa_v3_smoke": "v3_smoke", "ReEntryAI_jepa_v4_smoke": "v4_smoke",
           "ReEntryAI_jepa_v5_smoke": "v5_smoke_b"}


def base_drive() -> Path:
    return WORK / "base_drive"


def data_path(drive: Path) -> Path:
    return drive / "ReEntryAI_jepa_data" / "wide_smoke"


def prep() -> Path:
    """The base fake Drive (once): the smoke studies, the data, and the stored 4.5 g AS1/DS1 flights of R0 and the E3
    arms (flown with v5's own runner and jobs, exactly as the needed notebook flies them)."""
    from jepa import runguard_v5 as RG
    from jepa import study_v4 as S4
    from jepa import study_v5 as S5
    from jepa import study_v6 as S6
    d = base_drive()
    marker = d / "PREP_DONE.json"
    if marker.exists():
        print(f"fixture ready: {d}")
        return d
    section(f"prep: fake Drive at {d} from {FIXTURE}")
    if d.exists():
        shutil.rmtree(d)
    for dst, src in STUDIES.items():
        shutil.copytree(FIXTURE / src, d / dst)
    shutil.copytree(FIXTURE / "wide_smoke", data_path(d))
    cfg5 = S5.StudyConfigV5.smoke()
    rt = S6.roots(d, "smoke")
    L3 = S4.v3_layout(rt["v3"])
    L4 = S5.v4_layout(rt["v4"])
    L5 = S5.LayoutV5(rt["v5"], read_only=[rt["v3"], rt["v4"]])
    RG.BEAT_DIR = WORK / "beat_prep"
    t0 = time.time()
    for arm in S6.LEARNED_INPUT:
        jobs = S5.jobs_robust(cfg5, L5, L3, L4, arm)
        S5.run_jobs(cfg5, jobs, L5, "cpu", 1, 1, True, print, f"prep {arm} AS1/DS1")
        print(f"  {arm}: {len(S5.done_ids(L5, jobs))}/{len(jobs)} AS1/DS1 flights ({(time.time() - t0) / 60:.1f} min)")
    marker.write_text(json.dumps({"time": time.strftime("%Y-%m-%d %H:%M:%S"), "fixture": str(FIXTURE)}))
    return d


def fresh_drive(name: str) -> Path:
    """A copy of the base fake Drive (each test group gets its own v6 folder)."""
    src = prep()
    dst = WORK / name
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(src, dst, ignore=shutil.ignore_patterns("PREP_DONE.json"))
    return dst


def load_data(drive: Path):
    from jepa import ablate_v4 as AB
    from jepa import study_v4 as S4
    return AB.load_data_v4(S4.StudyConfigV4.smoke(), str(data_path(drive)), "cpu")


def unit_run(drive: Path, v6_name: str = None):
    """A Run on a fake Drive (v6_name: another v6 folder next to the default, e.g. for a second copy)."""
    from jepa import study_v6 as S6
    cfg = S6.StudyConfigV6.smoke()
    R = S6.make_run(cfg, drive, data_fn=lambda: load_data(drive), data_dirs=[str(data_path(drive))])
    if v6_name:
        rt = S6.roots(drive, "smoke")
        R.L = S6.LayoutV6(Path(drive) / v6_name, read_only=[rt["v3"], rt["v4"], rt["v5"], rt["data"]]).make()
    return R


def _same(a: dict, b: dict) -> List[str]:
    """Fields of two flight records (result + telemetry) that differ, labels and timings ignored."""
    import math
    import numpy as np
    from jepa import study_v5 as S5
    skip = set(S5._SKIP) | {"wall_s", "git_commit", "plan_ms_mean", "plan_ms_max", "plan_ms_median", "plan_ms_p99"}
    ra, rb = a["result"], b["result"]
    bad = [k for k in ra if k in rb and k not in skip and not (ra[k] == rb[k] or (
        isinstance(ra[k], float) and isinstance(rb[k], float) and math.isnan(ra[k]) and math.isnan(rb[k])))]
    ta, tb = a["telemetry"], b["telemetry"]
    bad += [f"tel.{k}" for k in ta if k in tb and k not in ("dec_ms",) and not np.array_equal(ta[k], tb[k], equal_nan=True)]
    if not tb or not ta:
        bad.append("telemetry missing")
    return bad


def _rec(L, job) -> dict:
    from jepa import fly_v5 as F5
    from jepa import study_v6 as S6
    fid = F5.flight_id_v5(job)
    return S6.read_record(L.result_path(fid), L.telemetry_path(fid))


def _sub(args: List[str], env_extra: dict = None, timeout: int = 7200) -> subprocess.CompletedProcess:
    env = {**os.environ, "PYTHONIOENCODING": "utf-8", **(env_extra or {})}
    if "JEPA_V5_FAIL_AT" not in (env_extra or {}):
        env.pop("JEPA_V5_FAIL_AT", None)
    return subprocess.run([sys.executable, str(Path(__file__).resolve())] + args, env=env, capture_output=True,
                          text=True, encoding="utf-8", errors="replace", timeout=timeout, cwd=SIM_DIR)


# ---- helpers run in subprocesses (test 5: a simulated disconnect kills the process) ----
def _train_child(drive: str, v6_name: str, seed: int) -> None:
    import torch
    from jepa import runguard_v5 as RG
    from jepa import staging_v6 as ST
    torch.set_num_threads(4)
    RG.BEAT_DIR = WORK / f"beat_{v6_name}"
    R = unit_run(Path(drive), v6_name)
    info = ST.train_staged_seed(R.cfg4, R.data(), R.L, seed, ST.nojepa_ckpt(R.nojepa_root, seed), R.L4.ckpt("R0", seed),
                                "cpu", print)
    print("TRAINED", json.dumps({k: info.get(k) for k in ("val0_T_first", "val_end_T_first", "cached")}))


def _fly_child(drive: str, v6_name: str, kind: str) -> None:
    import torch
    from jepa import runguard_v5 as RG
    from jepa import study_v6 as S6
    torch.set_num_threads(4)
    RG.BEAT_DIR = WORK / f"beat_{v6_name}"
    R = unit_run(Path(drive), v6_name)
    S6.run_jobs_v6(R, flight_resume_jobs(R, kind), print, f"t5 {kind}")
    print("FLOWN")


def flight_resume_jobs(R, kind: str) -> List[dict]:
    """Two model groups (seeds 0 and 1), one condition each: the fail point after the first group."""
    from jepa import study_v6 as S6
    c = R.a256()[0]
    if kind == "hybrid":
        return [S6.horizon_job(R, c, "R0", 6, s) for s in R.seeds]
    return [S6.gsweep_job(R, c, "R0", 8.0, s) for s in R.seeds]


# ============================================================================
# Test 14: the decision rules on planted effects (no Drive, seconds)
# ============================================================================
def decisions() -> None:
    """Test 14 (audit W7): every decision row of parts A, B and D (jepa/analysis_v6.py, the code the analysis notebook
    runs) on synthetic cubes with planted effects, including B1's dilution null, which the raw contrast Delta(6) -
    Delta(full) reads as "contradicts the framing" and kappa must not."""
    import numpy as np
    from jepa import analysis_v6 as AV
    section("14. the decision rules on planted effects")
    st = AV.Stats(range(5), 400)
    E = AV.EFFECT
    n = [100]

    def syn(effect, base=0.5, noise=0.1):
        n[0] += 1
        return AV.synthetic(n[0], base=base, effect=effect, noise=noise)

    def binary(p, n_cases=400, n_atm=2):
        n[0] += 1
        return (np.random.default_rng(n[0]).random((1, n_atm, n_cases)) < p).astype(float)

    def m(X):
        return float(np.nanmean(X))

    def pin(X, target):
        """X shifted by a constant so its mean is exactly target: a planted null holds exactly in the sample, so the
        test checks the rule's logic, not a 95% interval's luck."""
        return X + (target - m(X))

    # ---- part A: the share of the r0_nojepa -> R0 gap that r0_staged closes ----
    got_a, want_a = {}, {}
    r0, nj = syn(0.0), syn(E)
    for name, g_true, want in (("A256 like R0", 1.0, "≈ R0"), ("A256 like r0_nojepa", 0.0, "stays near r0_nojepa"),
                               ("A256 halfway", 0.5, "inconclusive")):
        stg = syn(E * (1.0 - g_true))
        if g_true == 0.5:
            stg = pin(stg, m(nj) - 0.5 * (m(nj) - m(r0)))
        gap = st.estimate(f"t14 {name} gap", [nj, stg, r0], AV.st_gap_closed)
        res = AV.reading_part_a("A256", gap, st.compare(f"t14 {name} edge", nj, r0),
                                st.compare(f"t14 {name} vs R0", stg, r0), st.compare(f"t14 {name} vs nj", stg, nj))
        got_a[name], want_a[name] = res, want
    ts = np.arange(400) % 5
    b0, b1 = binary(0.42), binary(0.64)
    for name, p, want in (("AS1 lands like R0", 0.42, "lands like R0"), ("AS1 lands like r0_nojepa", 0.64,
                                                                           "lands like r0_nojepa"),
                          ("AS1 halfway", 0.53, "inconclusive")):
        bs = binary(p)
        if want == "inconclusive":
            bs = pin(bs, m(b1) - 0.5 * (m(b1) - m(b0)))
        gap = st.estimate(f"t14 {name} gap", [b1, bs, b0], AV.st_gap_closed, ts)
        res = AV.reading_part_a("AS1", gap, st.compare(f"t14 {name} edge", b1, b0, "success", ts),
                                st.compare(f"t14 {name} vs R0", bs, b0, "success", ts),
                                st.compare(f"t14 {name} vs nj", bs, b1, "success", ts))
        got_a[name], want_a[name] = res, want
    no_edge = pin(syn(0.0), m(r0))
    res = AV.reading_part_a("A256", st.estimate("t14 no edge gap", [no_edge, syn(0.0), r0], AV.st_gap_closed),
                            st.compare("t14 no edge", no_edge, r0), st.compare("t14 ne r0", no_edge, r0),
                            st.compare("t14 ne nj", no_edge, no_edge))
    got_a["no edge to split"], want_a["no edge to split"] = res, "inconclusive"
    bad_a = [k for k in want_a if want_a[k] not in (got_a[k][0] + " | " + got_a[k][1])]
    check("14a. part A: r0_staged planted like R0, like r0_nojepa and halfway, on A256 (clustered bootstrap) and AS1 "
          "(binary landings, two-stage bootstrap by training seed), read as like R0 / like r0_nojepa / inconclusive; "
          "no edge between R0 and r0_nojepa reads as inconclusive", not bad_a,
          f"({ {k: got_a[k][0] for k in bad_a} })")

    # ---- part B: the g-limit interaction ----
    PRIM = ("R0", "r0_nojepa", "mppi_filtered", "fnpeg")
    allc = {a: True for a in PRIM}
    got_b, want_b = {}, {}
    for name, deltas, want in (("constant edge", (E, E, E), "holds across g limits"),
                               ("shrinks", (0.0, E, 2 * E), "edge shrinks"),
                               ("grows", (2 * E, E, 0.0), "the opposite of the framing")):
        lo, mid, hi = deltas                                    # Delta(3.5 g), Delta(4.5 g), Delta(8 g)
        cub = {g: (syn(0.0), syn(d)) for g, d in ((3.5, lo), (4.5, mid), (8.0, hi))}
        if name == "constant edge":
            cub = {g: (a, pin(b, m(a) + E)) for g, (a, b) in cub.items()}
        per_g = {g: st.compare(f"t14 B {name} {g}", b, a) for g, (a, b) in cub.items()}
        prim = st.compare(f"t14 B {name} prim", cub[3.5][1] - cub[3.5][0], cub[8.0][1] - cub[8.0][0])
        fl = AV.floor_part_b({a: 0.95 for a in PRIM}, PRIM, allc)
        got_b[name], want_b[name] = AV.reading_part_b(prim, per_g, fl, False, 3.5, 8.0), want
    fl_yes = AV.floor_part_b({"R0": 0.3, "r0_nojepa": 0.2, "mppi_filtered": 0.4, "fnpeg": 0.1}, PRIM, allc)
    fl_no = AV.floor_part_b({"R0": 0.3, "r0_nojepa": 0.2, "mppi_filtered": 0.4, "fnpeg": 0.9}, PRIM, allc)
    fl_pend = AV.floor_part_b({"R0": 0.3, "r0_nojepa": 0.2, "mppi_filtered": 0.4}, PRIM, {**allc, "fnpeg": False})
    got_b["floor"] = AV.reading_part_b(prim, per_g, fl_yes, False, 3.5, 8.0)
    want_b["floor"] = "floor effect"
    got_b["floor arm incomplete"] = AV.reading_part_b(prim, per_g, fl_pend, False, 3.5, 8.0)
    want_b["floor arm incomplete"] = "pending"
    got_b["invalid phase 4"] = AV.reading_part_b(prim, per_g, fl_no, True, 3.5, 8.0)
    want_b["invalid phase 4"] = "design failure"
    zero_at_lo = {g: (a, pin(b, m(a) + d)) for g, d in ((3.5, 0.0), (4.5, E), (8.0, 0.0))
                  for a, b in [(syn(0.0), syn(d))]}
    pg = {g: st.compare(f"t14 B z {g}", b, a) for g, (a, b) in zero_at_lo.items()}
    pz = st.compare("t14 B z prim", zero_at_lo[3.5][1] - zero_at_lo[3.5][0], zero_at_lo[8.0][1] - zero_at_lo[8.0][0])
    got_b["no edge at a limit"] = AV.reading_part_b(pz, pg, fl_no, False, 3.5, 8.0)
    want_b["no edge at a limit"] = "inconclusive"
    bad_b = [k for k in want_b if want_b[k] not in " | ".join(got_b[k])]
    check("14b. part B: a constant edge reads as 'holds across limits', a planted shrink / growth as shrinks / grows, "
          "a collapse of every primary arm as the floor, a missing primary arm as pending (not 'no floor'), an "
          "invalid phase 4 as left out, and no edge at one limit as inconclusive (not 'holds')",
          fl_yes is True and fl_no is False and fl_pend is None and not bad_b, f"({ {k: got_b[k][0] for k in bad_b} })")

    # ---- part D: the dilution-corrected horizon estimand ----
    K, LV = 188, (6, 24, 48)
    gR, gN = 0.5, 0.5 - E                                       # each arm's gain over physics at full horizon
    gbar = 0.5 * (gR + gN)

    def flights(edge_at, w, null=False, gb=gbar):
        """F, R0[L], NJ[L]: the learned share w(L) of the two arms' mean gain over physics (gb at full; negative: the
        learned arms worse than physics), and the edge edge_at(L) split evenly between them. null: NJ[L] shifted so
        kappa(L) is exactly 0 in the sample (pin's reason)."""
        F = syn(0.0, base=1.0)
        R, N = {}, {}
        for L in LV + (K,):
            ww = 1.0 if L == K else w[L]
            e = E if L == K else edge_at(L)
            R[L] = syn(-(ww * gb + e / 2), base=1.0)
            N[L] = syn(-(ww * gb - e / 2), base=1.0)
        if null:
            dK, gK = m(N[K]) - m(R[K]), m(F) - 0.5 * (m(R[K]) + m(N[K]))
            for L in LV:
                d, g = m(N[L]) - m(R[L]), m(F) - 0.5 * (m(R[L]) + m(N[L]))
                N[L] = N[L] + (g / gK - d / dK) / (1 / dK + 1 / (2 * gK))
        return F, R, N

    ok_all = lambda a, L: True                                   # noqa: E731
    w = {6: 0.2, 24: 0.5, 48: 0.8}
    got_d, want_d = {}, {}
    for name, edge_at, ww, valid, want, lvl, gb in (
            ("dilution null", lambda L: w[L] * E, w, ok_all, AV.ROW_NULL[1], 6, gbar),
            ("front-loaded edge", lambda L: E, w, ok_all, AV.ROW_FRONT[1], 6, gbar),
            ("back-loaded edge", lambda L: 0.0, w, ok_all, AV.ROW_BACK[1], 6, gbar),
            ("floor at L = 6", lambda L: (0.0 if L == 6 else w[L] * E), {**w, 6: 0.0}, ok_all, AV.ROW_NULL[1], 24,
             gbar),
            ("L = 6 invalid for r0_nojepa", lambda L: w[L] * E, w, lambda a, L: not (a == "r0_nojepa" and L == 6),
             AV.ROW_NULL[1], 24, gbar),
            ("dilution null, learned arms worse than physics", lambda L: w[L] * E, w, ok_all, AV.ROW_NULL[1], 6,
             -0.3),
            ("front-loaded edge, learned arms worse than physics", lambda L: E, w, ok_all, AV.ROW_FRONT[1], 6,
             -0.3)):
        F, R_, N_ = flights(edge_at, ww, null=want == AV.ROW_NULL[1], gb=gb)
        d = AV.part_d(st, F, R_, N_, K, LV, valid)
        got_d[name] = d
        want_d[name] = (want, lvl)
    F, R_, N_ = flights(lambda L: w[L] * E, w)
    R_[K] = syn(-E / 2, base=1.0)                               # the learned arms no better than physics on average
    N_[K] = pin(syn(E / 2, base=1.0), 2 * m(F) - m(R_[K]))
    got_d["no gain over physics"] = AV.part_d(st, F, R_, N_, K, LV, ok_all)
    want_d["no gain over physics"] = ("not identifiable", 6)
    F, R_, N_ = flights(lambda L: w[L] * E, w)
    N_[6] = N_[6].copy()
    N_[6][0, 0, 0] = np.nan
    got_d["a flight missing"] = AV.part_d(st, F, R_, N_, K, LV, ok_all)
    want_d["a flight missing"] = ("pending", None)
    bad_d = [k for k, (txt, lvl) in want_d.items()
             if txt not in " | ".join(got_d[k]["decision"]) or got_d[k].get("primary_level") != lvl]
    raw = got_d["dilution null"]["raw_6"]
    check("14c. part D: the dilution null (Delta grows with L only because more of the plan is learned) reads as 'no "
          "dependence on horizon', not 'contradicts', although the raw Delta(6) - Delta(full) CI is below 0; a planted "
          "front-loaded / back-loaded edge reads as row 1 / row 3, also when the learned arms are worse than physics; "
          "the floor at L = 6 and a level invalid for one arm move the primary level to 24; no gain over physics is "
          "'not identifiable'; a missing flight is pending",
          not bad_d and raw["ci_hi"] < 0,
          f"({ {k: (got_d[k]['decision'][0], got_d[k].get('primary_level')) for k in bad_d} }; raw Δ(6) - Δ(full) "
          f"{AV.fmt(raw)}; kappa(6) null {AV.fmt(got_d['dilution null']['kappa'][6])})")


# ============================================================================
# Test 13: the hybrid stitch
# ============================================================================
def stitch_test(R) -> None:
    """Test 13 (audit W7): the hybrid's stitch with mppi_filtered's physics as the "learned" model must reproduce
    pure physics (exact to step L, then float32 hand-off rounding); four mutants of HybridAdapter.rollout must be
    caught; one context() call opens one decision per flight it serves."""
    import inspect
    import math
    import textwrap
    import torch
    from jepa import fly_v5 as F5
    from jepa import horizon_v6 as H
    from jepa import study_v6 as S6
    section("13. the hybrid stitch with physics as the learned model; mutants; per-decision no-cross counts")

    class PhysAsLearned:
        """mppi_filtered's physics behind the learned-model interface: a correct stitch reproduces pure physics."""
        rf, M = 2, 1

        def __init__(self):
            self.p = F5.FilteredPhysicsAdapter("cpu", frozen=True)

        def context(self, y_hists, jobs):
            return self.p.context(y_hists, jobs).float()

        def rollout(self, s0, y0, uh, u, n_sub, h_stop):
            return self.p.rollout(s0, y0, uh, u, n_sub, h_stop)

    torch.manual_seed(0)
    B, K, h_stop = 64, 188, 7600.0
    y0 = torch.tensor([[120000.0, 0.1, 0.2, 7800.0, math.radians(-1.6), 0.4]], dtype=torch.float32).repeat(B, 1)
    y0[:, 4] += torch.linspace(-0.004, 0.004, B)
    u = (torch.rand(B, K) * 2 - 1) * math.radians(90)
    uh = torch.zeros(B, 24)
    ctx5 = torch.tensor([[0.5, 0.0, 1.0, 1.0, 1.0]], dtype=torch.float64).repeat(B, 1)[None]   # float32-exact
    s0 = torch.cat([ctx5, ctx5, torch.zeros(1, B, 1, dtype=torch.float64)], -1)
    y_ref, g_ref = F5.FilteredPhysicsAdapter("cpu", frozen=True).rollout(ctx5, y0, uh, u, 2, h_stop)

    def first_cross(y):
        c_ = y[..., 0] <= h_stop
        return torch.where(c_.any(-1), c_.float().argmax(-1), torch.full(c_.shape[:-1], -1.0)).long()

    def stitch(cls, L):
        ad_ = cls(PhysAsLearned(), L, "cpu", check=True)
        ad_.D = 5
        y6, gl = ad_.rollout(s0, y0, uh, u, 2, h_stop)
        n_ = min(y6.shape[2], y_ref.shape[2])
        dd = (y6[:, :, :n_] - y_ref[:, :, :n_]).abs()
        # rollout_physics freezes a row once below h_stop and checks its early stop every 5 of its own steps
        # (physics_v4.py), so the tail, which counts from L, may end up to 4 frozen rows apart: what the cost reads, the
        # first crossing of every sample, must be the same
        fa, fb = first_cross(y6[:, :, :n_]), first_cross(y_ref[:, :, :n_])
        return {"head": float(dd[:, :, :L + 1].max()), "h_m": float(dd[..., 0].max()), "V_mps": float(dd[..., 3].max()),
                "g": float((gl[:, :, :n_ - 1] - g_ref[:, :, :n_ - 1]).abs().max()),
                "rows": (int(y6.shape[2]), int(y_ref.shape[2])), "handoff": float(ad_.handoff["max_abs"]),
                "same_first_crossing": bool(torch.equal(fa, fb)),
                "lengths_ok": int(y6.shape[2]) == int(y_ref.shape[2]) or bool((fa >= 0).all() and (fb >= 0).all())}

    def within(r):
        return (r["head"] == 0.0 and r["h_m"] <= 1.0 and r["V_mps"] <= 0.1 and r["g"] <= 1e-4
                and r["same_first_crossing"] and r["lengths_ok"])

    good = {L: stitch(H.HybridAdapter, L) for L in (6, 24, 48)}
    src = textwrap.dedent(inspect.getsource(H.HybridAdapter.rollout))
    mutants = {"tail flown on u, not u[:, L:]": ("u_t = u[:, L:].repeat_interleave(M, 0)",
                                                 "u_t = u.repeat_interleave(M, 0)"),
               "bank not replayed to step L": ("c[:, 0] = sig_L", "c[:, 0] = c[:, 0]"),
               "hand-off a step early": ("y_hand = y6_l[:, :, L].reshape(B * M, 6)",
                                         "y_hand = y6_l[:, :, L - 1].reshape(B * M, 6)"),
               "a step lost at the join": ("y6_t[:, :, 1:].to(y6_l.dtype)", "y6_t[:, :, 2:].to(y6_l.dtype)")}
    missing = [k for k, (a_, _) in mutants.items() if a_ not in src]
    caught = {}
    for name, (a_, b_) in mutants.items():
        if a_ in src:
            ns = {}
            exec(compile(src.replace(a_, b_), f"<mutant: {name}>", "exec"), vars(H), ns)
            cls = type("HybridMutant", (H.HybridAdapter,), {"rollout": ns["rollout"]})
            caught[name] = all(not within(stitch(cls, L)) for L in (6, 24, 48))

    # per-decision counts: one context() call opens one decision for each flight it serves
    jobs13 = [S6.horizon_job(R, cc, "R0", 6, 0, stage="t13") for cc in R.a256()[:2]]
    yh = torch.zeros(2, 12)
    yh[:, 6] = 0.5
    ad13 = H.HybridAdapter(PhysAsLearned(), 6, "cpu")
    s1 = ad13.context([yh], jobs13[:1]).repeat(1, B, 1)          # decision 1 (flight 0): two MPPI iterations
    ad13.rollout(s1, y0, uh, u, 2, h_stop)
    ad13.rollout(s1, y0, uh, u, 2, h_stop)
    s2 = ad13.context([yh], jobs13[:1]).repeat(1, B, 1)          # decision 2: a 12-step plan never reaches the drogue
    ad13.rollout(s2, y0, uh, u[:, :12], 2, h_stop)
    c3 = ad13.context([yh, yh], jobs13)                          # decision 3 (flight 0) and 1 (flight 1), one batch
    ad13.rollout(torch.cat([c3[:, :1].repeat(1, B // 2, 1), c3[:, 1:].repeat(1, B // 2, 1)], 1), y0, uh, u, 2, h_stop)
    f0, f1 = (ad13.fields(H.F.flight_id(j)) for j in jobs13)
    sh0 = ad13.decision_shares(H.F.flight_id(jobs13[0]))
    ref_nc = int((~(y_ref[..., 0] <= h_stop).any(-1)).sum())     # pure physics' no-cross samples on the full plan
    dec = {"flight 0": {k: f0[k] for k in ("v6_decisions", "v6_rollouts", "v6_nocross_rows", "v6_blind_decisions",
                                           "v6_fully_blind_decisions")}, "shares": [round(float(x), 4) for x in sh0],
           "flight 1": {k: f1[k] for k in ("v6_decisions", "v6_rollouts", "v6_nocross_rows")}, "physics no-cross": ref_nc}
    dec_ok = (f0["v6_decisions"] == 3 and f0["v6_rollouts"] == 4 and f0["v6_nocross_rows"] == 3 * B + B // 2
              and f1["v6_decisions"] == 1 and f1["v6_rollouts"] == 1 and f1["v6_nocross_rows"] == B // 2
              and len(sh0) == 3 and sh0[1] == 1.0 and abs(sh0[0] - ref_nc / B) < 1e-12
              and f0["v6_blind_decisions"] == int((sh0 >= H.BLIND_SHARE).sum()) and f0["v6_fully_blind_decisions"] >= 1
              and len(ad13.telemetry(H.F.flight_id(jobs13[0]))["v6_decision_nocross_share"]) == 3)
    check("13. the hybrid stitch with physics as the 'learned' model reproduces pure physics at L = 6, 24, 48 (rows "
          "0..L identical, the tail within 1 m, 0.1 m/s and 1e-4 g of float32 hand-off rounding, every sample's first "
          "crossing the same, exact hand-off); each mutant (tail flown on u instead of u[:, L:], bank not replayed, hand-off a step early, a step "
          "lost at the join) is caught; per decision: one context() call opens one decision per flight, a 12-step plan "
          "is a fully blind decision, a mixed batch counts each flight's rows apart",
          all(within(r) and r["handoff"] == 0.0 for r in good.values()) and not missing and caught
          and all(caught.values()) and dec_ok,
          f"(good {good}; caught {caught}; mutant source missing {missing}; decisions {dec})")


# ============================================================================
# Tests 1-5, 7-9, 11, 13
# ============================================================================
def unit() -> None:
    import numpy as np
    import torch
    from jepa import fly_v5 as F5
    from jepa import horizon_v6 as H
    from jepa import models_v2 as V
    from jepa import models_v5 as M5
    from jepa import runguard_v5 as RG
    from jepa import staging_v6 as ST
    from jepa import study_v4 as S4
    from jepa import study_v5 as S5
    from jepa import study_v6 as S6
    drive = fresh_drive("drive_unit")
    RG.BEAT_DIR = WORK / "beat_unit"
    R = unit_run(drive)
    cfg4 = R.cfg4

    # ---- 11: the write guard ----
    section("11. a write outside ReEntryAI_jepa_v6/ raises")
    refused = []
    for p in (R.L5.root / "00_study" / "x.json", R.L4.root / "x.json", R.L3.root / "x.json", data_path(drive) / "x.pkl",
              drive / "x.json", drive / "ReEntryAI_jepa_v6_other" / "x.json", R.L.root.parent / "elsewhere.json"):
        try:
            R.L.write_json(p, {"x": 1})
            refused.append((str(p), False))
        except S6.ReadOnlyViolation:
            refused.append((str(p), True))
    try:
        S6.LayoutV6(drive / "ReEntryAI_jepa_v5_smoke")
        named = False
    except S6.ReadOnlyViolation:
        named = True
    R.L.write_json(R.L.study / "guard_ok.json", {"ok": 1})
    check("11. writes to v3, v4, v5, the data, Drive's root or another folder raise ReadOnlyViolation; a layout on a "
          "folder not named ReEntryAI_jepa_v6* raises; a write inside the v6 folder works",
          all(ok for _, ok in refused) and named and (R.L.study / "guard_ok.json").exists()
          and not (R.L5.root / "00_study" / "x.json").exists(), f"({[p for p, ok in refused if not ok]})")

    # ---- 1, 2: parameter count and stage-2 config ----
    section("1-2. parameter count and stage-2 config")
    full4 = S4.StudyConfigV4()
    n_full = M5.r0_param_count(full4.r0_arch)
    nj0 = ST.nojepa_ckpt(R.nojepa_root, 0)
    wm, pi, _, ck = ST.build_staged(cfg4, 0, nj0, "cpu")
    r0 = V.load_checkpoint_v2(str(R.L4.ckpt("R0", 0)), "cpu")
    n_smoke, n_r0 = ST.n_params(wm, pi), ST.n_params(r0["wm"], r0["pi"])
    check("1. the parameter count equals R0's: full architecture 2,454,531 (models_v5.r0_param_count), smoke "
          "r0_staged = R0's smoke checkpoint = r0_param_count", n_full == ST.R0_PARAMS_FULL == 2_454_531
          and n_smoke == n_r0 == M5.r0_param_count(cfg4.r0_arch), f"(full {n_full:,}; smoke {n_smoke:,} vs R0 {n_r0:,})")
    cc_full = ST.config_check(full4, ST.stage2_cfg(full4, 0), None)
    cc_smoke = ST.config_check(cfg4, ST.stage2_cfg(cfg4, 0), r0.get("extra"))
    bad_tc = ST.stage2_cfg(cfg4, 0)
    bad_tc.lr = bad_tc.lr * 2
    cc_bad = ST.config_check(cfg4, bad_tc, r0.get("extra"))
    tcf = ST.stage2_cfg(full4, 0)
    check("2. the stage-2 config equals study_v4.r0_pi field by field (full: 6000 steps, batch 512, warmup 300, lr 1e-3, "
          "wd 1e-4, curriculum 16/32/48 at 0/30/60%) and R0's own checkpoint (smoke); a changed lr is caught",
          not cc_full["diff_r0_pi"] and not cc_full["r0_pi_cfg_found"] and cc_smoke["ok"] and cc_smoke["r0_pi_cfg_found"]
          and not cc_bad["ok"] and (tcf.steps, tcf.batch, tcf.warmup, tcf.lr, tcf.weight_decay) == (6000, 512, 300, 1e-3, 1e-4)
          and [tuple(x) for x in tcf.curriculum] == [(0.0, 16), (0.3, 32), (0.6, 48)],
          f"(full {cc_full['diff_r0_pi']}, smoke {cc_smoke['diff_r0_pi']} / {cc_smoke['diff_r0_ckpt']}, bad "
          f"{list(cc_bad['diff_r0_pi'])})")

    # ---- 3: stage 2 on the frozen world model ----
    section("3. the frozen world model")
    t0 = time.time()
    info = ST.train_staged_seed(cfg4, R.data(), R.L, 0, nj0, R.L4.ckpt("R0", 0), "cpu", print)
    st = V.load_checkpoint_v2(str(R.L.ckpt(S6.STAGED, 0)), "cpu")
    nj = V.load_checkpoint_v2(str(nj0), "cpu")
    sa, sb = st["wm"].state_dict(), nj["wm"].state_dict()
    same_wm = set(sa) == set(sb) and all(torch.equal(sa[k], sb[k]) for k in sa)
    crit = info.get("criteria", {})
    check("3. the world model is hash-identical before and after stage 2, and equal to r0_nojepa's tensor by tensor; "
          "every criterion recorded (losses finite, validation loss fell, config equal, R0's parameter count)",
          same_wm and crit.get("wm_hash_identical") and crit.get("val_fell") and crit.get("config_equal")
          and crit.get("param_count") == n_r0 and (R.L.model_dir(S6.STAGED, 0) / "model.json").exists(),
          f"(val {info['val0_T_first']:.4g} -> {info['val_end_T_first']:.4g}, {time.time() - t0:.0f}s)")

    # ---- 4: r0_staged flies through the V2 adapter ----
    section("4. r0_staged loads and flies")
    ad = F5.load_adapter_v5("v2", str(R.L.ckpt(S6.STAGED, 0)), "cpu", None, R.cfg5.v2_chunk)
    job = [j for j in S6.staged_jobs(R) if j["seed"] == 0 and j["suite"] == "A256"][0]
    S5.run_jobs(R.cfg5, [job], R.L, "cpu", 1, 1, True, print, "t4")
    rec = _rec(R.L, job)
    check("4. r0_staged loads as a models_v2 checkpoint through fly_v5's V2 adapter and flies an A256 flight under v2's "
          "MPPI (record and telemetry written, with the git commit)",
          type(ad).__name__.startswith("V2") and rec is not None and rec["result"].get("outcome") is not None
          and bool(rec["telemetry"]) and rec["result"].get("git_commit"),
          f"({type(ad).__name__}; outcome {rec and rec['result'].get('outcome')}, miss {rec and rec['result'].get('miss_km')})")

    # ---- 8: the g-limit jobs ----
    section("8. a g-limit job differs only in its limit")
    c, s = R.a256()[0], R.seeds[0]
    rows = []
    for arm in S6.GSWEEP_PRIMARY + S6.GSWEEP_SECONDARY:
        for g in R.cfg.g_limits:
            a = S6.gsweep_job(R, c, arm, g, s)
            b = S6.job_45(R, c, arm, None if arm == "fnpeg" else s, S6.STAGE_G)
            top = sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))
            if arm == "fnpeg":
                inner = sorted(k for k in set(a["model"]["cfg"]) | set(b["model"]["cfg"])
                               if a["model"]["cfg"].get(k) != b["model"]["cfg"].get(k))
                ok = top == ["controller", "model"] and inner == ["amax_g"] and a["model"]["cfg"]["amax_g"] == g
            else:
                inner = sorted(k for k in set(a["mppi"]) | set(b["mppi"]) if a["mppi"].get(k) != b["mppi"].get(k))
                ok = top == ["g_limit", "load", "mppi"] and inner == ["g_limit"] and a["mppi"]["g_limit"] == g \
                    and a["mppi"]["seed"] == b["mppi"]["seed"]
            rows.append((arm, g, ok, top, inner))
    g5 = S6.gate_g5(R, print)
    check("8. every 8 g / 3.5 g job equals its arm's 4.5 g job except the load label and g_limit (MPPI, same noise "
          "seed) or the controller label and amax_g (FNPEG); gate G5 passes on the same jobs",
          all(r[2] for r in rows) and g5.get("pass") and g5.get("n") == len(rows),
          f"({[r for r in rows if not r[2]]}; G5 {g5.get('pass')})")

    # ---- 7: the hybrid's anchors, bit for bit ----
    section("7. hybrid L = 0 == mppi_filtered, hybrid L = full == the learned model")
    conds = R.a256()[:2]
    mppi = R.cfg5.mppi()

    def fly(jobs, adapter):
        return F5.run_mppi_v5(jobs, adapter, mppi, n_sub=int(mppi.get("n_sub", 2)), max_rows=R.cfg5.max_rows,
                              verbose=False)

    jf = [S6.job_45(R, cc, "mppi_filtered", 0, "t7") for cc in conds]
    j0 = [S6.horizon_job(R, cc, "R0", 0, 0, stage="t7") for cc in conds]
    jr = [S6.job_45(R, cc, "R0", 0, "t7") for cc in conds]
    jk = [S6.horizon_job(R, cc, "R0", R.cfg5.horizon(), 0, stage="t7") for cc in conds]
    a = fly(jf, F5.load_adapter_v5("physics_filtered", None, "cpu", beta=R.beta))
    b = fly(j0, H.load_hybrid(j0[0]["model"], "cpu", R.cfg5.v2_chunk))
    c_ = fly(jr, F5.load_adapter_v5("v2", jr[0]["model"]["ckpt"], "cpu", None, R.cfg5.v2_chunk))
    hk = H.load_hybrid(jk[0]["model"], "cpu", R.cfg5.v2_chunk)
    d = fly(jk, hk)
    d0 = [_same(x, y) for x, y in zip(a, b)]
    dk = [_same(x, y) for x, y in zip(c_, d)]
    nc = [hk.fields(r["result"]["v4_flight_id"]) for r in d]
    check("7. on the CPU, hybrid L = 0 equals mppi_filtered and hybrid L = full equals R0's own adapter bit for bit "
          "(every result field and telemetry array), and the hybrid counts its no-cross samples",
          all(not x for x in d0) and all(not x for x in dk) and all(f["v6_nocross_rows"] > 0 for f in nc),
          f"(L=0 diffs {d0}; L=full diffs {dk}; no-cross {[(f['v6_nocross_samples'], f['v6_nocross_rows']) for f in nc]})")

    # ---- 13: the stitch itself (the anchors of test 7 never reach it) ----
    stitch_test(R)

    # ---- 5: resume after a simulated disconnect (training and flights), in subprocesses ----
    section("5. resume is bit exact (training and flights)")
    procs = {}
    for tag, args, env in (("train_straight", ["_train", str(drive), "ReEntryAI_jepa_v6_smoke_t5a", "1"], {}),
                           ("train_cut", ["_train", str(drive), "ReEntryAI_jepa_v6_smoke_t5b", "1"],
                            {"JEPA_V5_FAIL_AT": "v6_staged:10"})):
        procs[tag] = _sub(args, env)
    r2 = _sub(["_train", str(drive), "ReEntryAI_jepa_v6_smoke_t5b", "1"])
    cut, straight = procs["train_cut"], procs["train_straight"]
    da = drive / "ReEntryAI_jepa_v6_smoke_t5a" / "02_models" / S6.STAGED / "seed_1"
    db = drive / "ReEntryAI_jepa_v6_smoke_t5b" / "02_models" / S6.STAGED / "seed_1"
    same_ck = False
    if (da / "ckpt.pt").exists() and (db / "ckpt.pt").exists():
        A_, B_ = V.load_checkpoint_v2(str(da / "ckpt.pt"), "cpu"), V.load_checkpoint_v2(str(db / "ckpt.pt"), "cpu")
        same_ck = all(torch.equal(x, y) for m in ("wm", "pi") for x, y in
                      zip(A_[m].state_dict().values(), B_[m].state_dict().values()))
    import pandas as pd
    la = pd.read_csv(da / "train_log.csv") if (da / "train_log.csv").exists() else None
    lb = pd.read_csv(db / "train_log.csv") if (db / "train_log.csv").exists() else None
    same_log = la is not None and lb is not None and la.drop(columns=["sec"]).equals(lb.drop(columns=["sec"]))
    check("5a. training: a disconnect at step 10 (curriculum switch, train_state.pt written) exits; the rerun resumes at "
          "step 10 and ends with weights and a training log identical to an uninterrupted run",
          cut.returncode == 17 and "simulated disconnect" in cut.stdout and r2.returncode == 0
          and "resumed at step 10" in r2.stdout and straight.returncode == 0 and same_ck and same_log,
          f"(cut {cut.returncode}, rerun {r2.returncode}, straight {straight.returncode}, weights {same_ck}, log "
          f"{same_log}) {(cut.stderr + r2.stderr + straight.stderr)[-800:] if not (same_ck and same_log) else ''}")
    for kind, fp in (("hybrid", "v6_hybrid_flights:1"), ("gsweep", "mppi_flights:1")):
        sa_ = _sub(["_fly", str(drive), f"ReEntryAI_jepa_v6_smoke_t5{kind}a", kind])
        sb_ = _sub(["_fly", str(drive), f"ReEntryAI_jepa_v6_smoke_t5{kind}b", kind], {"JEPA_V5_FAIL_AT": fp})
        Lb = S6.LayoutV6(drive / f"ReEntryAI_jepa_v6_smoke_t5{kind}b")
        La = S6.LayoutV6(drive / f"ReEntryAI_jepa_v6_smoke_t5{kind}a")
        jobs = flight_resume_jobs(R, kind)
        n_after_cut = sum(_rec(Lb, j) is not None for j in jobs)
        sc_ = _sub(["_fly", str(drive), f"ReEntryAI_jepa_v6_smoke_t5{kind}b", kind])
        diffs = [_same(_rec(La, j), _rec(Lb, j)) if _rec(La, j) and _rec(Lb, j) else ["missing"] for j in jobs]
        extra = all("v6_nocross_rows" in _rec(Lb, j)["result"] for j in jobs) if kind == "hybrid" and \
            all(_rec(Lb, j) for j in jobs) else True
        check(f"5b. flights ({kind}): a disconnect after the first model group ({fp}) leaves that group's records; the "
              "rerun skips them by flight id, flies the rest, and every record equals an uninterrupted run's",
              sb_.returncode == 17 and n_after_cut == 1 and sc_.returncode == 0 and sa_.returncode == 0
              and all(not x for x in diffs) and extra,
              f"(cut {sb_.returncode} with {n_after_cut}/2 written, rerun {sc_.returncode}, straight {sa_.returncode}, "
              f"diffs {diffs}) {(sa_.stderr + sb_.stderr + sc_.stderr)[-800:] if any(diffs) else ''}")

    # ---- 9: no existing file changed ----
    section("9. git diff against space-jepa5-needed")
    r = subprocess.run(["git", "diff", "--name-status", BASE_BRANCH, "--", "."], capture_output=True, text=True,
                       cwd=SIM_DIR.parent)
    rows = [ln.split("\t") for ln in r.stdout.strip().splitlines() if ln.strip()]
    changed = [x for x in rows if x[0] != "A"]
    un = subprocess.run(["git", "ls-files", "--others", "--exclude-standard"], capture_output=True, text=True,
                        cwd=SIM_DIR.parent).stdout.split()
    check("9. against space-jepa5-needed every tracked difference is a new file (status A) and the rest are untracked "
          "new files: no existing file changed (the simulator, guidance laws, mppi.py, v2/R0 untouched)",
          r.returncode == 0 and not changed, f"(added {[x[-1] for x in rows]}; untracked {un}; changed {changed})")


# ============================================================================
# Tests 12, 6, 10: the notebook
# ============================================================================
def _nb_text(path: Path) -> str:
    try:
        nb = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return ""
    out = []
    for c in nb["cells"]:
        if c["cell_type"] != "code":
            continue
        for o in c.get("outputs", []):
            out.append("".join(o.get("text", "")))
            if o.get("output_type") == "error":
                out.append(f"{o.get('ename')}: {o.get('evalue')}")
            for k in ("text/plain",):
                if k in o.get("data", {}):
                    out.append("".join(o["data"][k]))
    return "\n".join(out)


def nb_env(drive: Path, tag: str, extra: dict = None) -> dict:
    env = {**os.environ, "JEPA_V6_MODE": "smoke", "JEPA_V6_DRIVE": str(drive), "JEPA_WIDE_DATA": str(data_path(drive)),
           "JEPA_V6_LOCAL_DATA": str(WORK / "localdata"), "JEPA_V5_BEAT_DIR": str(WORK / f"beat_{tag}"),
           "PYTHONIOENCODING": "utf-8"}
    for k in ("JEPA_V5_FAIL_AT", "JEPA_V6_FAULT", "JEPA_V6_STALL_MIN", "JEPA_V6_WATCHDOG_CHECK_S", "JEPA_V6_ACK_STOP",
              "JEPA_V5_GIT"):
        env.pop(k, None)
    env.update(extra or {})
    return env


def nb_run(name: str, env: dict, tag: str, timeout_s: int):
    runs = WORK / "nb_runs"
    runs.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    r = subprocess.run([sys.executable, "-m", "nbconvert", "--to", "notebook", "--execute",
                        f"--ExecutePreprocessor.timeout={timeout_s}", "--ExecutePreprocessor.startup_timeout=180",
                        "--output-dir", str(runs), "--output", f"{tag}.ipynb", name], env=env, capture_output=True,
                       text=True, encoding="utf-8", errors="replace", cwd=SIM_DIR)
    txt = _nb_text(runs / f"{tag}.ipynb") + "\n" + r.stderr
    (runs / f"{tag}.txt").write_text(txt, encoding="utf-8")
    return r, txt, time.time() - t0


def static_notebook_checks() -> None:
    section("10. the notebook's release code (static)")
    subprocess.run([sys.executable, "jepa/build_notebook_v6.py"], check=True, capture_output=True, cwd=SIM_DIR)
    subprocess.run([sys.executable, "jepa/build_notebook_v6_analysis.py"], check=True, capture_output=True, cwd=SIM_DIR)
    nb = json.loads((SIM_DIR / NB).read_text(encoding="utf-8"))
    code = ["".join(c["source"]) for c in nb["cells"] if c["cell_type"] == "code"]
    md = "\n".join("".join(c["source"]) for c in nb["cells"] if c["cell_type"] == "markdown")
    setup = next(c for c in code if "S6.make_run(" in c)
    settings = next(c for c in code if "STALL_MIN = 45" in c)
    i_hook = setup.find('_ip.events.register("post_run_cell", _release_on_error)')
    order = 0 <= i_hook < setup.find("RG.check_stopped(") < setup.find("S6.check_inputs(") < setup.find(
        "S6.freeze_config_v6(") and setup.find("S6.make_run(") > i_hook
    end = code[-2]
    ok = (order and "drive.flush_and_unmount()" in setup and "runtime.unassign()" in setup
          and '_ip.events.unregister("post_run_cell", _cb)' in setup and "KeyboardInterrupt" in setup
          and "RG.start_watchdog(STALL_MIN" in setup and "RG.stall_action(L, release_runtime)" in setup
          and "every phase was already done at Setup" in setup and "if not S6.phases_left(L):" in setup
          and 'release_runtime("all GPU phases finished")' in end and code[-1].strip() == 'release_runtime("all cells finished")'
          and "AUTO_DISCONNECT = IN_COLAB" in settings and "MAX_SESSION_UNITS = None" in settings
          and "UNITS_PER_HOUR = 2.33" in settings and "STOP_RULES = True" in settings and "ACK_STOP = " in settings
          and "disconnects itself" in md and "AUTO_DISCONNECT = False" in md
          and nb["metadata"].get("accelerator") == "GPU" and nb["metadata"]["colab"].get("gpuType") == "L4"
          and "checkout -q --detach {PINNED_COMMIT}" in setup and 'if GIT != PINNED_COMMIT:' in setup)
    na = json.loads((SIM_DIR / NB_A).read_text(encoding="utf-8"))
    acode = ["".join(c["source"]) for c in na["cells"] if c["cell_type"] == "code"]
    amd = "\n".join("".join(c["source"]) for c in na["cells"] if c["cell_type"] == "markdown")
    ok_a = ("accelerator" not in na["metadata"] and acode[-1].strip() == 'release_runtime("all cells finished")'
            and any('_ip.events.register("post_run_cell", _release_on_error)' in c for c in acode)
            and "disconnects itself" in amd and "AUTO_DISCONNECT = False" in amd)
    check("10. GPU notebook: the release helper (Drive flush, then runtime.unassign), the post_run_cell hook registered "
          "first in Setup (old copy unregistered, KeyboardInterrupt ignored), the watchdog (STALL_MIN = 45, watchdog.log), "
          "the nothing-to-do release, the end-of-GPU release and the final release cell; L4 requested; the pinned "
          "commit; the text says it disconnects itself and how to turn it off. Analysis notebook: CPU (no accelerator), "
          "hook and final release cell", ok and ok_a, f"(GPU notebook {ok}, analysis notebook {ok_a})")


def stall_test(drive: Path) -> None:
    """Test 12: the watchdog releases on a simulated stall (phase 1 hangs, no progress)."""
    from jepa import study_v6 as S6
    v6 = drive / "ReEntryAI_jepa_v6_smoke"
    section("12. the watchdog releases on a simulated stall")
    env = nb_env(drive, "nb12", {"JEPA_V6_FAULT": "hang:1", "JEPA_V6_STALL_MIN": "0.5", "JEPA_V6_WATCHDOG_CHECK_S": "2"})
    r, txt, t = nb_run(NB, env, "t12_stall", 1200)
    wd = (v6 / "00_study" / "logs" / "watchdog.log")
    summ = (v6 / "00_study" / "RUN_SUMMARY.txt")
    wd_txt = wd.read_text(encoding="utf-8") if wd.exists() else ""
    s_txt = summ.read_text(encoding="utf-8") if summ.exists() else ""
    # the cell's error line, not the traceback's source listing (which prints both branches of the message)
    fired = "a cell failed (RuntimeError: simulated stall before phase 1: the watchdog fired (no progress" in txt
    conds = {"cell failed": r.returncode != 0, "error says the watchdog fired": fired,
             "watchdog.log": "[watchdog] no progress" in wd_txt, "RUN_SUMMARY [watchdog]": "[watchdog]" in s_txt,
             "RUN_SUMMARY released": "RELEASED: " in s_txt,
             "release_runtime called": "watchdog: no progress for" in txt,
             "no STOPPED.json": not (v6 / "00_study" / "STOPPED.json").exists(),
             "phase 1 not done": not S6.phase_path(S6.LayoutV6(v6), "1").exists()}
    check("12. phase 1 stalls with no progress: the watchdog fires after STALL_MIN, logs to 00_study/logs/watchdog.log "
          "and RUN_SUMMARY.txt, calls release_runtime; the stalled cell then fails and the hook releases too; no "
          "STOPPED.json (a watchdog release is not a stop rule) and phase 1 not marked done", all(conds.values()),
          f"(exit {r.returncode}, {t:.0f}s; failed: {[k for k, v in conds.items() if not v]}; watchdog.log: "
          f"{wd_txt.strip()[-200:]!r})")


def notebook() -> None:
    from jepa import study_v5 as S5
    from jepa import study_v6 as S6
    static_notebook_checks()
    drive = fresh_drive("drive_nb")
    v6 = drive / "ReEntryAI_jepa_v6_smoke"
    stall_test(drive)

    # ---- 6: the whole notebook on the smoke study (resumes after the watchdog's release) ----
    section("6. the whole notebook in smoke mode")
    r, txt, t = nb_run(NB, nb_env(drive, "nb6"), "t6_run", 6 * 3600)
    L = S6.LayoutV6(v6)
    marks = {ph: S6.phase_done(L, ph) for ph, _ in S6.PHASES}
    states = {ph: ((m or {}).get("info") or {}).get("status") for ph, m in marks.items()}
    R = unit_run(drive)
    have = {}
    for name, jobs in (("A256 r0_staged", [j for j in S6.staged_jobs(R) if j["suite"] == "A256"]),
                       ("AS1 r0_staged", [j for j in S6.staged_jobs(R) if j["suite"] == "AS1"]),
                       ("DS1 r0_staged", [j for j in S6.staged_jobs(R) if j["suite"] == "DS1"])):
        have[name] = (len(S5.done_ids(L, jobs)), len(jobs))
    for g in R.cfg.g_limits:
        js = S6.gsweep_jobs(R, S6.GSWEEP_PRIMARY + S6.GSWEEP_SECONDARY, g)
        have[f"{g:g}g"] = (len(S5.done_ids(L, js)), len(js))
    for Ls in R.cfg.horizon_levels:
        js = S6.horizon_jobs(R, S6.HORIZON_PRIMARY + S6.HORIZON_SECONDARY, Ls)
        have[f"L{Ls}"] = (len(S5.done_ids(L, js)), len(js))
    gates = {g: json.loads((L.checks / f"{g}.json").read_text()).get("pass") if (L.checks / f"{g}.json").exists()
             else None for g in ("G1", "G2", "G3", "G4", "G5")}
    s_txt = (v6 / "00_study" / "RUN_SUMMARY.txt").read_text(encoding="utf-8")
    ol = sorted(p.name for p in L.open_loop.glob("footprint_*.csv"))
    ll = sorted(p.name for p in L.open_loop.glob("lead_*.csv"))
    import pandas as pd
    lead_rows = {p: len(pd.read_csv(L.open_loop / p)) for p in ll}
    g2 = json.loads((L.checks / "G2.json").read_text()) if (L.checks / "G2.json").exists() else {}
    hyb = [_rec(L, j) for j in S6.horizon_jobs(R, S6.HORIZON_PRIMARY, R.cfg.horizon_levels[0])]
    per_dec = all(x is not None and x["result"].get("v6_decisions", 0) > 0
                  and len(x["telemetry"].get("v6_decision_nocross_share", [])) == x["result"]["v6_decisions"]
                  for x in hyb)
    check("6. the whole notebook runs in smoke mode after the watchdog's release: every gate passes, every phase "
          "is marked done (pass or invalid), records exist for every suite (A256, AS1, DS1), limit (8 g, 3.5 g) and "
          "horizon level (6, 24, 48); G2 flies cfg.g2_n conditions and keeps their per-condition L = 0 counts; hybrid "
          "records carry per-decision no-cross counts; open-loop footprint and lead-error CSVs (non-empty); status "
          "files; it releases with 'all GPU phases finished'",
          r.returncode == 0 and all(gates.values()) and all(s in ("pass", "invalid") for s in states.values())
          and all(n == m and m > 0 for n, m in have.values()) and "all GPU phases finished" in txt
          and (v6 / "00_study" / "status.json").exists() and (v6 / "00_study" / "status_history.csv").exists()
          and len(ol) == len(ll) == len(R.cfg.open_loop_arms) * len(R.seeds) and all(v > 0 for v in lead_rows.values())
          and g2.get("n") == R.cfg.g2_n and len(g2.get("l0_by_condition") or {}) == R.cfg.g2_n and per_dec
          and "phases (00_study/phases/):" in s_txt,
          f"(exit {r.returncode}, {t / 60:.0f} min; gates {gates}; phases {states}; records {have}; open loop "
          f"{len(ol)} footprint, {len(ll)} lead ({sorted(set(lead_rows.values()))} rows); G2 n {g2.get('n')}, "
          f"{len(g2.get('l0_by_condition') or {})} L = 0 conditions; per-decision counts {per_dec}) "
          + (txt[-3000:] if r.returncode else ""))
    inv = {ph: ((m or {}).get("info") or {}).get("note") for ph, m in marks.items() if states.get(ph) == "invalid"}
    print(f"   phases marked invalid in smoke (expected possible with tiny models): {inv}")

    # ---- 10 (dynamic): a rerun with every phase done releases at Setup ----
    section("10. nothing-to-do release on a rerun")
    r, txt, t = nb_run(NB, nb_env(drive, "nb10"), "t10_rerun", 1800)
    check("10. a Run all with every phase already done releases the runtime at Setup ('every phase was already done') "
          "and every phase cell skips", r.returncode == 0 and "every phase was already done at Setup" in txt
          and txt.count("skipped") >= len(S6.PHASES), f"(exit {r.returncode}, {t:.0f}s)")


def analysis() -> None:
    section("analysis notebook on the smoke study (read only)")
    drive = WORK / "drive_nb"
    out = WORK / "analysis_out"
    if out.exists():
        shutil.rmtree(out)

    def snap():
        return sorted((str(p.relative_to(drive)), p.stat().st_size, p.stat().st_mtime_ns)
                      for p in drive.rglob("*") if p.is_file())

    before = snap()
    env = nb_env(drive, "nba", {"JEPA_V6_ANALYSIS_OUT": str(out)})
    r, txt, t = nb_run(NB_A, env, "ta_analysis", 3600)
    after = snap()
    files = {p.name for p in out.glob("*")}
    want = {"power_check.csv", "partA_comparisons.csv", "partA_stage1.csv", "partA_decision.csv", "partB_delta.csv",
            "partB_interaction.csv", "partB_decision.csv", "partB_constraints.csv", "partD_delta.csv",
            "partD_gain_over_filtered.csv", "partD_kappa.csv", "partD_blind_planning.csv", "partD_decision.csv",
            "partC1_heating.csv", "v6_summary.md", "partD_mechanism.csv", "partD_mechanism_spearman.csv",
            "open_loop_footprint_ttg.csv", "inventory.csv"}
    check("analysis: the local notebook runs on the smoke study, writes every table to OUT_DIR, and leaves Drive "
          "untouched (no file added or changed)", r.returncode == 0 and want <= files and before == after,
          f"(exit {r.returncode}, {t:.0f}s, missing {sorted(want - files)}, drive changed {before != after}) "
          + (txt[-3000:] if r.returncode else ""))


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what == "prep":
        prep()
    elif what == "_train":
        _train_child(sys.argv[2], sys.argv[3], int(sys.argv[4]))
    elif what == "_fly":
        _fly_child(sys.argv[2], sys.argv[3], sys.argv[4])
    elif what == "t13":                                   # test 13 alone, on the unit tests' Drive copy
        RESULTS.clear()
        stitch_test(unit_run(WORK / "drive_unit" if (WORK / "drive_unit").exists() else fresh_drive("drive_unit")))
        save_results("t13")
        sys.exit(0 if all(r["pass"] for r in RESULTS) else 1)
    elif what == "t12":                                   # test 12 alone, on its own Drive copy
        RESULTS.clear()
        stall_test(fresh_drive("drive_t12"))
        save_results("t12")
        sys.exit(0 if all(r["pass"] for r in RESULTS) else 1)
    else:
        for part, fn in (("decisions", decisions), ("unit", unit), ("notebook", notebook), ("analysis", analysis)):
            if what in (part, "all"):
                RESULTS.clear()
                try:
                    fn()
                except Exception as e:                       # a crash is a failed check, then the summary
                    import traceback
                    traceback.print_exc()
                    check(f"{part}: ran to the end", False, f"{type(e).__name__}: {e}")
                save_results(part)
        sys.exit(0 if all(r["pass"] for r in RESULTS) else 1)
