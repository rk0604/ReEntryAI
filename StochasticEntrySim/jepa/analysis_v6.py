"""
jepa/analysis_v6.py

The v6 study's statistics and decision rules (jepa/plan_v6.md sections 4, 4b and 4d, with the dated deviations of
2026-11-30 in its section 8), as functions on [seeds | 1, atmospheres, cases] cubes. The local analysis notebook
(build_notebook_v6_analysis.py) and smoke test 14 (planted effects, jepa/smoke_v6.py) run the same code.

    Stats            the study's paired statistics for any statistic of the cubes' means, on the flights every cube
                     has: A256 cubes (seeds, atmospheres, cases) with the clustered bootstrap (seeds, then entry
                     cases with all their atmospheres; analyze_v5.ClusterBoot); AS1/DS1 cubes (one row; case i flown
                     by training seed i mod 5) with v5's E3_robust scheme, the two-stage bootstrap (seeds, then cases
                     within a seed) on case means (analyze_v5.orb_paired's draws; audit M4). Per-seed values give the
                     4-of-5-seeds rule.
    sig, covers, equivalent, excludes0, holds    readings of one estimate
    reading_part_a   section 4 by the share of the r0_nojepa -> R0 gap that r0_staged closes (audit W3)
    reading_part_b   section 4b; the floor needs every primary arm (audit M5); the robustness wording needs the edge
                     to hold (CI above 0, 4 of 5 seeds) at every limit (audit W3)
    part_d           section 4d's dilution-corrected estimand (audit B1) and its decision: a hybrid at a short L is
                     mostly the physics planner for both arms, so the raw edge Delta(L) grows with L even when the
                     JEPA edge does not depend on how far ahead the model predicts. kappa(L) = rho(L) - sigma(L)
                     compares the share of the full-horizon edge reached at L, rho = Delta(L) / Delta(full), with the
                     share of the learned models' gain over physics reached at L, sigma = gbar(L) / gbar(full); it is
                     0 when the edge accumulates like the learned models' gain. kappa is defined (identifiable) when
                     Delta(full) is above 0 and gbar(full) is away from 0 on either side; both come from stored
                     flights, so the local notebook's power check knows before any v6 flight.

Nothing here reads or writes Drive.
"""

from __future__ import annotations

import math
import zlib
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

from jepa import analyze_v4 as A4
from jepa import analyze_v5 as A5

EFFECT = 0.164                 # the current JEPA edge (log miss, v5.T15.J-r0_nojepa)
NEED_SEEDS = 4                 # the 4-of-5-seeds rule (all seeds when there are fewer)
GAP_SPLIT = 0.5                # part A (audit W3): the share of the r0_nojepa -> R0 gap that r0_staged closes; its 95% CI
                               # above this -> r0_staged recovers most of R0's edge, below -> most of the edge stays
                               # with the JEPA loss. Narrow bands around 1 and 0, e.g. [0.67, 1.33] and [-0.33, 0.33],
                               # would need a CI half-width under 0.33; v5's noise gives about 0.35 on A256 (edge 0.164
                               # [0.110, 0.215], v5.J-r0_nojepa.clustered) and about 0.5 on AS1 (-21.9 pp [-32.0, -11.7],
                               # v5.T16.AS1.r0_nojepa.success5), both provisional: inconclusive by design.
FLOOR_SUCCESS = 0.5            # part B floor: every primary arm's success@5km at the tight limit at or below this
FLOOR_EQUIV_LOG = 0.05         # part D floor: a primary arm's gain over mppi_filtered, 90% CI inside +-0.05 (audit W5;
                               # was 0.15, close to the whole edge of 0.164)
NAN = float("nan")

Stat = Callable[[List[np.ndarray]], np.ndarray]


# ============================================================================
# Statistics of the cubes' means
# ============================================================================
def st_diff(m):
    return m[0] - m[1]


def st_gap_closed(m):
    """(m0 - m1) / (m0 - m2): with (r0_nojepa, r0_staged, R0), the share of the gap r0_staged closes (1: like R0)."""
    return (m[0] - m[1]) / (m[0] - m[2])


def st_gbar(m):
    """With (mppi_filtered, R0, r0_nojepa) at one level: the two learned arms' mean gain over physics."""
    return m[0] - 0.5 * (m[1] + m[2])


def st_rho(m):
    """With (F, R0@L, nj@L, R0@full, nj@full): Delta(L) / Delta(full)."""
    return (m[2] - m[1]) / (m[4] - m[3])


def st_sigma(m):
    """With (F, R0@L, nj@L, R0@full, nj@full): gbar(L) / gbar(full)."""
    return (m[0] - 0.5 * (m[1] + m[2])) / (m[0] - 0.5 * (m[3] + m[4]))


def st_kappa(m):
    """rho(L) - sigma(L): 0 when the JEPA edge accumulates with L like the learned models' gain over physics; > 0
    when more of the edge is reached by L (front-loaded, a short-lookahead edge); < 0 when less (back-loaded)."""
    return st_rho(m) - st_sigma(m)


def st_kappa_slope(levels: Sequence[int]) -> Stat:
    """With (F, R0@L1, nj@L1, ..., R0@Ln, nj@Ln, R0@full, nj@full): the least-squares slope of kappa against log L."""
    x = np.log(np.asarray(levels, float))
    xc = x - x.mean()
    n = len(levels)

    def f(m):
        ks = [st_kappa([m[0], m[1 + 2 * i], m[2 + 2 * i], m[1 + 2 * n], m[2 + 2 * n]]) for i in range(n)]
        K = np.stack([np.asarray(k, float) for k in ks], -1)
        return ((K - K.mean(-1, keepdims=True)) * xc).sum(-1) / (xc @ xc)
    return f


def _means(cubes) -> List[np.ndarray]:
    return [A4._m(x) for x in cubes]


# ============================================================================
# The estimator
# ============================================================================
class Stats:
    """The study's paired statistics on cubes [seeds | 1, atmospheres, cases] (module docstring)."""

    def __init__(self, seeds: Sequence[int], n_boot: int):
        self.seeds, self.n_boot = list(seeds), int(n_boot)
        self.cb = A5.ClusterBoot(None, self.n_boot)

    @staticmethod
    def masked(cubes: Sequence[np.ndarray]) -> Tuple[List[np.ndarray], np.ndarray]:
        """Every cube broadcast to the most seeds, NaN wherever any cube lacks the flight (all statistics are then
        functions of the cubes' means on the same flights)."""
        S_ = max(X.shape[0] for X in cubes)
        Xs = [np.broadcast_to(np.asarray(X, float), (S_,) + X.shape[1:]) for X in cubes]
        ok = np.logical_and.reduce([np.isfinite(X) for X in Xs])
        return [np.where(ok, X, np.nan) for X in Xs], ok

    def estimate(self, name: str, cubes: Sequence[np.ndarray], stat: Stat, train_seeds=None,
                 scale: float = 1.0) -> dict:
        """stat of the cubes' means: point, 95% and 90% CI, p, per-seed values, pairs present / expected."""
        Xs, ok = self.masked(cubes)
        have, want = int(ok.sum()), int(ok.size)
        out = {"comparison": name, "n_pairs": have, "n_expected": want, "complete": have == want and want > 0}
        if have == 0:
            return {**out, "diff": NAN, "ci_lo": NAN, "ci_hi": NAN, "ci90_lo": NAN, "ci90_hi": NAN, "p_boot": NAN,
                    "seed_values": [], "n_seeds": 0, "status": "pending"}
        seed = zlib.crc32(name.encode()) & 0x7FFFFFFF
        if Xs[0].shape[0] == 1 and train_seeds is not None:
            r = self._two_stage(Xs, stat, np.asarray(train_seeds), seed)
        else:
            key = f"v6:{name}"
            A4.FNS[key] = lambda a, stat=stat: stat(_means(a))
            r = dict(self.cb.run(Xs, key, None, seed))
            sv = []
            if Xs[0].shape[0] > 1:
                for k in range(Xs[0].shape[0]):
                    with np.errstate(all="ignore"):
                        sv.append(float(stat([np.nanmean(X[k]) for X in Xs])))
            r["seed_values"] = sv
        for k in ("diff", "ci_lo", "ci_hi", "ci90_lo", "ci90_hi"):
            r[k] = r[k] * scale
        r["seed_values"] = [v * scale for v in r["seed_values"]]
        return {**out, **r, "n_seeds": len(r["seed_values"]), "status": "decided" if have == want else "pending"}

    def _two_stage(self, Xs: Sequence[np.ndarray], stat: Stat, train_seeds: np.ndarray, seed: int) -> dict:
        """Case means over each case's conditions; draw the training seeds (strata) with replacement, then the cases
        within each drawn seed (analyze_v5.orb_paired's scheme), the same draws for every cube."""
        with np.errstate(all="ignore"):
            cm = [np.nanmean(X[0], axis=0) for X in Xs]                     # [cases]
        keep = np.isfinite(cm[0])
        cm = [c[keep] for c in cm]
        strata = np.asarray(train_seeds)[keep]
        u = np.unique(strata)
        groups = [np.where(strata == s)[0] for s in u]
        S_ = len(u)
        with np.errstate(all="ignore"):
            point = float(stat([c.mean() for c in cm]))
            sv = [float(stat([c[g].mean() for c in cm])) for g in groups]
        rng = np.random.default_rng(seed)
        vals = []
        for b0 in range(0, self.n_boot, 1000):
            nb = min(1000, self.n_boot - b0)
            pick = rng.integers(0, S_, (nb, S_))                                # stage 1: the seeds
            tot = [np.zeros(nb) for _ in cm]
            cnt = np.zeros(nb)
            for k, g in enumerate(groups):                                      # stage 2: cases within a seed
                draw = g[rng.integers(0, len(g), (nb, S_, len(g)))]
                sel = pick == k
                for a, c in enumerate(cm):
                    tot[a] += np.where(sel, c[draw].sum(2), 0.0).sum(1)
                cnt += sel.sum(1) * len(g)
            with np.errstate(all="ignore"):
                vals.append(np.asarray(stat([t / cnt for t in tot]), float))
        d = np.concatenate(vals)
        d = d[np.isfinite(d)]
        if not len(d):
            return {"diff": point, "ci_lo": NAN, "ci_hi": NAN, "ci90_lo": NAN, "ci90_hi": NAN, "p_boot": NAN,
                    "seed_values": sv}
        lo, hi = np.percentile(d, [2.5, 97.5])
        lo90, hi90 = np.percentile(d, [5.0, 95.0])
        p = min(1.0, 2 * min((d <= 0).mean(), (d >= 0).mean()))
        return {"diff": point, "ci_lo": float(lo), "ci_hi": float(hi), "ci90_lo": float(lo90),
                "ci90_hi": float(hi90), "p_boot": float(max(p, 1.0 / len(d))), "seed_values": sv}

    def compare(self, name: str, XA: np.ndarray, XB: np.ndarray, kind: str = "log_miss", train_seeds=None) -> dict:
        """A - B, paired (log miss; or success@5km in percentage points)."""
        r = self.estimate(name, [XA, XB], st_diff, train_seeds, 1.0 if kind == "log_miss" else 100.0)
        k = holds(r, np.sign(r["diff"]) if np.isfinite(r["diff"]) and r["diff"] != 0 else 1.0)
        return {**r, "metric": "log miss" if kind == "log_miss" else "success@5km (pp)",
                "seeds_holding": f"{k}/{r['n_seeds']}", "k": k}


# ============================================================================
# Readings of one estimate
# ============================================================================
def _decided(r: Optional[dict]) -> bool:
    return bool(r) and r.get("status") == "decided" and np.isfinite(r.get("diff", NAN))


def holds(r: dict, direction: float) -> int:
    """Seeds (or training-seed groups) whose value has the given sign."""
    return int(sum(1 for v in r.get("seed_values") or [] if np.isfinite(v) and v != 0 and np.sign(v) == direction))


def need(r: dict) -> int:
    n = int(r.get("n_seeds") or len(r.get("seed_values") or []))
    return min(NEED_SEEDS, n)


def sig(r: dict, direction: float) -> Optional[bool]:
    """The 95% CI excludes 0 in `direction` (+1 / -1) and the value holds in 4 of 5 seeds (all, if fewer)."""
    if not _decided(r):
        return None
    excl = r["ci_lo"] > 0 if direction > 0 else r["ci_hi"] < 0
    return bool(excl and holds(r, direction) >= need(r))


def covers(r: dict) -> Optional[bool]:
    if not _decided(r) or not np.isfinite(r.get("ci_lo", NAN)):
        return None
    return bool(r["ci_lo"] <= 0 <= r["ci_hi"])


def excludes0(r: dict) -> Optional[bool]:
    c = covers(r)
    return None if c is None else not c


def identifiable(edge_full: Optional[dict], gain_full: Optional[dict]) -> Optional[bool]:
    """Part D's kappa needs both denominators away from 0: the full-horizon edge Delta(full) above 0 (the edge the
    question is about) and the learned arms' mean gain over mppi_filtered, gbar(full), with a CI excluding 0 on either
    side (learned models clearly worse than physics still give a well-defined share). None while either is pending."""
    if not (_decided(edge_full) and _decided(gain_full)):
        return None
    if not (np.isfinite(edge_full.get("ci_lo", NAN)) and np.isfinite(gain_full.get("ci_lo", NAN))):
        return False
    return bool(edge_full["ci_lo"] > 0 and excludes0(gain_full))


def equivalent(r: dict, margin: float) -> Optional[bool]:
    """The 90% CI inside +-margin (reported; used only for part D's floor)."""
    if not _decided(r) or not np.isfinite(r.get("ci90_lo", NAN)):
        return None
    return bool(-margin < r["ci90_lo"] and r["ci90_hi"] < margin)


def inside(r: dict, band: Tuple[float, float]) -> Optional[bool]:
    """The 95% CI inside the band."""
    if not _decided(r) or not np.isfinite(r.get("ci_lo", NAN)):
        return None
    return bool(band[0] <= r["ci_lo"] and r["ci_hi"] <= band[1])


def fmt(r: Optional[dict], d: int = 3) -> str:
    if not r or not np.isfinite(r.get("diff", NAN)):
        return "n/a"
    return f"{r['diff']:+.{d}f} [{r['ci_lo']:+.{d}f}, {r['ci_hi']:+.{d}f}]"


# ============================================================================
# Part A (section 4)
# ============================================================================
KEEP_A = "keep \"JEPA training (the objective with its frozen encoder)\""


def reading_part_a(question: str, gap: dict, edge: dict, vs_r0: dict, vs_nj: dict) -> Tuple[str, str, str]:
    """gap: (nj - staged) / (nj - R0), the share of the r0_nojepa -> R0 gap r0_staged closes (1: like R0, 0: like
    r0_nojepa); edge: nj - R0; vs_r0: staged - R0; vs_nj: staged - nj. "Like R0": the gap closed's 95% CI above
    GAP_SPLIT and staged - nj in R0's direction in 4 of 5 seeds; "like r0_nojepa": the CI below GAP_SPLIT and staged - R0
    in r0_nojepa's direction in 4 of 5 seeds; otherwise inconclusive (a CI covering one half is "in between"). Needs an
    edge to split (its CI excludes 0). question: "A256" (precision) or "AS1" (landing)."""
    if not all(_decided(x) for x in (edge, vs_r0, vs_nj)) or (gap or {}).get("status") != "decided":
        return "pending", "flights missing", ""
    if not excludes0(edge):                               # checked first: with no edge the gap closed is undefined
        return (f"no gap between R0 and r0_nojepa to split (r0_nojepa - R0 {fmt(edge)})", "inconclusive", KEEP_A)
    d_r0 = -float(np.sign(edge["diff"]))                  # the sign of R0 - r0_nojepa
    lo, hi = gap.get("ci_lo", NAN), gap.get("ci_hi", NAN)
    like_r0 = bool(np.isfinite(lo) and lo > GAP_SPLIT) and holds(vs_nj, d_r0) >= need(vs_nj)
    like_nj = bool(np.isfinite(hi) and hi < GAP_SPLIT) and holds(vs_r0, -d_r0) >= need(vs_r0)
    g = f"gap closed {fmt(gap, 2)}"
    if question == "A256":
        if like_nj:
            return (f"r0_staged stays near r0_nojepa, worse than R0: it recovers less than half of R0's edge ({g})",
                    "the JEPA loss gives most of the precision (the stage-1 objective with its stage-1 training)",
                    "\"the JEPA objective\" becomes allowed for the precision claim, worded as the stage-1 objective "
                    "with its stage-1 training, with the share of the edge it carries")
        if like_r0:
            return (f"r0_staged ≈ R0: it recovers more than half of R0's edge ({g})", "R0's two-stage recipe (freeze, "
                    "then its stage-2 prober training) gives most of the precision, not JEPA",
                    "\"the edge comes from two-stage training, not the objective\"")
    else:
        if like_r0:
            return (f"r0_staged lands like R0 (low): it closes more than half of the landing gap ({g})",
                    "the schedule (R0's stage-2 recipe) causes most of the brittleness",
                    "\"the frozen-encoder recipe, not the JEPA loss, is brittle\"")
        if like_nj:
            return (f"r0_staged lands like r0_nojepa (high): it closes less than half of the landing gap ({g})",
                    "the JEPA loss (the stage-1 objective with its stage-1 training) causes most of the brittleness",
                    "\"JEPA-trained latents are brittle under aero mismatch\"")
    return (f"in between (the CI covers one half), or seeds disagree ({g})", "inconclusive", KEEP_A)


# ============================================================================
# Part B (section 4b)
# ============================================================================
def floor_part_b(success_at_lo: Dict[str, Optional[float]], primary: Sequence[str],
                 complete: Dict[str, bool]) -> Optional[bool]:
    """Every primary arm (classical included) at or below FLOOR_SUCCESS at the tight limit; None while any primary arm
    is incomplete there (audit M5: a missing arm no longer reads as "no floor")."""
    if not all(complete.get(a) for a in primary):
        return None
    return bool(all(success_at_lo.get(a) is not None and success_at_lo[a] <= FLOOR_SUCCESS for a in primary))


def reading_part_b(prim: dict, per_g: Dict[float, dict], floor: Optional[bool], invalid: bool, lo_g: float,
                   hi_g: float) -> Tuple[str, str, str]:
    """prim: Delta(lo_g) - Delta(hi_g) for r0_nojepa; per_g: Delta(g) = nj - R0 at each limit (positive: JEPA better)."""
    if invalid:
        return ("phase 4 invalid", "the limit does not act on mppi_filtered (design failure)", "left out of the analysis")
    if floor is None or not _decided(prim) or not all(_decided(r) for r in per_g.values()):
        return ("pending", "flights missing (the floor check needs every primary arm at the tight limit)", "")
    if floor:
        return (f"every primary arm, classical included, collapses at {lo_g:g} g", "floor effect",
                f"report {lo_g:g} g as infeasible for this suite; use 4.5 and {hi_g:g} g only")
    if sig(prim, -1):
        return ("Δ shrinks as the limit tightens (CI excludes 0)", "the tighter the constraint, the less the JEPA "
                "objective matters", "\"under tighter load limits, the JEPA objective's edge shrinks\" (exploratory)")
    if sig(prim, +1):
        return ("Δ grows as the limit tightens", "the opposite of the framing",
                "report it plainly; drop any \"restrictive\" language")
    if covers(prim) and all(sig(r, +1) for r in per_g.values()):
        return ("the interaction's CI covers 0, and the edge holds (CI above 0, 4 of 5 seeds) at every limit",
                "no detectable dependence on the limit (absence of evidence, not an equivalence test)",
                f"\"the result holds across g limits from {lo_g:g} to {hi_g:g} g\" (a robustness line, not a claim "
                "about restrictiveness)")
    return ("the interaction is not decided, or the edge does not hold at every limit", "inconclusive",
            "report Δ per limit without a claim")


# ============================================================================
# Part D (section 4d)
# ============================================================================
ROW_FRONT = ("JEPA's edge is front-loaded: relative to the learned models' effect over physics (gain or loss), more of "
             "it is reached by L, a short-lookahead edge", "\"long-horizon\" is earned: \"the JEPA objective's edge "
             "shrinks as the prediction horizon grows\"")
ROW_BACK = ("JEPA's edge is back-loaded: it grows with lookahead faster than the learned models' effect over physics",
            "contradicts the framing: report it and reframe")
ROW_NULL = ("no detectable dependence on horizon beyond how much of the plan is learned (absence of evidence, not an "
            "equivalence test)", "keep \"long-horizon\" only as a description of the task, never as an explanation")


def part_d(st: Stats, F: np.ndarray, R0: Dict[int, np.ndarray], NJ: Dict[int, np.ndarray], K: int,
           levels: Sequence[int], valid: Callable[[str, int], bool]) -> dict:
    """Part D for the primary pair. F: mppi_filtered (the hybrid at L = 0); R0[L], NJ[L]: the arms' cubes at every
    level and at K (full, the stored flights). valid(arm, L): the GPU notebook's no-blind rule. Returns the tables
    (delta, gain, rho, sigma, kappa per level; the denominators; the slope), the primary level, the decision row
    (result, reading, paper wording) and notes."""
    levels = sorted(int(x) for x in levels)
    out: Dict[str, object] = {"delta": {}, "gain": {}, "rho": {}, "sigma": {}, "kappa": {}, "notes": []}
    notes: List[str] = out["notes"]                                         # type: ignore[assignment]
    for L in levels + [K]:
        out["delta"][L] = st.compare(f"Δ(L={lvl(L, K)}): r0_nojepa - R0", NJ[L], R0[L])
        for arm, X in (("R0", R0[L]), ("r0_nojepa", NJ[L])):
            out["gain"][(arm, L)] = st.compare(f"gain over mppi_filtered: {arm} at L={lvl(L, K)}", F, X)
    den_e = out["delta"][K]
    den_g = st.estimate("gbar(full): the learned arms' mean gain over mppi_filtered", [F, R0[K], NJ[K]], st_gbar)
    out["den"] = {"edge_full": den_e, "gain_full": den_g}
    for L in levels:
        cubes = [F, R0[L], NJ[L], R0[K], NJ[K]]
        out["rho"][L] = st.estimate(f"rho(L={L}) = Δ(L)/Δ(full)", cubes, st_rho)
        out["sigma"][L] = st.estimate(f"sigma(L={L}) = gbar(L)/gbar(full)", cubes, st_sigma)
        out["kappa"][L] = st.estimate(f"kappa(L={L}) = rho - sigma", cubes, st_kappa)
        out[f"raw_{L}"] = st.compare(f"raw Δ({L}) - Δ(full) (diluted: negative under the null)",
                                     NJ[L] - R0[L], NJ[K] - R0[K])
    ok_lv = [L for L in levels if valid("R0", L) and valid("r0_nojepa", L)]
    if len(ok_lv) >= 2:
        cubes = [F] + [X for L in ok_lv for X in (R0[L], NJ[L])] + [R0[K], NJ[K]]
        out["slope"] = st.estimate(f"slope of kappa against log L (L = {ok_lv})", cubes, st_kappa_slope(ok_lv))
    else:
        out["slope"] = None
    # ---- the primary level: the shortest level that is valid for both arms and not at the floor ----
    prim = None
    for L in levels:
        bad = [a for a in ("R0", "r0_nojepa") if not valid(a, L)]
        if bad:
            notes.append(f"L = {L} invalid for {', '.join(bad)} (blind planning): skipped as the primary level")
            continue
        eq = [equivalent(out["gain"][(a, L)], FLOOR_EQUIV_LOG) for a in ("R0", "r0_nojepa")]
        if any(e is None for e in eq):
            out["primary_level"], out["decision"] = None, ("pending", "flights missing", "")
            return out
        if all(eq):
            notes.append(f"floor at L = {L}: both arms' gain over mppi_filtered is within ±{FLOOR_EQUIV_LOG} (90% CI), "
                         f"{L * 5} s of learned prediction carries no signal")
            continue
        prim = L
        break
    out["primary_level"] = prim
    if prim is None:
        out["decision"] = ("no valid level above the floor", "the design cannot answer the horizon question here",
                           "report Δ(L) and the gains without a claim")
        return out
    k = out["kappa"][prim]
    if not (_decided(den_e) and _decided(den_g)):
        out["decision"] = ("pending", "flights missing", "")
        return out
    pre = f"at L = {prim}" + (f" (L < {prim} skipped: {'; '.join(notes)})" if prim != levels[0] else "")
    if not identifiable(den_e, den_g):                    # checked first: rho and sigma divide by these
        out["decision"] = (f"not identifiable {pre}: the full-horizon edge {fmt(den_e)} is not above 0, or the "
                           f"learned models' gain over physics {fmt(den_g)} is not away from 0",
                           "the dilution-corrected contrast is undefined",
                           "report Δ(L) and the gains descriptively, without a horizon claim")
        return out
    if not _decided(k):
        out["decision"] = ("pending", "flights missing", "")
        return out
    signs = {float(np.sign(out["delta"][L]["diff"])) for L in ok_lv + [K] if _decided(out["delta"][L])}
    if sig(k, +1):
        out["decision"] = (f"kappa > 0 {pre}, CI excludes 0, 4 of 5 seeds: {fmt(k)}",) + ROW_FRONT
    elif sig(k, -1):
        out["decision"] = (f"kappa < 0 {pre}, CI excludes 0, 4 of 5 seeds: {fmt(k)}",) + ROW_BACK
    elif covers(k) and len(signs) == 1:
        out["decision"] = (f"kappa's CI covers 0 {pre} ({fmt(k)}), and Δ keeps its sign at every valid L",) + ROW_NULL
    else:
        out["decision"] = (f"kappa not decided {pre} ({fmt(k)}), or Δ changes sign", "inconclusive",
                           "report Δ(L) and kappa(L) without a claim")
    return out


def lvl(L: int, K: int) -> str:
    return "full" if int(L) == int(K) else str(int(L))


# ============================================================================
# Synthetic cubes (smoke test 14)
# ============================================================================
def synthetic(seed: int, n_seeds: int = 5, n_atm: int = 4, n_cases: int = 64, base: float = 0.5,
              effect: float = 0.0, noise: float = 0.3, seed_sd: float = 0.0) -> np.ndarray:
    """A log-miss cube with a planted mean effect, case effects shared across arms (by seed) and independent noise."""
    rng = np.random.default_rng(seed)
    case = np.random.default_rng(12345).normal(0, 0.4, (1, 1, n_cases))
    sd = rng.normal(0, seed_sd, (n_seeds, 1, 1)) if seed_sd else 0.0
    return base + effect + case + sd + rng.normal(0, noise, (n_seeds, n_atm, n_cases))
