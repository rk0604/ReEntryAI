"""
paper/ledger_stats.py

The preregistered statistics of the SpaceJEPA studies, reimplemented for the ledger (paper/ledger.py) from
the plans and the frozen analysis code, without importing either. Each function names the frozen function
whose arithmetic and random stream it follows, so a mismatch with a published number points at data, not at
a different method.

    cube_from_rows      [seeds | 1, atmospheres, cases] array of one column (NaN where a flight is missing)
    hboot               paired hierarchical bootstrap: seeds, then cases within each atmosphere
                        (analyze_v3.hboot / analyze_v4.Boot.run; the random stream is a CRC of the comparison key)
    cluster_boot        the same with one case draw shared by every atmosphere (analyze_v5.ClusterBoot.run)
    orb_two_stage       ORB-1 / DS1 / AS1 by case: training seeds, then cases within each drawn seed
                        (analyze_v5.orb_paired after 2026-11-17)
    orb_one_stage       the frozen v5 commit's scheme: cases within fixed seed strata (analyze_v5.orb_paired at
                        f4503a7), kept to show what the amendment changed
    seed_t              seed-level paired t-test (analyze_v5.seed_t)
    holm, mcnemar_p, sign_test, per_seed_tests, holds
    clopper_pearson, requirement_lcb       exact binomial intervals (benchmark_v5)
    spearman, mechanism_rho                 rank correlation with a seed bootstrap (analyze_v4.mechanism)

Every bootstrap returns point, 95% and 90% percentile intervals, the two-sided bootstrap p floored at 1/n,
and the number of finite resamples.
"""

from __future__ import annotations

import math
import zlib
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np


# ============================================================================
# Cubes
# ============================================================================
def cube_from_rows(rows, col: str, seeds: Sequence[int], atms: Sequence[str], cases: Sequence[int],
                   deterministic: bool) -> np.ndarray:
    """rows: DataFrame with seed, atmosphere, case and col. Deterministic arms give [1, A, C], others [S, A, C]."""
    ss = [-1] if deterministic else list(seeds)
    X = np.full((len(ss), len(atms), len(cases)), np.nan)
    si = {s: i for i, s in enumerate(ss)}
    ai = {a: i for i, a in enumerate(atms)}
    ci = {int(c): i for i, c in enumerate(cases)}
    for s, a, c, v in zip(rows["seed"], rows["atmosphere"], rows["case"], rows[col]):
        s = -1 if deterministic else int(s)
        if s in si and a in ai and int(c) in ci:
            X[si[s], ai[a], ci[int(c)]] = float(v)
    return X


def _mean_over_rest(x: np.ndarray) -> np.ndarray:
    """Mean over every axis but the leading resample axis, NaN-safe (analyze_v4._m)."""
    with np.errstate(all="ignore"):
        return np.nanmean(x.reshape(x.shape[0], -1), axis=1)


FNS: Dict[str, Callable] = {
    "diff_mean": lambda a: _mean_over_rest(a[0]) - _mean_over_rest(a[1]),
    "paired_mean": lambda a: _mean_over_rest(a[0] - a[1]),
    "share": lambda a: (_mean_over_rest(a[0]) - _mean_over_rest(a[1])) / (_mean_over_rest(a[2]) - _mean_over_rest(a[3])),
    "gap_closed": lambda a: (_mean_over_rest(a[0]) - _mean_over_rest(a[1])) / (_mean_over_rest(a[0]) - _mean_over_rest(a[2])),
    # analyze_v3.hboot's statistics for its T03 (difference of medians / p90s of the pooled conditions)
    "diff_median": lambda a: _q(a[0], 50) - _q(a[1], 50),
    "diff_p90": lambda a: _q(a[0], 90) - _q(a[1], 90),
}


def _q(x: np.ndarray, q: float) -> np.ndarray:
    with np.errstate(all="ignore"):
        if q == 50:
            return np.nanmedian(x.reshape(x.shape[0], -1), axis=1)
        return np.nanpercentile(x.reshape(x.shape[0], -1), q, axis=1)


def stream_seed(stream: str, atm: Optional[int]) -> int:
    """analyze_v4.Boot: the resample stream of a comparison is CRC32 of '<stream>|<atm>' (atm None for pooled)."""
    return zlib.crc32(f"{stream}|{atm}".encode()) & 0x7FFFFFFF


def _summ(point: float, d: np.ndarray) -> dict:
    d = d[np.isfinite(d)]
    if not len(d):
        return {"diff": point, "ci_lo": np.nan, "ci_hi": np.nan, "ci90_lo": np.nan, "ci90_hi": np.nan,
                "p_boot": np.nan, "n_boot_ok": 0}
    lo, hi = np.percentile(d, [2.5, 97.5])
    lo90, hi90 = np.percentile(d, [5.0, 95.0])
    p = min(1.0, 2 * min((d <= 0).mean(), (d >= 0).mean()))
    return {"diff": point, "ci_lo": float(lo), "ci_hi": float(hi), "ci90_lo": float(lo90), "ci90_hi": float(hi90),
            "p_boot": float(max(p, 1.0 / len(d))), "n_boot_ok": int(len(d))}


def hboot(cubes: Sequence[np.ndarray], fn: str, n_boot: int, seed: int, atm: Optional[int] = None,
          clustered: bool = False) -> dict:
    """
    Paired hierarchical bootstrap of FNS[fn] over cubes sharing every index. Per chunk of 1,000 resamples: draw
    S seed indices with replacement, then C case indices per atmosphere (clustered: one draw of C shared by all
    atmospheres). A deterministic cube [1, A, C] is repeated over the seeds first. atm selects one atmosphere.
    analyze_v4.Boot.run (clustered: analyze_v5.ClusterBoot.run), the same numpy calls in the same order.
    """
    S_ = max(X.shape[0] for X in cubes)
    Xs = [np.repeat(X, S_, 0) if X.shape[0] == 1 else X for X in cubes]
    if atm is not None:
        Xs = [X[:, atm:atm + 1] for X in Xs]
    A, C = Xs[0].shape[1:]
    f = FNS[fn]
    with np.errstate(all="ignore"):
        point = float(f([X[None] for X in Xs])[0])
    rng = np.random.default_rng(seed)
    vals = []
    for b0 in range(0, n_boot, 1000):
        nb = min(1000, n_boot - b0)
        si = rng.integers(0, S_, (nb, S_))
        if clustered:
            ci = np.broadcast_to(rng.integers(0, C, (nb, 1, C)), (nb, A, C))
        else:
            ci = rng.integers(0, C, (nb, A, C))
        ix = (si[:, :, None, None], np.arange(A)[None, None, :, None], ci[:, None, :, :])
        with np.errstate(all="ignore"):
            vals.append(f([X[ix] for X in Xs]))
    return _summ(point, np.concatenate(vals))


def hboot_v3(XA: np.ndarray, XB: np.ndarray, stat: str, n_boot: int, seed: int, atm: Optional[int] = None) -> dict:
    """analyze_v3.hboot (v3's T03 and criteria C1, C2, C7): stat in mean | median | p90 of each arm's pooled values."""
    fn = {"mean": "diff_mean", "median": "diff_median", "p90": "diff_p90"}[stat]
    r = hboot([XA, XB], fn, n_boot, seed, atm)
    return {k: r[k] for k in ("diff", "ci_lo", "ci_hi", "p_boot")}


# ============================================================================
# ORB-1, DS1, AS1: paired by case, a seeded arm's case i flown by training seed i mod n_seeds
# ============================================================================
def orb_two_stage(a: np.ndarray, b: np.ndarray, strata: np.ndarray, n_boot: int, key: str) -> dict:
    """analyze_v5.orb_paired (since 2026-11-17): seeds drawn with replacement, then cases within each drawn seed;
    the statistic is the mean over all drawn cases. Random stream CRC32(key). Adds the seed-level t-test."""
    a, b, strata = np.asarray(a, float), np.asarray(b, float), np.asarray(strata, int)
    ok = np.isfinite(a) & np.isfinite(b)
    a, b, strata = a[ok], b[ok], strata[ok]
    n = len(a)
    if n == 0:
        return {"diff": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "p_boot": np.nan, "n": 0, "n_seeds": 0,
                "seed_diffs": [], **seed_t([])}
    d = a - b
    u = np.unique(strata)
    groups = [d[strata == s] for s in u]
    S_ = len(u)
    rng = np.random.default_rng(zlib.crc32(key.encode()) & 0x7FFFFFFF)
    vals = []
    for b0 in range(0, n_boot, 1000):
        nb = min(1000, n_boot - b0)
        pick = rng.integers(0, S_, (nb, S_))
        tot, cnt = np.zeros(nb), np.zeros(nb)
        for k, g in enumerate(groups):
            sums = g[rng.integers(0, len(g), (nb, S_, len(g)))].sum(2)
            sel = pick == k
            tot += np.where(sel, sums, 0.0).sum(1)
            cnt += sel.sum(1) * len(g)
        vals.append(tot / cnt)
    v = np.concatenate(vals)
    lo, hi = np.percentile(v, [2.5, 97.5])
    p = min(1.0, 2 * min((v <= 0).mean(), (v >= 0).mean()))
    sd = [float(g.mean()) for g in groups]
    return {"diff": float(d.mean()), "ci_lo": float(lo), "ci_hi": float(hi), "p_boot": float(max(p, 1.0 / n_boot)),
            "n": int(n), "n_seeds": int(S_), "seed_diffs": sd, **seed_t(sd)}


def orb_one_stage(a: np.ndarray, b: np.ndarray, strata: np.ndarray, n_boot: int, key: str) -> dict:
    """analyze_v5.orb_paired at the frozen commit f4503a7: cases resampled within fixed seed strata."""
    a, b, strata = np.asarray(a, float), np.asarray(b, float), np.asarray(strata, int)
    ok = np.isfinite(a) & np.isfinite(b)
    a, b, strata = a[ok], b[ok], strata[ok]
    n = len(a)
    if n == 0:
        return {"diff": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "p_boot": np.nan, "n": 0}
    d = a - b
    rng = np.random.default_rng(zlib.crc32(key.encode()) & 0x7FFFFFFF)
    tot = np.zeros(n_boot)
    for s in np.unique(strata):
        ds = d[strata == s]
        tot += ds[rng.integers(0, len(ds), (n_boot, len(ds)))].sum(1)
    v = tot / n
    lo, hi = np.percentile(v, [2.5, 97.5])
    p = min(1.0, 2 * min((v <= 0).mean(), (v >= 0).mean()))
    return {"diff": float(d.mean()), "ci_lo": float(lo), "ci_hi": float(hi), "p_boot": float(max(p, 1.0 / n_boot)),
            "n": int(n)}


# ============================================================================
# Seed-level t, per-seed tests, Holm
# ============================================================================
T_KEYS = ("t_diff", "t_lo", "t_hi", "t_lo90", "t_hi90", "t_p", "t_n")


def seed_t(diffs: Sequence[float]) -> dict:
    """analyze_v5.seed_t: paired t over the per-seed differences (df = n - 1), 95% and 90% intervals, two-sided p."""
    d = np.asarray([float(x) for x in diffs if x is not None and np.isfinite(float(x))], float)
    n = len(d)
    out = dict.fromkeys(T_KEYS, np.nan)
    out["t_n"] = int(n)
    if n:
        out["t_diff"] = float(d.mean())
    if n < 2:
        return out
    from scipy import stats
    m, se = float(d.mean()), float(d.std(ddof=1) / math.sqrt(n))
    if se == 0.0:
        out.update({"t_lo": m, "t_hi": m, "t_lo90": m, "t_hi90": m, "t_p": 1.0 if m == 0.0 else 0.0})
        return out
    q95, q90 = float(stats.t.ppf(0.975, n - 1)), float(stats.t.ppf(0.95, n - 1))
    out.update({"t_lo": m - q95 * se, "t_hi": m + q95 * se, "t_lo90": m - q90 * se, "t_hi90": m + q90 * se,
                "t_p": float(2 * stats.t.sf(abs(m) / se, n - 1))})
    return out


def binom_two_sided(k: int, n: int) -> float:
    """analyze_v3._binom_two_sided (exact, p = 1/2)."""
    if n == 0:
        return 1.0
    k = min(k, n - k)
    return min(1.0, 2 * sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n)


def mcnemar_p(a: np.ndarray, b: np.ndarray) -> Tuple[int, int, float]:
    ok = np.isfinite(a) & np.isfinite(b)
    a, b = a[ok].astype(bool), b[ok].astype(bool)
    n10, n01 = int((a & ~b).sum()), int((~a & b).sum())
    return n10, n01, binom_two_sided(n10, n10 + n01)


def sign_test(x: np.ndarray, y: np.ndarray) -> Tuple[int, int, float]:
    ok = np.isfinite(x) & np.isfinite(y)
    d = x[ok] - y[ok]
    w, n = int((d < 0).sum()), int((d != 0).sum())
    return w, n, binom_two_sided(w, n)


def per_seed_tests(XA: np.ndarray, XB: np.ndarray, seeds: Sequence[int], kind: str) -> List[dict]:
    """analyze_v4.per_seed_tests: per seed, success (McNemar, diff in pp) or log miss (sign test, mean paired diff)."""
    rows = []
    n = max(XA.shape[0], XB.shape[0])
    for k in range(n):
        a, b = XA[k if XA.shape[0] > 1 else 0].ravel(), XB[k if XB.shape[0] > 1 else 0].ravel()
        s = seeds[k] if n > 1 else -1
        with np.errstate(all="ignore"):
            if kind == "success":
                n10, n01, p = mcnemar_p(a, b)
                rows.append({"seed": s, "diff": 100 * (np.nanmean(a) - np.nanmean(b)), "a_only": n10, "b_only": n01,
                             "p": p})
            else:
                w, nn, p = sign_test(a, b)
                rows.append({"seed": s, "diff": float(np.nanmean(a - b)), "a_wins": w, "nonties": nn, "p": p})
    return rows


def holds(rows: List[dict], sign: float) -> Tuple[int, int]:
    """analyze_v4._holds: seeds whose effect has the given (pooled) sign, and the number of seeds."""
    k = sum(1 for r in rows if np.isfinite(r["diff"]) and np.sign(r["diff"]) == sign and r["diff"] != 0)
    return k, len(rows)


def holm(pvals: Sequence[float]) -> List[float]:
    """analyze_v3.holm: Holm-Bonferroni adjusted p-values in the given order."""
    p = np.asarray(pvals, dtype=float)
    order = np.argsort(p)
    adj = np.empty_like(p)
    run = 0.0
    for rank, i in enumerate(order):
        run = max(run, min(1.0, (len(p) - rank) * p[i]))
        adj[i] = run
    return adj.tolist()


# ============================================================================
# Exact binomial intervals (benchmark_v5)
# ============================================================================
EM1_REQUIREMENT = 0.99865
EM1_CONFIDENCE = 0.90


def clopper_pearson(k: int, n: int, conf: float = 0.95) -> Tuple[float, float]:
    from scipy.stats import beta
    if n == 0:
        return float("nan"), float("nan")
    a = 1.0 - conf
    lo = 0.0 if k == 0 else float(beta.ppf(a / 2, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(1 - a / 2, k + 1, n - k))
    return lo, hi


def requirement_lcb(k: int, n: int, conf: float = EM1_CONFIDENCE) -> float:
    """One-sided Clopper-Pearson lower bound on P(success) at level conf (benchmark_v5.requirement_lcb)."""
    from scipy.stats import beta
    if n == 0:
        return float("nan")
    if k == n:
        return float((1.0 - conf) ** (1.0 / n))
    if k == 0:
        return 0.0
    return float(beta.ppf(1.0 - conf, k, n - k + 1))


def flights_needed_for_requirement(conf: float = EM1_CONFIDENCE, req: float = EM1_REQUIREMENT) -> Dict[int, int]:
    """Smallest n with LCB >= req for 0 and 1 misses (how many flights a zero- or one-miss arm needs to pass)."""
    out = {}
    for misses in (0, 1):
        n = 100
        while requirement_lcb(n - misses, n, conf) < req:
            n += 1
        out[misses] = n
    return out


# ============================================================================
# Rank correlation (analyze_v3.spearman, analyze_v4.mechanism)
# ============================================================================
def spearman(a, b) -> float:
    import pandas as pd
    d = pd.DataFrame({"a": np.asarray(a, dtype=float), "b": np.asarray(b, dtype=float)}).dropna()
    if len(d) < 3 or d.a.nunique() < 2 or d.b.nunique() < 2:
        return float("nan")
    return float(np.corrcoef(d.a.rank(), d.b.rank())[0, 1])


def mechanism_rho(piv_x, piv_y, n_boot: int, seed_key: bytes = b"mechanism") -> dict:
    """analyze_v4.mechanism: rho of the per-model seed means; CI by resampling seeds jointly for all models."""
    rho = spearman(piv_x.mean(1), piv_y.mean(1))
    rng = np.random.default_rng(zlib.crc32(seed_key))
    S_ = piv_x.shape[1]
    vals = []
    for _ in range(n_boot):
        si = rng.integers(0, S_, S_)
        vals.append(spearman(piv_x.iloc[:, si].mean(1), piv_y.iloc[:, si].mean(1)))
    v = np.asarray(vals, dtype=float)
    v = v[np.isfinite(v)]
    lo, hi = np.percentile(v, [2.5, 97.5]) if len(v) else (np.nan, np.nan)
    return {"rho": rho, "ci_lo": float(lo), "ci_hi": float(hi), "n_models": int(piv_x.shape[0]), "n_boot_ok": len(v)}
