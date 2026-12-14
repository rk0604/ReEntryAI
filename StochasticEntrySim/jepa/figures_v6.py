"""
jepa/figures_v6.py

Paper figures for the v6 study, drawn from the local analysis notebook's tables (ReEntryAI_JEPA_v6_analysis_local.ipynb,
default folder paper/v6_analysis/full/). It reads CSVs only: no Drive, no simulator, no GPU. The figure notebook
(ReEntryAI_JEPA_v6_paper_figures.ipynb, built by jepa/build_notebook_v6_figures.py) calls these functions; they also
run from the command line:

    python -m jepa.figures_v6 --results paper/v6_analysis/full --out paper/v6_figures --venue icwm

Style: serif text that matches Times (NeurIPS, ICML and the ICWM draft all set Times), 7-8 pt type at print size,
TrueType (Type 42) fonts in the PDFs (conference checkers reject Type 3), thin marks, 95% intervals as bars, a zero
line on every contrast axis. Each figure is drawn at the venue's text width, so it goes into LaTeX with
\\includegraphics[width=\\linewidth]{...} at 100% scale, without resizing the type.

Colours follow the ICWM draft (paper/icwm2027/make_figures.py, figures/tikzstyles.tex): JEPA blue, no-JEPA orange,
physics green. r0_staged takes a magenta checked against those three for colour-vision separation (all pairs pass
jepa's palette validator: deutan dE >= 9.2, normal dE >= 16.3). The other baselines are neutral greys, told apart by
marker shape and direct labels, never by colour alone.
"""
from __future__ import annotations

import argparse
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

import matplotlib

if __name__ == "__main__":
    matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

# ============================================================================
# Venues, colours, style
# ============================================================================
# Text widths in inches. NeurIPS: 5.5 in single column. ICML: 6.75 in full width, 3.25 in per column. ICWM: the
# draft's article class with 1 in margins on letter paper (paper/icwm2027/main.tex), 6.5 in single column.
VENUES: Dict[str, Dict[str, float]] = {
    "neurips": {"full": 5.5, "column": 5.5},
    "icml": {"full": 6.75, "column": 3.25},
    "icwm": {"full": 6.5, "column": 6.5},
}

INK, MUTED, GRID, ZERO = "#1f1f1e", "#6b6a64", "#e4e3de", "#9a998f"

ARMS: Dict[str, dict] = {
    # arm: colour, marker, label in the figures
    "R0": dict(color="#2a78d6", marker="o", label="R0 (JEPA)"),
    "r0_nojepa": dict(color="#eb6834", marker="o", label="no-JEPA"),
    "r0_staged": dict(color="#c2417a", marker="D", label="staged (no-JEPA WM, R0 stage 2)"),
    "mppi_filtered": dict(color="#1baf7a", marker="s", label="physics MPPI"),
    "fnpeg": dict(color="#3d3d3a", marker="x", label="FNPEG"),
    "gru_direct": dict(color="#55544f", marker="s", label="GRU direct"),
    "gru_pi": dict(color="#8a8981", marker="^", label="GRU + PI prober"),
    "mlp_direct": dict(color="#a8a79f", marker="v", label="MLP direct"),
}
SHORT = {"R0": "R0", "r0_nojepa": "no-JEPA", "r0_staged": "staged", "mppi_filtered": "physics",
         "fnpeg": "FNPEG", "gru_direct": "GRU", "gru_pi": "GRU+PI", "mlp_direct": "MLP"}

L_LEVELS = [6, 24, 48, "full"]
L_LABEL = {6: "30 s", 24: "2 min", 48: "4 min", "full": "full"}
STEP_S = 5.0                                   # one planner step


def style(base_pt: float = 8.0) -> None:
    """Paper rcParams. Call before drawing."""
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Times", "Nimbus Roman", "TeX Gyre Termes", "STIXGeneral", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "font.size": base_pt, "axes.titlesize": base_pt, "axes.labelsize": base_pt,
        "xtick.labelsize": base_pt - 1, "ytick.labelsize": base_pt - 1, "legend.fontsize": base_pt - 1,
        "axes.edgecolor": MUTED, "axes.labelcolor": INK, "axes.titlecolor": INK, "text.color": INK,
        "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelcolor": INK, "ytick.labelcolor": INK,
        "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
        "xtick.direction": "out", "ytick.direction": "out",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": False, "grid.color": GRID, "grid.linewidth": 0.5,
        "lines.linewidth": 1.2, "lines.markersize": 4, "errorbar.capsize": 0,
        "legend.frameon": False, "legend.handlelength": 1.4, "legend.borderaxespad": 0.2,
        "figure.dpi": 150, "savefig.dpi": 300, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    })


def width(venue: str, kind: str = "full") -> float:
    if venue not in VENUES:
        raise ValueError(f"venue must be one of {sorted(VENUES)}")
    return VENUES[venue][kind]


def panel_title(ax, letter: str, text: str) -> None:
    ax.set_title(f"$\\bf{{({letter})}}$ {text}", loc="left", pad=4)


def zero_line(ax, axis: str = "y", at: float = 0.0) -> None:
    (ax.axhline if axis == "y" else ax.axvline)(at, color=ZERO, lw=0.7, zorder=1)


def ygrid(ax) -> None:
    ax.grid(True, axis="y", zorder=0)
    ax.set_axisbelow(True)


def xgrid(ax) -> None:
    ax.grid(True, axis="x", zorder=0)
    ax.set_axisbelow(True)


def log_axis(ax, axis: str = "y") -> None:
    """Log scale with plain tick labels (0.1, 1, 10), no minor labels."""
    (ax.set_yscale if axis == "y" else ax.set_xscale)("log")
    a = ax.yaxis if axis == "y" else ax.xaxis
    a.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 5.0)))
    a.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    a.set_minor_formatter(NullFormatter())


def fmt_ci(d: float, lo: float, hi: float, nd: int = 2, sign: bool = True) -> str:
    f = f"{{:{'+' if sign else ''}.{nd}f}}"
    return f"{f.format(d)} [{f.format(lo)}, {f.format(hi)}]".replace("-", "−")


# ============================================================================
# Results: the analysis notebook's CSVs
# ============================================================================
FILES = {
    "partA": "partA_comparisons.csv",
    "partB": "partB_delta.csv",
    "partB_inter": "partB_interaction.csv",
    "partB_cons": "partB_constraints.csv",
    "partC1": "partC1_heating.csv",
    "partD": "partD_delta.csv",
    "partD_kappa": "partD_kappa.csv",
    "partD_gain": "partD_gain_over_filtered.csv",
    "mech": "partD_mechanism.csv",
    "mech_rho": "partD_mechanism_spearman.csv",
    "footprint": "open_loop_footprint_ttg.csv",
    "records": "records.csv",
    "power": "power_check.csv",
}


class MissingResults(FileNotFoundError):
    pass


@dataclass
class Results:
    folder: Path

    def __post_init__(self):
        self.folder = Path(self.folder)
        self._cache: Dict[str, pd.DataFrame] = {}

    def has(self, key: str) -> bool:
        return (self.folder / FILES[key]).exists()

    def __getitem__(self, key: str) -> pd.DataFrame:
        if key not in self._cache:
            p = self.folder / FILES[key]
            if not p.exists():
                raise MissingResults(f"{p} not found: run ReEntryAI_JEPA_v6_analysis_local.ipynb first")
            self._cache[key] = pd.read_csv(p, low_memory=False)
        return self._cache[key]

    def inventory(self) -> pd.DataFrame:
        return pd.DataFrame([{"table": k, "file": f, "found": (self.folder / f).exists()} for k, f in FILES.items()])

    def row(self, key: str, comparison: str) -> Optional[pd.Series]:
        """One comparison row by its exact label; None if absent or pending (no number yet)."""
        d = self[key]
        r = d[d["comparison"] == comparison]
        if r.empty or pd.isna(r.iloc[0]["diff"]):
            return None
        return r.iloc[0]


def _ci(r: pd.Series) -> Tuple[float, float, float]:
    return float(r["diff"]), float(r["ci_lo"]), float(r["ci_hi"])


def _dot(ax, x, y, lo, hi, arm: Optional[str] = None, color: Optional[str] = None, marker: Optional[str] = None,
         horizontal: bool = False, ms: float = 4.2, label: Optional[str] = None, zorder: int = 3):
    a = ARMS.get(arm, {}) if arm else {}
    c, m = color or a.get("color", INK), marker or a.get("marker", "o")
    if horizontal:
        ax.errorbar(y, x, xerr=[[y - lo], [hi - y]], fmt=m, color=c, ms=ms, elinewidth=1.3, mew=0.8,
                    mfc=c if m != "x" else None, zorder=zorder, label=label)
    else:
        ax.errorbar(x, y, yerr=[[y - lo], [hi - y]], fmt=m, color=c, ms=ms, elinewidth=1.3, mew=0.8,
                    mfc=c if m != "x" else None, zorder=zorder, label=label)


# ============================================================================
# Figure 1, part A: objective or recipe
# ============================================================================
def fig_objective(R: Results, venue: str = "icwm") -> plt.Figure:
    """Forest plots of the three part-A contrasts on A256, AS1 and DS1, with the share of the gap closed."""
    panels = [
        ("A256", "A256, log miss", "log-miss difference\n(> 0: second arm better)", "log miss"),
        ("AS1 landing", "AS1, landed within 5 km", "landing-rate difference (pp)\n(> 0: first arm better)",
         "success@5km (pp)"),
        ("DS1", "DS1, log miss", "log-miss difference\n(> 0: second arm better)", "log miss"),
    ]
    rows = [("r0_nojepa - R0 (the edge)", "no-JEPA $-$ R0", "r0_nojepa"),
            ("r0_staged - R0", "staged $-$ R0", "r0_staged"),
            ("r0_staged - r0_nojepa", "staged $-$ no-JEPA", None)]
    fig, axes = plt.subplots(1, 3, figsize=(width(venue), 2.0), sharey=True)
    for k, (ax, (prefix, title, xlabel, metric)) in enumerate(zip(axes, panels)):
        nd = 1 if "pp" in metric else 2
        for i, (cmp, _, arm) in enumerate(rows):
            r = R.row("partA", f"{prefix}: {cmp}")
            if r is None:
                ax.text(0, i, "pending", ha="center", va="center", color=MUTED, style="italic")
                continue
            d, lo, hi = _ci(r)
            _dot(ax, i, d, lo, hi, arm=arm, color=None if arm else MUTED, marker=None if arm else "o",
                 horizontal=True)
        zero_line(ax, "x")
        xgrid(ax)
        ax.set_xlabel(xlabel)
        panel_title(ax, "abc"[k], title)
        g = R.row("partA", f"{prefix}: gap closed by r0_staged = (r0_nojepa - r0_staged) / (r0_nojepa - R0)")
        if g is not None and prefix != "DS1":
            ax.text(0.5, len(rows) + 0.15, "gap closed by staged\n" + fmt_ci(*_ci(g)),
                    transform=ax.get_yaxis_transform(), ha="center", va="center", linespacing=1.15,
                    fontsize=plt.rcParams["font.size"] - 1.5, color=INK, zorder=4,
                    bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none"))
    axes[0].set_yticks(range(len(rows)), [r[1] for r in rows])
    axes[0].set_ylim(len(rows) + 0.75, -0.6)
    axes[0].tick_params(axis="y", length=0)
    fig.tight_layout(w_pad=0.8)
    return fig


# ============================================================================
# Figure 2, part D: the horizon test
# ============================================================================
def _kappa_rows(R: Results) -> pd.DataFrame:
    d = R["partD_kappa"].copy()
    d["what"] = d["quantity"].str.split(" ").str[0]
    return d


def fig_horizon(R: Results, venue: str = "icwm") -> plt.Figure:
    """(a) the JEPA edge per learned horizon L, (b) rho and sigma per L (kappa = rho - sigma),
    (c) each learned model's gain over physics-only MPPI per L."""
    fig, axes = plt.subplots(1, 3, figsize=(width(venue), 1.9), gridspec_kw={"width_ratios": [1, 1, 1.25]})
    xs = list(range(len(L_LEVELS)))
    lab = [L_LABEL[L] for L in L_LEVELS]

    ax = axes[0]
    full = R.row("partD", "Δ(L=full): r0_nojepa - R0")
    if full is not None:
        _, flo, fhi = _ci(full)
        ax.axhspan(flo, fhi, color=ARMS["R0"]["color"], alpha=0.08, lw=0, zorder=0)
    for x, L in zip(xs, L_LEVELS):
        r = R.row("partD", f"Δ(L={L}): r0_nojepa - R0")
        if r is not None:
            _dot(ax, x, *_ci(r), arm="R0")
    zero_line(ax)
    ygrid(ax)
    ax.set_xticks(xs, lab)
    ax.set_xlim(-0.5, len(xs) - 0.5)
    ax.set_xlabel("learned prediction before physics, $L$")
    ax.set_ylabel(r"JEPA edge $\Delta(L)$ (log miss)")
    panel_title(ax, "a", "Edge vs learned horizon")

    ax = axes[1]
    k = _kappa_rows(R)
    for what, color, marker, name, dx in [("rho", ARMS["R0"]["color"], "o", r"$\rho$: share of JEPA edge", -0.09),
                                          ("sigma", ARMS["mppi_filtered"]["color"], "s",
                                           r"$\sigma$: share of learned gain", 0.09)]:
        sub = k[(k.what == what)]
        pts = []
        for x, L in zip(xs[:-1], L_LEVELS[:-1]):
            r = sub[sub["L"].astype(str) == str(L)]
            if r.empty or pd.isna(r.iloc[0]["diff"]):
                continue
            d, lo, hi = _ci(r.iloc[0])
            _dot(ax, x + dx, d, lo, hi, color=color, marker=marker, label=name if not pts else None)
            pts.append((x + dx, d))
        if pts:
            ax.plot(*zip(*pts), color=color, lw=0.8, alpha=0.6, zorder=2)
    ax.axhline(1.0, color=ZERO, lw=0.7, ls=(0, (3, 2)), zorder=1)
    zero_line(ax)
    ygrid(ax)
    ax.set_xticks(xs[:-1], lab[:-1])
    ax.set_xlim(-0.5, len(xs) - 1.5)
    ax.set_xlabel("$L$")
    ax.set_ylabel("share reached at $L$")
    k6 = k[(k.what == "kappa") & (k["L"].astype(str) == "6")]
    if not k6.empty and not pd.isna(k6.iloc[0]["diff"]):
        ax.text(0.97, 0.04, r"$\kappa(6)=\rho-\sigma$" + "\n" + fmt_ci(*_ci(k6.iloc[0])), transform=ax.transAxes,
                ha="right", va="bottom", fontsize=plt.rcParams["font.size"] - 1.5)
    ax.set_ylim(-0.45, 2.55)
    ax.legend(loc="upper left", handletextpad=0.3, fontsize=plt.rcParams["font.size"] - 1.5)
    panel_title(ax, "b", "Dilution-corrected test")

    ax = axes[2]
    arms = ["R0", "r0_nojepa", "r0_staged", "gru_direct"]
    for j, arm in enumerate(arms):
        dx = (j - 1.5) * 0.13
        pts = []
        for x, L in zip(xs, L_LEVELS):
            r = R.row("partD_gain", f"gain over mppi_filtered: {arm} at L={L}")
            if r is None:
                continue
            _dot(ax, x + dx, *_ci(r), arm=arm, ms=3.6)
            pts.append((x + dx, float(r["diff"])))
        if pts:
            ax.plot(*zip(*pts), color=ARMS[arm]["color"], lw=0.8, alpha=0.55, zorder=2)
    zero_line(ax)
    ygrid(ax)
    ax.set_xticks(xs, lab)
    ax.set_xlim(-0.5, len(xs) - 0.5)
    ax.set_xlabel("$L$")
    ax.set_ylabel("gain over physics (log miss)")
    ax.set_ylim(None, 1.35)
    ax.legend(handles=[Line2D([], [], color=ARMS[a]["color"], marker=ARMS[a]["marker"], lw=0.8, ms=3.6,
                              label=SHORT[a]) for a in arms], loc="upper right", ncol=2, columnspacing=0.8,
              handletextpad=0.3, fontsize=plt.rcParams["font.size"] - 1.5)
    panel_title(ax, "c", "Each model vs physics alone")
    fig.tight_layout(w_pad=0.9)
    return fig


# ============================================================================
# Figure 3, part B: the g-limit sweep
# ============================================================================
G_LIMITS = [3.5, 4.5, 8.0]


def _g(g: float) -> str:
    return f"{g:g}"


def fig_glimit(R: Results, venue: str = "icwm") -> plt.Figure:
    """(a) difference from R0 per arm and g limit, (b) landing rate, (c) flights over the limit."""
    fig, axes = plt.subplots(1, 3, figsize=(width(venue), 2.15), gridspec_kw={"width_ratios": [1.3, 1, 1]})
    xs = np.arange(len(G_LIMITS))
    ax = axes[0]
    arms = ["r0_nojepa", "r0_staged", "gru_pi", "gru_direct", "mlp_direct"]
    for j, arm in enumerate(arms):
        dx = (j - 2) * 0.12
        for x, g in zip(xs, G_LIMITS):
            r = R.row("partB", f"Δ({_g(g)} g): {arm} - R0")
            if r is not None:
                _dot(ax, x + dx, *_ci(r), arm=arm, ms=3.4)
    zero_line(ax)
    ygrid(ax)
    ax.set_xticks(xs, [f"{_g(g)} g" for g in G_LIMITS])
    ax.set_xlabel("deceleration limit")
    ax.set_ylabel(r"arm $-$ R0, log miss ($\uparrow$ R0 better)")
    ax.legend(handles=[Line2D([], [], color=ARMS[a]["color"], marker=ARMS[a]["marker"], ls="none", ms=3.6,
                              label=SHORT[a]) for a in arms], loc="upper center", bbox_to_anchor=(0.5, -0.27),
              ncol=5, columnspacing=0.7, handletextpad=0.1, fontsize=plt.rcParams["font.size"] - 1.5)
    panel_title(ax, "a", "Difference from R0 at each limit")

    c = R["partB_cons"]
    show = ["R0", "r0_nojepa", "r0_staged", "mppi_filtered", "fnpeg"]
    for k, (ax, col, ylabel, title, scale) in enumerate([
            (axes[1], "success_5km", "landed within 5 km (%)", "Landing rate", 100.0),
            (axes[2], "frac_over_limit_0.1g", "flights over limit + 0.1 g (%)", "Constraint violations", 100.0)]):
        for arm in show:
            d = c[c["arm"] == arm].set_index("g").reindex(G_LIMITS)
            if d[col].notna().any():
                a = ARMS[arm]
                ax.plot(xs, d[col] * scale, color=a["color"], marker=a["marker"], ms=3.4, lw=1.0,
                        mfc=a["color"] if a["marker"] != "x" else None, label=SHORT[arm])
        ygrid(ax)
        ax.set_xticks(xs, [f"{_g(g)} g" for g in G_LIMITS])
        ax.set_xlabel("deceleration limit")
        ax.set_ylabel(ylabel)
        panel_title(ax, "bc"[k], title)
    axes[2].legend(loc="upper right", handletextpad=0.3)
    fig.tight_layout(w_pad=0.9)
    return fig


# ============================================================================
# Figure 4, part C1: heating under the true air
# ============================================================================
def fig_heating(R: Results, venue: str = "icwm") -> plt.Figure:
    """Paired geometric-mean ratios of peak heat rate and heat load, as % difference, with 95% intervals."""
    d = R["partC1"].copy()
    d["row"] = (d["load"].astype(str).str.replace("g", " g") + " " + d["suite"] + ": " + d["jepa"].map(SHORT) + " / "
                + d["other"].map(SHORT))
    order = list(dict.fromkeys(d["row"]))
    fig, axes = plt.subplots(1, 2, figsize=(width(venue), 0.55 + 0.17 * len(order)), sharey=True)
    for k, (ax, metric, title) in enumerate([(axes[0], "peak_qdot_true", "Peak heat rate"),
                                             (axes[1], "heat_load_true", "Total heat load")]):
        sub = d[d["metric"] == metric].set_index("row").reindex(order)
        ax.axvspan(-0.5, 0.5, color=GRID, alpha=0.6, lw=0, zorder=0)
        for i, (_, r) in enumerate(sub.iterrows()):
            if pd.isna(r["gm_ratio"]):
                continue
            arm = r["jepa"] if r["jepa"] in ("R0", "r0_nojepa") else None
            y, lo, hi = [(float(r[c]) - 1.0) * 100 for c in ("gm_ratio", "gm_lo", "gm_hi")]
            _dot(ax, i, y, lo, hi, arm=arm, horizontal=True, ms=3.4)
        zero_line(ax, "x")
        ax.set_xlim(-0.75, 0.75)
        ax.set_xlabel("paired difference (%)")
        panel_title(ax, "ab"[k], title)
    axes[0].set_yticks(range(len(order)), order)
    axes[0].set_ylim(len(order) - 0.5, -0.5)
    axes[0].tick_params(axis="y", length=0)
    axes[1].text(0.5, 1.0, r"shaded: $\pm0.5\%$", transform=axes[1].get_xaxis_transform(), ha="center",
                 va="bottom", fontsize=plt.rcParams["font.size"] - 1.5, color=MUTED)
    fig.tight_layout(w_pad=0.8)
    return fig


# ============================================================================
# Figure 5, mechanism: open-loop prediction vs closed-loop landing
# ============================================================================
MECH_ARMS = ["R0", "r0_nojepa", "r0_staged", "gru_direct"]


def fig_openloop(R: Results, venue: str = "icwm") -> plt.Figure:
    """(a) median open-loop state error per lookahead (each seed a dot, the mean a line); (b-d) open-loop error
    against the hybrid's closed-loop log miss at the same lookahead, one point per model and seed."""
    m = R["mech"]
    rho = R["mech_rho"].set_index("lead_steps")["spearman_rho"] if R.has("mech_rho") else pd.Series(dtype=float)
    leads = sorted(m["lead_steps"].unique())
    fig = plt.figure(figsize=(width(venue), 1.95))
    gs = fig.add_gridspec(1, 1 + len(leads), width_ratios=[1.35] + [1] * len(leads), wspace=0.42)
    ax = fig.add_subplot(gs[0])
    xs = np.arange(len(leads))
    for j, arm in enumerate(MECH_ARMS):
        sub = m[m["arm"] == arm]
        if sub.empty:
            continue
        a = ARMS[arm]
        dx = (j - 1.5) * 0.08
        for x, L in zip(xs, leads):
            v = sub[sub["lead_steps"] == L]["median_state_km"].dropna()
            ax.scatter(np.full(len(v), x + dx), v, s=5, color=a["color"], alpha=0.45, lw=0, zorder=2)
        mean = sub.groupby("lead_steps")["median_state_km"].mean().reindex(leads)
        ax.plot(xs + dx, mean.values, color=a["color"], marker=a["marker"], ms=3.4, lw=1.0, label=SHORT[arm], zorder=3)
    log_axis(ax, "y")
    ax.set_xticks(xs, [L_LABEL.get(int(L), f"{int(L) * STEP_S:g} s") for L in leads])
    ax.set_xlabel("lookahead")
    ax.set_ylabel("open-loop state error (km)")
    ax.grid(True, axis="y", which="major", zorder=0)
    ax.legend(loc="upper left", handletextpad=0.3)
    panel_title(ax, "a", "Open-loop drift")

    for k, L in enumerate(leads):
        ax = fig.add_subplot(gs[1 + k])
        for arm in MECH_ARMS:
            sub = m[(m["arm"] == arm) & (m["lead_steps"] == L)].dropna(subset=["closed_loop_mean_log_miss"])
            if sub.empty:
                continue
            a = ARMS[arm]
            ax.scatter(sub["median_state_km"], sub["closed_loop_mean_log_miss"], s=11, color=a["color"],
                       marker=a["marker"], lw=0, zorder=3)
        ygrid(ax)
        ax.set_xlabel("open-loop error (km)")
        if k == 0:
            ax.set_ylabel("closed-loop log miss")
        sp = f", $r_s$ = {rho[L]:+.2f}".replace("-", "−") if L in rho.index else ""
        panel_title(ax, "bcdefg"[k], f"{L_LABEL.get(int(L), int(L))}{sp}")
    return fig


# ============================================================================
# Figure 6, open-loop footprint error against time to go
# ============================================================================
def fig_footprint(R: Results, venue: str = "icwm", kind: str = "column") -> plt.Figure:
    f = R["footprint"]
    f = f[f["lead"] == "ttg"]
    fig, ax = plt.subplots(figsize=(min(width(venue, kind), 3.4), 2.0))
    for arm in MECH_ARMS:
        sub = f[f["arm"] == arm].sort_values("ttg_s")
        if sub.empty:
            continue
        a = ARMS[arm]
        ax.plot(sub["ttg_s"], sub["median_err_km"], color=a["color"], marker=a["marker"], ms=3.4, lw=1.0,
                label=SHORT[arm])
    log_axis(ax, "y")
    ax.invert_xaxis()
    ax.grid(True, axis="y", which="major", zorder=0)
    ax.set_xlabel("time to go at the prediction start (s)")
    ax.set_ylabel("median footprint error (km)")
    ax.legend(loc="lower left", handletextpad=0.3)
    fig.tight_layout()
    return fig


# ============================================================================
# Figure 7, the miss distributions behind the means
# ============================================================================
def _base_records(R: Results) -> pd.DataFrame:
    d = R["records"].copy()
    d["arm"] = d["controller"].astype(str).str.split("@").str[0]
    d = d[~d["controller"].astype(str).str.contains("@")]           # full-horizon flights only (no part D hybrids)
    d.loc[d["suite"].isna(), "suite"] = "A256"
    d.loc[d["arm"] == "fnpeg", "g_limit"] = d.loc[d["arm"] == "fnpeg", "g_limit"].fillna(4.5)
    return d


def fig_miss_cdf(R: Results, venue: str = "icwm", g_limit: float = 4.5) -> plt.Figure:
    """Empirical CDF of the landing miss, A256 and AS1, at one g limit (default the study's 4.5 g)."""
    d = _base_records(R)
    d = d[np.isclose(d["g_limit"].astype(float), g_limit)]
    fig, axes = plt.subplots(1, 2, figsize=(width(venue), 1.9), sharey=True)
    for k, (ax, suite, title) in enumerate([(axes[0], "A256", "A256 (in distribution)"),
                                            (axes[1], "AS1", "AS1 (Orion aerodynamics)")]):
        sub = d[d["suite"] == suite]
        for arm in ["mlp_direct", "gru_pi", "gru_direct", "fnpeg", "mppi_filtered", "r0_staged", "r0_nojepa", "R0"]:
            v = np.sort(sub[sub["arm"] == arm]["miss_km"].dropna().to_numpy())
            if v.size == 0:
                continue
            a = ARMS[arm]
            grey = arm in ("mlp_direct", "gru_pi", "gru_direct", "fnpeg")
            ax.step(v, np.arange(1, v.size + 1) / v.size, where="post", color=a["color"],
                    lw=0.8 if grey else 1.1, ls=(0, (2, 1.5)) if arm == "fnpeg" else "-",
                    label=SHORT[arm], zorder=2 if grey else 3)
        ax.axvline(5.0, color=ZERO, lw=0.7, ls=(0, (3, 2)), zorder=1)
        log_axis(ax, "x")
        ax.set_xlim(0.05, 200)
        ax.set_ylim(0, 1.0)
        ax.set_xlabel("landing miss (km)")
        ax.grid(True, axis="both", which="major", zorder=0)
        panel_title(ax, "ab"[k], title)
    axes[0].set_ylabel("share of flights")
    h, l = axes[0].get_legend_handles_labels()
    axes[0].legend(h[::-1], l[::-1], loc="lower right", fontsize=plt.rcParams["font.size"] - 1.5,
                   handlelength=1.2, handletextpad=0.3)
    axes[1].text(5.3, 0.03, "5 km", color=MUTED, fontsize=plt.rcParams["font.size"] - 1.5)
    fig.tight_layout(w_pad=0.8)
    return fig


# ============================================================================
# Headline table (LaTeX, booktabs)
# ============================================================================
def table_headline(R: Results) -> str:
    """The four decisions as a booktabs table, numbers from the CSVs."""
    def cell(key, cmp, nd=3):
        r = R.row(key, cmp)
        return "pending" if r is None else "$" + fmt_ci(*_ci(r), nd=nd).replace("−", "-") + "$"

    k = _kappa_rows(R)
    k6 = k[(k.what == "kappa") & (k["L"].astype(str) == "6")]
    kap = "pending" if k6.empty else "$" + fmt_ci(*_ci(k6.iloc[0])).replace("−", "-") + "$"
    c = R["partC1"]
    worst = float((c["gm_ratio"] - 1).abs().max() * 100) if not c.empty else float("nan")
    lines = [
        r"\begin{tabular}{@{}llll@{}}", r"\toprule",
        r"Question & Quantity & Estimate [95\% CI] & Reading \\", r"\midrule",
        r"A: objective or recipe & gap closed by staged (A256) & "
        + cell("partA", "A256: gap closed by r0_staged = (r0_nojepa - r0_staged) / (r0_nojepa - R0)", 2)
        + r" & objective \\",
        r" & gap closed by staged (AS1 landing) & "
        + cell("partA", "AS1 landing: gap closed by r0_staged = (r0_nojepa - r0_staged) / (r0_nojepa - R0)", 2)
        + r" & objective \\",
        r"B: g limit & $\Delta$ at 3.5 g & " + cell("partB", "Δ(3.5 g): r0_nojepa - R0") + r" & \\",
        r" & $\Delta$ at 8 g & " + cell("partB", "Δ(8 g): r0_nojepa - R0") + r" & inconclusive \\",
        r"C1: heating & largest paired difference & " + (f"{worst:.1f}\\%" if worst == worst else "pending")
        + r" & no difference \\",
        r"D: horizon & $\Delta(L{=}6)$ & " + cell("partD", "Δ(L=6): r0_nojepa - R0") + r" & \\",
        r" & $\Delta(\mathrm{full})$ & " + cell("partD", "Δ(L=full): r0_nojepa - R0") + r" & \\",
        r" & $\kappa(6)$ & " + kap + r" & short-range \\",
        r"\bottomrule", r"\end{tabular}",
    ]
    return "\n".join(lines)


# ============================================================================
# Social (X) versions: one panel each, 16:9, type legible on a phone
# ============================================================================
# 8 x 4.5 in at 200 dpi = 1600 x 900 px, X's 16:9 card. A phone shows it about 400 px wide, so 17 pt labels land
# near 11 px on screen. Sans-serif, a headline that states the finding, a subtitle that says what was measured.
X_SIZE, X_DPI = (8.0, 4.5), 200


def x_style() -> None:
    style(17)
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "mathtext.fontset": "dejavusans", "axes.titlesize": 21, "axes.linewidth": 1.0,
        "xtick.major.width": 1.0, "ytick.major.width": 1.0, "xtick.major.size": 4, "ytick.major.size": 4,
        "lines.linewidth": 2.4, "savefig.dpi": X_DPI, "savefig.bbox": "standard",
    })


def _x_frame(fig, ax, title: str, subtitle: str, source: str = "ReEntryJEPA v6 · capsule reentry · 95% CIs, 5 seeds"):
    fig.subplots_adjust(left=0.13, right=0.97, top=0.76, bottom=0.21)
    fig.text(0.02, 0.965, title, ha="left", va="top", fontsize=21, fontweight="bold", color=INK)
    fig.text(0.02, 0.875, subtitle, ha="left", va="top", fontsize=14, color=MUTED)
    fig.text(0.98, 0.012, source, ha="right", va="bottom", fontsize=11, color=MUTED)


def _x_dot(ax, x, d, lo, hi, color, marker="o", ms=11):
    ax.errorbar(x, d, yerr=[[d - lo], [hi - d]], fmt=marker, color=color, ms=ms, elinewidth=3.2, mew=0,
                zorder=3)


def x_horizon(R: Results) -> plt.Figure:
    fig, ax = plt.subplots(figsize=X_SIZE)
    xs = list(range(len(L_LEVELS)))
    full = R.row("partD", "Δ(L=full): r0_nojepa - R0")
    if full is not None:
        ax.axhspan(float(full["ci_lo"]), float(full["ci_hi"]), color=ARMS["R0"]["color"], alpha=0.10, lw=0)
    for x, L in zip(xs, L_LEVELS):
        r = R.row("partD", f"Δ(L={L}): r0_nojepa - R0")
        if r is None:
            continue
        d, lo, hi = _ci(r)
        _x_dot(ax, x, d, lo, hi, ARMS["R0"]["color"])
        ax.text(x + 0.12, d, f"{d:+.2f}", va="center", ha="left", fontsize=15, color=INK)
    zero_line(ax)
    ygrid(ax)
    ax.set_xticks(xs, ["30 s", "2 min", "4 min", "whole flight"])
    ax.set_xlim(-0.5, len(xs) - 0.35)
    ax.set_ylim(-0.02, 0.29)
    ax.set_xlabel("learned prediction before exact physics takes over", fontsize=14)
    ax.set_ylabel("JEPA's edge\n(log miss)")
    _x_frame(fig, ax, "JEPA's whole edge is there after 30 s",
             "Same network with vs without the JEPA loss. Predicting further ahead adds nothing.")
    return fig


def x_openloop(R: Results) -> plt.Figure:
    m = R["mech"]
    leads = sorted(m["lead_steps"].unique())
    xs = np.arange(len(leads))
    fig, ax = plt.subplots(figsize=X_SIZE)
    for arm, lw, alpha in [("gru_direct", 1.6, 0.55), ("r0_staged", 1.6, 0.55), ("r0_nojepa", 3.0, 1.0),
                           ("R0", 3.0, 1.0)]:
        mean = m[m["arm"] == arm].groupby("lead_steps")["median_state_km"].mean().reindex(leads)
        ok = mean.notna().to_numpy()
        if not ok.any():
            continue
        grey = arm in ("gru_direct", "r0_staged")
        color = "#b5b4ac" if grey else ARMS[arm]["color"]
        ax.plot(xs[ok], mean.values[ok], color=color, lw=lw, marker="o", ms=7 if grey else 10, alpha=alpha,
                zorder=2 if grey else 3)
        last = mean.values[ok][-1]
        if not grey:
            name = "JEPA (R0)" if arm == "R0" else "no JEPA"
            ax.text(xs[ok][-1] + 0.08, last, f"{name}: {last:.1f} km", va="center", ha="left", fontsize=15,
                    color=color, fontweight="bold")
    ax.text(xs[-1] + 0.08, 2.25, "other models", va="center", ha="left", fontsize=13, color="#9a998f")
    ygrid(ax)
    ax.set_xticks(xs, [L_LABEL.get(int(L), f"{int(L) * STEP_S:g} s") for L in leads])
    ax.set_xlim(-0.25, len(xs) + 0.25)
    ax.set_ylim(0, None)
    ax.set_xlabel("how far ahead the world model predicts on its own", fontsize=14)
    ax.set_ylabel("prediction error\n(km, median)")
    edge = R.row("partA", "A256: r0_nojepa - R0 (the edge)")
    pct = f"{(math.exp(float(edge['diff'])) - 1) * 100:.0f}%" if edge is not None else "larger"
    _x_frame(fig, ax, "JEPA's own long-range predictions drift the furthest",
             f"Yet planning with it, the no-JEPA model's landing misses are ~{pct} larger.")
    return fig


def x_objective(R: Results) -> plt.Figure:
    rows = [("A256: r0_nojepa - R0 (the edge)", "no JEPA", ARMS["r0_nojepa"]["color"]),
            ("A256: r0_staged - R0", "no JEPA + JEPA's\ntraining recipe", ARMS["r0_staged"]["color"])]
    fig, ax = plt.subplots(figsize=X_SIZE)
    for i, (cmp, _, color) in enumerate(rows):
        r = R.row("partA", cmp)
        if r is None:
            continue
        d, lo, hi = _ci(r)
        ax.errorbar(d, i, xerr=[[d - lo], [hi - d]], fmt="o", color=color, ms=13, elinewidth=3.6, mew=0, zorder=3)
        ax.text(hi + 0.008, i, f"{d:+.2f}", va="center", ha="left", fontsize=15, color=INK)
    zero_line(ax, "x")
    xgrid(ax)
    ax.set_yticks(range(len(rows)), [r[1] for r in rows])
    ax.set_ylim(len(rows) - 0.4, -0.6)
    ax.set_xlim(-0.03, 0.29)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("how much worse it lands than the JEPA model (log miss)", fontsize=14)
    g = R.row("partA", "A256: gap closed by r0_staged = (r0_nojepa - r0_staged) / (r0_nojepa - R0)")
    sub = "The no-JEPA model trained with JEPA's two-stage recipe closes none of the gap"
    if g is not None:
        sub += f"\n(share of the gap closed: {fmt_ci(*_ci(g))})"
    _x_frame(fig, ax, "It's the JEPA objective, not the training recipe", sub)
    fig.subplots_adjust(left=0.26, top=0.72, bottom=0.21)
    return fig


X_FIGURES: Dict[str, Callable[[Results], plt.Figure]] = {
    "x_v6_1_horizon": x_horizon,
    "x_v6_2_openloop": x_openloop,
    "x_v6_3_objective": x_objective,
}


def make_x(results: Path, out: Path, show: Optional[Callable[[plt.Figure], None]] = None,
           log: Callable = print) -> pd.DataFrame:
    """The X (Twitter) versions, 1600 x 900 PNG, into out/x/."""
    x_style()
    R = Results(results)
    rows = []
    for name, fn in X_FIGURES.items():
        try:
            fig = fn(R)
        except MissingResults as e:
            log(f"skip {name}: {e}")
            rows.append({"figure": name, "status": "skipped", "files": str(e)})
            continue
        Path(out, "x").mkdir(parents=True, exist_ok=True)
        p = Path(out) / "x" / f"{name}.png"
        fig.savefig(p, bbox_inches=None)          # exact 1600 x 900, no tight crop
        if show is not None:
            show(fig)
        plt.close(fig)
        rows.append({"figure": name, "status": "saved", "files": p.name})
    style()
    return pd.DataFrame(rows)


# ============================================================================
# Run everything
# ============================================================================
FIGURES: Dict[str, Callable[..., plt.Figure]] = {
    "fig_v6_objective": fig_objective,
    "fig_v6_horizon": fig_horizon,
    "fig_v6_glimit": fig_glimit,
    "fig_v6_heating": fig_heating,
    "fig_v6_openloop": fig_openloop,
    "fig_v6_footprint": fig_footprint,
    "fig_v6_miss_cdf": fig_miss_cdf,
}


def save(fig: plt.Figure, out: Path, name: str, formats: Sequence[str] = ("pdf", "png")) -> List[Path]:
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    paths = []
    for ext in formats:
        p = out / f"{name}.{ext}"
        fig.savefig(p)
        paths.append(p)
    return paths


def make_all(results: Path, out: Path, venue: str = "icwm", formats: Sequence[str] = ("pdf", "png"),
             show: Optional[Callable[[plt.Figure], None]] = None, log: Callable = print) -> pd.DataFrame:
    style()
    R = Results(results)
    rows = []
    for name, fn in FIGURES.items():
        try:
            fig = fn(R, venue)
        except MissingResults as e:
            log(f"skip {name}: {e}")
            rows.append({"figure": name, "status": "skipped", "files": str(e)})
            continue
        paths = save(fig, Path(out) / venue, name, formats)
        if show is not None:
            show(fig)
        plt.close(fig)
        rows.append({"figure": name, "status": "saved", "files": ", ".join(p.name for p in paths)})
    try:
        tex = table_headline(R)
        (Path(out) / venue / "tab_v6_headline.tex").write_text(tex + "\n", encoding="utf-8")
        rows.append({"figure": "tab_v6_headline", "status": "saved", "files": "tab_v6_headline.tex"})
    except MissingResults as e:
        rows.append({"figure": "tab_v6_headline", "status": "skipped", "files": str(e)})
    return pd.DataFrame(rows)


def check_fonts(pdf: Path) -> List[str]:
    """Font types embedded in a PDF (needs PyMuPDF); a 'Type3' entry would fail a conference checker."""
    import fitz  # PyMuPDF
    doc = fitz.open(str(pdf))
    return sorted({f[2] for page in doc for f in page.get_fonts()})


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--results", default="paper/v6_analysis/full")
    ap.add_argument("--out", default="paper/v6_figures")
    ap.add_argument("--venue", default="icwm", choices=sorted(VENUES) + ["x"])
    a = ap.parse_args()
    if a.venue == "x":
        print(make_x(Path(a.results), Path(a.out)).to_string(index=False))
    else:
        print(make_all(Path(a.results), Path(a.out), a.venue).to_string(index=False))
