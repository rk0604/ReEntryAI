"""
Build StochasticEntrySim/ReEntryAI_heating_true_air_local.ipynb: true-air heating (jepa/plan_v6.md, 4c, C1).

A local notebook, run from VS Code on the laptop. It reads flight records from the synced Google Drive (read only)
and writes only to a local folder. It uses no Colab runtime, so CLAUDE.md's auto-release rule (for Colab notebooks)
does not apply.

    python jepa/build_notebook_heat_true_air.py
"""
from pathlib import Path

import nbformat as nbf

OUT = Path(__file__).resolve().parents[1] / "ReEntryAI_heating_true_air_local.ipynb"

INTRO = """\
# True-air heating, recomputed from flight telemetry (local)

**What this does.** The simulator's heating model reads the standard atmosphere table, so the logged heat numbers
ignore each test's air: A256's density scale and DS1's density profiles reach the forces, not the heating
(`jepa/simulator_fidelity_audit.md` §4.5). This notebook recomputes every selected flight's stagnation heat rate
and heat load from its 1 Hz altitude and speed:
- once with the table density, which must reproduce the logged heat rate (the check that the recomputation *is* the
  simulator's own formula)
- once with the **true** density: table × density scale × DS1 profile factor

Then it compares the JEPA models (R0, v2single) with the no-JEPA models, paired by seed, case and atmosphere, with
the study's bootstrap (seeds, then cases within each seed).

**Safety.**
- Drive is only read.
- Output goes to `OUT_DIR`, a local folder, by default `StochasticEntrySim/paper/heating_true_air/`.
- No flight is re-flown, and no simulator file changes. The plan is `jepa/plan_v6.md`, section 4c, measure C1.
- It runs on your laptop, not Colab, so there is no runtime to release.

**How to run.**
1. Open this notebook in VS Code and pick your Python 3 kernel. numpy, pandas, matplotlib and pymsis are needed,
   and are already installed.
2. Google Drive for desktop must be running, with `G:/My Drive` synced.
3. Run all. With `SMOKE = True` it takes about a minute, using 10 flights per arm. Set `SMOKE = False` for the
   full run. That reads about 10,000 flights from Drive at about 15 flights a second (measured in the smoke run),
   so roughly 10–30 minutes, depending on how many files Drive has cached.
4. The run resumes: if it stops, run all again, and it skips the flights already in the CSV.

**Send back** `OUT_DIR/heating_true_air_summary.md` (or the CSVs) once it finishes.
"""

CONFIG = """\
# ---- settings ----
from pathlib import Path
import sys

def find_repo(start=Path.cwd()):
    \"\"\"The StochasticEntrySim folder: this notebook's folder, or a parent that has jepa/heat_true_air.py.\"\"\"
    for p in [start, *start.parents]:
        if (p / "jepa" / "heat_true_air.py").exists():
            return p
        if (p / "StochasticEntrySim" / "jepa" / "heat_true_air.py").exists():
            return p / "StochasticEntrySim"
    raise FileNotFoundError("open this notebook from the StochasticEntrySim folder")

REPO = find_repo()
DRIVE = Path("G:/My Drive")               # Google Drive for desktop; read only
SMOKE = True                              # True: 10 flights per arm, a quick try. False: the full run.
WORKERS = 16                              # parallel Drive reads
OUT_DIR = REPO / "paper" / "heating_true_air" / ("smoke" if SMOKE else "full")

LEARNED = ["R0", "r0_nojepa", "gru_direct", "mlp_direct", "gru_pi", "v2single", "r0_staged"]
CLASSICAL = ["mppi_filtered", "fnpeg", "predguid", "classical"]
# R0's A256 flights are v4's (v5 pairs with them); missing folders (arms not flown yet) are skipped
SELECT = {
    "v4": {"A256": ["R0"]},
    "v5": {"A256": [a for a in LEARNED + CLASSICAL if a not in ("R0", "classical")],
           "AS1": LEARNED + CLASSICAL,
           "DS1": LEARNED + CLASSICAL},
}
JEPA = ["R0", "v2single"]
PAIRS = [("R0", o) for o in ("r0_nojepa", "gru_direct", "mlp_direct", "gru_pi", "r0_staged")] + \\
        [("v2single", o) for o in ("r0_nojepa", "gru_direct", "mlp_direct", "gru_pi")]

sys.path.insert(0, str(REPO))
assert DRIVE.exists(), f"{DRIVE} not found: is Google Drive for desktop running?"
OUT_DIR.mkdir(parents=True, exist_ok=True)
print("repo:", REPO); print("drive:", DRIVE); print("output:", OUT_DIR); print("SMOKE =", SMOKE)
"""

SELFCHECK = """\
# ---- self-check: the vectorized formulas equal the simulator's own ----
import numpy as np, pandas as pd
import AtmosphereModel, math_3d
from jepa import heat_true_air as H
from jepa.benchmark_v5 import ds1_profile, DS1_ATMOSPHERES, ds1_profile_id

rng = np.random.default_rng(0)
rho = 10 ** rng.uniform(-8, -2, 500); V = rng.uniform(1000, 12500, 500)
a = H.stagnation_qdot(rho, V); b = np.array([H.simulator_qdot(r, v) for r, v in zip(rho, V)])
e1 = float(np.max(np.abs(a - b) / np.maximum(b, 1e-12)))

h = rng.uniform(0, 160_000, 300)
e2 = max(abs(H.table_density([x])[0] / AtmosphereModel.get_atmosphere_state(x)[0] - 1) for x in h)

prof = ds1_profile(ds1_profile_id(DS1_ATMOSPHERES[0], 0))
f_me = H.density_factor({"dom_density_scale": 1.0, "dom_density_profile_id": ds1_profile_id(DS1_ATMOSPHERES[0], 0)}, h)
f_sim = np.array([math_3d.density_profile_factor(prof, x) for x in h])
e3 = float(np.max(np.abs(f_me - f_sim)))

for name, e, tol in (("heat rate formula", e1, 1e-12), ("table density", e2, 1e-12), ("DS1 profile factor", e3, 1e-12)):
    print(f"{name:20s} max error {e:.2e}  {'OK' if e <= tol else 'FAIL'}")
    assert e <= tol, name
"""

INDEX = """\
# ---- find the flights ----
items = H.index_flights(DRIVE, SELECT, limit_per_arm=10 if SMOKE else None)
print(len(items), "flights selected")
"""

RUN = """\
# ---- recompute (resumable: flights already in the CSV are skipped) ----
import time
t0 = time.time()
df = H.run(items, OUT_DIR / "flights_heating.csv", workers=WORKERS)
print(f"{len(df)} flights in {OUT_DIR / 'flights_heating.csv'}  ({time.time() - t0:.0f} s this run)")
"""

VALIDATE = """\
# ---- validation: the table-air recomputation must reproduce the logged heat rate ----
err = df.recompute_max_rel_err
print(f"max relative error vs the logged 1 Hz heat rate: median {err.median():.1e}, max {err.max():.1e}")
bad = df[err > 1e-4]
print(f"{len(bad)} flights above 1e-4" + ("" if bad.empty else " (listed below; investigate before using them)"))
if not bad.empty:
    display(bad[["study", "suite", "arm", "flight_id", "recompute_max_rel_err"]].head(20))
dl = (df.heat_load_table / df.heat_load_MJm2 - 1).abs()
print(f"heat load, recomputed (table air) vs the flight record: max relative difference {dl.max():.1e}")
"""

SUMMARY = """\
# ---- summary: table air vs true air, by suite, arm and atmosphere ----
d = df.copy()
d["load_ratio"] = d.heat_load_true / d.heat_load_table
d["peak_ratio"] = d.peak_qdot_true / d.peak_qdot_table
summ = (d.groupby(["suite", "arm", "atmosphere"])
          .agg(n=("flight_id", "size"),
               density_scale=("dom_density_scale", "mean"),
               peak_table=("peak_qdot_table", "mean"), peak_true=("peak_qdot_true", "mean"),
               load_table=("heat_load_table", "mean"), load_true=("heat_load_true", "mean"),
               load_ratio=("load_ratio", "mean"))
          .round(3).reset_index())
summ.to_csv(OUT_DIR / "summary_by_arm.csv", index=False)
pd.set_option("display.max_rows", 200)
display(summ)
print("peak heat rate in MW/m^2, heat load in MJ/m^2; load_ratio = true / table")
"""

PAIRED = """\
# ---- paired: no-JEPA / JEPA heating ratios (true air, and table air for contrast) ----
rows = []
for suite in sorted(df.suite.dropna().unique()):
    for jepa, other in PAIRS:
        for metric in ("heat_load_true", "peak_qdot_true", "heat_load_table", "peak_qdot_table"):
            r = H.paired(df, suite, jepa, other, metric, n_boot=300 if SMOKE else 2000)
            if r:
                rows.append(r)
pair = pd.DataFrame(rows)
if pair.empty:
    print("no paired flights (in SMOKE mode, the first 10 flights of two arms may not overlap)")
else:
    pair.to_csv(OUT_DIR / "paired_ratios.csv", index=False)
    show = pair.copy()
    for c in ("median_ratio", "median_lo", "median_hi", "gm_ratio", "gm_lo", "gm_hi"):
        show[c] = show[c].round(4)
    display(show)
    print("ratio > 1: the no-JEPA model heats more than the JEPA model; v3's C5 rule calls a model "
          "'no worse on heating' when the median paired ratio is <= 1.10")
"""

FIGS = """\
# ---- figures ----
import matplotlib.pyplot as plt
for suite in sorted(d.suite.dropna().unique()):
    s = d[d.suite == suite]
    arms = [a for a in LEARNED + CLASSICAL if a in set(s.arm)]
    fig, ax = plt.subplots(1, 2, figsize=(12, 4))
    ax[0].boxplot([s[s.arm == a].heat_load_true for a in arms], tick_labels=arms, showfliers=False)
    ax[0].set_title(f"{suite}: heat load under the true air"); ax[0].set_ylabel("MJ/m²")
    ax[0].tick_params(axis="x", rotation=45)
    atms = sorted(s.atmosphere.astype(str).unique())
    ax[1].boxplot([s[s.atmosphere.astype(str) == a].load_ratio for a in atms], tick_labels=atms, showfliers=False)
    ax[1].axhline(1, color="grey", lw=0.8)
    ax[1].set_title(f"{suite}: true / table heat load, by atmosphere"); ax[1].tick_params(axis="x", rotation=45)
    fig.tight_layout(); fig.savefig(OUT_DIR / f"heating_{suite}.png", dpi=150); plt.show()
"""

REPORT = """\
# ---- a short summary file to send back ----
lines = ["# True-air heating (jepa/plan_v6.md 4c, C1)", "",
         f"Flights: {len(df)} ({'SMOKE' if SMOKE else 'full'} run). Validation: max relative error of the "
         f"table-air recomputation vs the logged heat rate = {df.recompute_max_rel_err.max():.1e}.", "",
         "## True / table heat load, mean by suite and atmosphere", "",
         d.groupby(["suite", "atmosphere"]).load_ratio.mean().round(3).to_frame().to_markdown(), ""]
if not pair.empty:
    lines += ["## Paired no-JEPA / JEPA ratios", "",
              pair[["suite", "jepa", "other", "metric", "n_pairs", "median_ratio", "median_lo", "median_hi",
                    "gm_ratio", "gm_lo", "gm_hi", "seeds_agree"]].round(4).to_markdown(index=False), ""]
(OUT_DIR / "heating_true_air_summary.md").write_text("\\n".join(lines), encoding="utf-8")
print("wrote", OUT_DIR / "heating_true_air_summary.md")
"""

READ = """\
## How to read the results

- **Validation** must show a maximum error of about 1e-6, which is float32 rounding of the logged heat rate. A larger
  error means a flight was logged differently: investigate it before using it.
- **True / table** shows how far the logged heat numbers were from the air actually flown. Heating scales with about
  √density, so A256's thinner atmospheres (density scale < 1) read lower and its denser ones higher.
- **Paired ratios** are what goes in the paper. For example, a median heat-load ratio of 1.02 [0.99, 1.05] for
  R0 vs `r0_nojepa` reads: "without the JEPA objective, heat load is within 5% of R0's (true air, paired)".
- **Caveats to keep in the paper:**
  - stagnation-point heating only, from engineering correlations
  - the radiative velocity table is a calibration, not Tauber–Sutton's published table (`constants.py`). It is
    zero below 8 km/s, so it barely matters for these LEO-speed entries.
  - no controller in the study, learned or classical, constrains heating
"""


def main():
    nb = nbf.v4.new_notebook()
    nb.metadata["kernelspec"] = {"display_name": "Python 3", "language": "python", "name": "python3"}
    nb.cells = [nbf.v4.new_markdown_cell(INTRO), nbf.v4.new_code_cell(CONFIG), nbf.v4.new_code_cell(SELFCHECK),
                nbf.v4.new_code_cell(INDEX), nbf.v4.new_code_cell(RUN), nbf.v4.new_code_cell(VALIDATE),
                nbf.v4.new_code_cell(SUMMARY), nbf.v4.new_code_cell(PAIRED), nbf.v4.new_code_cell(FIGS),
                nbf.v4.new_code_cell(REPORT), nbf.v4.new_markdown_cell(READ)]
    nbf.write(nb, OUT)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
