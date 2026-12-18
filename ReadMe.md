# ReEntryAI

**Simulation, classical guidance and learned world models for crewed-capsule atmospheric entry.**

This repository holds a 3-DOF Orion-class entry simulator and everything built on it: classical
predictor-corrector guidance, a reinforcement-learning pipeline, a mission-control dashboard, and the
six SpaceJEPA studies (v1 to v6) behind the paper below.

> ### When Do State-Based World Models Need a JEPA Objective? Evidence from Long-Horizon Atmospheric Entry
>
> **Rishab Kokate**<sup>1</sup> and **Laurent Burlion**<sup>2</sup>
>
> <sup>1</sup> Department of Computer Science, Rutgers University, New Brunswick, NJ, USA<br>
> <sup>2</sup> Department of Mechanical and Aerospace Engineering, Rutgers University, New Brunswick, NJ, USA

<p align="center">
  <img src="docs/figures/main_results.png" width="92%" alt="Main results: (a) change in log miss distance of each non-JEPA world model against Trans-JEPA on A256; (b) landing rate on AS1, Orion's published aerodynamics">
</p>

---

## Contents

- [The paper in brief](#the-paper-in-brief)
- [The entry task](#the-entry-task)
- [The world model and the planner](#the-world-model-and-the-planner)
- [Results in figures](#results-in-figures)
- [Repository map](#repository-map)
- [Paper names and code names](#paper-names-and-code-names)
- [Project history: from ReEntryAI to SpaceJEPA v6](#project-history-from-reentryai-to-spacejepa-v6)
- [Reproducing the experiments](#reproducing-the-experiments)
- [The simulator](#the-simulator)
- [Earlier work: reinforcement learning against classical guidance](#earlier-work-reinforcement-learning-against-classical-guidance)
- [Mission-control dashboard](#mission-control-dashboard)
- [Known limitations](#known-limitations)
- [Requirements](#requirements)
- [Citation](#citation)

---

## The paper in brief

JEPA (joint-embedding predictive architecture) world models learn to predict the future in a latent
space instead of predicting raw observations. Recent work (SkyJEPA, for quadrotors) pairs such a model
with a sampling-based planner and reports better long-horizon control. This project asks whether the
**JEPA objective itself** is what helps, or whether the surrounding recipe (two-stage training,
training horizon, model size, physical grounding) does the work.

We scale SkyJEPA's recipe to Orion-class atmospheric entry. The capsule steers only by rolling its
lift vector, and success means deploying the drogue within 5 km of the target while keeping the load
within 4.5 g. Holding the network size (about 2.45M parameters), the training data (6,000 simulated
flights), the sample budget and the MPPI planner fixed, we compare the JEPA-trained transformer with
the same transformer trained without JEPA losses and with size-matched recurrent and feedforward world
models. Two published guidance laws and a physics planner with online filters serve as baselines.

What we found:

- **Against classical guidance.** Under Orion's published aerodynamics, which the training data never
  shows, planning with a single JEPA world model lands 28.9 to 37.5 percentage points more often than
  the tuned guidance laws FNPEG and PredGuid. A recurrent model trained without the JEPA objective lands
  more often still, though it misses by more under density shear.
- **Inside the transformer.** Removing the JEPA objective raises the geometric-mean miss distance by 18%
  at the same landing rate on the main suite. Under the vehicle mismatch, though, the JEPA-trained
  transformer lands less often than the same transformer trained without it.
- **Where the effect comes from.** A staging control (the no-JEPA network frozen, with a fresh prober
  trained by the JEPA model's second-stage recipe) points to stage-1 training, not freezing, as the
  source of both effects. The miss-distance gain appears within the first 30 seconds of each plan.
- **Other ingredients.** Shrinking the network or shortening the training horizon also raises miss
  distance; pooling the SIGReg regularizer over time instead of per step has no detectable effect.
- **Bottom line.** For fully observed, state-based, long-horizon planning, a JEPA objective can improve
  a world model's task error, but it is not clearly necessary: simpler non-JEPA models can do as well.

Every test suite is frozen with SHA-256 checksums, and each study's decision rules were written in its
plan before its flights, with every later change logged and dated in the plan itself.

---

## The entry task

<p align="center">
  <img src="docs/figures/entry_task.png" width="85%" alt="The entry task: one flight from entry interface to drogue deploy, steering by banking the lift vector, and the simulation loop">
</p>

One flight runs from the entry interface (120 km) to drogue deploy (7.6 km). Every 5 s the guidance
chooses a bank angle σ in [−90°, +90°], and the actuator slews at most 20°/s. Banking the lift vector
changes how much of it points up, which stretches or shortens the range. A flight **succeeds** when the
drogue deploys less than 5 km from the target; the planner keeps the peak load within **4.5 g**.

---

## The world model and the planner

<p align="center">
  <img src="docs/figures/architecture.png" width="100%" alt="Two-stage JEPA world model (R0) with closed-loop MPPI planning, and the controlled non-JEPA world-model arms">
</p>

**Trans-JEPA** (code name `R0`) is trained in two stages:

1. **Stage 1, JEPA latent dynamics.** A banded causal transformer encodes 120 s of state history into a
   64-dimensional latent; a causal transformer predictor rolls the latent forward under planned bank
   commands. The loss is latent MSE plus λ·SIGReg (λ = 0.08), with a horizon curriculum of
   24 → 48 → 96 steps of 5 s.
2. **Stage 2, physics-informed decoding.** The world model is frozen. A small physics-informed (PI)
   prober maps each predicted latent to drag and lift corrections and a bank offset, which drive the
   3-DOF equations of motion to give physical states.

**MPPI** plans with the learned model: 256 candidate bank plans on 6 knots, a 188-step (940 s) horizon,
replanning every 5 s, with a cost of predicted miss, smoothness and the 4.5 g load limit.

### The non-JEPA controls

Every control has about the same parameter count, the same flights, split, inputs, optimizer schedule
and sample budget, and is flown by the same MPPI planner.

<p align="center">
  <img src="docs/figures/non_jepa_controls.png" width="100%" alt="The four non-JEPA world models: Trans-NoJEPA, GRU-Direct, MLP-Direct and GRU-PI">
</p>

### The five-member ensemble (JEPA-Ens)

The v2 model is an ensemble of five independently initialized JEPA world models; MPPI scores each
candidate by the members' mean predicted miss plus a spread penalty. The main experiments fly
single-member models (JEPA-Single and Trans-JEPA).

<p align="center">
  <img src="docs/figures/jepa_ensemble.png" width="100%" alt="The five-member JEPA ensemble and ensemble planning">
</p>

---

## Results in figures

**Main result** (top of this page). Panel (a): on the 256-flight main suite (A256), removing the JEPA
objective from the transformer (Trans-NoJEPA) makes it miss by more, while the simpler GRU-Direct and
MLP-Direct models do as well or better. Panel (b): under Orion's published aerodynamics (AS1), every
learned model except MLP-Direct lands far more often than the classical guidance laws, and the
transformer trained without JEPA lands more often than the JEPA-trained one.

**Why AS1 is hard, and the standard orbital-return scenario.** Panel (a): Orion's published
aerodynamic database has up to 30% less lift mid-flight than the simulator the models were trained on.
Panel (b): on dispersed Orion-class orbital returns (ORB-1), the landing rate with and without
counting flights that exceed the load limit as failures.

<p align="center">
  <img src="docs/figures/as1_orb1.png" width="92%" alt="AS1 lift-to-drag shift and ORB-1 landing rate against the load limit">
</p>

The full tables, confidence intervals and statistical tests are in the paper.

---

## Repository map

```
ReEntryAI/
├── ReadMe.md                      you are here
├── CLAUDE.md                      working rules for the Colab notebooks (auto-disconnect)
├── docs/figures/                  the figures in this README (from the paper)
├── mission_control_ui/            React + Vite mission-control dashboard
└── StochasticEntrySim/            the simulator and everything built on it
    ├── run_sim.py                 fly one mission from a JSON config
    ├── run_baseline.py            classical baseline over a test set, in parallel
    ├── make_test_set.py           the frozen 1,000-case held-out set (RL work)
    ├── rl_env.py, bc_dataset.py   Gymnasium environment and behavior-cloning data
    ├── point_math_3d.py, math_3d.py, control.py, constants.py, AtmosphereModel.py,
    │   ReactionControl.py, cpas.py, interval_math.py, telemetry.py,
    │   mission_config.py, plotting.py        the simulator (see "The simulator")
    ├── configs/
    │   ├── *.json                 mission definitions
    │   ├── heldout_testset.csv    1,000 dispersed cases (RL work)
    │   ├── v3_testset.csv         the 64 entry cases behind A256 (+ spec, footprints)
    │   └── benchmark_v5/          frozen test suites A256, ORB-1, DEV48, AS1, DS1 + SHA256SUMS
    ├── ReEntryAI_JEPA*.ipynb      the study notebooks (generated; see below)
    ├── ReEntryAI_heating_true_air_local.ipynb   v6 heating audit (local)
    ├── ReEntryAI_run2.ipynb       the simulator notebook
    ├── colab/                     the RL training notebook and its builder
    ├── jepa_runs/                 v1 checkpoints and cached flights
    ├── helpers/                   notebook-surgery scripts (dev tooling)
    └── jepa/                      all SpaceJEPA code, plans and audits
        ├── PLAN.md                v1 and v2 design, first results
        ├── v3_plan.md, v4_plan.md, v5_plan.md, plan_jepa_needed_v5.md, plan_v6.md
        ├── data.py                the 6,000-flight training set
        ├── models.py, mppi.py, evaluate.py              v1
        ├── models_v2.py, train_v2.py, mppi_v2.py, evaluate_v2.py   v2 (the JEPA model used throughout)
        ├── testset_v3.py, study_v3.py, fly_v3.py, analyze_v3.py, results_pdf_v3.py   v3
        ├── study_v4.py, ablate_v4.py, fly_v4.py, physics_v4.py, analyze_v4.py, report_v4.py   v4
        ├── benchmark_v5.py        builds and verifies the frozen suites
        ├── guidance_fnpeg.py, guidance_predguid.py      the classical guidance baselines
        ├── study_v5.py, models_v5.py, fly_v5.py, runguard_v5.py, analyze_v5.py, report_v5.py   v5
        ├── study_v6.py, staging_v6.py, horizon_v6.py, analysis_v6.py, figures_v6.py,
        │   heat_true_air.py       v6
        ├── smoke_v2.py ... smoke_v6.py   CPU smoke tests of each study's code
        ├── build_*.py             notebook builders (edit these, never the .ipynb)
        ├── simulator_fidelity_audit.md, guidance_audit.md, interval_layer_audit.md,
        │   v5_code_audit.md       audits
        ├── audit_runs/            the scripts and results behind the audits
        └── figures/               v1 pipeline and architecture figures
```

---

## Paper names and code names

The paper uses descriptive names; the code, notebooks and stored results use short identifiers.

| Paper name | Code identifier | What it is |
|---|---|---|
| Trans-JEPA | `R0` | single-member JEPA transformer, two-stage training (v4 onward) |
| JEPA-Single | `v2single` | one member of the v2 ensemble |
| JEPA-Ens | `v2` | five-member JEPA ensemble |
| Trans-NoJEPA | `r0_nojepa` | same network as Trans-JEPA, trained end to end without JEPA losses |
| Trans-NoJEPA-Staged | `r0_staged` | Trans-NoJEPA's network frozen, with a fresh prober trained by Trans-JEPA's stage-2 recipe (v6) |
| GRU-Direct | `gru_direct` | recurrent model predicting the state change directly |
| GRU-PI | `gru_pi` | recurrent core with the physics-informed prober |
| MLP-Direct | `mlp_direct` | feedforward model over the flattened history |
| MPPI-Filtered | `mppi_filtered` | MPPI with the physics model and online density and L/D estimation |
| MPPI-Nominal / -Prior / -Truth | `mppi_nominal` / `mppi_prior` / `mppi_truth` | MPPI with nominal physics, an untrained prober, or each flight's true parameters |
| FNPEG | `fnpeg` | fully numerical predictor-corrector entry guidance |
| PredGuid | `predguid` | the Apollo-heritage predictive guidance |

| Suite | What it tests |
|---|---|
| A256 | 64 entry cases × 4 atmospheres (nominal, thin, dense, out of range): the main suite |
| AS1 | Orion's published aerodynamic database in place of the simulator's own |
| DS1 | density errors that change with altitude during the flight |
| ORB-1 | dispersed Orion-class orbital returns to three targets |
| DEV48 | 12 cases × 4 atmospheres, for tuning the baselines only, never a result |

Details and sources for every suite: [`configs/benchmark_v5/README.md`](StochasticEntrySim/configs/benchmark_v5/README.md).

---

## Project history: from ReEntryAI to SpaceJEPA v6

The project started as a simulator for testing whether reinforcement learning could match classical
entry guidance. When it could not (see [below](#earlier-work-reinforcement-learning-against-classical-guidance)),
the work turned to learned world models with a planner, following SkyJEPA, and grew into six studies.
Each study has a written plan, its own notebooks, and its own branch.

| Study | Question | Plan | Notebooks | Branch |
|---|---|---|---|---|
| ReEntryAI | Can RL match a classical predictor-corrector? | [colab/README.md](StochasticEntrySim/colab/README.md) | `colab/ReEntryAI_RL_Colab.ipynb` | `main` |
| v1 | A first JEPA world model with MPPI for entry | [PLAN.md](StochasticEntrySim/jepa/PLAN.md) §1–10 | `ReEntryAI_JEPA_data`, `ReEntryAI_JEPA` | `jepa-variant` |
| v2 | A larger transformer JEPA (2.45M parameters), a PI prober and a five-member ensemble | [PLAN.md](StochasticEntrySim/jepa/PLAN.md) §11 | `ReEntryAI_JEPA_v2` | `jepa-v2` |
| v3 | v1 vs v2 vs classical on a frozen test set, 5 seeds; built A256 | [v3_plan.md](StochasticEntrySim/jepa/v3_plan.md) | `ReEntryAI_JEPA_v3_0_testset` … `_3_analyze`, `_resultspdf` | `jepa-v3` |
| v4 | Why is v2 better? Single-ingredient ablations of `R0` | [v4_plan.md](StochasticEntrySim/jepa/v4_plan.md) | `ReEntryAI_JEPA_v4` | `space-jepa4` |
| v5 | Strong baselines and a standard benchmark; is JEPA needed? | [v5_plan.md](StochasticEntrySim/jepa/v5_plan.md), [plan_jepa_needed_v5.md](StochasticEntrySim/jepa/plan_jepa_needed_v5.md) | `ReEntryAI_JEPA_v5`, `ReEntryAI_JEPA_v5_needed` | `space-jepa5`, `space-jepa5-needed` |
| v6 | The objective or the recipe? Staging control, load-limit sweep, true-air heating, hybrid horizons | [plan_v6.md](StochasticEntrySim/jepa/plan_v6.md) | `ReEntryAI_JEPA_v6_objective_or_recipe`, `_v6_analysis_local`, `_v6_paper_figures`, `ReEntryAI_heating_true_air_local` | `space-jepa6` |

`main` now contains everything through v6. The study branches stay as they were, because each
notebook clones the branch it was built on. The v5 notebooks `ReEntryAI_JEPA_v5_gpu_cost`,
`_rl_cost` and `_kaggle_rl` measured compute costs and ran RL baselines; v5's later RL-baseline
notebook was developed on `space-jepa5` and is not part of the paper.

---

## Reproducing the experiments

### 1. Set up

```bash
git clone https://github.com/rk0604/ReEntryAI.git
cd ReEntryAI/StochasticEntrySim
pip install numpy pandas scipy matplotlib pymsis torch nbformat reportlab
```

Run every command below from `StochasticEntrySim/`.

### 2. Check the test suites

The suites in `configs/benchmark_v5/` are frozen, and every load verifies them against `SHA256SUMS`.
To check them yourself:

```bash
python jepa/benchmark_v5.py --verify      # prints "verified 12 files"
```

### 3. Run the studies on Google Colab

All training and flights run in Colab notebooks on an **L4 GPU**. Each notebook:

- is generated by a builder in `jepa/` (for example `python jepa/build_notebook_v6.py`). Edit the
  builder, never the `.ipynb`;
- clones its study branch, mounts Google Drive and keeps all checkpoints and flights in its own Drive
  folder (`MyDrive/ReEntryAI_jepa_data/`, `MyDrive/ReEntryAI_jepa_v3/` … `MyDrive/ReEntryAI_jepa_v6/`);
- resumes where it stopped after a disconnect, skipping finished work;
- **releases the Colab runtime by itself** when it finishes or fails. Set `AUTO_DISCONNECT = False` in
  its setup cell to turn this off.

Later studies read earlier studies' Drive folders (read only), so run them in this order:

| Step | Notebook | What it does |
|---|---|---|
| 1 | `ReEntryAI_JEPA_data.ipynb` | collects the 6,000-flight wide-envelope training set |
| 2 | `ReEntryAI_JEPA_v3_0_testset` → `_1_train` → `_2_fly` → `_3_analyze` | freezes the 64 cases, trains v1 and v2 for 5 seeds, flies them and the classical baseline |
| 3 | `ReEntryAI_JEPA_v4.ipynb` | trains `R0` and its single-ingredient ablations, flies A256 |
| 4 | `ReEntryAI_JEPA_v5.ipynb` | checks the frozen suites, tunes FNPEG and PredGuid on DEV48 only, flies the baselines on every suite |
| 5 | `ReEntryAI_JEPA_v5_needed.ipynb` | MPPI-Filtered, `R0` on AS1 and DS1, and the four non-JEPA controls (trained and flown) |
| 6 | `ReEntryAI_JEPA_v6_objective_or_recipe.ipynb` | `r0_staged`, the load-limit sweep, the hybrid-horizon flights |
| 7 | `ReEntryAI_JEPA_v6_analysis_local.ipynb` | v6 statistics and decision tables, on a laptop (reads Drive through Google Drive for desktop) |
| 8 | `ReEntryAI_heating_true_air_local.ipynb`, `ReEntryAI_JEPA_v6_paper_figures.ipynb` | heating under the true air; the paper figures |

The v1 and v2 notebooks (`ReEntryAI_JEPA.ipynb`, `ReEntryAI_JEPA_v2.ipynb`) are the original
prototypes; v3 retrains both models from scratch.

Model checkpoints and flight records live in Google Drive, not in this repository (except the v1
checkpoints in `jepa_runs/`).

### 4. Smoke tests

Each study's code has a CPU smoke test that runs every stage with tiny models and checks the plumbing
(the numbers it prints are meaningless): `jepa/smoke_v2.py` to `jepa/smoke_v6.py`. Each file's
docstring lists its checks and the fixtures it builds; later ones reuse the earlier ones' fixtures.

### 5. Where the decisions are written down

- The plans in `jepa/` state each study's questions and decision rules before its flights. Later
  changes are logged with dates: `v5_plan.md` §15, `plan_v6.md` §8, and the notes in each plan.
- [`jepa/simulator_fidelity_audit.md`](StochasticEntrySim/jepa/simulator_fidelity_audit.md) compares the
  simulator with Orion and the literature; [`jepa/guidance_audit.md`](StochasticEntrySim/jepa/guidance_audit.md)
  checks the FNPEG and PredGuid implementations against their papers;
  [`jepa/audit_runs/`](StochasticEntrySim/jepa/audit_runs/README.md) holds the scripts behind both.

---

## The simulator

The state is `[r, φ, λ, V, γ, χ]` (radius, latitude, longitude, speed, flight-path angle, heading). The
classical guidance decides once a second (the JEPA studies' planners every 5 s), and the physics
integrates at `dt = 0.25 s` with explicit forward Euler.

| Capability | Where |
|---|---|
| 3-DOF entry dynamics | `math_3d.py`, `point_math_3d.py` |
| NRLMSISE atmosphere (and a fast lookup table) | `AtmosphereModel.py` |
| Reduced-order Orion aerodynamics (CD and L/D scheduled on a Mach and velocity parameter) | `math_3d.py` |
| Convective and radiative heating, wall temperature | `constants.py` (`HeatShield`) |
| Classical predictor-corrector guidance with bank reversals | `control.py` |
| 12-jet RCS, bank actuator, roll control | `ReactionControl.py`, `control.py` |
| CPAS parachutes (reefing, squidding, pendulum, failures) | `cpas.py` |
| Interval-arithmetic uncertainty supervisor | `interval_math.py`, `math_3d.py` |
| Mission configs and entry-state dispersion | `mission_config.py`, `configs/*.json` |

| Module | Responsibility |
|---|---|
| `point_math_3d.py` | The closed-loop step: guidance, bank actuator, roll torque, RCS firing, realized bank, then the translational state. Used by `run_sim.py` and `rl_env.py`. |
| `math_3d.py` | Equations of motion; the Orion-like aerodynamics (after Bibb et al.); the interval heating envelope and supervisor; the predictor-corrector rollout. |
| `control.py` | `SimpleBankGuidance` (golden-section bank-magnitude solver, long rollout, Apollo/Lu-style bank reversals), `PolicyGuidance` (an RL policy supplies the bank), observations, the bank actuator, the roll controller. |
| `ReactionControl.py` | 12-jet body-frame RCS, bang-bang firing, propellant accounting. |
| `constants.py` | `HeatShield` (Sutton-Graves convective, Tauber-Sutton radiative, radiative-equilibrium wall temperature) and the physical constants. |
| `AtmosphereModel.py` | NRLMSISE via `pymsis`, a tabulated log-density lookup, the interval atmosphere. |
| `cpas.py` | Drogue, pilot and main parachute sequencing, reefing, squidding, pendulum, forward-bay-cover jettison, chute failures. |
| `interval_math.py` | The `Interval` class and conservative interval arithmetic. |
| `telemetry.py` | Derived quantities (load factor, specific energy), the RCS propellant model, the RL reward. |
| `mission_config.py` | Loads a JSON mission, applies aerodynamics, builds the entry state, samples dispersions, resolves targets. |

In the JEPA studies the simulator runs in one fixed configuration (perfect navigation, no wind, flights
end at drogue deploy); the paper's appendix lists every equation and setting.

### Run one mission

```bash
python run_sim.py                                                  # the default mission
SIM_CONFIG=configs/scenario_artemis_skip.json python run_sim.py   # an Artemis-style skip entry
python rl_env.py configs/default.json                              # the RL environment in baseline mode
```

`run_sim.py` writes a per-step trajectory CSV, `run_summary.json`, `landing_summary.json` and a folder
of figures to `<output_dir>_py/` (the `_py` suffix keeps it apart from the notebook's output). Filter
the figures with `PLOT_CATEGORIES`.

| Config | Mission |
|---|---|
| `default.json` | Nominal orbital entry from about 120 km |
| `scenario_a_lunar.json` | Faster lunar-return entry |
| `scenario_artemis_skip.json` | Artemis-style lunar skip entry (dip, skip out, land); the dashboard's data |
| `example_dispersed_entry.json` | Entry with entry-state dispersion |
| `example_failure_2of3.json` | Forces a 2-of-3 main-chute failure |

---

## Earlier work: reinforcement learning against classical guidance

Before SpaceJEPA, the goal was a learned controller that matches the classical predictor-corrector,
with an interval-arithmetic shield guaranteeing the heat-rate and load limits. On the frozen
1,000-case test set (`configs/heldout_testset.csv`), the classical controller lands a median 2.05 km
from the target with 99.9% success. No RL attempt came close:

| Approach | Success | Median miss |
|---|---|---|
| Classical predictor-corrector | 99.9% | 2.05 km |
| PPO from scratch (weak reward) | 1.3% | about 198 km |
| PPO from scratch (strong reward, more exploration) | about 1% | 91 to 198 km |
| Behavior clone of the classical controller | 14.8% | 91 km |
| Clone, then PPO fine-tuning | 0% | 438 km |

From-scratch PPO never found the narrow bank schedule with its reversals, behavior cloning suffered
compounding errors, and fine-tuning the clone with an untrained critic destroyed it. These results
motivated the move to world models with a planner. The pipeline is in `rl_env.py`, `bc_dataset.py`,
`run_baseline.py` and [`colab/`](StochasticEntrySim/colab/README.md).

---

## Mission-control dashboard

```bash
cd mission_control_ui
npm install
npm run dev
```

A React + Vite dashboard that replays a flown trajectory: 3-D path, ground track, telemetry, parachute
sequencing and RCS activity. The dev server serves `StochasticEntrySim/revision_v1/` live when that
folder exists (written by `ReEntryAI_run2.ipynb`); otherwise it shows the bundled Artemis-style skip
flight in `public/data/`.

---

## Known limitations

- **Simplified physics.** Explicit Euler at 0.25 s, a non-rotating spherical Earth, a reduced-order
  Orion-like aerodynamic model instead of the official database, and one tabulated atmosphere.
- **Optimistic sensing.** Perfect state knowledge and no wind before drogue deploy, for every
  controller alike.
- **Heating is calibrated, not validated** against a reference trajectory.
- **One simulator.** All results are relative comparisons within this simulator; AS1 and the fidelity
  audit test how far they carry to Orion's published aerodynamics.

---

## Requirements

- **Simulator:** Python 3.10+, `numpy`, `pandas`, `matplotlib`, `pymsis`.
- **SpaceJEPA studies:** add `torch`, `scipy`, `nbformat`, `reportlab`; Google Colab with an L4 GPU for
  training and flights, and Google Drive for storage.
- **RL work:** `gymnasium`, `stable-baselines3`, `wandb` (installed by the Colab notebook).
- **Dashboard:** Node 18+ and `npm`.

---

## Citation

```bibtex
@misc{kokate2026jepa,
  title  = {When Do State-Based World Models Need a {JEPA} Objective? Evidence from Long-Horizon Atmospheric Entry},
  author = {Kokate, Rishab and Burlion, Laurent},
  year   = {2026}
}
```
