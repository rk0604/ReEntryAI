# v6 "objective-or-recipe": final plan, approved by the user on 2026-11-28

Status: **approved by the user on 2026-11-28** (C2 off; none of the four proposed extra tests). It is built in the
session "v6 objective-or-recipe build". The Colab run starts only when the user launches it.

**Goal.** Test the locked framing where it is weakest. Every part is exploratory (added after v5's preregistration),
relative, within one simulator, with its decision rule written before any flight.
- **Part A (sections 1–4), `r0_staged`:** does R0's edge come from the JEPA loss or from its two-stage
  frozen-encoder recipe? This decides whether the paper may say "the JEPA objective" or must keep "JEPA training".
- **Part B (section 4b), the g-limit sweep:** does the JEPA result change with how tight the g-load limit is?
- **Part C (section 4c), heating:** C0 is the wording, C1 (done) measures heating under the true air, and C2 is an
  optional heat-aware planner.
- **Part D (section 4d), the horizon test:** does the JEPA edge change with how far the world model must predict?
  This tests the "long-horizon" in the title.
- **Sections 5–7:** the notebooks, the run standard, the release and watchdog rules, the pass/fail criteria for
  every phase, cost, and decisions.

## 1. The question

R0 differs from `r0_nojepa` in two ways:
1. **The loss.** R0's encoder and predictor learn with the JEPA loss (latent prediction + SIGReg, λ = 0.08);
   `r0_nojepa` learns with the prober's state loss.
2. **The schedule.** R0 trains in two stages: the world model first, then it is frozen, and a fresh prober is
   trained on top. `r0_nojepa` trains everything together in one stage.

Every no-JEPA arm in v5 trains in one stage, so v5 cannot tell which difference causes R0's results:
- the A256 precision edge (`v5.T15.J-r0_nojepa`: without JEPA, misses are ×1.18 larger)
- the AS1 brittleness (R0 lands 42.19% against `r0_nojepa`'s 64.06%)

`r0_staged` fills the missing cell: **no JEPA loss, but R0's two-stage schedule**.

| | one stage | two stages (world model frozen, fresh prober) |
|---|---|---|
| JEPA loss | not run | R0 |
| state loss | `r0_nojepa` | **`r0_staged`** |

## 2. Design (recommended: option A, reuse `r0_nojepa`'s world models)

Without the JEPA loss, the world model can only learn through a state loss, and that needs a prober attached.
So `r0_nojepa`'s training already *is* the natural stage 1 of a no-JEPA two-stage recipe. Option A reuses it:

- **Stage 1 (reused, read only):** `ReEntryAI_jepa_v5/02_models/r0_nojepa/seed_k/ckpt.pt`, k = 0 to 4. The
  world model (`WorldModelV2`, one member) is taken as is.
- **Stage 2 (new):** freeze the world model (`requires_grad_(False)`, `eval()`). Train a **freshly initialized**
  `PIProberV2` with **R0's stage-2 recipe exactly**, `study_v4.r0_pi`:
  - 6,000 steps, batch 512, warmup 300, lr 1e-3, weight decay 1e-4
  - curriculum (16, 32, 48) at 0 / 30 / 60%
  - `prober_loss_v2` with w_acc = 1, the same seeding as `ablate_v4.train_prober_v4` (`seed + 1`), and
    validation generator seed 2
- **Parameters:** identical to R0 (2,454,531); a smoke check verifies this.
- **Saved as** a `models_v2` checkpoint, like `r0_nojepa`, so it flies with fly_v4's V2 adapter under v2's
  MPPI, unchanged.

What each comparison then isolates:
- **`r0_staged` against `r0_nojepa`: only the freeze-and-retrain-the-prober step.** Same world-model weights,
  same data. This tests the schedule.
- **`r0_staged` against R0: only how the frozen world model was trained** (JEPA loss against state loss). Both
  have a frozen world model and an identically trained fresh prober. This tests the loss.

Caveat to state in the paper: without JEPA, the stage-1 latents are shaped through a prober. That is the only way
to train this architecture without a latent loss, so "the loss" means the whole stage-1 objective.

**Option B (not recommended):** retrain stage 1 from scratch at R0's own stage-1 budget (24,000 steps), with
`r0_nojepa`'s loss and learning rate, then run stage 2 as above.
- It matches R0's budget exactly, but costs about 30 L4-hours (`r0_nojepa`'s 5 seeds took about 37.7 h with
  pilots).
- It adds a second difference against `r0_nojepa` (the stage-1 budget), which muddies that comparison.

## 3. Flights (mirror `E3_robust` and A256 exactly)

- **A256:** 64 cases × 4 atmospheres × 5 seeds = 1,280 flights, paired with R0's and `r0_nojepa`'s.
- **AS1 and DS1:** the same case split as `E3_robust` (case mod 5), 384 flights.
- **Planner and settings:** v2's MPPI and settings, g limit 4.5 g, flown through the needed notebook's runner.
- **Gates:** before the full flights, an E0-style check re-flies a few R0 flights in this session and compares
  them with the stored ones. This doubles as the R0 pairing check on the TODO list.

## 4. Analysis and decision rules (written now, before any flight)

The statistics are the study's: a paired, seed- and case-clustered bootstrap, 95% CI, and an effect must hold in
at least 4 of 5 seeds. The arm is **exploratory**, since it was added after the preregistration, and is labelled
so everywhere.

| Result | Reading | Paper wording |
|---|---|---|
| A256: `r0_staged` ≈ `r0_nojepa`, worse than R0 | the JEPA loss gives the precision | "the JEPA objective" becomes allowed for the precision claim |
| A256: `r0_staged` ≈ R0 | freezing and retraining the prober gives the precision, not JEPA | "the edge comes from two-stage training, not the objective" |
| AS1: `r0_staged` lands like R0 (low) | the schedule causes the brittleness | "the frozen-encoder recipe, not the JEPA loss, is brittle" |
| AS1: `r0_staged` lands like `r0_nojepa` (high) | the JEPA loss causes the brittleness | "JEPA-trained latents are brittle under aero mismatch" |
| in between, or seeds disagree | inconclusive | keep "JEPA training (the objective with its frozen encoder)" |

Ledger rows to add afterwards: `v5x.staged.*` (an exploratory namespace), paired against R0 and `r0_nojepa` on
A256, AS1 and DS1.

## 4b. Part B: the g-limit sweep

### What has been flown already

- Every v5 flight, and v4's R0, flew MPPI with `g_limit = 4.5` (`study_v5.g_primary`).
- v4 already flew **v2 (v3's 3-member JEPA ensemble)** on A256 at 3.5, 4.0, 4.5 and 8 g (`study_v4` E2 and E4;
  ledger `v4.T01.v2.<limit>.*`). On nominal air it gives success@5km 94.4 / 97.5 / 98.4% and mean peak g
  3.39 / 4.10 / 6.11 at 3.5 / 4.5 / 8 g. So the limit does change how the planner flies.
- **No no-JEPA arm, and not R0, has ever flown at any limit other than 4.5 g.** So v4's sweep cannot answer the
  JEPA question.

### Design

- **Limits:** 3.5 g (tighter) and 8 g (looser), on top of the existing 4.5 g flights.
- **Arms**, all with checkpoints that already exist (or `r0_staged` from part A), nothing retrained:
  - R0 and `r0_nojepa`: the key pair, the same architecture
  - `gru_direct`, `mlp_direct`, `gru_pi`, `r0_staged`
  - **classical baselines at each limit:** `mppi_filtered` (the same MPPI with the physics model and
    `g_limit` set to each value) and FNPEG with its load limit (`amax_g`) set to each value. They show whether
    any change is a floor effect that hits every controller, rather than a JEPA finding.
- **Suite:** A256, 64 cases × 4 atmospheres × 5 seeds = 1,280 flights per arm per limit, paired with the 4.5 g
  flights. The only change is `g_limit` in the MPPI job (and `amax_g` for FNPEG). The simulator, the models
  and every other planner setting stay unchanged.

### The out-of-distribution check (done 2026-11-28)

The worry: if the training flights rarely went above 4.5 g, flying at 8 g would put the models in states they
barely saw. Checked on the training set every model uses (`ReEntryAI_jepa_data/wide_6000/episodes_wide_6000.pkl`,
6,000 random-bank flights; g = |aero acceleration| from the logged `a_drag`, `a_lift` at 1 Hz):

| | value |
|---|---|
| peak g per flight, percentiles 5 / 25 / 50 / 75 / 95 | 3.8 / 6.3 / 8.5 / 11.1 / 15.2 g (max 19.3) |
| flights peaking above 4.5 g / 8 g | 90.9% / 55.8% |
| logged steps above 4.5 g / 8 g | 13.6% / 4.4% (about 331,000 / 108,000 steps) |

**Conclusion:** 8 g is well inside the training data, so distribution shift does not explain a change at 8 g.
Every limit in the sweep is covered. The paper should state this table in one sentence.

### Measurements

For every arm and limit: success@5km, mean log miss, median miss, **mean and 95th-percentile peak g, and the
fraction of flights over the limit + 0.1 g**. The constraint metrics show the limit really changed behaviour.

### Analysis and decision rules (written now, before any flight)

The test is the **interaction**: Δ(g) = mean log miss of the no-JEPA arm − that of R0, at each limit, paired by
case, atmosphere and seed, with the study's clustered bootstrap (95% CI) and the 4-of-5-seeds rule. Primary
contrast: Δ(3.5 g) − Δ(8 g) for `r0_nojepa`. The other arms are secondary.

| Result | Reading | Paper wording |
|---|---|---|
| the interaction's CI covers 0, and Δ keeps its sign at every limit | the JEPA result does not depend on the limit | "the result holds across g limits from 3.5 to 8 g" (a robustness line, not a claim about restrictiveness) |
| Δ shrinks as the limit tightens (CI excludes 0) | the tighter the constraint, the less the JEPA objective matters | "under tighter load limits, the JEPA objective's edge shrinks" (exploratory) |
| Δ grows as the limit tightens | the opposite of the framing | report it plainly; drop any "restrictive" language |
| every arm, classical included, collapses at 3.5 g | floor effect | report 3.5 g as infeasible for this suite; use 4.5 and 8 g only |

Ledger namespace: `v6.gsweep.*`.

## 4c. Heating: what was done in v1–v5, and what the paper may say

**How heating was handled (checked in the code, 2026-11-28):**
- **Computed and logged in every flight.** The simulator computes stagnation-point heating (Sutton–Graves
  convective + Tauber–Sutton radiative, nose radius 6.0 m) every step. Each flight records peak heat rate and
  heat load (`fly_v3.flight_summary`), and the T01 tables report them.
- **Checked once, as a guardrail.** v3's C5: v2 is no worse on heating than classical guidance (median paired
  ratio ≤ 1.10). Met.
- **Never in the planner.** MPPI's cost (`mppi.py`) has miss, no-cross, smoothness, g-overload and
  flight-path-angle terms, and no heat term. The world models do not even predict heating: their state has no
  heat variable.
- **Never binding.** Peak heat rate is about 0.43–0.53 MW/m² against the simulator's 15 MW/m² limit
  (`HEAT_RATE_LIMIT_DEFAULT`), and heat load about 64–76 MJ/m² against 2,500 MJ/m².
- **Not under the test atmosphere.** The heating model reads the table density, so A256's density scale and
  DS1's profile never reach it (`simulator_fidelity_audit.md` §4.5). The heat numbers compare trajectories,
  not true heating.
- The classical guidance's interval heat screen is diagnostic and cannot change its command
  (`interval_layer_audit.md`). Heat terms exist only in the RL environment's reward, which is out of scope.

- The published guidance baselines, as implemented here (`guidance_fnpeg.py`, `guidance_predguid.py`), have no
  heat constraint either: like the planner, they steer to the target under a load limit.

**What to do (part C).** Expect a reviewer with an entry background to ask about heating. Three measures,
cheapest first:

- **C0, the wording (free).** The task is "one bank-angle control under a g-load limit, trading load against
  landing accuracy". The paper notes that every controller, learned and classical, steers to the target under a
  load limit, and that heating in this simulator never comes near its limit.
- **C1, recompute heating under the true air (analysis only, CPU, no flight changes).** Every flight's 1 Hz
  telemetry has altitude and speed. Phase H recomputes stagnation heating offline with the simulator's own
  Sutton–Graves and Tauber–Sutton functions, using each flight's **true** density (A256's density scale, DS1's
  profile). It then reports peak heat rate and heat load per arm, paired JEPA vs no-JEPA, as in v3's C5. This
  removes the "heating ignores the test atmosphere" caveat, and runs locally from the synced Drive at no
  Colab cost.
  - **Built 2026-11-28, for the user to run:** `ReEntryAI_heating_true_air_local.ipynb` (builder
    `jepa/build_notebook_heat_true_air.py`, module `jepa/heat_true_air.py`).
  - Smoke-tested on 230 flights: the table-air recomputation matches the logged heat rate to 1.1e-6, and the
    heat load to 7.9e-7.
- **C2, optional: a heat-aware planner arm (flights, about 3 L4-hours).** The world models already predict
  altitude and speed, so a new cost in a new module (`jepa/mppi_heat_v6.py`; `mppi.py` unchanged) can add
  w_q · relu(q̇(h, V) − q̇_lim)², using the nominal density table. It flies R0, `r0_nojepa` and `mppi_filtered`
  on A256 at 4.5 g.
  - Limit: q̇_lim = the median peak heat rate of the 4.5 g `mppi_filtered` flights, fixed before any C2 flight,
    so it binds in about half the cases. It is a test value, not an Orion specification, and the paper says so.
  - Test: does R0's edge over `r0_nojepa` hold when the planner must also trade heating? Same rule as part B.
  - Risk: a reviewer may call the limit invented. That is why C2 is optional, and why C1 matters more.
  - **Sources checked (2026-11-28, `re_entry_ai_research/`):**
    - The Orion aerodynamic database (Part II) and the Orion entry flight-control paper give **no heat-rate
      limit**. The flight-control paper only says guidance must keep the capsule "within thermal and g-load
      boundaries".
    - Lu 2014, the FNPEG source, constrains **only the load factor** in its Orion-class (CEV) example
      (amax 2.3–2.7 g). It constrains heat rate only for the X-33 and CAV-H. For the X-33 it sets Q̇max to "the
      lowest peak heating rate the X-33 can ever achieve in this particular mission" (726,784 W/m²): a limit
      derived from the vehicle's own trajectories, the same method as C2's.
    - So C2's limit has a published precedent for the method, but no published Orion value. The paper should
      cite Lu 2014 for the method and call the value a test limit.
  - **NASA documents checked (2026-11-28, `SpaceJEPA/docs/`):**
    - *Orion Aerosciences and TPS for EDL* (summer seminar, Rev10). Still **no in-flight heat limit**. It shows
      how Orion handles heating instead:
      - Slide 11: the acceptable entry flight-path angles are "dictated by heating, loads, GN&C performance,
        and debris disposal constraints". Heating bounds the **entry corridor**, which is chosen before entry.
      - Slide 12: velocity, flight-path angle, L/D and mass dictate **peak heat flux**; downrange and time under
        parachutes dictate **heat load**. The design trajectories fly at FPA −5.79° to −5.90°, with L/D 0.27.
      - Slide 22: the TPS is **sized to design trajectories** (for example "EM Guided Design (EI6 3500 nmi)"
        and "EM-1 Guided Projected Uncrewed Limit (S11 4000 nmi)"), with body-point convective heat flux on
        an axis up to 300 W/cm². That limit is a design trajectory, not a constraint the guidance enforces.
      - Slide 8: EFT-1 entered at about 8.5 km/s, between LEO and lunar speed, and was flown to maximize heating.
    - *Artemis II Mission Performance of the Orion Active Thermal Control System* covers cabin coolant loops.
      Its only entry content is that entry heat loads "are not felt inside the cabin until after splashdown".
      Nothing for guidance or heat limits.
  - **What this means for the paper (C0):** Orion handles heating through the entry corridor and heat-shield
    sizing, not as an in-flight guidance constraint. That matches every controller here, learned and classical.
    Cite the seminar (slides 11, 12, 22) for this, and Lu 2014 for the Orion-class load-only constraint.
  - **Our heating scale for comparison:** our entries start at about 7.9 km/s, and the simulator's peak
    stagnation heating is about 0.5 MW/m² (50 W/cm²), below EFT-1's speed and well below the lunar design
    environments (hundreds of W/cm²). The paper should state the entry speed plainly.

**Recommendation:** C0 and C1 always; C2 only if L4 time allows after parts A and B. **Decided 2026-11-28: C2 is off.**

## 4d. Part D: how far the world model must predict (the "long-horizon" test). Draft of 2026-11-28

### The question

The title says "long-horizon", but every flight so far used one horizon. **Does the JEPA objective's edge change
with how far ahead the world model has to predict?**

### Why simply shortening the horizon is invalid

MPPI's cost (`mppi.py`, `_cost`) is the predicted miss **at the drogue crossing**, plus a 3,000 km penalty when a
rollout never crosses. A flight lasts about 500–580 s from entry interface (A256 telemetry: 499–582 rows at
1 Hz), about 100–115 planner steps of 5 s. So `horizon = 188` already plans to the end at every step. Any horizon
shorter than the time to go makes every sample "not crossed", and the planner goes blind. A naive sweep would
measure that failure, not the models.

### Design: a hybrid rollout with a fixed physics tail

Each plan predicts the first **L** steps with the learned world model, then continues **to drogue with the same
physics model `mppi_filtered` uses** (`fly_v5.FilteredPhysicsAdapter`, with that flight's filter estimates at
the time). It starts from the learned model's predicted state at step L. The cost is unchanged and is computed
on the stitched trajectory.

- **The only thing that varies between arms is the learned segment.** The tail is identical code for every arm.
- **Both ends are anchored to flights that already exist:**
  - L = 0 is exactly `mppi_filtered`
  - L = 188 is exactly the stored R0 and `r0_nojepa` flights
- Near the end of a flight, when the time to go is shorter than L, the whole rollout is learned, as now.
- **New code only:** a `HybridAdapter` in `jepa/horizon_v6.py` composes the two existing adapters behind the
  `rollout_fn` interface. `mppi.py`, the adapters, the models and the simulator are unchanged.

**Levels:** L = 6, 24 and 48 steps (30 s, 2 min and 4 min of learned prediction), plus the two anchors that are
already flown (L = 0 and full, which reaches about 9 min at entry). Both world-model recipes were trained on
rollouts up to 96 steps (`models_v5`: curriculum 24 → 48 → 96), so L ≤ 48 is inside every model's training
horizon, and full is slightly beyond it for both.

**Arms:**
- primary: R0 and `r0_nojepa` (the same architecture)
- secondary: `gru_direct`, and `r0_staged` if part A has built it

**Suite and settings:**
- A256, 64 cases × 4 atmospheres × 5 seeds, paired with the existing flights
- the same MPPI seeds, samples, iterations, knots and g limit (4.5 g)
- planning time logged per level

### Controls and validity gates (each must pass before the full flights)

1. **Anchor L = 0:** 8 hybrid flights equal `mppi_filtered`'s stored flights bit for bit.
2. **Anchor L = full:** 8 hybrid flights equal the stored R0 and `r0_nojepa` flights (bit for bit, or within the
   study's E0 tolerance).
3. **Hand-off:** at step L, the physics tail's initial state equals the learned model's predicted state.
4. **No blind planning:** the fraction of samples with the no-cross penalty is reported per level. It must stay
   at the full-horizon flights' level. If it doesn't, the design failed and the level is dropped.
5. **Power, before any flight:** from the existing A256 flights, compute the smallest change in the JEPA edge
   the 5-seed design can detect. If it's above about half the current effect (log miss 0.164), say so before
   spending L4 time, and consider fewer levels with more seeds.

### Mechanism, nearly free

v5's open-loop stage (`study_v5.open_loop_stage`, footprint error by lead time) has not run yet: its Drive
folder is empty. Run it for R0, `r0_nojepa`, `gru_direct` (and `r0_staged`) at the same lead times, 6/24/48/full.
It shows whether a model that predicts better at lead time L also plans better at L.

### Analysis and decision rules (written now, before any flight)

- **Edge:** Δ(L) = mean log miss of `r0_nojepa` − that of R0 at each L, paired by seed, case and atmosphere,
  with the study's clustered bootstrap (95% CI) and the 4-of-5-seeds rule. Positive means JEPA is better.
- **Primary contrast:** Δ(6) − Δ(full), short minus long.
- **Secondary:**
  - the slope of Δ against log L
  - how much each learned model adds over physics alone: log miss of `mppi_filtered` − log miss of the hybrid at L

| Result | Reading | Paper wording |
|---|---|---|
| Δ(6) > Δ(full), CI excludes 0 | JEPA's edge is a short-lookahead one that shrinks as the model predicts further | "long-horizon" is earned: "the JEPA objective's edge shrinks as the prediction horizon grows" |
| CI covers 0, and Δ keeps its sign at every L | the edge does not depend on horizon | keep "long-horizon" only as a description of the task, never as an explanation |
| Δ(full) > Δ(6), CI excludes 0 | JEPA helps more the further it predicts | contradicts the framing: report it and reframe |
| every hybrid ≈ `mppi_filtered` at L = 6 | 30 s of learned prediction carries no signal (floor) | use L ≥ 24 only |

Ledger namespace: `v6.horizon.*`. Exploratory, like the rest of v6.

### Cost

- 2 primary arms × 3 levels × 1,280 flights at about 1 L4-hour each: about 6 L4-hours (12 units)
- the secondary arms add about 3 L4-hours each
- the open-loop stage: about 0.5 L4-hour
- minimum: R0 and `r0_nojepa` at L = 6 and 48, about 4 L4-hours (8 units)

### A framing detail this exposed

The framing says "a 940-second (188-step)" plan and "a fifteen-minute Orion entry". 188 steps (940 s) is the
horizon cap, but the flights themselves last about 500–580 s (about 9 minutes) from entry interface to drogue.
Suggested wording: "a nine-minute entry, planned to the end at every step". Check this against the ledger's
flight times before changing the paper.

## 5. Notebooks, code and the run standard

Earlier drafts of sections 5–7 (phase table, costs, decisions) are replaced by this section and section 6.

### Files (all new; no existing file changes)

- **Colab notebook (GPU):** `StochasticEntrySim/ReEntryAI_JEPA_v6_objective_or_recipe.ipynb`, built by
  `jepa/build_notebook_v6.py`.
- **Local analysis notebook (laptop, free):** `StochasticEntrySim/ReEntryAI_JEPA_v6_analysis_local.ipynb`, built
  by `jepa/build_notebook_v6_analysis.py`. It reads Drive and computes every decision table in sections 4, 4b,
  4c and 4d. The Colab notebook does no analysis, so it can release the GPU as soon as the flights are done.
- **Modules:**
  - `jepa/study_v6.py`: config, layout and job builders; imports v5's runner and `runguard_v5` unchanged
  - `jepa/staging_v6.py`: stage-2 training on a frozen world model (part A)
  - `jepa/horizon_v6.py`: the hybrid learned-then-physics rollout (part D)
  - not built, since C2 is off: `jepa/mppi_heat_v6.py` (the C2 heat-penalty cost)
  - `jepa/smoke_v6.py`: the local smoke tests
  - `jepa/heat_true_air.py` gains `ReEntryAI_jepa_v6` as a source, so C1 covers v6 flights too
- **Branch:** `space-jepa6`, cut from `space-jepa5-needed`. Pushed only after every smoke test passes, never
  forced. It is separate, so the running needed notebook never pulls it.
- **Drive:** every v6 write goes to a new folder, `MyDrive/ReEntryAI_jepa_v6/`. `ReEntryAI_jepa_v3/`, `_v4/`,
  `_v5/` and `ReEntryAI_jepa_data/` are read only, and the code guards this: a write outside `ReEntryAI_jepa_v6/`
  raises.

### The run standard (the same as the needed notebook)

- **Frozen config:** `00_study/study_config_v6.json` is written on first use. A rerun with different settings
  stops at Setup, so results are never mixed.
- **Training checkpoints:**
  - `train_state.pt` (and `.prev`) every 5 minutes and at every curriculum switch, written atomically
  - `ckpt.pt` written last, only when a seed is finished
  - a disconnect resumes bit for bit
- **Flights:**
  - one JSON record and one `.npz` telemetry file per flight, written atomically once the flight is complete
  - each record carries its git commit
  - a rerun skips every flight that already has a record
- **Phases:**
  - each writes a `.done` marker and is skipped on rerun
  - `status.json`, `status_history.csv` and `RUN_SUMMARY.txt` are rewritten after every phase
- **GPU lock:** an L4 only, checked against the study's `00_study/gpu_platform.json`, so v6 shares v5's numeric
  path. Any other GPU stops at Setup.

### Releasing the GPU and the watchdog (CLAUDE.md, plus `runguard_v5` unchanged)

The runtime is released (Drive flushed and unmounted, then `runtime.unassign()`) when any of these happens:

| Trigger | What happens |
|---|---|
| **The GPU work is done** | the last GPU phase writes `RUN_SUMMARY.txt`, then `release_runtime("all GPU phases finished")`. No analysis runs on the GPU. |
| **Nothing left to do** | if every phase is already `.done` at Setup, it releases at once, so a stray Run all costs about a minute |
| **A cell fails** | the `post_run_cell` hook releases on any exception except `KeyboardInterrupt` (pressing stop). Rerunning Setup unregisters the old hook first. |
| **Stall watchdog** | no progress (a log line, a Drive write, a worker's progress report) for `STALL_MIN = 45` minutes. The reason goes to `00_study/logs/watchdog.log` and `RUN_SUMMARY.txt`. Drive steps time out, so a hung Drive cannot block the release. |
| **Stop rule** | a run that more compute will not fix writes `00_study/STOPPED.json` and releases. The next Run all stops at Setup until `ACK_STOP` is set to its trigger id. |
| **Failure limit** | 3 failure records in one session (`FAILURE_LIMIT`) stop the run |
| **Unit budget (optional, your call)** | `MAX_SESSION_UNITS = None` by default (no cap). If you set it, no model or flight group starts that would not fit, and it releases when the budget is used. `UNITS_PER_HOUR = 2.33` (your measured L4 rate). |

`AUTO_DISCONNECT = IN_COLAB` in Settings, and the notebook text says it disconnects itself and that
`AUTO_DISCONNECT = False` turns that off. Colab's own 24-hour limit is not a stop: the next session resumes.

## 5b. Phases and pass/fail criteria

The notebook runs the phases in this order, so a partial run still answers the most important questions first.
**Fail (stop)** means a stop rule: `STOPPED.json`, then release, with no more GPU time spent. **Fail (invalid)**
means the phase's results are marked invalid in `RUN_SUMMARY.txt` and left out of the analysis, and the notebook
goes on to the next phase.

| # | Phase | Pass | Fail |
|---|---|---|---|
| S | **Setup** | GPU is an NVIDIA L4 matching `gpu_platform.json`; the repo is at the pinned commit; the frozen config matches; no unacknowledged `STOPPED.json`; every input loads: R0, `r0_nojepa`, `gru_direct`, `mlp_direct`, `gru_pi` checkpoints (5 seeds each), and their stored 4.5 g flights (A256 1,280 per learned arm; AS1/DS1 384) | stop, before any GPU work |
| 1 | **Gates** | G1: 8 stored R0 and 8 stored `r0_nojepa` A256 flights re-fly to the same result under v5's E0 rule. G2: hybrid L = 0 equals `mppi_filtered`'s stored flights bit for bit (8 flights). G3: hybrid L = full equals the stored R0/`r0_nojepa` flights under the E0 rule (8 flights). G4: at the hand-off, the physics tail's initial state equals the learned model's predicted state exactly. G5: a 3.5 g and an 8 g job differ from the 4.5 g job only in `g_limit` (`amax_g` for FNPEG). | any gate: stop |
| 2 | **Train `r0_staged`** (part A, 5 seeds) | parameter count 2,454,531 (R0's); stage-2 config equals `study_v4.r0_pi` field by field; world-model weights hash-identical before and after (the freeze holds); every loss finite; final validation loss below the first evaluation's | non-finite loss, a changed world-model hash, or a config mismatch: stop. The recipe is fixed by design, so no retuning. |
| 3 | **Fly `r0_staged`** at 4.5 g | 1,280 A256 + 384 AS1/DS1 records, 0 flight errors | the first flights fail: stop (v5's MPPI rule); a later error: one failure record |
| 4 | **g-limit sweep, primary:** R0, `r0_nojepa`, `mppi_filtered`, FNPEG at 8 g and 3.5 g | all records present; **the limit acts:** `mppi_filtered`'s mean peak g is higher at 8 g and lower at 3.5 g than at 4.5 g | missing records: failure record; the limit doesn't act: invalid (design failure) |
| 5 | **Horizon sweep, primary:** R0, `r0_nojepa` at L = 6, 24, 48 | all records present; **no blind planning:** the share of samples taking the no-cross penalty at each L is at most the full-horizon flights' share + 1 percentage point | that L invalid |
| 6 | **g-limit sweep, secondary:** `gru_direct`, `mlp_direct`, `gru_pi`, `r0_staged` at 8 g and 3.5 g | all records present | missing records: failure record |
| 7 | **Horizon sweep, secondary:** `gru_direct`, `r0_staged` at L = 6, 24, 48 | as phase 5 | as phase 5 |
| 8 | **Open loop:** footprint error at the part-D lead times for R0 and `r0_staged` (the E3 models' come from the needed notebook's stage 9) | a finite CSV per model and seed | a non-finite error: invalid |
| 9 | **C2, heat-aware planner: off (decided 2026-11-28), not built.** As designed: R0, `r0_nojepa`, `mppi_filtered` on A256 at 4.5 g | the heat limit (the median peak heat rate of `mppi_filtered`'s 4.5 g A256 flights, under the true air, from C1) is written to the frozen config before any C2 flight; **the limit binds:** 20–80% of `mppi_filtered`'s C2 flights touch it | the limit never or always binds: invalid |
| end | **Release** | `RUN_SUMMARY.txt` lists every phase as done, invalid or failed; `release_runtime("all GPU phases finished")` | n/a |

**In the local analysis notebook (no GPU):**
- **The power check** (part D, section 4d): the smallest change in the JEPA edge that 5 seeds can detect, computed
  from the existing flights. It is reported, not a gate. If it's above half the current effect, you decide
  whether to go ahead.
- **The decision tables** in sections 4 (A), 4b (B), 4c (C) and 4d (D), written before any flight. They decide
  the paper's wording, not pass/fail.

### Smoke tests before the push (local, CPU, smoke mode)

1. the parameter count equals R0's
2. the stage-2 config equals `study_v4.r0_pi`
3. the frozen world model is hash-identical after stage 2
4. `r0_staged` loads and flies through the V2 adapter
5. resume is bit exact after a simulated disconnect, for both training and flights
6. one smoke flight per suite, limit and horizon level
7. hybrid L = 0 equals `mppi_filtered`, and hybrid L = full equals the learned model, bit for bit on the CPU
8. a g-limit job differs only in `g_limit` / `amax_g`
9. `git diff` against `space-jepa5-needed` shows no change to any existing file
10. the notebook has the release helper, the `post_run_cell` hook, the watchdog, the nothing-to-do release and
    the final release cell
11. a write outside `ReEntryAI_jepa_v6/` raises
12. the watchdog releases on a simulated stall (as in `ReEntryAI_watchdog_test.ipynb`)

## 6. Cost and timing (estimates; credits are the user's decision)

Rates: about 1 L4-hour per 1,280-flight A256 arm (v5's E3 flight rate), and **2.33 units per L4-hour** (the
user's Colab, measured 2026-11-28).

| Phase | L4 hours | Units at 2.33/h |
|---|---|---|
| S + 1: setup and gates | ~0.5 | ~1 |
| 2–3: part A (train 5 seeds, then fly) | ~4–6 | ~9–14 |
| 4 + 6: part B (6 learned arms + `mppi_filtered`, 2 limits) | ~14 | ~33 |
| 5 + 7: part D (4 arms × 3 levels) | ~12 | ~28 |
| 8: open loop | ~0.5 | ~1 |
| **v6 without C2** | **~31–33** | **~72–77** |
| 9: C2 (optional) | ~3 | ~7 |
| **v6 with C2** | **~34–36** | **~79–84** |

- No experiment is scaled down. Whether to buy units, and whether to switch on C2, is the user's decision.
- It is longer than one Colab session (24 h), so it spans at least two. Each resumes where the last stopped.
- It runs after E3 (including `gru_pi`) finishes, because it needs every E3 checkpoint.
- If the ×10 pilot wins and `r0_nojepa` is retrained, add about 5 L4-hours to rebuild `r0_staged`, and the
  `r0_nojepa` flights in parts B and D are re-flown on the new checkpoints.

## 7. Decisions

1. **Decided 2026-11-28:** part A reuses `r0_nojepa`'s world models (option A).
2. **Decided 2026-11-28:** if the ×10 pilot wins and `r0_nojepa` is retrained, `r0_staged` is rebuilt on it.
3. **Decided 2026-11-28:** part B is in, with classical baselines at each limit (8 g is in distribution).
4. **Decided 2026-11-28:** part D (the horizon test) is in, with the hybrid design of section 4d.
5. **Done 2026-11-28:** C1 (true-air heating, 10,240 flights). JEPA and no-JEPA models differ by under 0.5% in heat
   load and under 3% in peak heat rate.
6. **Decided 2026-11-28: C2 is off.** Phase 9 and `jepa/mppi_heat_v6.py` are not built, and the notebook has no `RUN_C2` switch. The unit budget stays
   the user's setting (`MAX_SESSION_UNITS = None`).
7. **Decided 2026-11-28: none of the four proposals are in v6** (navigation noise, the AS1 dose-response,
   no-JEPA models on ORB-1, the TOST equivalence test).

**Build status: approved by the user on 2026-11-28.** Built in the session "v6 objective-or-recipe build". The
Colab run starts only when the user launches it.
