# v6 "objective-or-recipe": final plan, approved by the user on 2026-11-28

Status: **approved by the user on 2026-11-28** (C2 off; none of the four proposed extra tests). It is built in the
session "v6 objective-or-recipe build". The Colab run starts only when the user launches it. **Changed on
2026-11-29 and 2026-11-30, after a code audit and before any v6 flight: section 8** (gates, the no-blind rule, and
the readings of parts A, B and D).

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

**Changed 2026-11-30 (section 8.3):** "≈" and "like" are read by the share of the gap that `r0_staged` closes, and
"the JEPA loss" means the stage-1 objective with its stage-1 training.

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

**Changed 2026-11-30 (section 8.4):** the floor uses the primary arms and waits until each is complete; "holds
across limits" also needs the edge above 0 at every limit.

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

**Changed 2026-11-29 and 2026-11-30 (sections 8.1 and 8.2):** gate 1 is G2's same-batch bit-for-bit test plus E0
against the stored flights, on 64 conditions; gate 4 is paired on those 64 L = 0 conditions and also counts blind
decisions.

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

**Changed 2026-11-30 (section 8.5):** the primary contrast Δ(6) − Δ(full) cannot separate "how far ahead the model
predicts" from "how much of the plan is learned", and under that dilution its null reads as row 3. The decision now
uses the dilution-corrected κ(L), with a floor of ±0.05 on the primary arms; the raw contrast is descriptive. The
mechanism uses the open-loop state error at lead L (section 8.2, item 4).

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

Rows 1, 2, 5, 7 and 8 changed on 2026-11-29 and 2026-11-30: section 8.2.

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
13. (added 2026-11-30, section 8.7) the hybrid stitch reproduces pure physics with physics as the learned model, and
    four broken stitches are caught
14. (added 2026-11-30, section 8.7) every decision row of parts A, B and D on planted effects, including the
    dilution null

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

Changed 2026-11-30: G2 at 64 conditions and phase 8's lead-L errors add about 0.1 L4-hour (about 0.25 units);
section 8.8.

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

## 8. Changes after the code audit (2026-11-29 and 2026-11-30, before any v6 flight)

On 2026-11-30 an independent, read-only audit of the built code (side session "Audit: does v6 code test what
plan_v6 claims?"; its notes are not in the repo, and this section summarizes them) found:
- one problem that blocks a conclusion (B1, part D)
- seven that weaken conclusions (W1–W7)
- ten minor ones (M1–M10)

The user approved the fixes the same day. Every change below was made before any v6 flight, so the decision rules
are still written before the data. **Where this section and sections 4–5b disagree, this section holds.** The
statistics and decision rules now live in one module, `jepa/analysis_v6.py`, which the local analysis notebook and
smoke test 14 both run.

### 8.1 Decisions from the build that the plan text did not yet show

1. **G2, the L = 0 anchor (built 2026-11-29 in `bdde38d`, approved by the user).** A bit-for-bit match against
   stored flights cannot be guaranteed:
   - `mppi_filtered` itself, re-flown in another batch, can differ in the last float32 bit and then drift (smoke,
     2026-11-28: case 0, `mismatch_high`, seed 1)
   - v5's batches (worker shards, resumed runs) were not recorded

   So G2 is two tests:
   - G2a: the hybrid at L = 0 and `mppi_filtered`, flown now in the same batches, are identical bit for bit
   - G2b: the re-flown `mppi_filtered` flights match the stored ones under v5's E0 rule

   Section 8.2, item 1, enlarges it.
2. **No-blind rule (the user's decision, 2026-11-29, `1b71a56`):** a level's limit was max(full-horizon share,
   L = 0 share) + 1 pp. **Superseded on 2026-11-30** by section 8.2, item 2.

### 8.2 The GPU notebook: what is flown and recorded

1. **G2 on 64 conditions (W4).** G2a and G2b each fly 64 conditions, up from 8: G1's 8 first, then further
   distinct pairs in a fixed shuffled order.
   - G2b passes when the flights are bit-identical. Otherwise it needs both of these:
     - the same outcome in at least 98% of flights
     - the paired log-miss difference's 95% CI covering 0, or a mean shift of at most 0.05 log miss. This is the
       materiality floor: at 64 flights a CI can exclude 0 for a shift far below anything that matters.
   - G1, G2b and G3 also report the share of identical flights and the share within 0.1 log miss. These are
     reported, not required: a last-bit difference can make single flights drift apart (as in the smoke case)
     without any systematic shift.
   - The 64 hybrid L = 0 flights are the no-blind rule's reference (item 2).
   - Cost: section 8.8.
2. **The no-blind rule, per decision and paired (W2).**
   - **What the hybrid logs:** for every MPPI decision, the share of its samples that never cross. The records
     carry `v6_decisions`, `v6_blind_decisions` and `v6_fully_blind_decisions`; the telemetry carries
     `v6_decision_nocross_share`.
   - **Blind decision:** at least half of its samples never cross.
   - **The rule:** take G2's 64 conditions, which are part of every level's 1,280 flights. On those flights, a
     level's no-cross share and its share of blind decisions may each be at most the L = 0 flights' + 1 percentage
     point.
   - **The arm's full-horizon share is now reported only.** In smoke, `gru_direct` was 94% blind at full horizon,
     so the max(full, L = 0) + 1 pp rule let any of its levels pass. For the arms that always cross at full horizon
     (0% in smoke), the new rule is the same as the old one.
   - **A failing level** is invalid for that arm. When a level is invalid for one arm only, the analysis reports it
     rather than dropping it silently.
3. **Phase 2 (M2, W1).**
   - "Final validation loss below the first evaluation's" now compares with the first logged evaluation at the
     first curriculum horizon, on the same fixed validation batch. Before, it compared with the untrained prober at
     step 0, which any training beats.
   - Two things are now recorded in `model.json` (recorded only, not stop rules):
     - whether the training data's normalization equals R0's checkpoint's (a mismatch with `r0_nojepa`'s stays a
       stop rule)
     - how each frozen world model's stage 1 was trained: `r0_nojepa`'s learning-rate multiplier, steps and run,
       and R0's recipe. These go into the ledger next to the part A result.
4. **Phase 8 (W6).** It runs for R0, `r0_staged`, `r0_nojepa` and `gru_direct` (section 4d's list; the 5b row named
   only two), on the test split.
   - **`lead_<arm>_seed<k>.csv` (new):** the open-loop **state error at lookahead L** = 6, 24 and 48 steps.
     - Starts: every 10 steps (50 s) of each episode with at least 48 steps left.
     - Commands: the episode's own.
     - This is the state a hybrid at level L hands to its physics tail.
     - Errors: horizontal position, altitude, speed, flight-path angle, and position with altitude (`state_km`).
   - **`footprint_<arm>_seed<k>.csv` (unchanged):** now labelled as what it is: the drogue-point error from **times
     to go**, not from lookaheads. The times to go are 30, 120 and 240 s before the crossing, plus stage 9's, and
     entry.
5. **Silent drops (M9).** Records whose peak g is missing are now counted. The count appears in phase 4's criteria
   and in the part B constraint table, instead of those records silently leaving the mean.

### 8.3 Part A (W1, W3, M4)

- **Gap closed** = (`r0_nojepa` − `r0_staged`) / (`r0_nojepa` − R0), with the study's bootstrap. It is the share of
  the `r0_nojepa` → R0 gap that `r0_staged` closes: 1 means like R0, 0 means like `r0_nojepa`. A256 uses log miss;
  AS1 uses the landing rate (success@5km).
- **The rule:**
  - **A gap is needed first.** If the CI of `r0_nojepa` − R0 covers 0, the reading is inconclusive.
  - **"≈ R0" / "lands like R0":** the gap closed's 95% CI is above 0.5, and `r0_staged` − `r0_nojepa` points in R0's
    direction in 4 of 5 seeds.
  - **"≈ `r0_nojepa`" / "lands like `r0_nojepa`":** the CI is below 0.5, and `r0_staged` − R0 points in
    `r0_nojepa`'s direction in 4 of 5 seeds.
  - **Otherwise:** in between (the CI covers 0.5), or the seeds disagree: inconclusive.
- **Why a split at one half, not bands around 1 and 0.** The audit's example bands were [0.67, 1.33] and
  [−0.33, 0.33]. They need a CI half-width under 0.33. v5's noise gives about:
  - 0.35 on A256 (edge +0.164 [+0.110, +0.215], `v5.J-r0_nojepa.clustered`, provisional)
  - 0.5 on AS1 (−21.9 pp [−32.0, −11.7], `v5.T16.AS1.r0_nojepa.success5`, provisional)

  So bands would be inconclusive by design. The split asks only which side of halfway `r0_staged` lands. AS1 may
  still be inconclusive; the power check reports the likely half-width.
- **Wording (W1).**
  - **"The JEPA loss"** in the readings means **the JEPA stage-1 objective with its stage-1 training**. The two
    stage-1 runs differ in more than the loss:
    - R0's stage 1: 24,000 steps, lr 6e-4, the JEPA loss
    - `r0_nojepa`'s stage 1: 36,000 steps, lr 6e-4 × its pilot's multiplier, the state loss trained jointly with its
      prober to T = 96
  - **"The schedule"** means **R0's stage-2 recipe**: freeze, then R0's prober training with its T ≤ 48 curriculum.
    It is more than freezing.
  - **Row 1's paper wording** ("the JEPA objective becomes allowed") is now worded as the stage-1 objective with its
    stage-1 training, with the share of the edge it carries.
  - **Recorded:** each seed's stage-1 training, in the analysis table `partA_stage1`.
- **AS1 and DS1 statistics (M4).** These suites fly case i with training seed i mod 5. The bootstrap is now v5's
  E3_robust scheme: training seeds, then cases within a seed, on case means. It makes the same draws as
  `analyze_v5.orb_paired`, checked equal on a test cube. A256 keeps the clustered bootstrap: seeds, then entry cases
  with all their atmospheres.

### 8.4 Part B (W3, M5, M1)

- **The floor (row 4)** is read on the primary arms: R0, `r0_nojepa`, `mppi_filtered` and FNPEG.
  - It fires when every one of them is at or below 50% success@5km at 3.5 g.
  - It waits ("pending") until each primary arm's 3.5 g flights are complete. Before, a missing secondary arm made
    the floor false, and the decision went ahead.
- **"Holds across g limits" (row 1)** needs the interaction's CI to cover 0, and also the edge Δ(g) above 0 (95% CI,
  4 of 5 seeds) at every limit: 3.5, 4.5 and 8 g. It is worded as absence of evidence, not as equivalence. Decision 7
  keeps the equivalence test out of v6.
- **Shrinks / grows (rows 2, 3):** the interaction Δ(3.5 g) − Δ(8 g) is below / above 0, with its CI excluding 0, in
  4 of 5 seeds. This is unchanged, now written out.
- **Order of checks:**
  1. phase 4 invalid (the limit does not act)
  2. pending
  3. floor
  4. shrinks
  5. grows
  6. holds
  7. otherwise inconclusive
- **FNPEG (M1)** at 3.5 and 8 g keeps its 4.5 g tuning; only `amax_g` changes. That is fair for a floor check, and
  the paper says so.

### 8.5 Part D (B1, W5, M3, M6, M10)

**The problem (B1).** A short horizon dilutes the edge, so the old contrast reads a null as "contradicts":
- At L = 6, both arms are about 95% `mppi_filtered`: 30 s learned, then physics to the drogue. At full horizon, the
  plan is all learned.
- Suppose the JEPA edge does not depend on how far ahead the model predicts. Then Δ(6) is near 0 while Δ(full) is
  near 0.164, so Δ(6) − Δ(full) < 0.
- Row 3 would have read that null as "contradicts the framing".
- Smoke test 14 shows it on a planted null: the raw contrast is −0.135 [−0.157, −0.115], while κ(6) is −0.000
  [−0.080, +0.091].

**The estimand.** F is `mppi_filtered` (the hybrid at L = 0). At each level L:
- Δ(L) = log miss of `r0_nojepa` − R0 (unchanged)
- ḡ(L) = F − the mean of R0 and `r0_nojepa`: the learned models' mean gain over physics alone
- ρ(L) = Δ(L) / Δ(full): the share of the full-horizon edge reached at L
- σ(L) = ḡ(L) / ḡ(full): the share of the learned models' gain reached at L
- **κ(L) = ρ(L) − σ(L)**, read as:

| κ(L) | Meaning |
|---|---|
| 0 | the edge accumulates with L like the learned models' gain: pure dilution |
| > 0 | more of the edge than of the gain is reached by L: front-loaded, a short-lookahead edge |
| < 0 | less of the edge than of the gain is reached by L: back-loaded |

**Identifiable** only when both denominators are away from 0:
- Δ(full)'s CI is above 0.
- ḡ(full)'s CI excludes 0, on either side. Learned models clearly worse than physics still give a defined share.

Both are stored 4.5 g flights, so the local notebook's power check answers this before any v6 flight. If κ is not
identifiable, part D reports Δ(L) and the gains descriptively, with no horizon claim.

The ledger's A256 means (`v5.T01.A256.<arm>.all.mean_log_miss`, 1,280 flights each, provisional) suggest it is
identifiable:

| Arm | Mean log miss | Gain over `mppi_filtered` |
|---|---|---|
| `mppi_filtered` | 0.670 | (reference) |
| R0 | 0.467 | about 0.20 |
| `r0_nojepa` | 0.631 | about 0.04 |

So ḡ(full) ≈ +0.12. The paired CI comes from the power check.

**Primary level (W5).** It is the shortest level that is valid for both primary arms (the no-blind rule) and not at
the floor: L = 6, else 24, else 48.
- **Floor at L:** both primary arms' gain over `mppi_filtered` has its 90% CI inside ±0.05 log miss.
- **Before:** the floor was ±0.15 on every arm. That margin was close to the whole edge of 0.164, and a missing
  secondary arm disabled the floor.
- **No level qualifies:** the reading is "the design cannot answer the horizon question here".

**Rows**, read at the primary level in this order:

| Result | Row |
|---|---|
| κ > 0, CI excludes 0, 4 of 5 seeds | row 1 (front-loaded) |
| κ < 0, CI excludes 0, 4 of 5 seeds | row 3 (back-loaded) |
| κ's CI covers 0, and Δ keeps its sign at every valid level and at full | row 2 (absence of evidence, not equivalence) |
| otherwise | inconclusive: report Δ(L) and κ(L) without a claim |

The rows' paper wording is unchanged. **Before the run, re-read rows 1 and 3** against the title's "long-horizon"
(audit B1 d). Row 1 says "long-horizon is earned" for an edge that shrinks as the horizon grows.

**Descriptive only:**
- the raw Δ(L) − Δ(full), which is negative under the null
- ρ, σ and the gains at each level
- the slope of κ against log L, over the valid levels only, with "full" left out (M3). Full's real lookahead is the
  time to go: about 100–115 steps at entry and shrinking, not 188.

**Mechanism:** the lead-L state error (section 8.2, item 4), as a median per arm and seed, against the hybrid's
closed-loop mean log miss at the same L. With four models, the Spearman correlation is descriptive.

**Methods notes:**
- **(M6) Two g-load definitions in the stitched cost.** The learned segment uses the mean specific aero force over
  substeps; the physics tail uses the maximum over substeps. So the g term shifts slightly with L. It is the same for
  both arms, so it mostly cancels in Δ(L).
- **(M10) The power check.** Its target, half the current effect, was set for the raw contrast, which no longer
  decides. The check now also reports a rough detectable κ and whether κ is identifiable.

### 8.6 Found and left as is

- **M7, hand-off precision:** the physics tail restarts from the float32 learned state, a centimetre-level effect.
  Test 13 measures it: within 3.1 cm and 3.4 mm/s. Negligible.
- **M8, anchor provenance:** Δ(full) uses stored flights (v4's runner for R0, v5's for `r0_nojepa`); the levels use v6
  flights. G1 and G3 (the E0 rule) are the bridge, now with the identical share reported.
- **M1:** the rest of the code checked out as faithful to the plan:
  - the parameter count
  - R0's recipe fields
  - the AS1/DS1 seeding
  - the common-random-number pairing
  - the g-sweep jobs
- **Not built (it needs new flights, so it is the user's call):**
  - a physics-first, learned-last arm: physics for the first T − L steps, learned for the last L. It would test "how
    far ahead" directly (B1 c).
  - a full 1,280-flight L = 0 reference for the no-blind rule, instead of G2's 64 paired flights: about 1 L4-hour
    (about 2.3 units)

### 8.7 Smoke tests added (W7)

- **13. The stitch.** The hybrid runs with physics standing in for the learned model, at L = 6, 24 and 48, against
  pure physics on 64 samples.
  - Passes when: rows up to L are identical, the hand-off is exact, the tail is within 1 m, 0.1 m/s and 1e-4 g, and
    each sample's first drogue crossing is the same.
  - Four broken stitches must each be caught:
    - the tail flown on u instead of u[:, L:]
    - the bank not replayed to step L
    - the hand-off a step early
    - a step lost at the join
  - A scripted batch checks the per-decision no-cross counts.
- **14. The decision rules.** Every decision row of parts A, B and D, on synthetic cubes with planted effects:
  - **Part A:** like R0, like `r0_nojepa` and halfway, on A256 and AS1; and no edge
  - **Part B:** holds, shrinks, grows, floor, pending, invalid, and no edge at one limit
  - **Part D:**
    - the dilution null
    - front- and back-loaded edges, also with the learned arms worse than physics
    - the floor, and a level invalid for one arm, each moving the primary level to 24
    - no gain over physics (not identifiable)
    - a missing flight (pending)
- **6. The whole notebook** now also checks the lead CSVs, G2's 64 per-condition L = 0 counts, and the per-decision
  counts in the hybrid records.

### 8.8 Cost

| Change | L4 time | Units at 2.33/h |
|---|---|---|
| G2 at 64 conditions: 112 more flights (the hybrid at L = 0 and `mppi_filtered`, about 1,200 per L4-hour) | about 6 minutes | about 0.25 |
| the lead-L errors in phase 8: open-loop predictions, no planner (an estimate) | a few minutes | small |
| the per-decision log | none measurable | none |

Section 6's totals stand: about 31–33 L4-hours (72–77 units) without C2.

## 9. Phase 1's first run stopped on G1, G2 and G3 (2026-12-01, before any study flight)

The first Colab run stopped on `gate_failed:G2_G1_G3`. G4 and G5 passed. Every re-flown flight kept its outcome.

- **G2a: 49/64 bit-identical.** The miss matched to 6 decimals in 62 of 64 flights; the other 2 differ by 0.0007 and
  0.002 in log miss. The cause was the test, not the hybrid. `_fly_inproc` chunks a batch by model kind: 2048 rows for
  the hybrid, 16384 for `mppi_filtered`. A different chunking moves `rollout_physics`' early stop, so the last bits
  differ. **Fix:** G2 flies both halves in `mppi_filtered`'s chunks (`max_rows_physics`).
- **G1/G3 `r0_nojepa`: 0/8 identical, CI [+0.016, +0.59].** One flight decided it (case 40, mismatch, seed 0: 2.47 to
  5.30 km). R0 showed the same pattern and passed by a hair. This is batch-shape drift that a long flight amplifies;
  8 flights are too few for the CI. **Fix (user's decision):**
  - G1 and G3 fly 32 flights per arm (`g13_n`, G4's 8 conditions first). G4 stays at 8.
  - G1 checks that each seed's R0 and `r0_nojepa` checkpoint is the file v5 (v4 for R0) flew. v5 recorded no hash,
    so the check is that the path equals the one in v5's job and the file was not written after the seed's first
    stored A256 flight. The SHA-256 is recorded in `G1.json`.
- `g13_n` is a gate-only setting: the frozen `study_config_v6.json` of a folder started before it ignores it.
- G4 and G5 keep their `.done` files; G1, G2 and G3 rerun. Continue with `ACK_STOP = "gate_failed:G2_G1_G3"`.
- Cost: 48 more gate flights per gate (G1, G3) for 2 arms, about 200 flights: a few L4-minutes.

