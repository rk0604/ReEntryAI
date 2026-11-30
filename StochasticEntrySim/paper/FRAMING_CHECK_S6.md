# Ledger snapshot 6 against paper/FRAMING.md

This checks snapshot 6 (`1804b72`, 2026-11-30 09:34:11 Eastern Standard Time, 2026-11-30T14:34:11Z) against
`paper/FRAMING.md`. That file is in the `strange-borg-dd1b94` worktree, is untracked, and was last changed
2026-11-30 03:30 local time. It was read and not edited. Line numbers below are that file's. Every number here is a
registry row. Look one up with `python -m paper.query <id>`. Every row cited is **final** unless marked otherwise.

Read the sign of each difference:

- J-each (`v5.J-<arm>`, `v5.T06.J-<arm>.*`) is **arm − R0**.
- T16 (`v5.T16.<suite>.<arm>.*`) is **R0 − arm**.
- For log miss, a negative T16 value means R0's misses are smaller. For success, a positive T16 value means R0 lands
  more often.

## Summary

| # | FRAMING.md phrase (line) | holds as worded? | changed since snapshot 5 |
|---|---|---|---|
| 1 | "without it, misses are 18% larger" (11-12, 33, 58) | **yes** | value unchanged; provisional → final |
| 2 | "but the landing rate doesn't change" (34) | **yes** | value unchanged; provisional → final |
| 3 | "a plain recurrent world model of the same size is not detectably worse" / "an equal-sized GRU ... shows no significant difference" (12, 35, 59) | **yes** on A256 (see 4) | value unchanged; provisional → final |
| 4 | (new evidence on 3 and the thesis: mlp_direct and gru_pi on A256) | n/a | new: mlp_direct beats R0, R0 beats gru_pi |
| 5 | "under Orion's published aerodynamics the frozen-encoder JEPA model degrades the most of the learned models we flew" / "the two JEPA models land least often of the four learned models tested" (13, 36-37, 45-47, 60) | **no** | new: mlp_direct and gru_pi flew AS1 |
| 6 | tuning limitation: the grid {×0.3, ×1, ×3}, a 3,600-step pilot, "the largest value won for every one" (21-24, 58) | **yes**, with one omission | new: gru_pi's choice; ×10 decision recorded |
| 7 | "JEPA training is not the secret ingredient" (9; the bold thesis at 30-31 reads the same way), against the pre-registered answer | an interpretation (see 7) | T15 now decided: decoder_not_needed not met |
| 8 | "All v5 numbers are provisional, from ledger snapshot 5 (7c78a5d)" (54) | **no longer true** | v5 is final in snapshot 6 |
| 9 | "exact ground truth for thousands of paired flights" (14-15, 40-41) | **yes** | provisional → final |
| 10 | "published guidance laws as a strong non-learned baseline" (15, 41) | **yes** | values unchanged; provisional → final |
| 11 | "a fifteen-minute Orion entry" / "940-second (188-step)" (10, 31, 40) | **yes** | provisional → final |
| 12 | Artemis I (16, 42, 62), "JEPA training" wording (61), heating (65-67) | not affected | not v5 registry rows |

## 1. "without it, misses are 18% larger"

- `v5.J-r0_nojepa` = +0.164 [+0.116, +0.210]: met, holds in 5 of 5 seeds (r0_nojepa − R0, paired log miss on A256,
  1,280 pairs). `v5.T15.J-r0_nojepa` gives it as a miss ratio of ×1.18.
- The two alternative intervals agree. `v5.J-r0_nojepa.t` (seed-level t) is [+0.138, +0.189]; `.clustered` (cases
  clustered across atmospheres) is [+0.110, +0.215].
- `v5.J-equiv` = +0.164, with a 90% CI of [+0.124, +0.202]: not met, so the two are not equivalent within ±0.15.
- Same size: `v5.T06.J-r0_nojepa.params.a` = `v5.T06.J-r0_nojepa.params.R0` = 2,454,531.
- **Holds.** The tuning limitation (6) still bounds it, as FRAMING.md says.

## 2. "but the landing rate doesn't change"

- `v5.T06.J-r0_nojepa.success5.all` = +0.16 pp [−0.23, +0.78] (r0_nojepa − R0, success@5km on A256).
- The A256 rates are `v5.T01.A256.R0.all.success_5km` = 96.72% and `v5.T01.A256.r0_nojepa.all.success_5km` = 96.88%.
- **Holds** in the sense that no difference is detectable.

## 3. "a plain recurrent world model of the same size is not detectably worse"

- `v5.J-gru_direct` = −0.101 [−0.300, +0.102]: not met, holds in 3 of 5 seeds. `.t` is [−0.399, +0.198].
- Success: `v5.T06.J-gru_direct.success5.all` = −0.16 pp [−0.62, +0.00].
- Same size: `v5.train.gru_direct.seed0.params` = 2,454,690 and `v5.train.gru_direct.seed0.r0_params` = 2,454,531,
  a difference of +159 (+0.0065%). The other seeds are the same. FRAMING's "within 0.01%" holds for gru_direct. It
  does not hold for every E3 arm:
  - mlp_direct: +250 (+0.0102%)
  - gru_pi: +1,236 (+0.0504%)
  - The study's design bound is ±10% (`plan_jepa_needed_v5.md` at f41340e8c4: "parameter count within ±10% of R0's
    2,454,531"). v5_plan.md's smoke check rounds gru_direct to +0.01%.
- **Holds as worded on A256.** Two caveats, both unchanged since snapshot 5:
  - It is not an equivalence test (FRAMING says so).
  - Under DS1 (density shear) the GRU's misses are larger. `v5.T16.DS1.gru_direct.log_miss` = −0.370
    [−0.615, −0.167], so R0's misses are smaller. This is exploratory (T16 verdict `estimate`).

## 4. New since snapshot 5: the other two E3 arms on A256

Neither row existed with a value in snapshot 5 (both were `not run`). Both bear on claim 3 and on the thesis.

- `v5.J-mlp_direct` = −0.467 [−0.558, −0.375] (miss ratio ×0.63), not met, 5 of 5 seeds. `.t` is [−0.529, −0.405].
  - A same-size MLP misses **less** than R0 on A256: R0 is significantly worse. mlp_direct's flown models train at
    the fallback ×1 (see 6).
  - Success: `v5.T06.J-mlp_direct.success5.all` = −0.16 pp [−0.94, +0.47].
- `v5.J-gru_pi` = +0.155 [+0.104, +0.205] (×1.17), met, 5 of 5 seeds. `.t` is [+0.118, +0.192].
  - R0 beats the physics-informed GRU on A256.
  - Success: `v5.T06.J-gru_pi.success5.all` = +0.16 pp [+0.00, +0.62].
- `v5.J-mech` = +0.37 [−0.09, +0.37] (Spearman ρ across 6 models; verdict `estimate`).

Claim 3 is still true as worded. Next to it, though, a plain feedforward model of the same size is detectably better
on A256, and a physics-informed recurrent model is detectably worse. If the paper reports all four E3 arms, the
sentence names only one of them.

## 5. "the frozen-encoder JEPA model degrades the most" / "the two JEPA models land least often of the four"

| arm | AS1 success@5km (`v5.T01.AS1.<arm>.all.success_5km`) | change from A256 nominal, pp (`v5.T14b.<arm>.change_pp`) | R0 − arm on AS1, pp (`v5.T16.AS1.<arm>.success5`) |
|---|---:|---:|---|
| mlp_direct | 11.72 | −86.09 | +30.47 [+18.46, +42.31] |
| R0 | 42.19 | −55.31 | |
| v2single | 43.75 | −53.75 | |
| gru_pi | 48.44 | −49.38 | −6.25 [−15.62, +1.56] |
| gru_direct | 60.16 | −37.34 | −17.97 [−28.12, −7.93] |
| r0_nojepa | 64.06 | −34.06 | −21.88 [−32.03, −11.72] |

**No longer holds as worded.**

- mlp_direct flew AS1 after snapshot 5. It degrades the most (−86.09 pp) and lands least often (11.72%).
- R0 is second, at −55.31 pp.
- The "two JEPA models land least often" statement was true of the four learned models in snapshot 5. With six
  flown, it no longer is.
- FRAMING's evidence table (line 60) listed "mlp_direct and gru_pi on AS1" as what could still change this, and
  they did. The four rates it quotes there are unchanged.

What does hold, all exploratory (T16 `estimate`, 128 of 128 paired flights each):

- R0 lands less often than r0_nojepa and gru_direct (both paired intervals exclude 0).
- R0 is not detectably different from gru_pi.
- R0 lands more often than mlp_direct.
- Log miss: `v5.T16.AS1.r0_nojepa.log_miss` = +0.303 [+0.015, +0.587] (R0's misses larger).
  `v5.T16.AS1.mlp_direct.log_miss` = −1.085 [−1.406, −0.763] (R0's misses smaller).
- T14b's caption notes that AS1 includes targets the weaker vehicle cannot reach.

## 6. The tuning limitation

`v5.train.<arm>.lr_chosen` is ×3 for all four arms. Each arm's `lr_choice.json` records 3 pilots of 3,600 steps,
chosen on the validation open-loop state loss at T=96. In every case ×3 had the lowest loss, at the top of the grid:

| arm | ×0.3 | ×1 | ×3 |
|---|---:|---:|---:|
| r0_nojepa | 0.3980 | 0.2052 | 0.1478 |
| gru_direct | 4.3955 | 1.3540 | 0.6051 |
| gru_pi | 0.6607 | 0.2503 | 0.1078 |
| mlp_direct | 1.6847 | 0.8611 | 0.7534 |

`v5.train.lr_pilot_x10` = not run (the user's decision, 2026-11-30, reported as a limitation).

**Holds as worded, with one omission.**

- mlp_direct's ×3 diverged in full training on all 5 seeds (`v5.train.mlp_direct.seed<k>.failed` = diverged;
  `.failed_step` 3,070 to 3,714).
- Its flown models train at the fallback ×1 (`v5.train.mlp_direct.seed<k>.lr_x1.lr_mult` = 1.00).
  `v5.T10b.mlp_direct.seed<k>.state` = finished, with the note "runs: x3 stopped (nonfinite_train) at step …; x1
  finished (flies)".
- So for mlp_direct the pilot's winner is not the rate it flies at. A higher rate already failed for it.
- Its A256 advantage (4) is one of the "results that favour the no-JEPA models".

## 7. The thesis against the pre-registered answer

`v5.T15.answer` = "A learned model is needed there; then Q-C decides whether the JEPA objective is; The JEPA objective
is needed". This is the study's rule applied to T15. The report prints the same "Answer so far". The outcome rows:

- `v5.T15.learned_needed`: met
- `v5.T15.jepa_needed`: met (J-r0_nojepa met)
- `v5.T15.jepa_not_needed`: not met (J-equiv not met)
- `v5.T15.inconclusive`: not met
- `v5.T15.not_needed`: not met
- `v5.T15.decoder_not_needed`: **not met**. It read "pending" in snapshot 5. The evidence is "J-mlp_direct: not met,
  J-gru_direct: not met, J-gru_pi: met".

FRAMING's line 9 ("JEPA training is not the secret ingredient") is an interpretation that goes past the pre-registered
answer, which reads "The JEPA objective is needed". The bold thesis at lines 30-31 makes the same reading. The numbers
support both readings:

- J-r0_nojepa is met.
- J-gru_direct is not met.
- J-mlp_direct favours the MLP.
- J-gru_pi favours R0.

The paper needs to state the pre-registered outcome as T15 states it and argue its reading separately.

## 8. "All v5 numbers are provisional, from ledger snapshot 5 (7c78a5d)"

Out of date. In snapshot 6, every v5 row FRAMING.md cites is **final**.

What is still not final in v5:

- The five ORB-1 requirement criteria `v5.Q1-*` are provisional. Their table reports 1,000 of 3,000 paired flights.
- The ledger's own computations on v5 flights (`x.*`, 72 rows) and its training-log parses (`active_h`, `last_val`,
  36 rows) are provisional, as before.
- The RL criteria `v5.R-*` are pending, marked "not in this notebook". The RL study has them as `rl5.*`.

## 9-11. Unchanged claims, now final

- **9.** Every J-each comparison is 1,280 paired flights (`n` of `v5.J-*`).
- **10.** The guidance-law baseline rows:
  - `v5.G1` = −0.16 pp [−1.33, +0.94]: v2single − FNPEG on A256, not met.
  - `v5.G4` = −0.31 pp [−1.33, +0.62]: v2single at FNPEG's own load − FNPEG, not met.
  - `v5.Q3a` = −30.60 pp [−33.70, −27.60]: v2single − FNPEG on ORB-1 block 1 (1,000 cases), so FNPEG is better.
  - `v5.A1` = +37.50 pp [+21.87, +53.08]: v2single − FNPEG on AS1, met.
- **11.** `v5.gate.S0` passes. Its note records horizon_s 940.0 (188 steps of 5 s).

## 12. Not affected by snapshot 6

None of these are v5 registry rows:

- Artemis I (`simulator_fidelity_onepager.pdf`, one flight replayed open loop).
- The "JEPA training" wording (it waits on v6's staging-control arm).
- The heating statement (`jepa/plan_v6.md` §4c).
