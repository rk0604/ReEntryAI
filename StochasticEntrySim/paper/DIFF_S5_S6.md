# Ledger snapshot 6 (v5 final) against snapshot 5

Snapshot 6: 2026-11-30 09:34:11 Eastern Standard Time (2026-11-30T14:34:11Z), commit `1804b72`. Snapshot 5: 2026-11-26 09:11:40 Eastern Standard Time (2026-11-26T14:11:40Z), commit `7c78a5d`. Every row below, and every status change and new row in full, is in `paper/ledger/changes_vs_previous.csv` (old and new value, status and verdict). Look any ID up with `python -m paper.query <id>`.

## Counts

| | snapshot 5 | snapshot 6 |
|---|---:|---:|
| numbers | 26,726 | 30,536 |
| final | 0 | 17,798 |
| official | 12,709 | 12,618 |
| provisional | 13,962 | 113 |
| pending | 55 | 7 |

51 values changed, 14,001 statuses changed, 3,810 rows added, 0 removed.

## Every value that changed (51)

None of them had a number in snapshot 5. 48 were pending (empty, `not run`, `pending`, or a training state such as `train` or `partial`). The other 3 were provisional: mlp_direct seeds 2-4, whose current run in snapshot 5 was the ×3 run that stopped; their current run is now the ×1 retrain, which finished. No number that existed in snapshot 5 moved. Old → new, with the status change.

| ID | snapshot 5 | snapshot 6 | status | label |
|---|---|---|---|---|
| `v5.J-gru_pi` | not run | +0.155 [+0.104, +0.205] | pending → final | Does R0 beat gru_pi? (paired log miss gru_pi − R0) |
| `v5.J-mech` | not run | +0.37 [-0.09, +0.37] | pending → final | Does open-loop error at 300 s predict closed-loop log miss? (Spearman ρ across 6 models) |
| `v5.J-mlp_direct` | not run | -0.467 [-0.558, -0.375] | pending → final | Does R0 beat mlp_direct? (paired log miss mlp_direct − R0) |
| `v5.T06.J-gru_direct.ol_err.ttg100.a` | (empty) | 0.78 | pending → final | gru_direct: open-loop error at 100 s to go |
| `v5.T06.J-gru_direct.ol_err.ttg200.a` | (empty) | 1.30 | pending → final | gru_direct: open-loop error at 200 s to go |
| `v5.T06.J-gru_direct.ol_err.ttg300.a` | (empty) | 2.28 | pending → final | gru_direct: open-loop error at 300 s to go |
| `v5.T06.J-gru_direct.ol_err.ttg400.a` | (empty) | 4.00 | pending → final | gru_direct: open-loop error at 400 s to go |
| `v5.T06.J-gru_direct.ol_err.ttg50.a` | (empty) | 0.54 | pending → final | gru_direct: open-loop error at 50 s to go |
| `v5.T06.J-r0_nojepa.ol_err.ttg100.a` | (empty) | 0.68 | pending → final | r0_nojepa: open-loop error at 100 s to go |
| `v5.T06.J-r0_nojepa.ol_err.ttg200.a` | (empty) | 2.18 | pending → final | r0_nojepa: open-loop error at 200 s to go |
| `v5.T06.J-r0_nojepa.ol_err.ttg300.a` | (empty) | 2.30 | pending → final | r0_nojepa: open-loop error at 300 s to go |
| `v5.T06.J-r0_nojepa.ol_err.ttg400.a` | (empty) | 1.97 | pending → final | r0_nojepa: open-loop error at 400 s to go |
| `v5.T06.J-r0_nojepa.ol_err.ttg50.a` | (empty) | 0.14 | pending → final | r0_nojepa: open-loop error at 50 s to go |
| `v5.T10b.gru_pi.seed0.state` | train | finished | pending → final | gru_pi seed 0: training state |
| `v5.T10b.gru_pi.seed1.state` | train | finished | pending → final | gru_pi seed 1: training state |
| `v5.T10b.gru_pi.seed2.state` | train | finished | pending → final | gru_pi seed 2: training state |
| `v5.T10b.gru_pi.seed3.state` | train | finished | pending → final | gru_pi seed 3: training state |
| `v5.T10b.gru_pi.seed4.state` | train | finished | pending → final | gru_pi seed 4: training state |
| `v5.T10b.mlp_direct.seed1.lr_x1.state` | partial | finished | pending → final | mlp_direct seed 1, run at lr x1: training state |
| `v5.T10b.mlp_direct.seed1.state` | partial | finished | pending → final | mlp_direct seed 1: training state (current run) |
| `v5.T10b.mlp_direct.seed2.state` | stopped (nonfinite_train) | finished | provisional → final | mlp_direct seed 2: training state (current run) |
| `v5.T10b.mlp_direct.seed3.state` | stopped (nonfinite_train) | finished | provisional → final | mlp_direct seed 3: training state (current run) |
| `v5.T10b.mlp_direct.seed4.state` | stopped (nonfinite_train) | finished | provisional → final | mlp_direct seed 4: training state (current run) |
| `v5.T15.J-gru_pi` | pending | met | pending → final | mean paired log miss +0.155 [+0.104, +0.205] (miss ratio ×1.17), holds in 5/5 seeds; … |
| `v5.T15.J-mech` | pending | estimate | pending → final | ρ = +0.37 [-0.09, +0.37] |
| `v5.T15.J-mlp_direct` | pending | not met | pending → final | mean paired log miss -0.467 [-0.558, -0.375] (miss ratio ×0.63), holds in 5/5 seeds; … |
| `v5.T15.decoder_not_needed` | pending | not met | pending → final | Even the physics-informed decoder is not needed |
| `v5.T16.AS1.gru_pi.log_miss` | (empty) | +0.108 [-0.155, +0.351] | pending → final | R0 − gru_pi on AS1, log_miss |
| `v5.T16.AS1.gru_pi.log_miss.R0` | (empty) | 1.682 | pending → final | R0 on AS1 (log_miss), paired conditions |
| `v5.T16.AS1.gru_pi.log_miss.arm` | (empty) | 1.574 | pending → final | gru_pi on AS1 (log_miss), paired conditions |
| `v5.T16.AS1.gru_pi.success5` | (empty) | -6.25 [-15.62, +1.56] | pending → final | R0 − gru_pi on AS1, success5 |
| `v5.T16.AS1.gru_pi.success5.R0` | (empty) | 42.19 | pending → final | R0 on AS1 (success5), paired conditions |
| `v5.T16.AS1.gru_pi.success5.arm` | (empty) | 48.44 | pending → final | gru_pi on AS1 (success5), paired conditions |
| `v5.T16.AS1.mlp_direct.log_miss` | (empty) | -1.085 [-1.406, -0.763] | pending → final | R0 − mlp_direct on AS1, log_miss |
| `v5.T16.AS1.mlp_direct.log_miss.R0` | (empty) | 1.682 | pending → final | R0 on AS1 (log_miss), paired conditions |
| `v5.T16.AS1.mlp_direct.log_miss.arm` | (empty) | 2.768 | pending → final | mlp_direct on AS1 (log_miss), paired conditions |
| `v5.T16.AS1.mlp_direct.success5` | (empty) | +30.47 [+18.46, +42.31] | pending → final | R0 − mlp_direct on AS1, success5 |
| `v5.T16.AS1.mlp_direct.success5.R0` | (empty) | 42.19 | pending → final | R0 on AS1 (success5), paired conditions |
| `v5.T16.AS1.mlp_direct.success5.arm` | (empty) | 11.72 | pending → final | mlp_direct on AS1 (success5), paired conditions |
| `v5.T16.DS1.gru_pi.log_miss` | (empty) | -0.169 [-0.390, +0.028] | pending → final | R0 − gru_pi on DS1, log_miss |
| `v5.T16.DS1.gru_pi.log_miss.R0` | (empty) | -0.014 | pending → final | R0 on DS1 (log_miss), paired conditions |
| `v5.T16.DS1.gru_pi.log_miss.arm` | (empty) | 0.155 | pending → final | gru_pi on DS1 (log_miss), paired conditions |
| `v5.T16.DS1.gru_pi.success5` | (empty) | +1.56 [-1.17, +3.91] | pending → final | R0 − gru_pi on DS1, success5 |
| `v5.T16.DS1.gru_pi.success5.R0` | (empty) | 96.48 | pending → final | R0 on DS1 (success5), paired conditions |
| `v5.T16.DS1.gru_pi.success5.arm` | (empty) | 94.92 | pending → final | gru_pi on DS1 (success5), paired conditions |
| `v5.T16.DS1.mlp_direct.log_miss` | (empty) | -0.371 [-0.535, -0.225] | pending → final | R0 − mlp_direct on DS1, log_miss |
| `v5.T16.DS1.mlp_direct.log_miss.R0` | (empty) | -0.014 | pending → final | R0 on DS1 (log_miss), paired conditions |
| `v5.T16.DS1.mlp_direct.log_miss.arm` | (empty) | 0.357 | pending → final | mlp_direct on DS1 (log_miss), paired conditions |
| `v5.T16.DS1.mlp_direct.success5` | (empty) | +2.34 [-0.40, +5.08] | pending → final | R0 − mlp_direct on DS1, success5 |
| `v5.T16.DS1.mlp_direct.success5.R0` | (empty) | 96.48 | pending → final | R0 on DS1 (success5), paired conditions |
| `v5.T16.DS1.mlp_direct.success5.arm` | (empty) | 94.14 | pending → final | mlp_direct on DS1 (success5), paired conditions |

## Verdicts that changed (41)

Every one of them was `not run`, `pending` or a training state in snapshot 5: 3 criteria (`v5.J-gru_pi`, `v5.J-mlp_direct`, `v5.J-mech`), 4 T15 rows, 10 training states and 24 T16 rows. No verdict went from met to not met, or the other way.

| ID | snapshot 5 | snapshot 6 |
|---|---|---|
| `v5.J-gru_pi` | not run | met |
| `v5.J-mech` | not run | estimate |
| `v5.J-mlp_direct` | not run | not met |
| `v5.T10b.gru_pi.seed0.state` | train | finished |
| `v5.T10b.gru_pi.seed1.state` | train | finished |
| `v5.T10b.gru_pi.seed2.state` | train | finished |
| `v5.T10b.gru_pi.seed3.state` | train | finished |
| `v5.T10b.gru_pi.seed4.state` | train | finished |
| `v5.T10b.mlp_direct.seed1.lr_x1.state` | partial | finished |
| `v5.T10b.mlp_direct.seed1.state` | partial | finished |
| `v5.T10b.mlp_direct.seed2.state` | stopped (nonfinite_train) | finished |
| `v5.T10b.mlp_direct.seed3.state` | stopped (nonfinite_train) | finished |
| `v5.T10b.mlp_direct.seed4.state` | stopped (nonfinite_train) | finished |
| `v5.T15.J-gru_pi` | pending | met |
| `v5.T15.J-mech` | pending | estimate |
| `v5.T15.J-mlp_direct` | pending | not met |
| `v5.T15.decoder_not_needed` | pending | not met |
| `v5.T16.AS1.gru_pi.log_miss` | not run | estimate |
| `v5.T16.AS1.gru_pi.log_miss.R0` | not run | estimate |
| `v5.T16.AS1.gru_pi.log_miss.arm` | not run | estimate |
| `v5.T16.AS1.gru_pi.success5` | not run | estimate |
| `v5.T16.AS1.gru_pi.success5.R0` | not run | estimate |
| `v5.T16.AS1.gru_pi.success5.arm` | not run | estimate |
| `v5.T16.AS1.mlp_direct.log_miss` | not run | estimate |
| `v5.T16.AS1.mlp_direct.log_miss.R0` | not run | estimate |
| `v5.T16.AS1.mlp_direct.log_miss.arm` | not run | estimate |
| `v5.T16.AS1.mlp_direct.success5` | not run | estimate |
| `v5.T16.AS1.mlp_direct.success5.R0` | not run | estimate |
| `v5.T16.AS1.mlp_direct.success5.arm` | not run | estimate |
| `v5.T16.DS1.gru_pi.log_miss` | not run | estimate |
| `v5.T16.DS1.gru_pi.log_miss.R0` | not run | estimate |
| `v5.T16.DS1.gru_pi.log_miss.arm` | not run | estimate |
| `v5.T16.DS1.gru_pi.success5` | not run | estimate |
| `v5.T16.DS1.gru_pi.success5.R0` | not run | estimate |
| `v5.T16.DS1.gru_pi.success5.arm` | not run | estimate |
| `v5.T16.DS1.mlp_direct.log_miss` | not run | estimate |
| `v5.T16.DS1.mlp_direct.log_miss.R0` | not run | estimate |
| `v5.T16.DS1.mlp_direct.log_miss.arm` | not run | estimate |
| `v5.T16.DS1.mlp_direct.success5` | not run | estimate |
| `v5.T16.DS1.mlp_direct.success5.R0` | not run | estimate |
| `v5.T16.DS1.mlp_direct.success5.arm` | not run | estimate |

## Every status change (14,001)

By transition and family (each row's ID is in the CSV):

| transition | family | rows |
|---|---|---:|
| official → final | `v5.train.gru_direct*` | 37 |
| official → final | `v5.train.r0_nojepa*` | 37 |
| official → final | `v5.train.mlp_direct*` | 17 |
| pending → final | `v5.T16.AS1*` | 12 |
| pending → final | `v5.T16.DS1*` | 12 |
| pending → final | `v5.T06.J-gru_direct*` | 5 |
| pending → final | `v5.T06.J-r0_nojepa*` | 5 |
| pending → final | `v5.T10b.gru_pi*` | 5 |
| pending → final | `v5.T15*` | 4 |
| pending → final | `v5.T10b.mlp_direct*` | 2 |
| pending → final | `v5.J-gru_pi*` | 1 |
| pending → final | `v5.J-mech*` | 1 |
| pending → final | `v5.J-mlp_direct*` | 1 |
| provisional → final | `v5.T01.A256*` | 4,275 |
| provisional → final | `v5.T02.A256*` | 4,275 |
| provisional → final | `v5.T10*` | 1,098 |
| provisional → final | `v5.T01.DS1*` | 840 |
| provisional → final | `v5.T01.AS1*` | 504 |
| provisional → final | `v5.T02.AS1*` | 504 |
| provisional → final | `v5.T01.ORB1*` | 420 |
| provisional → final | `v5.T02.ORB1*` | 420 |
| provisional → final | `v5.T08*` | 420 |
| provisional → final | `v5.T04*` | 252 |
| provisional → final | `v5.T01.HELD256*` | 210 |
| provisional → final | `v5.T11*` | 148 |
| provisional → final | `v5.T08b*` | 36 |
| provisional → final | `v5.T14*` | 36 |
| provisional → final | `v5.T13*` | 32 |
| provisional → final | `v5.T06.J-gru_direct*` | 31 |
| provisional → final | `v5.T06.J-r0_nojepa*` | 31 |
| provisional → final | `v5.T15*` | 22 |
| provisional → final | `v5.T10b.mlp_direct*` | 14 |
| provisional → final | `v5.T16.AS1*` | 12 |
| provisional → final | `v5.T16.DS1*` | 12 |
| provisional → final | `v5.T13b.R0*` | 7 |
| provisional → final | `v5.T13b.classical*` | 7 |
| provisional → final | `v5.T13b.fnpeg*` | 7 |
| provisional → final | `v5.T13b.gru_direct*` | 7 |
| provisional → final | `v5.T13b.mppi_filtered*` | 7 |
| provisional → final | `v5.T13b.predguid*` | 7 |
| provisional → final | `v5.T13b.r0_nojepa*` | 7 |
| provisional → final | `v5.T13b.v2single*` | 7 |
| provisional → final | `v5.T14b.R0*` | 7 |
| provisional → final | `v5.T14b.classical*` | 7 |
| provisional → final | `v5.T14b.fnpeg*` | 7 |
| provisional → final | `v5.T14b.gru_direct*` | 7 |
| provisional → final | `v5.T14b.mppi_filtered*` | 7 |
| provisional → final | `v5.T14b.predguid*` | 7 |
| provisional → final | `v5.T14b.r0_nojepa*` | 7 |
| provisional → final | `v5.T14b.v2single*` | 7 |
| provisional → final | `v5.gate*` | 6 |
| provisional → final | `v5.T06b.A1_inputs_v1*` | 5 |
| provisional → final | `v5.T06b.A1b_no_measured_aero*` | 5 |
| provisional → final | `v5.T06b.A2_memory_35s*` | 5 |
| provisional → final | `v5.T06b.A3_blind_prober*` | 5 |
| provisional → final | `v5.T06b.A4_train_T24*` | 5 |
| provisional → final | `v5.T06b.A5_sigreg_pooled*` | 5 |
| provisional → final | `v5.T06b.A6_latent_32*` | 5 |
| provisional → final | `v5.T06b.A7a_size_250k*` | 5 |
| provisional → final | `v5.T06b.A7b_size_33k*` | 5 |
| provisional → final | `v5.T06b.A8_actions_v1*` | 5 |
| provisional → final | `v5.T06b.B1_v1_plus_inputs*` | 5 |
| provisional → final | `v5.T06b.B2_v1_plus_state_prober*` | 5 |
| provisional → final | `v5.T06b.B3_v1_plus_memory_120s*` | 5 |
| provisional → final | `v5.T06b.R0*` | 5 |
| provisional → final | `v5.T06b.v1*` | 5 |
| provisional → final | `v5.T10b.gru_direct*` | 5 |
| provisional → final | `v5.T10b.r0_nojepa*` | 5 |
| provisional → final | `v5.G1*` | 3 |
| provisional → final | `v5.G2*` | 3 |
| provisional → final | `v5.G4*` | 3 |
| provisional → final | `v5.G5*` | 3 |
| provisional → final | `v5.G7e*` | 3 |
| provisional → final | `v5.J-gru_direct*` | 3 |
| provisional → final | `v5.J-r0_nojepa*` | 3 |
| provisional → final | `v5.A1*` | 2 |
| provisional → final | `v5.A1-reach*` | 2 |
| provisional → final | `v5.A2*` | 2 |
| provisional → final | `v5.A2-reach*` | 2 |
| provisional → final | `v5.A3*` | 2 |
| provisional → final | `v5.A4*` | 2 |
| provisional → final | `v5.D1*` | 2 |
| provisional → final | `v5.D2*` | 2 |
| provisional → final | `v5.D3*` | 2 |
| provisional → final | `v5.D4*` | 2 |
| provisional → final | `v5.G7a*` | 2 |
| provisional → final | `v5.G7b*` | 2 |
| provisional → final | `v5.G7c*` | 2 |
| provisional → final | `v5.G7d*` | 2 |
| provisional → final | `v5.J-equiv*` | 2 |
| provisional → final | `v5.Q3a*` | 2 |
| provisional → final | `v5.Q3b*` | 2 |
| provisional → final | `v5.A-shift*` | 1 |
| provisional → final | `v5.D-shift*` | 1 |
| provisional → final | `v5.G3*` | 1 |
| provisional → final | `v5.G6*` | 1 |
| provisional → final | `v5.Q2-classical*` | 1 |
| provisional → final | `v5.Q2-fnpeg*` | 1 |
| provisional → final | `v5.Q2-mppi_filtered*` | 1 |
| provisional → final | `v5.Q2-predguid*` | 1 |
| provisional → final | `v5.Q2-v2single*` | 1 |
| provisional → final | `v5.Q3a-sens*` | 1 |
| provisional → final | `v5.Q3b-sens*` | 1 |
| provisional → final | `x.A256*` | 1 |

v5 rows that are not final in snapshot 6 (118), and why:

- **pending** (5): `v5.R-dagger_fnpeg*` 1, `v5.R-bcppo_fnpeg*` 1, `v5.R-ppo_hist*` 1, `v5.R-imit*` 1, `v5.R-gap*` 1
- **provisional** (113): `x.ORB1b1*` 66, `v5.train.gru_pi*` 13, `v5.train.r0_nojepa*` 13, `v5.train.gru_direct*` 10, `x.DS1*` 3, `x.AS1*` 3, `v5.Q1-classical*` 1, `v5.Q1-fnpeg*` 1, `v5.Q1-mppi_filtered*` 1, `v5.Q1-predguid*` 1, `v5.Q1-v2single*` 1
  - the ORB-1 requirement criteria (`v5.Q1-classical`, `v5.Q1-fnpeg`, `v5.Q1-mppi_filtered`, `v5.Q1-predguid`, `v5.Q1-v2single`): flights incomplete (1000 of 3000 paired flights): provisional, not final
  - `v5.train.<arm>.seed<k>.active_h` / `last_val` and `pilot.x<m>.last_val`: parsed from the training logs by the ledger (a ledger computation), not a study output
  - `v5.R-*`: the RL criteria, `not in this notebook` (the RL study, `rl5.*`, has them)
- `x.*` (73): provisional 72, final 1 (ledger computations with the study's functions; the exact difference `x.A256.feasible.*` takes its inputs' status)

## Every new row (3,810)

By family (each ID is in the CSV):

| family | rows | what |
|---|---:|---|
| `v5.T01.A256*` | 210 | metrics by arm (new arms on A256, AS1, DS1) |
| `v5.T01.DS1*` | 210 | metrics by arm (new arms on A256, AS1, DS1) |
| `v5.T02.A256*` | 210 | metrics on the feasible conditions (new arms) |
| `v5.T06b.A1_inputs_v1*` | 155 | open loop cell by cell (each seed and split: median, p90, cases), p90 mean over seeds; new arms' means |
| `v5.T06b.A1b_no_measured_aero*` | 155 | open loop cell by cell (each seed and split: median, p90, cases), p90 mean over seeds; new arms' means |
| `v5.T06b.A2_memory_35s*` | 155 | open loop cell by cell (each seed and split: median, p90, cases), p90 mean over seeds; new arms' means |
| `v5.T06b.A3_blind_prober*` | 155 | open loop cell by cell (each seed and split: median, p90, cases), p90 mean over seeds; new arms' means |
| `v5.T06b.A4_train_T24*` | 155 | open loop cell by cell (each seed and split: median, p90, cases), p90 mean over seeds; new arms' means |
| `v5.T06b.A5_sigreg_pooled*` | 155 | open loop cell by cell (each seed and split: median, p90, cases), p90 mean over seeds; new arms' means |
| `v5.T06b.A6_latent_32*` | 155 | open loop cell by cell (each seed and split: median, p90, cases), p90 mean over seeds; new arms' means |
| `v5.T06b.A7a_size_250k*` | 155 | open loop cell by cell (each seed and split: median, p90, cases), p90 mean over seeds; new arms' means |
| `v5.T06b.A7b_size_33k*` | 155 | open loop cell by cell (each seed and split: median, p90, cases), p90 mean over seeds; new arms' means |
| `v5.T06b.A8_actions_v1*` | 155 | open loop cell by cell (each seed and split: median, p90, cases), p90 mean over seeds; new arms' means |
| `v5.T06b.B1_v1_plus_inputs*` | 155 | open loop cell by cell (each seed and split: median, p90, cases), p90 mean over seeds; new arms' means |
| `v5.T06b.B2_v1_plus_state_prober*` | 155 | open loop cell by cell (each seed and split: median, p90, cases), p90 mean over seeds; new arms' means |
| `v5.T06b.B3_v1_plus_memory_120s*` | 155 | open loop cell by cell (each seed and split: median, p90, cases), p90 mean over seeds; new arms' means |
| `v5.T06b.R0*` | 155 | open loop cell by cell (each seed and split: median, p90, cases), p90 mean over seeds; new arms' means |
| `v5.T06b.v1*` | 155 | open loop cell by cell (each seed and split: median, p90, cases), p90 mean over seeds; new arms' means |
| `v5.T01.AS1*` | 126 | metrics by arm (new arms on A256, AS1, DS1) |
| `v5.T02.AS1*` | 126 | metrics on the feasible conditions (new arms) |
| `v5.T06b.gru_direct*` | 85 | open loop cell by cell (each seed and split: median, p90, cases), p90 mean over seeds; new arms' means |
| `v5.T06b.gru_pi*` | 85 | open loop cell by cell (each seed and split: median, p90, cases), p90 mean over seeds; new arms' means |
| `v5.T06b.mlp_direct*` | 85 | open loop cell by cell (each seed and split: median, p90, cases), p90 mean over seeds; new arms' means |
| `v5.T06b.r0_nojepa*` | 85 | open loop cell by cell (each seed and split: median, p90, cases), p90 mean over seeds; new arms' means |
| `v5.train.gru_pi*` | 55 | E3 training records |
| `v5.T06.J-gru_pi*` | 36 | J-each paired differences (new arms) |
| `v5.T06.J-mlp_direct*` | 36 | J-each paired differences (new arms) |
| `v5.train.mlp_direct*` | 35 | E3 training records |
| `v5.T10b.mlp_direct*` | 9 | E3 training runs |
| `v5.T13b.gru_pi*` | 7 | DS1 against A256 (new arms) |
| `v5.T13b.mlp_direct*` | 7 | DS1 against A256 (new arms) |
| `v5.T14b.gru_pi*` | 7 | AS1 against A256 (new arms) |
| `v5.T14b.mlp_direct*` | 7 | AS1 against A256 (new arms) |
| `v5.T09.gru_direct*` | 6 | compute per guidance decision (ms median, p99) and parameters, per arm and device |
| `v5.T09.gru_pi*` | 6 | compute per guidance decision (ms median, p99) and parameters, per arm and device |
| `v5.T09.mlp_direct*` | 6 | compute per guidance decision (ms median, p99) and parameters, per arm and device |
| `v5.T09.mppi_filtered*` | 6 | compute per guidance decision (ms median, p99) and parameters, per arm and device |
| `v5.T09.r0_nojepa*` | 6 | compute per guidance decision (ms median, p99) and parameters, per arm and device |
| `v5.T09.v2single*` | 6 | compute per guidance decision (ms median, p99) and parameters, per arm and device |
| `v5.train.gru_direct*` | 5 | E3 training records |
| `v5.train.r0_nojepa*` | 5 | E3 training records |
| `v5.T09.classical*` | 3 | compute per guidance decision (ms median, p99) and parameters, per arm and device |
| `v5.T09.classical_noscreen*` | 3 | compute per guidance decision (ms median, p99) and parameters, per arm and device |
| `v5.T09.fnpeg*` | 3 | compute per guidance decision (ms median, p99) and parameters, per arm and device |
| `v5.T09.predguid*` | 3 | compute per guidance decision (ms median, p99) and parameters, per arm and device |
| `v5.J-gru_pi*` | 2 | the criterion's seed-level t and clustered intervals (`.t`, `.clustered`) |
| `v5.J-mlp_direct*` | 2 | the criterion's seed-level t and clustered intervals (`.t`, `.clustered`) |
| `v5.T15*` | 1 | the pre-registered answer |
| `v5.train.lr_pilot_x10*` | 1 | E3 training records |

New rows that the paper is likely to cite:

| ID | value | status | label |
|---|---|---|---|
| `v5.J-gru_pi.clustered` | +0.155 [+0.099, +0.207] | final | Does R0 beat gru_pi? (paired log miss gru_pi − R0) |
| `v5.J-gru_pi.t` | +0.155 [+0.118, +0.192] | final | Does R0 beat gru_pi? (paired log miss gru_pi − R0) |
| `v5.J-mlp_direct.clustered` | -0.467 [-0.578, -0.355] | final | Does R0 beat mlp_direct? (paired log miss mlp_direct − R0) |
| `v5.J-mlp_direct.t` | -0.467 [-0.529, -0.405] | final | Does R0 beat mlp_direct? (paired log miss mlp_direct − R0) |
| `v5.T15.answer` | A learned model is needed there; then Q-C decides whether the JEPA objective is; The JEPA objective is needed | final | Is JEPA needed? The pre-registered answer |
| `v5.train.gru_pi.lr_chosen` | 3.00 | final | gru_pi: learning-rate multiplier chosen |
| `v5.train.lr_pilot_x10` | not run | final | E3 learning rates: the x10 pilot |
| `v5.train.mlp_direct.seed0.lr_x1.lr_mult` | 1.00 | final | mlp_direct seed_0, the retrain at lr x1: learning-rate multiplier |
| `v5.train.mlp_direct.seed0.lr_x1.params` | 2454781 | final | mlp_direct seed_0, the retrain at lr x1: parameters |
| `v5.train.mlp_direct.seed0.lr_x1.val_open_loop_T96` | 0.2927 | final | mlp_direct seed_0, the retrain at lr x1: validation open-loop state loss at T=96 |
| `v5.train.mlp_direct.seed1.lr_x1.lr_mult` | 1.00 | final | mlp_direct seed_1, the retrain at lr x1: learning-rate multiplier |
| `v5.train.mlp_direct.seed1.lr_x1.params` | 2454781 | final | mlp_direct seed_1, the retrain at lr x1: parameters |
| `v5.train.mlp_direct.seed1.lr_x1.val_open_loop_T96` | 0.2684 | final | mlp_direct seed_1, the retrain at lr x1: validation open-loop state loss at T=96 |
| `v5.train.mlp_direct.seed2.lr_x1.lr_mult` | 1.00 | final | mlp_direct seed_2, the retrain at lr x1: learning-rate multiplier |
| `v5.train.mlp_direct.seed2.lr_x1.params` | 2454781 | final | mlp_direct seed_2, the retrain at lr x1: parameters |
| `v5.train.mlp_direct.seed2.lr_x1.val_open_loop_T96` | 0.2634 | final | mlp_direct seed_2, the retrain at lr x1: validation open-loop state loss at T=96 |
| `v5.train.mlp_direct.seed3.lr_x1.lr_mult` | 1.00 | final | mlp_direct seed_3, the retrain at lr x1: learning-rate multiplier |
| `v5.train.mlp_direct.seed3.lr_x1.params` | 2454781 | final | mlp_direct seed_3, the retrain at lr x1: parameters |
| `v5.train.mlp_direct.seed3.lr_x1.val_open_loop_T96` | 0.2733 | final | mlp_direct seed_3, the retrain at lr x1: validation open-loop state loss at T=96 |
| `v5.train.mlp_direct.seed4.lr_x1.lr_mult` | 1.00 | final | mlp_direct seed_4, the retrain at lr x1: learning-rate multiplier |
| `v5.train.mlp_direct.seed4.lr_x1.params` | 2454781 | final | mlp_direct seed_4, the retrain at lr x1: parameters |
| `v5.train.mlp_direct.seed4.lr_x1.val_open_loop_T96` | 0.2915 | final | mlp_direct seed_4, the retrain at lr x1: validation open-loop state loss at T=96 |
