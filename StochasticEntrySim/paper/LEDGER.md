# SpaceJEPA results ledger

Snapshot **2026-12-08 08:11:31 Eastern Standard Time** (2026-12-08T13:11:31Z). Drive `G:\My Drive` (read only). Written by `python -m paper.ledger` (StochasticEntrySim/, repo fc36d89 + uncommitted changes to paper/*.py). Every number here is computed by `paper/ledger*.py` from the files it names; v5 is finished and Drive's v5 tables are current, so v5's entries report the study's final tables as written (section 3).

Frozen commits: v3 `f0094aa6ca` (2026-10-19 19:30:12), v4 `25658086fa` (2026-10-24 18:52:40), v5 `f4503a7224` (2026-11-16 15:08:21).

## 1. Inventory

Flights per study (result flights; gate and tuning flights counted separately):

| study | expected | results | telemetry | complete |
|---|---|---|---|---|
| v3 | 5120 | 5120 | 5120 | yes |
| v4 | 27720 | 27720 | 27720 | yes |
| v5 | 25608 | 20616 | 20616 | no |

Not results (gates, tuning, learning curves): v5 gates 55, v5 tuning 3984 flights.

v5's own accounting (`00_study/status.json`, 2026-11-30 13:51:44 UTC, runtime cpu): 12368 of 12368 flights, 20 of 20 trainings; 0 of 22 arm rows (suite, arm, load) disagree with this inventory (planned total differs, or more flights done than are on Drive).

### 1.1 Flights by stage and arm

status: complete = every expected flight has its result and telemetry; partial; missing = none yet.

| study | stage | suite | arm | load | seeds | expected | results | telemetry | status | newest |
|---|---|---|---|---|---|---|---|---|---|---|
| v3 | classical | A256 | classical | own | - | 256 | 256 | 256 | complete | 2026-10-21 10:48 |
| v3 | learned @4.5g | A256 | v1 | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-10-22 05:59 |
| v3 | learned @4.5g | A256 | v2 | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-10-22 07:50 |
| v3 | learned @4.5g | A256 | v2single | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-10-22 08:17 |
| v3 | legacy @8g | A256 | v1 | 8g | 0 | 256 | 256 | 256 | complete | 2026-10-21 16:38 |
| v3 | legacy @8g | A256 | v2 | 8g | 0 | 256 | 256 | 256 | complete | 2026-10-21 18:25 |
| v3 | planner-noise repeats | A256 | v2 | 4.5g | 0 | 512 | 512 | 512 | complete | 2026-10-21 22:07 |
| v4 | E0 | A256 | classical_E0a | own | - | 32 | 32 | 32 | complete | 2026-10-24 15:00 |
| v4 | E0 | A256 | v2single_v4run | 4.5g | 0 | 256 | 256 | 256 | complete | 2026-10-24 15:37 |
| v4 | E0 | A256 | v1_v4run | 4.5g | 0 | 256 | 256 | 256 | complete | 2026-10-24 15:52 |
| v4 | E1 | A256 | classical_oracle | own | - | 256 | 256 | 256 | complete | 2026-10-24 16:35 |
| v4 | E1 | A256 | mppi_nominal | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-10-24 20:55 |
| v4 | E1 | A256 | mppi_nominal | matched | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-10-24 21:12 |
| v4 | E1 | A256 | mppi_truth | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-10-24 21:28 |
| v4 | E1 | A256 | mppi_prior | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-10-24 21:39 |
| v4 | E2 | A256 | v2 | 4g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-10-25 22:55 |
| v4 | E2 | A256 | v2 | 3.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-10-26 00:47 |
| v4 | E2 | A256 | v2 | matched | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-10-26 02:40 |
| v4 | E4 | A256 | diag_case10 | v2_4.5g | 0,1,2,3,4 | 10 | 10 | 10 | complete | 2026-10-26 02:53 |
| v4 | E4 | A256 | diag_case10 | v2_8g | 0,1,2,3,4 | 10 | 10 | 10 | complete | 2026-10-26 02:54 |
| v4 | E4 | A256 | diag_case10 | v2single_4.5g | 0,1,2,3,4 | 10 | 10 | 10 | complete | 2026-10-26 02:54 |
| v4 | E4 | A256 | diag_case10 | v2single_8g | 0,1,2,3,4 | 10 | 10 | 10 | complete | 2026-10-26 02:55 |
| v4 | E3 | A256 | R0 | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-11-14 20:59 |
| v4 | E3 | A256 | A1_inputs_v1 | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-11-14 21:22 |
| v4 | E3 | A256 | A1b_no_measured_aero | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-11-14 21:45 |
| v4 | E3 | A256 | A2_memory_35s | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-11-14 22:08 |
| v4 | E3 | A256 | A3_blind_prober | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-11-14 22:31 |
| v4 | E3 | A256 | A4_train_T24 | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-11-14 22:55 |
| v4 | E3 | A256 | A5_sigreg_pooled | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-11-15 13:12 |
| v4 | E3 | A256 | A6_latent_32 | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-11-15 13:35 |
| v4 | E3 | A256 | A7a_size_250k | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-11-15 13:44 |
| v4 | E3 | A256 | A7b_size_33k | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-11-15 13:54 |
| v4 | E3 | A256 | A8_actions_v1 | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-11-15 14:17 |
| v4 | E3 | A256 | B1_v1_plus_inputs | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-11-15 14:25 |
| v4 | E3 | A256 | B2_v1_plus_state_prober | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-11-15 14:33 |
| v4 | E3 | A256 | B3_v1_plus_memory_120s | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-11-15 14:40 |
| v5 | A256 | A256 | fnpeg | own | - | 256 | 256 | 256 | complete | 2026-11-18 00:54 |
| v5 | A256 | A256 | predguid | own | - | 256 | 256 | 256 | complete | 2026-11-18 00:59 |
| v5 | A256 | A256 | mppi_filtered | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-11-21 14:13 |
| v5 | A256 | A256 | v2single | fnpeg_matched | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-11-21 22:56 |
| v5 | ORB1_block1 | ORB1 | classical | own | - | 1000 | 1000 | 1000 | complete | 2026-11-18 05:28 |
| v5 | ORB1_block1 | ORB1 | fnpeg | own | - | 1000 | 1000 | 1000 | complete | 2026-11-18 07:38 |
| v5 | ORB1_block1 | ORB1 | predguid | own | - | 1000 | 1000 | 1000 | complete | 2026-11-18 08:14 |
| v5 | ORB1_block1 | ORB1 | mppi_filtered | 4.5g | 0,1,2,3,4 | 1000 | 1000 | 1000 | complete | 2026-11-22 02:38 |
| v5 | ORB1_block1 | ORB1 | v2single | 4.5g | 0,1,2,3,4 | 1000 | 1000 | 1000 | complete | 2026-11-22 01:03 |
| v5 | E3 | A256 | mlp_direct | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-11-28 06:30 |
| v5 | E3 | A256 | gru_direct | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-11-26 03:50 |
| v5 | E3 | A256 | gru_pi | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-11-30 04:48 |
| v5 | E3 | A256 | r0_nojepa | 4.5g | 0,1,2,3,4 | 1280 | 1280 | 1280 | complete | 2026-11-25 22:00 |
| v5 | E4 | A256 | dagger_fnpeg | own | 0,1,2,3,4 | 1280 | 0 | 0 | missing |  |
| v5 | E4 | A256 | bcppo_fnpeg | own | 0,1,2,3,4 | 1280 | 0 | 0 | missing |  |
| v5 | E4 | A256 | ppo_hist | own | 0,1,2,3,4 | 1280 | 0 | 0 | missing |  |
| v5 | explore | A256 | fnpeg_180 | own | - | 256 | 256 | 256 | complete | 2026-11-18 11:20 |
| v5 | explore | A256 | predguid_180 | own | - | 256 | 256 | 256 | complete | 2026-11-18 11:24 |
| v5 | explore | A256 | fnpeg_oracle | own | - | 256 | 256 | 256 | complete | 2026-11-18 11:46 |
| v5 | explore | A256 | fnpeg_norelief | own | - | 256 | 256 | 256 | complete | 2026-11-18 12:01 |
| v5 | DS1 | DS1 | classical | own | - | 256 | 256 | 256 | complete | 2026-11-18 09:14 |
| v5 | DS1 | DS1 | fnpeg | own | - | 256 | 256 | 256 | complete | 2026-11-18 09:39 |
| v5 | DS1 | DS1 | predguid | own | - | 256 | 256 | 256 | complete | 2026-11-18 09:48 |
| v5 | DS1 | DS1 | mppi_filtered | 4.5g | 0,1,2,3,4 | 256 | 256 | 256 | complete | 2026-11-21 12:32 |
| v5 | DS1 | DS1 | v2single | 4.5g | 0,1,2,3,4 | 256 | 256 | 256 | complete | 2026-11-21 12:07 |
| v5 | DS1 | DS1 | dagger_fnpeg | own | 0,1,2,3,4 | 256 | 0 | 0 | missing |  |
| v5 | DS1 | DS1 | bcppo_fnpeg | own | 0,1,2,3,4 | 256 | 0 | 0 | missing |  |
| v5 | DS1 | DS1 | ppo_hist | own | 0,1,2,3,4 | 256 | 0 | 0 | missing |  |
| v5 | AS1 | AS1 | classical | own | - | 128 | 128 | 128 | complete | 2026-11-18 10:40 |
| v5 | AS1 | AS1 | fnpeg | own | - | 128 | 128 | 128 | complete | 2026-11-18 10:54 |
| v5 | AS1 | AS1 | predguid | own | - | 128 | 128 | 128 | complete | 2026-11-18 10:56 |
| v5 | AS1 | AS1 | mppi_filtered | 4.5g | 0,1,2,3,4 | 128 | 128 | 128 | complete | 2026-11-21 11:38 |
| v5 | AS1 | AS1 | v2single | 4.5g | 0,1,2,3,4 | 128 | 128 | 128 | complete | 2026-11-21 11:21 |
| v5 | AS1 | AS1 | dagger_fnpeg | own | 0,1,2,3,4 | 128 | 0 | 0 | missing |  |
| v5 | AS1 | AS1 | bcppo_fnpeg | own | 0,1,2,3,4 | 128 | 0 | 0 | missing |  |
| v5 | AS1 | AS1 | ppo_hist | own | 0,1,2,3,4 | 128 | 0 | 0 | missing |  |
| v5 | legacy | HELD256 | rl_legacy_bc_orion_entry_v1 | own | - | 256 | 256 | 256 | complete | 2026-11-16 14:27 |
| v5 | legacy | A256 | rl_legacy_bc_orion_entry_v1 | own | - | 256 | 256 | 256 | complete | 2026-11-16 23:16 |
| v5 | legacy | HELD256 | rl_legacy_ppo_ft_from_bc_v1_final | own | - | 256 | 256 | 256 | complete | 2026-11-16 23:49 |
| v5 | legacy | A256 | rl_legacy_ppo_ft_from_bc_v1_final | own | - | 256 | 256 | 256 | complete | 2026-11-17 00:20 |
| v5 | legacy | HELD256 | rl_legacy_ppo_orion_entry_final | own | - | 256 | 256 | 256 | complete | 2026-11-16 10:49 |
| v5 | legacy | A256 | rl_legacy_ppo_orion_entry_final | own | - | 256 | 256 | 256 | complete | 2026-11-16 11:25 |
| v5 | legacy | HELD256 | rl_legacy_ppo_orion_entry_v3_final | own | - | 256 | 256 | 256 | complete | 2026-11-16 11:58 |
| v5 | legacy | A256 | rl_legacy_ppo_orion_entry_v3_final | own | - | 256 | 256 | 256 | complete | 2026-11-16 12:27 |
| v5 | legacy | HELD256 | rl_legacy_ppo_orion_entry_v4_diag_final | own | - | 256 | 256 | 256 | complete | 2026-11-16 13:11 |
| v5 | legacy | A256 | rl_legacy_ppo_orion_entry_v4_diag_final | own | - | 256 | 256 | 256 | complete | 2026-11-16 13:54 |
| v5 | E3_robust | AS1 | R0 | 4.5g | 0,1,2,3,4 | 128 | 128 | 128 | complete | 2026-11-22 02:53 |
| v5 | E3_robust | DS1 | R0 | 4.5g | 0,1,2,3,4 | 256 | 256 | 256 | complete | 2026-11-22 03:22 |
| v5 | E3_robust | AS1 | r0_nojepa | 4.5g | 0,1,2,3,4 | 128 | 128 | 128 | complete | 2026-11-25 22:15 |
| v5 | E3_robust | DS1 | r0_nojepa | 4.5g | 0,1,2,3,4 | 256 | 256 | 256 | complete | 2026-11-25 22:45 |
| v5 | E3_robust | AS1 | gru_direct | 4.5g | 0,1,2,3,4 | 128 | 128 | 128 | complete | 2026-11-26 03:56 |
| v5 | E3_robust | DS1 | gru_direct | 4.5g | 0,1,2,3,4 | 256 | 256 | 256 | complete | 2026-11-26 04:09 |
| v5 | E3_robust | AS1 | mlp_direct | 4.5g | 0,1,2,3,4 | 128 | 128 | 128 | complete | 2026-11-28 06:40 |
| v5 | E3_robust | DS1 | mlp_direct | 4.5g | 0,1,2,3,4 | 256 | 256 | 256 | complete | 2026-11-28 06:57 |
| v5 | E3_robust | AS1 | gru_pi | 4.5g | 0,1,2,3,4 | 128 | 128 | 128 | complete | 2026-11-30 04:57 |
| v5 | E3_robust | DS1 | gru_pi | 4.5g | 0,1,2,3,4 | 256 | 256 | 256 | complete | 2026-11-30 05:13 |

### 1.2 Models, policies, tuning, gates, analysis outputs

| study | kind | item | expected | present | status | newest | note |
|---|---|---|---|---|---|---|---|
| v3 | model | 02_models/v1/seed_k/ckpt.pt | 5 | 5 | complete | 2026-10-20 22:18 |  |
| v3 | model | 02_models/v2/seed_k/ckpt.pt | 5 | 5 | complete | 2026-10-20 21:53 |  |
| v3 | open loop | 03_open_loop/*.csv | 25 | 25 | complete | 2026-10-22 10:21 |  |
| v3 | table | 05_analysis/tables/* |  | 12 | present | 2026-10-22 12:43 | T01_metrics_primary, T01b_metrics_per_seed, T02_metrics_feasible_only, T03_paired_differences, T04_per_seed_tests, T05_criteria, T06_load_matching_cost, T07_planner_noise_share, T08_rcs_usage, T09_open_loop_error_by_seed, T10_ensemble_spread_calibration, T11_per_case |
| v3 | figure | 05_analysis/figures/* |  | 12 | present | 2026-10-22 12:43 | 12 files |
| v3 | report | 06_report/* |  | 1 | present | 2026-10-22 13:48 | SpaceJEPA_v3_full_results |
| v4 | model | 02_models/R0/seed_k/ckpt.pt | 5 | 5 | complete | 2026-10-28 00:16 |  |
| v4 | model | 02_models/A1_inputs_v1/seed_k/ckpt.pt | 5 | 5 | complete | 2026-10-28 01:07 |  |
| v4 | model | 02_models/A1b_no_measured_aero/seed_k/ckpt.pt | 5 | 5 | complete | 2026-10-28 01:59 |  |
| v4 | model | 02_models/A2_memory_35s/seed_k/ckpt.pt | 5 | 5 | complete | 2026-10-28 02:49 |  |
| v4 | model | 02_models/A3_blind_prober/seed_k/ckpt.pt | 5 | 5 | complete | 2026-10-28 03:38 |  |
| v4 | model | 02_models/A4_train_T24/seed_k/ckpt.pt | 5 | 5 | complete | 2026-10-28 04:07 |  |
| v4 | model | 02_models/A5_sigreg_pooled/seed_k/ckpt.pt | 5 | 5 | complete | 2026-10-28 04:57 |  |
| v4 | model | 02_models/A6_latent_32/seed_k/ckpt.pt | 5 | 5 | complete | 2026-10-28 05:47 |  |
| v4 | model | 02_models/A7a_size_250k/seed_k/ckpt.pt | 5 | 5 | complete | 2026-10-28 06:34 |  |
| v4 | model | 02_models/A7b_size_33k/seed_k/ckpt.pt | 5 | 5 | complete | 2026-10-28 07:20 |  |
| v4 | model | 02_models/A8_actions_v1/seed_k/ckpt.pt | 5 | 5 | complete | 2026-10-28 08:10 |  |
| v4 | model | 02_models/B1_v1_plus_inputs/seed_k/ckpt.pt | 5 | 5 | complete | 2026-10-28 08:36 |  |
| v4 | model | 02_models/B2_v1_plus_state_prober/seed_k/ckpt.pt | 5 | 5 | complete | 2026-10-28 09:09 |  |
| v4 | model | 02_models/B3_v1_plus_memory_120s/seed_k/ckpt.pt | 5 | 5 | complete | 2026-10-28 09:42 |  |
| v4 | check | 01_checks/E0a.csv | 1 | 1 | complete | 2026-11-15 21:54 |  |
| v4 | check | 01_checks/E0b.csv | 1 | 1 | complete | 2026-11-15 21:59 |  |
| v4 | check | 01_checks/E0b_summary.json | 1 | 1 | complete | 2026-11-15 21:59 |  |
| v4 | check | 01_checks/E0c.csv | 1 | 1 | complete | 2026-10-24 15:09 |  |
| v4 | check | 01_checks/E0_summary.json | 1 | 1 | complete | 2026-11-15 21:59 |  |
| v4 | check | 01_checks/E0_physics_port.json | 1 | 1 | complete | 2026-10-24 15:52 |  |
| v4 | check | 01_checks/E0_physics_fidelity.csv | 1 | 1 | complete | 2026-10-24 15:54 |  |
| v4 | open loop | 03_open_loop/footprint_<model>_seed<k>.csv | 75 | 75 | complete | 2026-11-15 14:52 | mechanism (M) input |
| v4 | table | 05_analysis/tables/* |  | 14 | present | 2026-11-16 00:27 | T01_metrics_by_arm, T02_metrics_feasible_only, T03_reproducibility_and_fidelity, T04_rq1_paired_differences, T05_criteria, T06_gap_decomposition, T07_load_curve, T08_ablations, T09_ablations_per_seed, T10_open_loop_by_variant, T10b_along_track_bias, T11_case10_diagnosis, T12_success_vs_threshold, T13_ensemble_rescore |
| v4 | figure | 05_analysis/figures/* |  | 9 | present | 2026-11-16 00:28 | 9 files |
| v4 | report | 06_report/* |  | 1 | present | 2026-11-16 00:28 | SpaceJEPA_v4_report |
| v5 | model (E3) | 02_models/mlp_direct/seed_k/ckpt.pt | 5 | 0 | missing |  |  |
| v5 | model (E3) | 02_models/gru_direct/seed_k/ckpt.pt | 5 | 5 | complete | 2026-11-26 02:49 |  |
| v5 | model (E3) | 02_models/gru_pi/seed_k/ckpt.pt | 5 | 5 | complete | 2026-11-30 03:32 |  |
| v5 | model (E3) | 02_models/r0_nojepa/seed_k/ckpt.pt | 5 | 5 | complete | 2026-11-23 20:01 |  |
| v5 | policy (E4) | 02_policies/dagger_fnpeg/seed_k/policy.pt | 5 | 0 | missing |  |  |
| v5 | policy (E4) | 02_policies/bcppo_fnpeg/seed_k/policy.pt | 5 | 0 | missing |  |  |
| v5 | policy (E4) | 02_policies/ppo_hist/seed_k/policy.pt | 5 | 0 | missing |  |  |
| v5 | tuning | 03_tuning/fnpeg/chosen.json | 1 | 1 | complete | 2026-11-18 00:22 |  |
| v5 | tuning | 03_tuning/predguid/chosen.json | 1 | 1 | complete | 2026-11-18 00:22 |  |
| v5 | tuning (RL) | 03_tuning/rl_dagger_fnpeg/config_jj.json (12 configurations planned) | 12 | 10 | partial | 2026-11-18 19:47 | 10 configuration files on Drive |
| v5 | tuning (RL) | 03_tuning/rl_dagger_fnpeg/chosen.json | 1 | 0 | missing |  |  |
| v5 | tuning (RL) | 03_tuning/rl_bcppo_fnpeg/config_jj.json (12 configurations planned) | 12 | 0 | missing |  | 0 configuration files on Drive |
| v5 | tuning (RL) | 03_tuning/rl_bcppo_fnpeg/chosen.json | 1 | 0 | missing |  |  |
| v5 | tuning (RL) | 03_tuning/rl_ppo_hist/config_jj.json (12 configurations planned) | 12 | 0 | missing |  | 0 configuration files on Drive |
| v5 | tuning (RL) | 03_tuning/rl_ppo_hist/chosen.json | 1 | 0 | missing |  |  |
| v5 | gate | 01_checks/S0.json + .done | 2 | 2 | complete | 2026-11-16 10:09 |  |
| v5 | gate | 01_checks/V1.json + .done | 2 | 2 | complete | 2026-11-17 00:40 |  |
| v5 | gate | 01_checks/V2.json + .done | 2 | 2 | complete | 2026-11-17 00:40 |  |
| v5 | gate | 01_checks/V3.json + .done | 2 | 2 | complete | 2026-11-17 00:40 |  |
| v5 | gate | 01_checks/V4.json + .done | 2 | 2 | complete | 2026-11-17 15:43 |  |
| v5 | gate | 01_checks/E0.json + .done | 2 | 2 | complete | 2026-11-17 00:55 |  |
| v5 | check | 01_checks/compute_per_decision.csv (RQ5 timing) | 1 | 1 | complete | 2026-11-30 05:51 |  |
| v5 | study | 00_study/gpu_platform.json | 1 | 1 | complete | 2026-11-29 11:09 |  |
| v5 | study | 00_study/legacy_rl_inventory.csv | 1 | 1 | complete | 2026-11-19 10:28 |  |
| v5 | table | 05_analysis/tables/* |  | 22 | present | 2026-11-30 08:41 | T01_metrics_by_arm, T02_metrics_feasible_only, T03_gates, T04_rq1_paired_differences, T05_criteria, T06_rq2_vs_r0, T06b_open_loop, T07_rq3_rl, T07b_rl_runs, T08_rq4_orb1, T08b_rq4_q3_sensitivity, T09_rq5_compute, T10_tuning, T10b_e3_learning_rates, T11_legacy_rl, T12_success_vs_threshold, T13_ds1_density_shear, T13b_ds1_vs_a256, T14_as1_aero_sensitivity, T14b_as1_vs_a256, T15_is_jepa_needed, T16_e3_robustness |
| v5 | figure | 05_analysis/figures/* |  | 20 | present | 2026-11-30 08:51 | 20 files |
| v5 | report | 06_report/* |  | 1 | present | 2026-11-30 08:52 | SpaceJEPA_v5_report |
| v3 | flight table | 04_flights/flights.csv (rows vs result files) | 5120 | 5120 | complete | 2026-11-26 00:55 | 0 result files not in it (0 of them gate/tuning flights); 0 rows without a result file; 0 duplicate ids |
| v4 | flight table | 04_flights/flights.csv (rows vs result files) | 27720 | 27720 | complete | 2026-11-26 00:55 | 0 result files not in it (0 of them gate/tuning flights); 0 rows without a result file; 0 duplicate ids |
| v5 | flight table | 04_flights/flights.csv (rows vs result files) | 24655 | 24655 | complete | 2026-11-30 08:39 | 0 result files not in it (0 of them gate/tuning flights); 0 rows without a result file; 0 duplicate ids |

### 1.3 Which code flew the v5 flights

From the flight records' `git_commit` (ReEntryAI_jepa_v5/04_flights/flights.csv (2026-11-30 08:39)). The study is frozen at `f4503a7`; later commits must not change a flight (checked in the entries).

| stage | suite | arm | commit | flights | is_frozen_commit |
|---|---|---|---|---|---|
| A256 | A256 | fnpeg | abbb3fc | 256 | False |
| A256 | A256 | mppi_filtered | f41340e | 1280 | False |
| A256 | A256 | predguid | abbb3fc | 256 | False |
| A256 | A256 | v2single | f41340e | 1280 | False |
| AS1 | AS1 | classical | 4c4b011 | 120 | False |
| AS1 | AS1 | classical | abbb3fc | 8 | False |
| AS1 | AS1 | fnpeg | 4c4b011 | 128 | False |
| AS1 | AS1 | mppi_filtered | f41340e | 128 | False |
| AS1 | AS1 | predguid | 4c4b011 | 128 | False |
| AS1 | AS1 | v2single | f41340e | 128 | False |
| DS1 | DS1 | classical | abbb3fc | 256 | False |
| DS1 | DS1 | fnpeg | abbb3fc | 256 | False |
| DS1 | DS1 | mppi_filtered | f41340e | 256 | False |
| DS1 | DS1 | predguid | abbb3fc | 256 | False |
| DS1 | DS1 | v2single | f41340e | 256 | False |
| E3 | A256 | gru_direct | f41340e | 1280 | False |
| E3 | A256 | gru_pi | f41340e | 1280 | False |
| E3 | A256 | mlp_direct | f41340e | 1280 | False |
| E3 | A256 | r0_nojepa | f41340e | 1280 | False |
| E3_robust | AS1 | R0 | f41340e | 128 | False |
| E3_robust | AS1 | gru_direct | f41340e | 128 | False |
| E3_robust | AS1 | gru_pi | f41340e | 128 | False |
| E3_robust | AS1 | mlp_direct | f41340e | 128 | False |
| E3_robust | AS1 | r0_nojepa | f41340e | 128 | False |
| E3_robust | DS1 | R0 | f41340e | 256 | False |
| E3_robust | DS1 | gru_direct | f41340e | 256 | False |
| E3_robust | DS1 | gru_pi | f41340e | 256 | False |
| E3_robust | DS1 | mlp_direct | f41340e | 256 | False |
| E3_robust | DS1 | r0_nojepa | f41340e | 256 | False |
| ORB1 | ORB1 | classical | abbb3fc | 1000 | False |
| ORB1 | ORB1 | fnpeg | abbb3fc | 1000 | False |
| ORB1 | ORB1 | mppi_filtered | f41340e | 1000 | False |
| ORB1 | ORB1 | predguid | abbb3fc | 1000 | False |
| ORB1 | ORB1 | v2single | f41340e | 1000 | False |
| explore | A256 | fnpeg_180 | 4c4b011 | 256 | False |
| explore | A256 | fnpeg_norelief | 4c4b011 | 256 | False |
| explore | A256 | fnpeg_oracle | 4c4b011 | 256 | False |
| explore | A256 | predguid_180 | 4c4b011 | 256 | False |
| legacy | A256 | rl_legacy_bc_orion_entry_v1 | eb0ad95 | 224 | False |
| legacy | A256 | rl_legacy_bc_orion_entry_v1 | f4503a7 | 32 | True |
| legacy | A256 | rl_legacy_ppo_ft_from_bc_v1_final | eb0ad95 | 256 | False |
| legacy | A256 | rl_legacy_ppo_orion_entry_final | f4503a7 | 256 | True |
| legacy | A256 | rl_legacy_ppo_orion_entry_v3_final | f4503a7 | 256 | True |
| legacy | A256 | rl_legacy_ppo_orion_entry_v4_diag_final | f4503a7 | 256 | True |
| legacy | HELD256 | rl_legacy_bc_orion_entry_v1 | f4503a7 | 256 | True |
| legacy | HELD256 | rl_legacy_ppo_ft_from_bc_v1_final | eb0ad95 | 256 | False |
| legacy | HELD256 | rl_legacy_ppo_orion_entry_final | f4503a7 | 256 | True |
| legacy | HELD256 | rl_legacy_ppo_orion_entry_v3_final | f4503a7 | 256 | True |
| legacy | HELD256 | rl_legacy_ppo_orion_entry_v4_diag_final | f4503a7 | 256 | True |
| tuning | DEV48 | classical | 20daea2 | 48 | False |

Commits: `20daea2` 2026-11-17 v5: gate V4 amended to 10 of 12 (PredGuid's misses are rounding-sensitive); frozen-config amendments; `4c4b011` 2026-11-18 Created using Colab; `abbb3fc` 2026-11-17 v5: GPU cost measurement notebook (ReEntryAI_JEPA_v5_gpu_cost.ipynb); `eb0ad95` 2026-11-16 v5: every RL run trains on Kaggle, one platform and one GPU type for all of them; `f41340e` 2026-11-21 v5 notebook 1: E3 training projection from measured pilot times, on Drive as soon as pilots finish; `f4503a7` 2026-11-16 v5 benchmark: hash the A256 pointer (v3_testset.csv) independent of line endings

### 1.4 Before pre-registration (v1, v2), the legacy RL folder, the cost probes

No frozen job list: the grid is the one the study's own file or notebook spans.

| study | arm | grid | expected | present | status | source | note |
|---|---|---|---|---|---|---|---|
| v1 | classical | 16 held-out cases x 2 conditions (nominal, mismatch), 1 seed | 32 | 0 | summary only | git origin/jepa-variant:StochasticEntrySim/jepa_runs/full/ReEntryAI_JEPA_full_executed.ipynb | 28 flown in the notebook, 4 from its local cache; printed summary tables only, no per-flight records saved |
| v1 | jepa | 16 held-out cases x 2 conditions (nominal, mismatch), 1 seed | 32 | 0 | summary only | git origin/jepa-variant:StochasticEntrySim/jepa_runs/full/ReEntryAI_JEPA_full_executed.ipynb | flown in the notebook; printed summary tables only, no per-flight records saved |
| v1 | pred | 16 held-out cases x 2 conditions (nominal, mismatch), 1 seed | 32 | 0 | summary only | git origin/jepa-variant:StochasticEntrySim/jepa_runs/full/ReEntryAI_JEPA_full_executed.ipynb | flown in the notebook; printed summary tables only, no per-flight records saved |
| v2 | classical | 16 cases x 4 atmospheres (mismatch, mismatch_high, nominal, out_of_range), 1 seed | 64 | 64 | complete | ReEntryAI_jepa_v2/full/closed_loop.csv | success is defined at 25 km in this file |
| v2 | v1 | 16 cases x 4 atmospheres (mismatch, mismatch_high, nominal, out_of_range), 1 seed | 64 | 64 | complete | ReEntryAI_jepa_v2/full/closed_loop.csv | success is defined at 25 km in this file |
| v2 | v1-wide | 16 cases x 4 atmospheres (mismatch, mismatch_high, nominal, out_of_range), 1 seed | 64 | 64 | complete | ReEntryAI_jepa_v2/full/closed_loop.csv | success is defined at 25 km in this file |
| v2 | v2 | 16 cases x 4 atmospheres (mismatch, mismatch_high, nominal, out_of_range), 1 seed | 64 | 64 | complete | ReEntryAI_jepa_v2/full/closed_loop.csv | success is defined at 25 km in this file |
| v2 | v2 (no unc.) | 16 cases x 4 atmospheres (mismatch, mismatch_high, nominal, out_of_range), 1 seed | 64 | 64 | complete | ReEntryAI_jepa_v2/full/closed_loop.csv | success is defined at 25 km in this file |
| v1 | classical_cache.pkl |  |  | 1 | present | git origin/jepa-variant:StochasticEntrySim/jepa_runs/classical_cache.pkl | classical flights (the cache the notebook loaded and re-saved; the only per-flight v1 records; re-saved after the full run of 2026-10-01, so whether it holds that run's flights is checked in the v1 entry); local copy identical to git, last written 2026-10-09 18:18 |
| v1 | jepa_ckpt.pt |  |  | 1 | present | git origin/jepa-variant:StochasticEntrySim/jepa_runs/full/jepa_ckpt.pt | v1 model checkpoint; local copy identical to git, last written 2026-10-01 17:08 |
| v1 | figures |  |  | 5 | present | local SpaceJEPA/results/initial_runs_results_with_reentryAI | PNG images of the notebook's plots (e.g. training-episode bank profiles); no data files |
| v1 | (Drive) |  |  | 0 | none on Drive | study folders listed in 1.5 | no v1 folder; the v1 arms inside v2's and v3's folders are those studies' own re-runs of a v1 model, not the v1 study |
| legacy RL | bc_orion_entry_v1 | final model | 1 | 1 | complete | ReEntryAI/models/bc_orion_entry_v1.zip | re-flown by v5 (stage legacy: HELD256 and A256) |
| legacy RL | ppo_ft_from_bc_v1_final | final model | 1 | 1 | complete | ReEntryAI/models/ppo_ft_from_bc_v1_final.zip | re-flown by v5 (stage legacy: HELD256 and A256) |
| legacy RL | ppo_orion_entry_final | final model | 1 | 1 | complete | ReEntryAI/models/ppo_orion_entry_final.zip | re-flown by v5 (stage legacy: HELD256 and A256) |
| legacy RL | ppo_orion_entry_v3_final | final model | 1 | 1 | complete | ReEntryAI/models/ppo_orion_entry_v3_final.zip | re-flown by v5 (stage legacy: HELD256 and A256) |
| legacy RL | ppo_orion_entry_v4_diag_final | final model | 1 | 1 | complete | ReEntryAI/models/ppo_orion_entry_v4_diag_final.zip | re-flown by v5 (stage legacy: HELD256 and A256) |
| legacy RL | baseline_metrics | training-era evaluation |  | 1000 | present | ReEntryAI/data/baseline_metrics.csv | rows |
| legacy RL | bc_policy_metrics | training-era evaluation |  | 1000 | present | ReEntryAI/data/bc_policy_metrics.csv | rows |
| legacy RL | ft_policy_metrics | training-era evaluation |  | 1000 | present | ReEntryAI/data/ft_policy_metrics.csv | rows |
| legacy RL | policy_metrics | training-era evaluation |  | 1000 | present | ReEntryAI/data/policy_metrics.csv | rows |
| v5 cost probe | gpu_cost_NVIDIA_L4_20261117_2356 | GPU NVIDIA L4, 3 GPU worker(s), 12 CPU cores; study: /content/drive/MyDrive/ReEntryAI_jepa_v5 |  | 1 | not a result | ReEntryAI_v5_gpu_cost/gpu_cost_NVIDIA_L4_20261117_2356.txt | time and Colab-unit projection: ALL REMAINING GPU WORK EXCEPT RL: 110 hours = about 526 Colab units (at 4.8/h) |
| v5 cost probe | rl_cost_Tesla_T4_20261117_2110 | GPU Tesla T4, 2 CPU cores |  | 1 | not a result | ReEntryAI_v5_rl_cost/rl_cost_Tesla_T4_20261117_2110.txt | time and Colab-unit projection: ALL TIER 1 RL ON THIS RUNTIME: 30 hours = about 54 Colab units (at 1.8/h); on Kaggle's free 30 h/week: about 1.0 weeks |

### 1.5 Other folders (file counts only; nothing opened)

| folder | sub | files | mb | newest |
|---|---|---|---|---|
| ReEntryAI_jepa_v2 | (top level) | 1 | 1.65 | 2026-10-18 13:31 |
| ReEntryAI_jepa_v2 | full | 12 | 346.42 | 2026-10-18 13:31 |
| ReEntryAI_jepa_data | wide_6000 | 27 | 220.62 | 2026-10-16 23:08 |
| ReEntryAI | checkpoints | 44 | 14.29 | 2026-06-19 13:35 |
| ReEntryAI | data | 5 | 1.99 | 2026-06-20 01:32 |
| ReEntryAI | models | 5 | 1.75 | 2026-06-19 23:28 |
| ReEntryAI | tb | 6 | 0.37 | 2026-06-19 23:28 |
| ReEntryAI_v5_gpu_cost | (top level) | 2 | 0.01 | 2026-11-17 18:56 |
| ReEntryAI_v5_rl_cost | (top level) | 2 | 0.0 | 2026-11-17 16:10 |
| ReEntryAI_rl_v5 | 00_study | 9 | 0.01 | 2026-11-21 08:26 |
| ReEntryAI_rl_v5 | 01_checks | 32 | 130.93 | 2026-11-21 08:26 |
| ReEntryAI_rl_v5 | 05_analysis | 11 | 0.0 | 2026-11-21 08:26 |
| ReEntryAI_orb1_diag | (not found) | 0 | 0.0 |  |

### 1.6 Local copies (cross-check only)

Each CSV/JSON in the project's local results folder against the Drive file of the same name (line endings aside). Drive wins wherever they differ.

| folder | drive_folder | data_files | identical_to_drive | differ | no_drive_copy | other_files |
|---|---|---|---|---|---|---|
| SpaceJEPA/results/v2run | ReEntryAI_jepa_v2 | 6 | 6 | 0 | 0 | 11 (.pdf, .png) |
| SpaceJEPA/results/v3 run | ReEntryAI_jepa_v3 | 0 | 0 | 0 | 0 | 1 (.pdf) |
| SpaceJEPA/results/V4 run | ReEntryAI_jepa_v4 | 14 | 14 | 0 | 0 | 16 (.pdf, .png, .zip) |

### 1.8 v6 (objective or recipe): flights, gates and the provisional layer

v6's own flights on Drive (`ReEntryAI_jepa_v6/04_flights`) against the GPU notebook's job list (`00_study/status.json`, written 2026-12-04 05:50:44 UTC at a session's start: its own 'done' counts are as of then): **34,176 of 35,456 result files**. v6 also reads v5's stored 4.5 g flights and v4's and v5's models (read only).

| phase | suite | arm | load | expected | results | telemetry | seeds | status | status_json_done | newest_utc |
|---|---|---|---|---|---|---|---|---|---|---|
| 3 | A256 | r0_staged | 4.5g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-01 19:12:05 |
| 3 | AS1 | r0_staged | 4.5g | 128 | 128 | 128 | 5 | complete | 128 | 2026-12-01 19:26:46 |
| 3 | DS1 | r0_staged | 4.5g | 256 | 256 | 256 | 5 | complete | 256 | 2026-12-01 19:55:21 |
| 4 | A256 | R0 | 3.5g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-02 04:33:10 |
| 4 | A256 | R0 | 8g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-01 22:13:20 |
| 4 | A256 | fnpeg@3.5g | own | 256 | 256 | 256 | 0 | complete | 256 | 2026-12-02 08:39:29 |
| 4 | A256 | fnpeg@8g | own | 256 | 256 | 256 | 0 | complete | 256 | 2026-12-02 02:07:46 |
| 4 | A256 | mppi_filtered | 3.5g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-02 08:20:45 |
| 4 | A256 | mppi_filtered | 8g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-02 01:50:04 |
| 4 | A256 | r0_nojepa | 3.5g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-02 06:57:22 |
| 4 | A256 | r0_nojepa | 8g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-02 00:30:31 |
| 5 | A256 | R0@L24 | 4.5g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-02 19:47:31 |
| 5 | A256 | R0@L48 | 4.5g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-03 01:32:35 |
| 5 | A256 | R0@L6 | 4.5g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-02 12:18:36 |
| 5 | A256 | r0_nojepa@L24 | 4.5g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-02 22:54:51 |
| 5 | A256 | r0_nojepa@L48 | 4.5g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-03 04:08:27 |
| 5 | A256 | r0_nojepa@L6 | 4.5g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-02 15:44:33 |
| 6 | A256 | gru_direct | 3.5g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-03 12:05:30 |
| 6 | A256 | gru_direct | 8g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-03 05:03:40 |
| 6 | A256 | gru_pi | 3.5g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-03 14:38:39 |
| 6 | A256 | gru_pi | 8g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-03 08:51:49 |
| 6 | A256 | mlp_direct | 3.5g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-03 13:23:30 |
| 6 | A256 | mlp_direct | 8g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-03 06:18:56 |
| 6 | A256 | r0_staged | 3.5g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-03 17:00:49 |
| 6 | A256 | r0_staged | 8g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-03 11:10:23 |
| 7 | A256 | gru_direct@L24 | 4.5g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-04 03:03:43 |
| 7 | A256 | gru_direct@L48 | 4.5g | 1280 | 1280 | 1280 | 5 | complete | 0 | 2026-12-04 09:51:37 |
| 7 | A256 | gru_direct@L6 | 4.5g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-03 20:26:41 |
| 7 | A256 | r0_staged@L24 | 4.5g | 1280 | 1280 | 1280 | 5 | complete | 768 | 2026-12-04 07:05:46 |
| 7 | A256 | r0_staged@L48 | 4.5g | 1280 | 0 | 0 | 0 | missing | 0 |  |
| 7 | A256 | r0_staged@L6 | 4.5g | 1280 | 1280 | 1280 | 5 | complete | 1280 | 2026-12-03 23:50:20 |

Phase 1 gates (`01_checks`, read as written):

| gate | pass | time | git_commit | n | done_file |
|---|---|---|---|---|---|
| G1 | True | 2026-12-01 12:19:21 | 3e68df8515 |  | True |
| G2 | True | 2026-12-01 12:02:00 | 3e68df8515 | 64.0 | True |
| G3 | True | 2026-12-01 12:34:44 | 3e68df8515 |  | True |
| G4 | True | 2026-12-01 04:33:04 | a287b47c29 | 48.0 | True |
| G5 | True | 2026-12-01 04:32:11 | a287b47c29 | 16.0 | True |

Stopped sessions: gate_failed:G2_G1_G3 at 2026-12-01 05:37:57 UTC (`00_study/logs/failures.log`; archived as `00_study/stopped_history/STOPPED_20261201_111448_gate_failed_G2_G1_G3.json`).

**Provisional layer** (`paper/ledger/provisional/v6`): `StochasticEntrySim/ReEntryAI_JEPA_v6_analysis_local.ipynb` at `872394c2bf` (origin/space-jepa6), unchanged, run with nbclient from 2026-12-08T07:51:44Z to 2026-12-08T08:29:25Z UTC on the flights on Drive (read only; the Drive listing before and after the run is identical: not checked). It read 34176 v6 flight results. 19 tables, the summary and the executed notebook (23 cells, errors in cells none). Against the study's own run of the same notebook on 2026-12-05: 18 of 18 tables equal cell for cell.

## 2. Reproduction gate

**13 of 13 headline numbers reproduced; 2,843 of 2,843 cells of the source tables equal.**

The ledger recomputed each number from the per-flight records with the pre-registered statistics, replaying the frozen code's random streams, and compared it with the study's own table on Drive (at the precision the table was written) and with the published report (at the precision it prints). Nothing was adjusted.

Inputs, each study's `04_flights/flights.csv`, read the way each analysis read its inputs: a study's own flights with pandas' round-trip float parser (its analysis took them from the result JSONs, which these values equal exactly, below), an earlier study's table with pandas' default parser: v3 5,120 result rows used (2026-11-26 00:55); v4 27,720 result rows used (2026-11-26 00:55); v5 10,496 A256 result rows used (2026-11-30 08:39).

flights.csv against the result JSONs, on the columns used here (controller, load, seed, mppi_rep, case, atmosphere, outcome, miss_km, success_5km, peak_g), read with pandas' round-trip float parser: v3: 5,120 of 5,120 rows checked, 0 differ; v4: 27,720 of 27,720 rows checked, 0 differ; v5: 11,855 of 24,655 rows checked, 0 differ, 12,800 JSONs not read yet.

Caveat, immaterial at the published precision: `analyze_v4` and `analyze_v5` read v3's flights.csv, and `analyze_v5` read v4's, with pandas' default float parser, which reads some values one unit in the last place off the stored text: v3 1,607 of 10,240 miss_km and peak_g values; v4 9,185 of 55,440 miss_km and peak_g values. No flight moves across the 2, 5, 10 or 25 km success thresholds. The gate reads these files as the analyses did, so it reproduces the misreads rather than correcting them.

Code: v4 numbers by `analyze_v4` as frozen at `2565808`; v5 numbers by `analyze_v5`'s A256 path, which is the same at the frozen `f4503a7` and at `4c4b011`, the code the provisional analysis ran. On this path the later commit 7311be7 only added seed-level t columns to the comparisons, which no number here uses; its ORB-1 changes are outside the gate.

| target | what | ledger | Drive table | equal | report | equal | status |
|---|---|---|---|---|---|---|---|
| v4 gap: total | classical -> v2 at 4.5 g, success@5km (pp) | +54.1 | 54.0625 | yes | +54.1 | yes | reproduced |
| v4 gap: planner | MPPI + nominal physics - classical (pp) | -5.9 | -5.8594 | yes | -5.9 | yes | reproduced |
| v4 gap: model | v2 - MPPI + nominal physics (pp) | +59.9 | 59.9219 | yes | +59.9 | yes | reproduced |
| v4 ceiling | largest \|MPPI + true physics - v2\| over the 4 atmospheres (pp) | 0.6 | 0.625 | yes | 0.6 | yes | reproduced |
| v4 mechanism | Spearman rho, open-loop error vs closed-loop log miss | +0.77 | 0.775 | yes | +0.77 | yes | reproduced |
| v4 mechanism CI low | 95% interval, low end | +0.65 | 0.65 | yes | +0.65 | yes | reproduced |
| v4 mechanism CI high | 95% interval, high end | +0.89 | 0.889286 | yes | +0.89 | yes | reproduced |
| v5 FNPEG rate | FNPEG success@5km on A256 (%) | 96.9 | 96.875 | yes | 96.9 | yes | reproduced |
| v5 v2single rate | v2single success@5km on A256 (%) | 96.7 | 96.719 | yes | 96.7 | yes | reproduced |
| v5 G1 | v2single - FNPEG, success@5km (pp) | -0.2 | -0.15625 | yes | -0.2 | yes | reproduced |
| v5 G1 CI low | 95% interval, low end | -1.3 | -1.32813 | yes | -1.3 | yes | reproduced |
| v5 G1 CI high | 95% interval, high end | +0.9 | 0.9375 | yes | +0.9 | yes | reproduced |
| v5 G1 seeds | seeds (of 5) where the pooled sign holds | 3 | 3 | yes | 3 | yes | reproduced |

Cell by cell (every cell of the rows the headlines come from):

| table | cells | equal | first differences |
|---|---|---|---|
| v4 T06_gap_decomposition | 340 | 340 |  |
| v4 T10_open_loop_by_variant (mechanism input) | 2250 | 2250 |  |
| v4 T05_criteria (M) | 3 | 3 |  |
| v5 T04_rq1_paired_differences (G1) | 230 | 230 |  |
| v5 T01_metrics_by_arm (success@5km) | 20 | 20 |  |

The ceiling per atmosphere (MPPI + true physics − v2, success@5km, pp): nominal +0.0000, mismatch -0.6250, mismatch_high -0.3125, out_of_range -0.3125.

## 3. Ledger entries

**117 entries; 8,870 of 8,959 recomputed cells equal the studies' own tables on Drive.**

One entry per pre-registered criterion, estimate or descriptive result, v1 to v6 and the legacy RL policies. Each number is recomputed from the per-flight records with the frozen analysis's statistics and random streams (section 2 shows this reproduces the headlines), then compared cell by cell with the study's own table on Drive. v5 is finished: its entries report Drive's final tables as written (T05, T15, T16, lr_choice.json), and the ledger's own recomputation at the frozen commit is kept in each entry as a check. v6's entries are the study's own analysis notebook, unchanged, run by the ledger on the flights on Drive (provisional: v6's analysis has not written to Drive; section 1.8 and paper/ledger_v6.py). Each verdict is on the claim the entry names:

| verdict | meaning |
|---|---|
| supported | the pre-registered criterion is met (for a check: the property holds) |
| contradicted | the data point the other way: a check fails, or a test's 95% interval lies wholly on the side opposite to the claim |
| not supported | decided on complete data: the criterion is not met, and nothing points the other way |
| open | cannot be decided yet: flights not run or still pending, or no per-flight record to recompute from |
| estimate | a pre-registered estimate or a descriptive result: no pass/fail claim |

### 3.1 Verdicts by study

| study | supported | contradicted | not supported | open | estimate | entries |
|---|---|---|---|---|---|---|
| v1 | 0 | 0 | 0 | 1 | 0 | 1 |
| v2 | 2 | 1 | 0 | 3 | 0 | 6 |
| v3 | 6 | 1 | 1 | 0 | 0 | 8 |
| v4 | 11 | 2 | 8 | 0 | 6 | 27 |
| v5 | 9 | 9 | 10 | 5 | 27 | 60 |
| v6 | 5 | 0 | 1 | 2 | 6 | 14 |
| legacy RL | 0 | 0 | 0 | 0 | 1 | 1 |

### 3.2 Recomputed cells against Drive

Each recomputed cell next to the study's own table, at the precision the table was written (criteria text exactly; v5's measured text without the seed-level t clause 4c4b011 appends, whose columns are compared):

| table | cells | equal | first differences |
|---|---|---|---|
| v3 T03 | 240 | 240 |  |
| v3 T04 | 140 | 140 |  |
| v3 T05 | 40 | 40 |  |
| v4 T04 | 1200 | 1200 |  |
| v4 T07 | 360 | 360 |  |
| v4 T08 | 364 | 364 |  |
| v4 T09 | 455 | 455 |  |
| v4 T05 | 240 | 240 |  |
| v4 T11 | 384 | 384 |  |
| v4 T13 | 60 | 60 |  |
| v5 T04 | 2970 | 2970 |  |
| v5 T05 | 768 | 722 | R-dagger_fnpeg status: Drive not in this notebook, ledger not run; R-bcppo_fnpeg status: Drive not in this notebook, ledger not run; R-ppo_hist status: Drive not in this notebook, ledger not run |
| v5 T06 | 1080 | 1080 |  |
| v5 T13 | 52 | 43 | D1 ci_lo_pp: Drive -3.84615, ledger -3.125; D1 ci_hi_pp: Drive 0.0, ledger -0.390625; D1 p_boot: Drive 0.1174, ledger 0.025 |
| v5 T13b | 70 | 70 |  |
| v5 T14 | 78 | 63 | A1 ci_lo_pp: Drive 21.87248, ledger 27.34375; A1 ci_hi_pp: Drive 53.07692, ledger 47.65625; A2 ci_lo_pp: Drive 13.28125, ledger 17.96875 |
| v5 T14b | 70 | 70 |  |
| v5 T08 | 50 | 50 |  |
| v5 T08b | 108 | 89 | Q3a \| pooled (pre-registered) ci_lo_pp: Drive -33.7, ledger -33.5; Q3a \| pooled (pre-registered) ci_hi_pp: Drive -27.6, ledger -27.800000000000004; Q3a \| load-feasible cases (4.5 g at constant bank) ci_lo_pp: Drive -3.07918, ledger -2.658788774002954 |
| v5 T11 | 50 | 50 |  |
| v2 closed_loop_summary | 180 | 180 |  |

### 3.3 Claims at a glance

The result column is each entry's first clause; the entry below gives the rest.

| study | id | claim | result | verdict |
|---|---|---|---|---|
| v1 | v1 | v1 flies as well as the classical controller (descriptive; no pre-registered criterion) | v1 vs classical within 25 km: mismatch 93.8% vs 87.5%, nominal 100.0% vs 100.0% | open |
| v2 | v2-1 | The JEPA codes do not collapse | recorded: min effective rank 19.0 / 64 (met True) | open |
| v2 | v2-2 | v2's gain comes from the model, not the wider data | v2 2.9/4.1 km vs v1-wide 13.1/41.9 km (200/300 s) | supported |
| v2 | v2-3 | v2 predicts the footprint better than the nominal physics model | v2 2.9/4.1 km vs 12.7/37.7 km | supported |
| v2 | v2-4 | v2 removes v1's dense-air bias | recorded: mean along-track v2 +0.2 km, v1 +1.1 km (met True) | open |
| v2 | v2-5 | v2 is robust in closed loop | v2 success 81% (worst truth); mismatch_high median v2 1.89 vs classical 1.07 km | contradicted |
| v2 | v2-6 | The ensemble's uncertainty is informative | recorded: Spearman rho 0.44; p90 no worse than no-unc. in 4/4 truths (met True); recomputed: p90 no worse than no-unc. in 4/4 truths (the ρ half, 0.44, cannot be checked) | open |
| v3 | C1 | v2 beats v1 at an equal planning budget (success@5km at 4.5 g) | success@5km +59.5 pp [+54.9, +63.9], holds in 5/5 seeds | supported |
| v3 | C2 | v2 beats the classical controller at 4.5 g (success@5km) | success@5km +54.1 pp [+48.9, +59.0], holds in 5/5 seeds; classical significantly better in: none | supported |
| v3 | C3 | The comparison is load-matched (v2 − classical mean peak g ≤ +0.5 g in every atmosphere) | v2 − classical mean peak g: nominal +0.50, thin ×0.88 +0.37, dense ×1.12 +0.56, ×0.78 / L/D ×0.80 +0.18 | contradicted |
| v3 | C4 | v2 reaches ≥ 90% success@5km on the feasible conditions of every atmosphere | nominal 99.0%, thin ×0.88 100.0%, dense ×1.12 98.4%, ×0.78 / L/D ×0.80 100.0% | supported |
| v3 | C5 | v2 is no worse on heating (median paired peak heat-rate and heat-load ratios ≤ 1.10) | peak heat rate ratio 0.986, heat load ratio 1.010 | supported |
| v3 | C6 | v2 is stable across seeds (success@5km range ≤ 10 pp in every atmosphere) | nominal 1.6 pp, thin ×0.88 0.0 pp, dense ×1.12 0.0 pp, ×0.78 / L/D ×0.80 0.0 pp | supported |
| v3 | C7 | The ensemble matters: v2's 5 members beat a single member (secondary) | v2 − single member success@5km -0.1 pp [-0.5, +0.0] | not supported |
| v3 | Bridge | v3 reproduces v2's first run (v2 at 8 g, seed 0, the 16 bridge cases: median miss within 1 km of v2's in every atmosphere) | nominal 1.23 vs 0.90 km, thin ×0.88 1.24 vs 1.29 km, dense ×1.12 1.76 vs 1.89 km, ×0.78 / L/D ×0.80 2.22 vs 2.42 km | supported |
| v4 | P1 | What the MPPI planner adds over classical guidance when both use nominal physics | success@5km -5.9 pp [-10.6, -1.3] pooled; nominal +45.9 [+33.1, +57.8], thin ×0.88 +17.5 [+7.5, +27.5], dense ×1.12 -84.4 [-91.9, -76.6], ×0.78 / L/D ×0.80 -2.5 [-8.4, +2.5] | estimate |
| v4 | P2 | v2's learned model, not the planner, carries the gain: v2 beats MPPI with nominal physics | success@5km +59.9 pp [+56.5, +63.2], holds in 5/5 seeds | supported |
| v4 | P5 | v2's learned corrections matter: v2 beats MPPI with v2's own physics prior | success@5km +71.0 pp [+67.2, +74.8], holds in 5/5 seeds | supported |
| v4 | P3 | v2's model is as good as the true physics for planning (within ±5 pp everywhere) | nominal +0.0 (90% [+0.0, +0.0]), thin ×0.88 -0.6 (90% [-1.9, +0.0]), dense ×1.12 -0.3 (90% [-1.9, +1.2]), ×0.78 / L/D ×0.80 -0.3 (90% [-1.2, +0.0]) | supported |
| v4 | P4 | Classical guidance suffers from its model: knowing true density and mass helps it | success@5km -5.1 pp [-7.8, -2.7]; nominal +0.0 [+0.0, +0.0], thin ×0.88 -12.5 [-21.9, -4.7], dense ×1.12 -3.1 [-7.8, +0.0], ×0.78 / L/D ×0.80 -4.7 [-10.9, +0.0] | contradicted |
| v4 | P6 | How the classical → v2 gap splits between planner and model | success5 @4.5g: planner -0.11 [-0.21, -0.02], model 1.11 [1.02, 1.21] | estimate |
| v4 | L1 | v2 at the matched load flies at classical's peak g (within +0.1 g in every atmosphere) | nominal -0.20 g, thin ×0.88 -0.25 g, dense ×1.12 -0.14 g, ×0.78 / L/D ×0.80 -0.26 g | supported |
| v4 | L2 | v2 beats classical at the same load | success@5km +52.8 pp [+47.3, +58.0], holds in 5/5 seeds; classical significantly better in: none | supported |
| v4 | L3 | What extra load buys v2 | matched: 3.48 g, 95.4%, log miss 0.65; 3.5g: 3.42 g, 93.5%, log miss 0.72; 4g: 3.71 g, 95.2%, log miss 0.62; 4.5g: 4.10 g, 96.6%, log miss 0.48; 8g: 5.65 g, 97.3%, log miss 0.35 | estimate |
| v4 | A1_inputs_v1 | Necessary: removing 'encoder inputs = v1's 10 features (no sin/cos bank, log a_D, measured aero)' from v2's recipe (R0) makes it miss more | log miss vs R0 +0.062 [-0.089, +0.201] (×1.06 geometric-mean miss), holds in 3/5 seeds | not supported |
| v4 | A1b_no_measured_aero | Necessary: removing 'no measured-aero inputs (cD_meas, cL_meas)' from v2's recipe (R0) makes it miss more | log miss vs R0 +0.171 [+0.028, +0.310] (×1.19 geometric-mean miss), holds in 4/5 seeds | not supported |
| v4 | A2_memory_35s | Necessary: removing 'encoder receptive field 120 s -> 35 s (band 3)' from v2's recipe (R0) makes it miss more | log miss vs R0 +0.003 [-0.059, +0.068] (×1.00 geometric-mean miss), holds in 2/5 seeds | not supported |
| v4 | A3_blind_prober | Necessary: removing 'prober sees the latent only, not the rollout's h and V' from v2's recipe (R0) makes it miss more | log miss vs R0 -0.099 [-0.227, +0.022] (×0.91 geometric-mean miss), holds in 2/5 seeds | not supported |
| v4 | A4_train_T24 | Necessary: removing 'v1's training horizons (stage 1 T = 24, stage 2 T = 16)' from v2's recipe (R0) makes it miss more | log miss vs R0 +0.377 [+0.243, +0.514] (×1.46 geometric-mean miss), holds in 5/5 seeds | supported |
| v4 | A5_sigreg_pooled | Necessary: removing 'v1's SIGReg: pooled over time, lambda 0.02' from v2's recipe (R0) makes it miss more | log miss vs R0 -0.008 [-0.101, +0.081] (×0.99 geometric-mean miss), holds in 2/5 seeds | not supported |
| v4 | A6_latent_32 | Necessary: removing 'latent 64 -> 32' from v2's recipe (R0) makes it miss more | log miss vs R0 +0.081 [+0.024, +0.139] (×1.08 geometric-mean miss), holds in 5/5 seeds | supported |
| v4 | A7a_size_250k | Necessary: removing 'about 250k parameters (widths scaled ~10x down)' from v2's recipe (R0) makes it miss more | log miss vs R0 +0.229 [+0.151, +0.300] (×1.26 geometric-mean miss), holds in 5/5 seeds | supported |
| v4 | A7b_size_33k | Necessary: removing 'about 33k parameters (v1's size)' from v2's recipe (R0) makes it miss more | log miss vs R0 +0.513 [+0.407, +0.642] (×1.67 geometric-mean miss), holds in 5/5 seeds | supported |
| v4 | A8_actions_v1 | Necessary: removing 'v1's action input: 7-command window, u / sigma_max only' from v2's recipe (R0) makes it miss more | log miss vs R0 +0.089 [-0.016, +0.196] (×1.09 geometric-mean miss), holds in 4/5 seeds | not supported |
| v4 | B1_v1_plus_inputs | Sufficient: adding 'v1 + the five v2 input features' to v1 makes it miss less | log miss vs v1 -0.127 [-0.308, +0.045], holds in 4/5 seeds; gap closed 0.08 [-0.03, 0.19] -> not sufficient on its own | not supported |
| v4 | B2_v1_plus_state_prober | Sufficient: adding 'v1's prober also sees the rollout's h and V' to v1 makes it miss less | log miss vs v1 -0.094 [-0.253, +0.067], holds in 3/5 seeds; gap closed 0.06 [-0.04, 0.15] -> not sufficient on its own | not supported |
| v4 | B3_v1_plus_memory_120s | Sufficient: adding 'v1's TCNs with a 120 s receptive field' to v1 makes it miss less | log miss vs v1 +0.209 [+0.077, +0.339], holds in 0/5 seeds; gap closed -0.13 [-0.23, -0.05] -> not sufficient on its own | contradicted |
| v4 | R0-check | Retraining v2's recipe reproduces v3's v2single (within ±3 pp per atmosphere) | nominal +0.0 pp, thin ×0.88 +0.0 pp, dense ×1.12 +0.0 pp, ×0.78 / L/D ×0.80 +0.0 pp | supported |
| v4 | M | Open-loop prediction error predicts closed-loop miss across the 15 models | Spearman rho +0.77 [+0.65, +0.89] over 15 models (open loop at 300 s, test split) | estimate |
| v4 | size | Model size matters: both smaller models miss more than R0 | A7a_size_250k log miss +0.229 [+0.151, +0.300] (×1.26 miss), success@5km 96.3% (-0.4 pp); A7b_size_33k log miss +0.513 [+0.407, +0.642] (×1.67 miss), success@5km 95.9% (-0.8 pp) | supported |
| v4 | case10 | Case 10 is a planner/model failure, not a test-set artefact (descriptive) | success@5km on the case: classical@own 100% of 4, mppi_nominal@4.5g 20% of 20, mppi_truth@4.5g 50% of 20, v2@4.5g 60% of 20, v2single@4.5g 65% of 20 | estimate |
| v4 | ensemble | The ensemble matters | log miss -0.039 [-0.135, +0.056]; success@5km -0.1 pp [-0.5, +0.0] | estimate |
| v5 | G1 | v2 beats FNPEG (Lu 2014) on success@5km at 4.5 g | success@5km -0.2 pp [-1.3, +0.9], holds in 3/5 seeds | not supported |
| v5 | G2 | v2 beats PredGuid (Bairstow 2006) on success@5km at 4.5 g | success@5km +20.9 pp [+17.0, +24.8], holds in 5/5 seeds | supported |
| v5 | G4 | v2 beats FNPEG at FNPEG's own realized load | success@5km -0.3 pp [-1.3, +0.6], holds in 2/5 seeds | not supported |
| v5 | G5 | v2's learned model beats explicit parameter estimation (MPPI + filtered physics) | success@5km +0.4 pp [+0.0, +1.2], holds in 4/5 seeds | not supported |
| v5 | G3 | The load comparison is valid (FNPEG ≤ 4.6 g; the matched v2 arm ≤ FNPEG + 0.1 g) | thin ×0.88: fnpeg 3.67 g, matched 3.46 g; dense ×1.12: fnpeg 3.95 g, matched 3.61 g; nominal: fnpeg 3.80 g, matched 3.50 g; ×0.78 / L/D ×0.80: fnpeg 3.64 g, matched 3.50 g | supported |
| v5 | G6 | The baselines are competent (gates V1-V4 pass) | gates V1 pass, V2 pass, V3 pass, V4 pass, S0 pass, E0 pass | supported |
| v5 | G7a | Exploratory variant of a baseline (no claim) | success@5km +0.0 pp [+0.0, +0.0] | estimate |
| v5 | G7b | Exploratory variant of a baseline (no claim) | success@5km +0.0 pp [-1.6, +1.6] | estimate |
| v5 | G7c | Exploratory variant of a baseline (no claim) | success@5km +0.0 pp [+0.0, +0.0] | estimate |
| v5 | G7d | Exploratory variant of a baseline (no claim) | success@5km +0.0 pp [+0.0, +0.0] | estimate |
| v5 | G7e | Exploratory variant of a baseline (no claim) | success@5km -0.2 pp [-1.3, +0.9] | estimate |
| v5 | J-mlp_direct | v2's recipe (R0) beats the E3 world model mlp_direct (it misses less) | mean paired log miss -0.467 [-0.558, -0.375] (miss ratio ×0.63), holds in 5/5 seeds | contradicted |
| v5 | J-gru_direct | v2's recipe (R0) beats the E3 world model gru_direct (it misses less) | mean paired log miss -0.101 [-0.300, +0.102] (miss ratio ×0.90), holds in 3/5 seeds | not supported |
| v5 | J-gru_pi | v2's recipe (R0) beats the E3 world model gru_pi (it misses less) | mean paired log miss +0.155 [+0.104, +0.205] (miss ratio ×1.17), holds in 5/5 seeds | supported |
| v5 | J-r0_nojepa | v2's recipe (R0) beats the E3 world model r0_nojepa (it misses less) | mean paired log miss +0.164 [+0.116, +0.210] (miss ratio ×1.18), holds in 5/5 seeds | supported |
| v5 | J-equiv | The JEPA objective does not matter: r0_nojepa equivalent to R0 (90% interval inside the margin) | 90% CI [+0.124, +0.202]: the JEPA objective matters (R0 better); seed-level t (5 seeds, 90%) [+0.144, +0.183] | contradicted |
| v5 | J-mech | Open-loop error predicts closed-loop miss across R0, v1 and the E3 models | ρ = +0.37 [-0.09, +0.37] | estimate |
| v5 | R-dagger_fnpeg | v2 beats the RL policy dagger_fnpeg | not run | open |
| v5 | R-bcppo_fnpeg | v2 beats the RL policy bcppo_fnpeg | not run | open |
| v5 | R-ppo_hist | v2 beats the RL policy ppo_hist | not run | open |
| v5 | R-imit | The imitation gap of DAgger behind its FNPEG expert | not run | open |
| v5 | R-gap | The RL policies' sim-to-sim gap | not run | open |
| v5 | Q1-classical | classical meets the ORB-1 accuracy requirement (P(miss ≤ 10 km), 90% lower bound ≥ 0.99865) | 1000 of 3000 cases flown, 33 beyond 10 km, LCB 0.95853 | contradicted |
| v5 | Q1-fnpeg | fnpeg meets the ORB-1 accuracy requirement (P(miss ≤ 10 km), 90% lower bound ≥ 0.99865) | 1000 of 3000 cases flown, 2 beyond 10 km, LCB 0.99469 | contradicted |
| v5 | Q1-mppi_filtered | mppi_filtered meets the ORB-1 accuracy requirement (P(miss ≤ 10 km), 90% lower bound ≥ 0.99865) | 1000 of 3000 cases flown, 334 beyond 10 km, LCB 0.64615 | contradicted |
| v5 | Q1-predguid | predguid meets the ORB-1 accuracy requirement (P(miss ≤ 10 km), 90% lower bound ≥ 0.99865) | 1000 of 3000 cases flown, 195 beyond 10 km, LCB 0.78800 | contradicted |
| v5 | Q1-v2single | v2single meets the ORB-1 accuracy requirement (P(miss ≤ 10 km), 90% lower bound ≥ 0.99865) | 1000 of 3000 cases flown, 329 beyond 10 km, LCB 0.65122 | contradicted |
| v5 | Q2-classical | classical's share of ORB-1 flights within the crew g-duration limits | 99.0% of flights compliant [98.2, 99.5] | estimate |
| v5 | Q2-fnpeg | fnpeg's share of ORB-1 flights within the crew g-duration limits | 97.2% of flights compliant [96.0, 98.1] | estimate |
| v5 | Q2-mppi_filtered | mppi_filtered's share of ORB-1 flights within the crew g-duration limits | 99.2% of flights compliant [98.4, 99.7] | estimate |
| v5 | Q2-predguid | predguid's share of ORB-1 flights within the crew g-duration limits | 99.7% of flights compliant [99.1, 99.9] | estimate |
| v5 | Q2-v2single | v2single's share of ORB-1 flights within the crew g-duration limits | 99.6% of flights compliant [99.0, 99.9] | estimate |
| v5 | Q3a | v2 beats FNPEG on ORB-1 block 1 | success@5km -30.6 pp [-33.7, -27.6] over 1000 cases (seeds, then cases within each seed, resampled); seed-level t (5 seeds) [-32.3, -28.9] | contradicted |
| v5 | Q3b | v2 beats PredGuid on ORB-1 block 1 | success@5km -9.4 pp [-11.6, -7.3] over 1000 cases (seeds, then cases within each seed, resampled); seed-level t (5 seeds) [-11.3, -7.5] | contradicted |
| v5 | Q3a-sens | Sensitivity analysis (no claim) | load-feasible cases (4.5 g at constant bank): -1.6 pp [-3.1, -0.4] (n 677) | estimate |
| v5 | Q3b-sens | Sensitivity analysis (no claim) | load-feasible cases (4.5 g at constant bank): -1.5 pp [-2.8, -0.4] (n 677) | estimate |
| v5 | D1 | v2 beats FNPEG under density shear (DS1) | success@5km -1.6 pp [-3.8, +0.0] over 64 cases (atmospheres averaged within a case) | not supported |
| v5 | D2 | v2 beats PredGuid under density shear (DS1) | success@5km -0.4 pp [-2.7, +1.6] over 64 cases (atmospheres averaged within a case) | not supported |
| v5 | D3 | Estimate (no claim) | success@5km -1.2 pp [-2.7, +0.0] over 64 cases (atmospheres averaged within a case) | estimate |
| v5 | D4 | Estimate (no claim) | success@5km +53.9 pp [+41.8, +66.9] over 64 cases (atmospheres averaged within a case) | estimate |
| v5 | D-shift | How much each arm loses under density shear | R0 -0.2 pp; classical +0.4 pp; fnpeg +1.6 pp; gru_direct +1.1 pp; gru_pi -2.0 pp; mlp_direct -2.4 pp; mppi_filtered +1.7 pp; predguid +21.5 pp; r0_nojepa +0.0 pp; v2single +0.2 pp | estimate |
| v5 | A1 | v2 beats FNPEG on the published Orion aerodynamics (AS1) | success@5km +37.5 pp [+21.9, +53.1] over 64 cases (vehicles averaged within a case); per vehicle {"bibb_ld": 39.06, "bibb_ld_cd": 35.94}; seed-level t (5 seeds) [+18.2, +56.4] | supported |
| v5 | A1-reach | Sensitivity analysis (no claim) | success@5km +40.0 pp [+23.7, +55.6] (120 of 120 reachable conditions flown by both); seed-level t (5 seeds) [+20.1, +59.1] | estimate |
| v5 | A2 | v2 beats PredGuid on the published Orion aerodynamics (AS1) | success@5km +28.9 pp [+13.3, +46.2] over 64 cases (vehicles averaged within a case); per vehicle {"bibb_ld": 29.69, "bibb_ld_cd": 28.12}; seed-level t (5 seeds) [+9.7, +47.6] | supported |
| v5 | A2-reach | Sensitivity analysis (no claim) | success@5km +30.8 pp [+14.4, +48.4] (120 of 120 reachable conditions flown by both); seed-level t (5 seeds) [+10.1, +50.9] | estimate |
| v5 | A3 | Estimate (no claim) | success@5km -13.3 pp [-28.1, +1.6] over 64 cases (vehicles averaged within a case); per vehicle {"bibb_ld": -10.94, "bibb_ld_cd": -15.62}; seed-level t (5 seeds) [-30.0, +3.5] | estimate |
| v5 | A4 | Estimate (no claim) | success@5km +43.8 pp [+29.0, +58.5] over 64 cases (vehicles averaged within a case); per vehicle {"bibb_ld": 43.75, "bibb_ld_cd": 43.75}; seed-level t (5 seeds) [+25.9, +61.0] | estimate |
| v5 | A-shift | How much each arm loses on the published Orion aerodynamics | R0 -55.3 pp; classical -51.6 pp; fnpeg -92.2 pp; gru_direct -37.3 pp; gru_pi -49.4 pp; mlp_direct -86.1 pp; mppi_filtered -40.5 pp; predguid -83.6 pp; r0_nojepa -34.1 pp; v2single -53.8 pp | estimate |
| v5 | T15 | The pre-registered answer to 'Is JEPA needed?' (T15) | A learned model is needed there; then Q-C decides whether the JEPA objective is; The JEPA objective is needed | estimate |
| v5 | T15-not_needed | Not needed: a classical law or a physics planner with filters does as well | not met: G1: not met, D1: not met, A1: met, G5: not met | not supported |
| v5 | T15-learned_needed | A learned model is needed there; then Q-C decides whether the JEPA objective is | met: D1: not met, A1: met, G5: not met | supported |
| v5 | T15-jepa_needed | The JEPA objective is needed | met: J-r0_nojepa: met | supported |
| v5 | T15-jepa_not_needed | The JEPA objective is not needed (the architecture and data do the work) | not met: J-equiv: not met | not supported |
| v5 | T15-inconclusive | Inconclusive (as v5_plan.md 8.2 says) | not met: J-r0_nojepa: met, J-equiv: not met | not supported |
| v5 | T15-decoder_not_needed | Even the physics-informed decoder is not needed | not met: J-mlp_direct: not met, J-gru_direct: not met, J-gru_pi: met | not supported |
| v5 | E3-lr | Each E3 arm's learning rate, chosen by pilot (descriptive) | every arm chose the top of {x0.3, x1, x3} | estimate |
| v5 | E3-AS1 | R0 against each E3 world model on AS1 (estimate, no claim) | mlp_direct: success@5km +30.47 [+18.46, +42.31] (R0 42.19%, mlp_direct 11.72%), log miss -1.085 [-1.406, -0.763] (128 of 128 paired flights) | estimate |
| v5 | E3-DS1 | R0 against each E3 world model on DS1 (estimate, no claim) | mlp_direct: success@5km +2.34 [-0.40, +5.08] (R0 96.48%, mlp_direct 94.14%), log miss -0.371 [-0.535, -0.225] (256 of 256 paired flights) | estimate |
| v5 | RQ5 | v2's planner fits the decision budget (descriptive) | median ms per decision on the GPU (cuda): mppi_filtered 1590; v2single 210; mlp_direct 258; gru_direct 41; gru_pi 213; r0_nojepa 211 | estimate |
| v5 | legacy | The legacy RL policies are not competitive (descriptive) | within 25 km, by suite: bc_orion_entry_v1 A256 6.6%, HELD256 15.6%; ppo_ft_from_bc_v1_final A256 0.0%, HELD256 0.0%; ppo_orion_entry_final A256 0.4%, HELD256 0.0%; ppo_orion_entry_v3_final A256 0.4%, HELD256 1.2%; ppo_orion_entry_v4_diag_final A256 0.0%, HELD256 0.0% | estimate |
| v6 | v5x.staged.A256 | A256: r0_staged ≈ r0_nojepa, worse than R0, so the stage-1 objective with its stage-1 training gives the precision (plan_v6 section 4, row 1, read by the gap closed: section 8.3) | r0_staged stays near r0_nojepa, worse than R0: it recovers less than half of R0's edge (gap closed -0.08 [-0.48, +0.15]) | supported |
| v6 | v5x.staged.AS1 | AS1: r0_staged lands like r0_nojepa (high), so the stage-1 objective with its stage-1 training causes the brittleness (plan_v6 section 4, row 4, read by the gap closed on success@5km) | r0_staged lands like r0_nojepa (high): it closes less than half of the landing gap (gap closed -0.04 [-0.62, +0.40]) | supported |
| v6 | v5x.staged.other | Part A's other views: DS1 (density shear) on log miss and landing, AS1 on log miss | DS1 (log miss): edge r0_nojepa − R0 +0.091 [-0.099, +0.289] (3/5), r0_staged − R0 +0.194 [+0.043, +0.373] (5/5), gap closed -1.14 [-15.66, +15.59] | estimate |
| v6 | v6.gsweep | the edge holds at every limit from 3.5 to 8 g and does not depend on it (plan_v6 section 4b, row 1: the interaction's CI covers 0, and the edge is above 0 at every limit) | the interaction is not decided, or the edge does not hold at every limit (the study's reading: inconclusive) | not supported |
| v6 | v6.gsweep.constraints | Did the limit change how the planner flies (and is 3.5 g a floor for every controller)? | R0 3.5 g: success 93.3%, mean peak g 3.42, over limit + 0.1 g 13.7% | estimate |
| v6 | v6.heat | Recomputed under each flight's true density, does peak heat rate or heat load change between the JEPA and no-JEPA arms (and r0_staged)? | median paired ratios 0.9998 to 1.0013 across 12 comparisons | estimate |
| v6 | v6.horizon | the edge is front-loaded: at the primary level (the shortest valid, non-floor L) κ(L) > 0 with its CI excluding 0 in 4 of 5 seeds (plan_v6 section 4d, after section 8.5's dilution correction) | kappa > 0 at L = 6, CI excludes 0, 4 of 5 seeds: +1.011 [+0.668, +1.629] | supported |
| v6 | v6.horizon.noblind | no level plans blind: the share of blind decisions stays at L = 0's + 1 pp (gate 4) | blind decisions 0 of 1,515,502; no-cross sample share 0.61% to 0.70%; mean planning time per decision 142 to 207 ms | supported |
| v6 | v6.horizon.secondary | Each learned model's gain over physics alone at each level (secondary arms gru_direct and r0_staged included) | R0 at L=6 +0.088 [+0.043, +0.138] | open |
| v6 | v6.horizon.mechanism | Does a model that predicts the state better at lookahead L also plan better at L? | L = 6: ρ = -0.41 over 20 model-seeds; L = 24: ρ = -0.79 over 20 model-seeds; L = 48: ρ = -0.47 over 15 model-seeds (a negative ρ: larger open-loop error went with lower closed-loop miss) | estimate |
| v6 | v6.openloop | How far off is each model's predicted drogue point, from entry and from the last ttg seconds? | R0: from entry 9.26 km, last 240 s 3.29 km, last 30 s 0.05 km | estimate |
| v6 | v6.gates | every phase 1 gate passes before any study flight | G1 pass (2026-12-01 12:19:21 UTC, 3e68df8515) | supported |
| v6 | v6.power | Before the flights: what can 5 seeds detect, and is part D's κ identifiable? | current edge Δ(full), log miss: 0.164 | estimate |
| v6 | v6.flights | every planned flight is on Drive | missing or partial: phase 7 A256 r0_staged@L48 4.5g: 0 of 1280 | open |
| legacy RL | legacy-eval | The legacy RL policies are far behind the classical baseline (descriptive) | within 25 km: classical predictor-corrector 99.9%, behaviour clone 14.8%, PPO fine-tuned from the clone 0.0%, PPO with the safety shield 0.0% | estimate |

### 3.4 Entries

#### v1

**v1: v1 flies as well as the classical controller (descriptive; no pre-registered criterion)**

Verdict **open** (status: no records). Experiment: v1 closed loop (exploratory).

- Question: How does v1 (JEPA world model + MPPI) fly against the classical controller and the prediction-only planner? (no pre-registered criterion)
- Design: the executed notebook (git origin/jepa-variant): 16 held-out cases × 2 conditions (mismatch, nominal), 1 seed; success = the simulator's 25 km radius; summary statistics only (no intervals)
- Data on Drive: printed summary only (closed loop: 92 episodes); no per-flight records were saved for the learned arms
- Result: v1 (jepa) vs classical, success within 25 km, median and p90 miss: mismatch 93.75% vs 87.50%, median 5.07 vs 3.85 km, p90 11.65 vs 23.81 km / nominal 100.00% vs 100.00%, median 1.69 vs 2.24 km, p90 4.67 vs 6.89 km; the prediction-only planner (pred) vs classical: mismatch 81.25% vs 87.50%, median 10.21 vs 3.85 km, p90 45.02 vs 23.81 km / nominal 87.50% vs 100.00%, median 13.09 vs 2.24 km, p90 34.10 vs 6.89 km
- Checked against Drive: v1's printed classical rows equal v2's closed_loop_summary.csv classical rows in every column on 2 conditions (the same classical flights)
- Source: git origin/jepa-variant:StochasticEntrySim/jepa_runs/full/ReEntryAI_JEPA_full_executed.ipynb (cell outputs)
- Caveats: Not recomputable: the notebook saved no per-flight records for v1 or pred, so the numbers cannot be checked or given intervals. 16 cases and 1 seed. Success is at 25 km, not the 5 km used from v3 on. The v1 arms in v2's and v3's folders are those studies' own re-runs of a v1 model.

#### v2

**v2-1: The JEPA codes do not collapse**

Verdict **open** (status: no records). Experiment: v2 decision criteria (v2 PLAN 11.5).

- Question: Did the codes stay healthy? (no collapse: every member's effective rank > 16 of 64)
- Design: jepa/build_notebook_v2.py section 9 (rules fixed before the full run, PLAN.md section 11.5)
- Data on Drive: none on Drive (the effective ranks (model health) were not saved)
- Result: recorded: min effective rank 19.0 / 64 (met True)
- Checked against Drive: decision_criteria.csv only (nothing to recompute from)
- Source: ReEntryAI_jepa_v2/full/decision_criteria.csv; jepa/build_notebook_v2.py section 9 (rules fixed before the full run, PLAN.md section 11.5)
- Caveats: No interval: 16 cases and 1 seed; v2 is exploratory (before pre-registration). Not recomputable: the effective ranks (model health) were not saved.

**v2-2: v2's gain comes from the model, not the wider data**

Verdict **supported** (status: met). Experiment: v2 decision criteria (v2 PLAN 11.5).

- Question: Is it the model, not just the data? (v2's median footprint error < v1-wide's at 200 and 300 s to go, wide test set)
- Design: jepa/build_notebook_v2.py section 9 (rules fixed before the full run, PLAN.md section 11.5); open loop: median footprint error on the wide test set by time to go
- Data on Drive: full/footprint_wide_test.csv
- Result: v2 2.9/4.1 km vs v1-wide 13.1/41.9 km (200/300 s)
- Checked against Drive: equal to decision_criteria.csv (text and verdict)
- Source: ReEntryAI_jepa_v2/full/footprint_wide_test.csv; jepa/build_notebook_v2.py section 9 (rules fixed before the full run, PLAN.md section 11.5)
- Caveats: No interval: 16 cases and 1 seed; v2 is exploratory (before pre-registration).

**v2-3: v2 predicts the footprint better than the nominal physics model**

Verdict **supported** (status: met). Experiment: v2 decision criteria (v2 PLAN 11.5).

- Question: Does v2 beat the classical predictor's model? (v2 < physics-nominal at 200 and 300 s)
- Design: jepa/build_notebook_v2.py section 9 (rules fixed before the full run, PLAN.md section 11.5); open loop: median footprint error on the wide test set by time to go
- Data on Drive: full/footprint_wide_test.csv
- Result: v2 2.9/4.1 km vs 12.7/37.7 km
- Checked against Drive: equal to decision_criteria.csv (text and verdict)
- Source: ReEntryAI_jepa_v2/full/footprint_wide_test.csv; jepa/build_notebook_v2.py section 9 (rules fixed before the full run, PLAN.md section 11.5)
- Caveats: No interval: 16 cases and 1 seed; v2 is exploratory (before pre-registration).

**v2-4: v2 removes v1's dense-air bias**

Verdict **open** (status: no records). Experiment: v2 decision criteria (v2 PLAN 11.5).

- Question: Is the dense-air bias gone? (truth density/mass > 1.15: |mean along-track error| at 200 s < 2 km and < v1's)
- Design: jepa/build_notebook_v2.py section 9 (rules fixed before the full run, PLAN.md section 11.5)
- Data on Drive: none on Drive (the per-point along-track errors were not saved)
- Result: recorded: mean along-track v2 +0.2 km, v1 +1.1 km (met True)
- Checked against Drive: decision_criteria.csv only (nothing to recompute from)
- Source: ReEntryAI_jepa_v2/full/decision_criteria.csv; jepa/build_notebook_v2.py section 9 (rules fixed before the full run, PLAN.md section 11.5)
- Caveats: No interval: 16 cases and 1 seed; v2 is exploratory (before pre-registration). Not recomputable: the per-point along-track errors were not saved.

**v2-5: v2 is robust in closed loop**

Verdict **contradicted** (status: not met). Experiment: v2 decision criteria (v2 PLAN 11.5).

- Question: Is the closed loop robust? (v2 success ≥ 95% under all four truths, and median miss ≤ classical's under mismatch_high)
- Design: jepa/build_notebook_v2.py section 9 (rules fixed before the full run, PLAN.md section 11.5); closed loop: 16 cases × 4 truths, 1 seed, success = 25 km radius
- Data on Drive: full/closed_loop.csv
- Result: v2 success 81% (worst truth); mismatch_high median v2 1.89 vs classical 1.07 km
- Checked against Drive: equal to decision_criteria.csv (text and verdict)
- Source: ReEntryAI_jepa_v2/full/closed_loop.csv; jepa/build_notebook_v2.py section 9 (rules fixed before the full run, PLAN.md section 11.5)
- Caveats: No interval: 16 cases and 1 seed; v2 is exploratory (before pre-registration). Success is the 25 km radius (the data bracket it: largest successful miss 24.47 km, smallest failed miss 25.15 km). v3 asked the closed-loop question again at scale, with seeds and intervals, at a 4.5 g load (entries v3 C2, C3); v4 decomposed the gap to classical (entries v4 P1-P6).

**v2-6: The ensemble's uncertainty is informative**

Verdict **open** (status: no records). Experiment: v2 decision criteria (v2 PLAN 11.5).

- Question: Is the uncertainty informative? (spread-error Spearman ρ > 0.4 at 200 s, and v2's p90 miss ≤ v2 without uncertainty's under ≥ 3 of 4 truths)
- Design: jepa/build_notebook_v2.py section 9 (rules fixed before the full run, PLAN.md section 11.5); closed loop: 16 cases × 4 truths, 1 seed, success = 25 km radius
- Data on Drive: full/closed_loop.csv
- Result: recorded: Spearman rho 0.44; p90 no worse than no-unc. in 4/4 truths (met True); recomputed: p90 no worse than no-unc. in 4/4 truths (the ρ half, 0.44, cannot be checked)
- Checked against Drive: p90 half: 4/4 recomputed, equal to decision_criteria.csv's 4/4; ρ half: decision_criteria.csv only
- Source: ReEntryAI_jepa_v2/full/closed_loop.csv; jepa/build_notebook_v2.py section 9 (rules fixed before the full run, PLAN.md section 11.5)
- Caveats: No interval: 16 cases and 1 seed; v2 is exploratory (before pre-registration). Success is the 25 km radius (the data bracket it: largest successful miss 24.47 km, smallest failed miss 25.15 km). Not recomputable: the spread-error calibration was not saved: ρ is taken from decision_criteria.csv.

#### v3

**v3 C1: v2 beats v1 at an equal planning budget (success@5km at 4.5 g)**

Verdict **supported** (status: met). Experiment: v3 confirmatory study (v3 section 8.2).

- Question: Is v2 better than v1 at an equal budget?
- Design: v2 − v1, success@5km (pp) at 4.5 g, 64 cases × 4 atmospheres, seeds [0, 1, 2, 3, 4]; paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; random seed 17 pooled, 18-21 per atmosphere); met: > 0 with the 95% interval above 0, holds in ≥ n−1 seeds (per-seed McNemar), Holm p < 0.05 over C1, C2, C7
- Data on Drive: 1,280 flights of v2, 1,280 of v1
- Result: success@5km +59.5 pp [+54.9, +63.9], holds in 5/5 seeds (p = 0.0001, Holm p = 0.0003, seeds holding 5/5)
- Checked against Drive: T05 C1: 5 of 5 cells equal; T03 v2 | v1 | success5 | all: 4 of 4 cells equal
- Source: v3 04_flights/flights.csv (= the result JSONs); configs/v3_testset.csv at f0094aa6 (feasibility); analyze_v3 at f0094aa6 (hboot, criteria); Drive tables T03, T04, T05
- Caveats: Learned arms at 4.5 g, MPPI repetition 0; classical flown once per condition and repeated over seeds. The test set's feasibility flags come from the frozen commit's configs/v3_testset.csv, identical to Drive's 01_testset/v3_testset.csv. Seed-level t-test (5 seeds; a post-freeze check, the v5 audit's A1, not v3's plan): [+55.3, +63.8], agrees with the bootstrap. Median miss -6.37 km [-7.75, -5.38]. P90 miss -49.43 km [-64.80, -38.25].

**v3 C2: v2 beats the classical controller at 4.5 g (success@5km)**

Verdict **supported** (status: met). Experiment: v3 confirmatory study (v3 section 8.2).

- Question: Does v2 beat the classical controller?
- Design: v2 − classical, success@5km (pp) at 4.5 g, 64 cases × 4 atmospheres, seeds [0, 1, 2, 3, 4]; paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; random seed 17 pooled, 18-21 per atmosphere); met: > 0 with the 95% interval above 0, holds in ≥ n−1 seeds (per-seed McNemar), classical not significantly better in any atmosphere, Holm p < 0.05 over C1, C2, C7
- Data on Drive: 1,280 flights of v2, 256 of classical
- Result: success@5km +54.1 pp [+48.9, +59.0], holds in 5/5 seeds; classical significantly better in: none (p = 0.0001, Holm p = 0.0003, seeds holding 5/5)
- Checked against Drive: T05 C2: 5 of 5 cells equal; T03 v2 | classical | success5 | all: 4 of 4 cells equal
- Source: v3 04_flights/flights.csv (= the result JSONs); configs/v3_testset.csv at f0094aa6 (feasibility); analyze_v3 at f0094aa6 (hboot, criteria); Drive tables T03, T04, T05
- Caveats: Learned arms at 4.5 g, MPPI repetition 0; classical flown once per condition and repeated over seeds. The test set's feasibility flags come from the frozen commit's configs/v3_testset.csv, identical to Drive's 01_testset/v3_testset.csv. Seed-level t-test (5 seeds; a post-freeze check, the v5 audit's A1, not v3's plan): [+53.8, +54.3], agrees with the bootstrap. Median miss -6.00 km [-7.63, -3.99]. P90 miss -23.14 km [-27.54, -21.42]. C3 is not met: v2's mean peak g exceeds classical's by more than the 0.5 g allowed in nominal +0.50 g, dense ×1.12 +0.56 g, so C2 compares the two at unequal loads; v4's L1 and L2 repeat it at a matched load.

**v3 C3: The comparison is load-matched (v2 − classical mean peak g ≤ +0.5 g in every atmosphere)**

Verdict **contradicted** (status: not met). Experiment: v3 confirmatory study (v3 section 8.2).

- Question: Is the comparison really load-matched?
- Design: mean peak g of v2 at 4.5 g minus classical's, per atmosphere; met when ≤ +0.5 g in all four
- Data on Drive: 1,280 v2 flights, 256 classical
- Result: v2 − classical mean peak g: nominal +0.50, thin ×0.88 +0.37, dense ×1.12 +0.56, ×0.78 / L/D ×0.80 +0.18
- Checked against Drive: T05 C3: 5 of 5 cells equal
- Source: v3 04_flights/flights.csv (= the result JSONs); configs/v3_testset.csv at f0094aa6 (feasibility); analyze_v3 at f0094aa6 (hboot, criteria); Drive tables T03, T04, T05
- Caveats: Learned arms at 4.5 g, MPPI repetition 0; classical flown once per condition and repeated over seeds. The test set's feasibility flags come from the frozen commit's configs/v3_testset.csv, identical to Drive's 01_testset/v3_testset.csv.

**v3 C4: v2 reaches ≥ 90% success@5km on the feasible conditions of every atmosphere**

Verdict **supported** (status: met). Experiment: v3 confirmatory study (v3 section 8.2).

- Question: Does v2 reach the goal (≥ 90% within 5 km, feasible conditions)?
- Design: v2's success@5km on the conditions whose target is inside the conservative 4.5 g footprint (feasible_&lt;atmosphere> in the frozen test set), per atmosphere, pooled over seeds; met when ≥ 90% in all four
- Data on Drive: 1,235 feasible v2 flights of 1,280
- Result: nominal 99.0%, thin ×0.88 100.0%, dense ×1.12 98.4%, ×0.78 / L/D ×0.80 100.0%
- Checked against Drive: T05 C4: 5 of 5 cells equal
- Source: v3 04_flights/flights.csv (= the result JSONs); configs/v3_testset.csv at f0094aa6 (feasibility); analyze_v3 at f0094aa6 (hboot, criteria); Drive tables T03, T04, T05
- Caveats: Learned arms at 4.5 g, MPPI repetition 0; classical flown once per condition and repeated over seeds. The test set's feasibility flags come from the frozen commit's configs/v3_testset.csv, identical to Drive's 01_testset/v3_testset.csv.

**v3 C5: v2 is no worse on heating (median paired peak heat-rate and heat-load ratios ≤ 1.10)**

Verdict **supported** (status: met). Experiment: v3 confirmatory study (v3 section 8.2).

- Question: Is v2 no worse on heating (median paired ratio ≤ 1.10)?
- Design: median over v2's flights of the paired ratios v2 / classical (same case and atmosphere) of peak heat rate and of heat load; met when both ≤ 1.10
- Data on Drive: 1,280 v2 flights paired with classical's
- Result: peak heat rate ratio 0.986, heat load ratio 1.010
- Checked against Drive: T05 C5: 5 of 5 cells equal
- Source: v3 04_flights/flights.csv (= the result JSONs); configs/v3_testset.csv at f0094aa6 (feasibility); analyze_v3 at f0094aa6 (hboot, criteria); Drive tables T03, T04, T05
- Caveats: Learned arms at 4.5 g, MPPI repetition 0; classical flown once per condition and repeated over seeds. The test set's feasibility flags come from the frozen commit's configs/v3_testset.csv, identical to Drive's 01_testset/v3_testset.csv.

**v3 C6: v2 is stable across seeds (success@5km range ≤ 10 pp in every atmosphere)**

Verdict **supported** (status: met). Experiment: v3 confirmatory study (v3 section 8.2).

- Question: Is v2 stable across seeds (success@5km range ≤ 10 pp)?
- Design: per atmosphere, the range over seeds of v2's success@5km; met when ≤ 10 pp in all four
- Data on Drive: v2, 5 seeds
- Result: nominal 1.6 pp, thin ×0.88 0.0 pp, dense ×1.12 0.0 pp, ×0.78 / L/D ×0.80 0.0 pp
- Checked against Drive: T05 C6: 5 of 5 cells equal
- Source: v3 04_flights/flights.csv (= the result JSONs); configs/v3_testset.csv at f0094aa6 (feasibility); analyze_v3 at f0094aa6 (hboot, criteria); Drive tables T03, T04, T05
- Caveats: Learned arms at 4.5 g, MPPI repetition 0; classical flown once per condition and repeated over seeds. The test set's feasibility flags come from the frozen commit's configs/v3_testset.csv, identical to Drive's 01_testset/v3_testset.csv.

**v3 C7: The ensemble matters: v2's 5 members beat a single member (secondary)**

Verdict **not supported** (status: not met). Experiment: v3 confirmatory study (v3 section 8.2).

- Question: Does the ensemble matter (secondary)?
- Design: v2 − v2single, success@5km (pp) at 4.5 g, 64 cases × 4 atmospheres, seeds [0, 1, 2, 3, 4]; paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; random seed 17 pooled, 18-21 per atmosphere); met: > 0 with the 95% interval above 0, Holm p < 0.05 over C1, C2, C7
- Data on Drive: 1,280 flights of v2, 1,280 of v2single
- Result: v2 − single member success@5km -0.1 pp [-0.5, +0.0] (p = 1, Holm p = 1)
- Checked against Drive: T05 C7: 5 of 5 cells equal; T03 v2 | v2single | success5 | all: 4 of 4 cells equal
- Source: v3 04_flights/flights.csv (= the result JSONs); configs/v3_testset.csv at f0094aa6 (feasibility); analyze_v3 at f0094aa6 (hboot, criteria); Drive tables T03, T04, T05
- Caveats: Learned arms at 4.5 g, MPPI repetition 0; classical flown once per condition and repeated over seeds. The test set's feasibility flags come from the frozen commit's configs/v3_testset.csv, identical to Drive's 01_testset/v3_testset.csv. Seed-level t-test (5 seeds; a post-freeze check, the v5 audit's A1, not v3's plan): [-0.3, +0.1], agrees with the bootstrap. Median miss -0.16 km [-0.33, -0.01]. P90 miss -0.34 km [-0.57, -0.05].

**v3 Bridge: v3 reproduces v2's first run (v2 at 8 g, seed 0, the 16 bridge cases: median miss within 1 km of v2's in every atmosphere)**

Verdict **supported** (status: met). Experiment: v3 confirmatory study (v3 section 8.2).

- Question: Does v3 reproduce v2's first run (seed 0, 8 g, 16 bridge cases)?
- Design: v2 at 8 g, seed 0, cases 0-15 (the frozen test set's 'bridge' set, v2's 16 cases): median miss per atmosphere against v2's first run (nominal 0.90, thin ×0.88 1.29, dense ×1.12 1.89, ×0.78 / L/D ×0.80 2.42 km, analyze_v3.BRIDGE_REF_MEDIAN_KM); met when within 1.0 km in all four
- Data on Drive: 64 v2 flights at 8 g
- Result: nominal 1.23 vs 0.90 km, thin ×0.88 1.24 vs 1.29 km, dense ×1.12 1.76 vs 1.89 km, ×0.78 / L/D ×0.80 2.22 vs 2.42 km
- Checked against Drive: T05 Bridge: 5 of 5 cells equal
- Source: v3 04_flights/flights.csv (= the result JSONs); configs/v3_testset.csv at f0094aa6 (feasibility); analyze_v3 at f0094aa6 (hboot, criteria); Drive tables T03, T04, T05
- Caveats: Learned arms at 4.5 g, MPPI repetition 0; classical flown once per condition and repeated over seeds. The test set's feasibility flags come from the frozen commit's configs/v3_testset.csv, identical to Drive's 01_testset/v3_testset.csv. The reference medians are typed into analyze_v3; all four equal v2's closed_loop_summary.csv (v2 rows, 2 decimals).

#### v4

**v4 P1: What the MPPI planner adds over classical guidance when both use nominal physics**

Verdict **estimate** (status: estimate). Experiment: gap decomposition (RQ1).

- Question: How much does the planner add? (MPPI + nominal physics − classical)
- Design: MPPI + nominal physics − classical, success@5km in pp, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4] (deterministic arms flown once, repeated over seeds); paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream = crc32 of the comparison key and atmosphere), stream 'P1|('mppi_nominal', '4.5g')|('classical', 'own')|success5'; per-seed McNemar tests; estimate (no pass/fail)
- Data on Drive: 1280 of 1280 flights of A, 256 of B
- Result: success@5km -5.9 pp [-10.6, -1.3] pooled; nominal +45.9 [+33.1, +57.8], thin ×0.88 +17.5 [+7.5, +27.5], dense ×1.12 -84.4 [-91.9, -76.6], ×0.78 / L/D ×0.80 -2.5 [-8.4, +2.5]
- Checked against Drive: T05 P1: 10 of 10 cells equal; T04 P1 | success5 | all: 12 of 12 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 P2: v2's learned model, not the planner, carries the gain: v2 beats MPPI with nominal physics**

Verdict **supported** (status: met). Experiment: gap decomposition (RQ1).

- Question: Does the learned model add beyond the planner? (v2 − MPPI + nominal physics)
- Design: v2 ensemble − MPPI + nominal physics, success@5km in pp, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4] (deterministic arms flown once, repeated over seeds); paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream = crc32 of the comparison key and atmosphere), stream 'P2|('v2', '4.5g')|('mppi_nominal', '4.5g')|success5'; per-seed McNemar tests; met: > 0, 95% interval above 0, same sign in ≥ n−1 seeds, Holm p < 0.05 in RQ1 (P2, P4, P5)
- Data on Drive: 1280 of 1280 flights of A, 1280 of B
- Result: success@5km +59.9 pp [+56.5, +63.2], holds in 5/5 seeds (p = 0.0001, Holm p = 0.0003, seeds holding 5/5)
- Checked against Drive: T05 P2: 10 of 10 cells equal; T04 P2 | success5 | all: 12 of 12 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 P5: v2's learned corrections matter: v2 beats MPPI with v2's own physics prior**

Verdict **supported** (status: met). Experiment: gap decomposition (RQ1).

- Question: Do the learned corrections matter? (v2 − MPPI + v2's physics prior)
- Design: v2 ensemble − MPPI + v2's physics prior, success@5km in pp, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4] (deterministic arms flown once, repeated over seeds); paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream = crc32 of the comparison key and atmosphere), stream 'P5|('v2', '4.5g')|('mppi_prior', '4.5g')|success5'; per-seed McNemar tests; met: > 0, 95% interval above 0, same sign in ≥ n−1 seeds, Holm p < 0.05 in RQ1 (P2, P4, P5)
- Data on Drive: 1280 of 1280 flights of A, 1280 of B
- Result: success@5km +71.0 pp [+67.2, +74.8], holds in 5/5 seeds (p = 0.0001, Holm p = 0.0003, seeds holding 5/5)
- Checked against Drive: T05 P5: 10 of 10 cells equal; T04 P5 | success5 | all: 12 of 12 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 P3: v2's model is as good as the true physics for planning (within ±5 pp everywhere)**

Verdict **supported** (status: met). Experiment: gap decomposition (RQ1).

- Question: Is v2's model close to a perfect one? (MPPI + true physics − v2, equivalent within ±5 pp)
- Design: MPPI + true physics − v2 ensemble, success@5km in pp, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4] (deterministic arms flown once, repeated over seeds); paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream = crc32 of the comparison key and atmosphere), stream 'P3|('mppi_truth', '4.5g')|('v2', '4.5g')|success5'; per-seed McNemar tests; met: every atmosphere's 90% interval inside ±5 pp (equivalence)
- Data on Drive: 1280 of 1280 flights of A, 1280 of B
- Result: nominal +0.0 (90% [+0.0, +0.0]), thin ×0.88 -0.6 (90% [-1.9, +0.0]), dense ×1.12 -0.3 (90% [-1.9, +1.2]), ×0.78 / L/D ×0.80 -0.3 (90% [-1.2, +0.0])
- Checked against Drive: T05 P3: 10 of 10 cells equal; T04 P3 | success5 | all: 12 of 12 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 P4: Classical guidance suffers from its model: knowing true density and mass helps it**

Verdict **contradicted** (status: not met). Experiment: gap decomposition (RQ1).

- Question: Does the classical controller suffer from its model? (knowing true density & mass − classical; a lower bound: its predictor keeps the nominal L/D)
- Design: classical, knows density & mass − classical, success@5km in pp, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4] (deterministic arms flown once, repeated over seeds); paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream = crc32 of the comparison key and atmosphere), stream 'P4|('classical_oracle', 'own')|('classical', 'own')|success5'; per-seed McNemar tests; met: > 0 with the 95% interval above 0, Holm p < 0.05 in RQ1 (P2, P4, P5)
- Data on Drive: 256 of 256 flights of A, 256 of B
- Result: success@5km -5.1 pp [-7.8, -2.7]; nominal +0.0 [+0.0, +0.0], thin ×0.88 -12.5 [-21.9, -4.7], dense ×1.12 -3.1 [-7.8, +0.0], ×0.78 / L/D ×0.80 -4.7 [-10.9, +0.0] (p = 0.0001, Holm p = 0.0003)
- Checked against Drive: T05 P4: 10 of 10 cells equal; T04 P4 | success5 | all: 12 of 12 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 P6: How the classical → v2 gap splits between planner and model**

Verdict **estimate** (status: estimate). Experiment: gap decomposition (RQ1).

- Question: Decomposition: planner and model shares of the classical → v2 gap
- Design: T06: the classical → v2 gap at 4.5 g and at the matched load, split into planner (MPPI + nominal physics − classical) and model (v2 − MPPI + nominal physics); shares with intervals from one shared resample stream per load and metric ('gap|&lt;load>|&lt;metric>'), 10,000 resamples
- Data on Drive: v2, MPPI + nominal physics, classical: 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4]
- Result: success5 @4.5g: planner -0.11 [-0.21, -0.02], model 1.11 [1.02, 1.21]; log_miss @4.5g: planner -0.12 [-0.21, -0.04], model 1.12 [1.04, 1.21]; success5 @matched: planner 0.02 [-0.09, 0.12], model 0.98 [0.88, 1.09]; log_miss @matched: planner 0.01 [-0.09, 0.10], model 0.99 [0.90, 1.09]
- Checked against Drive: T05 P6: 10 of 10 cells equal; T06: in the reproduction gate (340 of 340 cells equal)
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 L1: v2 at the matched load flies at classical's peak g (within +0.1 g in every atmosphere)**

Verdict **supported** (status: met). Experiment: load curve (RQ2).

- Question: Is the matched arm really matched? (v2@matched mean peak g ≤ classical's + 0.1 g)
- Design: L1: mean peak g of v2 at the matched limit (classical's own peak g per condition) minus classical's, per atmosphere; met when ≤ +0.1 g in all four
- Data on Drive: 5,376 v2 flights over 5 loads
- Result: nominal -0.20 g, thin ×0.88 -0.25 g, dense ×1.12 -0.14 g, ×0.78 / L/D ×0.80 -0.26 g
- Checked against Drive: T05 L1: 10 of 10 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 L2: v2 beats classical at the same load**

Verdict **supported** (status: met). Experiment: load curve (RQ2).

- Question: Does v2 beat classical at matched load? (v2@matched − classical)
- Design: v2 ensemble @matched − classical, success@5km in pp, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4] (deterministic arms flown once, repeated over seeds); paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream = crc32 of the comparison key and atmosphere), stream 'total@matched|('v2', 'matched')|('classical', 'own')|success5'; per-seed McNemar tests; met: > 0, 95% interval above 0, same sign in ≥ n−1 seeds, classical not significantly better in any atmosphere, Holm p < 0.05 (RQ2); valid only if L1 holds
- Data on Drive: 1280 of 1280 flights of A, 256 of B
- Result: success@5km +52.8 pp [+47.3, +58.0], holds in 5/5 seeds; classical significantly better in: none (p = 0.0001, Holm p = 0.0001, seeds holding 5/5)
- Checked against Drive: T05 L2: 10 of 10 cells equal; T04 total@matched | success5 | all: 12 of 12 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 L3: What extra load buys v2**

Verdict **estimate** (status: estimate). Experiment: load curve (RQ2).

- Question: What does load buy? (v2: success@5km and mean log miss against mean peak g)
- Design: T07: v2 at the matched limit and at 3.5, 4, 4.5 and 8 g (8 g: v3, seed 0), with classical and MPPI + nominal physics: mean peak g, success@5km and @2km, mean log miss, median miss
- Data on Drive: 5,376 v2 flights over 5 loads
- Result: matched: 3.48 g, 95.4%, log miss 0.65; 3.5g: 3.42 g, 93.5%, log miss 0.72; 4g: 3.71 g, 95.2%, log miss 0.62; 4.5g: 4.10 g, 96.6%, log miss 0.48; 8g: 5.65 g, 97.3%, log miss 0.35
- Checked against Drive: T05 L3: 10 of 10 cells equal; T07 (5 rows): 45 of 45 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 A1_inputs_v1: Necessary: removing 'encoder inputs = v1's 10 features (no sin/cos bank, log a_D, measured aero)' from v2's recipe (R0) makes it miss more**

Verdict **not supported** (status: not met). Experiment: ablations (RQ3).

- Question: Necessary: encoder inputs = v1's 10 features (no sin/cos bank, log a_D, measured aero)
- Design: A1_inputs_v1 against R0 (v2 recipe, 1 member) at 4.5 g, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4]; mean paired difference of ln(miss) (variant − reference), paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream = crc32 of the comparison key and atmosphere), stream 'abl|A1_inputs_v1|log_miss'; met: > 0 with the 95% interval above 0 and the same sign in at least n−1 seeds (per-seed sign tests), and Holm p < 0.05 over the 13 variants
- Data on Drive: 1280 of 1280 variant flights, 1280 reference; 2,453,891 parameters per member
- Result: log miss vs R0 +0.062 [-0.089, +0.201] (×1.06 geometric-mean miss), holds in 3/5 seeds (p = 0.381, Holm p = 1, seeds holding 3/5)
- Checked against Drive: T05 A1_inputs_v1: 10 of 10 cells equal; T08 A1_inputs_v1: 28 of 28 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05, T08
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 A1b_no_measured_aero: Necessary: removing 'no measured-aero inputs (cD_meas, cL_meas)' from v2's recipe (R0) makes it miss more**

Verdict **not supported** (status: not met). Experiment: ablations (RQ3).

- Question: Necessary: no measured-aero inputs (cD_meas, cL_meas)
- Design: A1b_no_measured_aero against R0 (v2 recipe, 1 member) at 4.5 g, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4]; mean paired difference of ln(miss) (variant − reference), paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream = crc32 of the comparison key and atmosphere), stream 'abl|A1b_no_measured_aero|log_miss'; met: > 0 with the 95% interval above 0 and the same sign in at least n−1 seeds (per-seed sign tests), and Holm p < 0.05 over the 13 variants
- Data on Drive: 1280 of 1280 variant flights, 1280 reference; 2,454,275 parameters per member
- Result: log miss vs R0 +0.171 [+0.028, +0.310] (×1.19 geometric-mean miss), holds in 4/5 seeds (p = 0.0196, Holm p = 0.157, seeds holding 4/5)
- Checked against Drive: T05 A1b_no_measured_aero: 10 of 10 cells equal; T08 A1b_no_measured_aero: 28 of 28 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05, T08
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 A2_memory_35s: Necessary: removing 'encoder receptive field 120 s -> 35 s (band 3)' from v2's recipe (R0) makes it miss more**

Verdict **not supported** (status: not met). Experiment: ablations (RQ3).

- Question: Necessary: encoder receptive field 120 s -> 35 s (band 3)
- Design: A2_memory_35s against R0 (v2 recipe, 1 member) at 4.5 g, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4]; mean paired difference of ln(miss) (variant − reference), paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream = crc32 of the comparison key and atmosphere), stream 'abl|A2_memory_35s|log_miss'; met: > 0 with the 95% interval above 0 and the same sign in at least n−1 seeds (per-seed sign tests), and Holm p < 0.05 over the 13 variants
- Data on Drive: 1280 of 1280 variant flights, 1280 reference; 2,454,531 parameters per member
- Result: log miss vs R0 +0.003 [-0.059, +0.068] (×1.00 geometric-mean miss), holds in 2/5 seeds (p = 0.938, Holm p = 1, seeds holding 2/5)
- Checked against Drive: T05 A2_memory_35s: 10 of 10 cells equal; T08 A2_memory_35s: 28 of 28 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05, T08
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 A3_blind_prober: Necessary: removing 'prober sees the latent only, not the rollout's h and V' from v2's recipe (R0) makes it miss more**

Verdict **not supported** (status: not met). Experiment: ablations (RQ3).

- Question: Necessary: prober sees the latent only, not the rollout's h and V
- Design: A3_blind_prober against R0 (v2 recipe, 1 member) at 4.5 g, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4]; mean paired difference of ln(miss) (variant − reference), paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream = crc32 of the comparison key and atmosphere), stream 'abl|A3_blind_prober|log_miss'; met: > 0 with the 95% interval above 0 and the same sign in at least n−1 seeds (per-seed sign tests), and Holm p < 0.05 over the 13 variants
- Data on Drive: 1280 of 1280 variant flights, 1280 reference; 2,454,275 parameters per member
- Result: log miss vs R0 -0.099 [-0.227, +0.022] (×0.91 geometric-mean miss), holds in 2/5 seeds (p = 0.12, Holm p = 0.719, seeds holding 2/5)
- Checked against Drive: T05 A3_blind_prober: 10 of 10 cells equal; T08 A3_blind_prober: 28 of 28 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05, T08
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 A4_train_T24: Necessary: removing 'v1's training horizons (stage 1 T = 24, stage 2 T = 16)' from v2's recipe (R0) makes it miss more**

Verdict **supported** (status: met). Experiment: ablations (RQ3).

- Question: Necessary: v1's training horizons (stage 1 T = 24, stage 2 T = 16)
- Design: A4_train_T24 against R0 (v2 recipe, 1 member) at 4.5 g, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4]; mean paired difference of ln(miss) (variant − reference), paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream = crc32 of the comparison key and atmosphere), stream 'abl|A4_train_T24|log_miss'; met: > 0 with the 95% interval above 0 and the same sign in at least n−1 seeds (per-seed sign tests), and Holm p < 0.05 over the 13 variants
- Data on Drive: 1280 of 1280 variant flights, 1280 reference; 2,454,531 parameters per member
- Result: log miss vs R0 +0.377 [+0.243, +0.514] (×1.46 geometric-mean miss), holds in 5/5 seeds (p = 0.0001, Holm p = 0.0013, seeds holding 5/5)
- Checked against Drive: T05 A4_train_T24: 10 of 10 cells equal; T08 A4_train_T24: 28 of 28 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05, T08
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 A5_sigreg_pooled: Necessary: removing 'v1's SIGReg: pooled over time, lambda 0.02' from v2's recipe (R0) makes it miss more**

Verdict **not supported** (status: not met). Experiment: ablations (RQ3).

- Question: Necessary: v1's SIGReg: pooled over time, lambda 0.02
- Design: A5_sigreg_pooled against R0 (v2 recipe, 1 member) at 4.5 g, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4]; mean paired difference of ln(miss) (variant − reference), paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream = crc32 of the comparison key and atmosphere), stream 'abl|A5_sigreg_pooled|log_miss'; met: > 0 with the 95% interval above 0 and the same sign in at least n−1 seeds (per-seed sign tests), and Holm p < 0.05 over the 13 variants
- Data on Drive: 1280 of 1280 variant flights, 1280 reference; 2,454,531 parameters per member
- Result: log miss vs R0 -0.008 [-0.101, +0.081] (×0.99 geometric-mean miss), holds in 2/5 seeds (p = 0.843, Holm p = 1, seeds holding 2/5)
- Checked against Drive: T05 A5_sigreg_pooled: 10 of 10 cells equal; T08 A5_sigreg_pooled: 28 of 28 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05, T08
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 A6_latent_32: Necessary: removing 'latent 64 -> 32' from v2's recipe (R0) makes it miss more**

Verdict **supported** (status: met). Experiment: ablations (RQ3).

- Question: Necessary: latent 64 -> 32
- Design: A6_latent_32 against R0 (v2 recipe, 1 member) at 4.5 g, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4]; mean paired difference of ln(miss) (variant − reference), paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream = crc32 of the comparison key and atmosphere), stream 'abl|A6_latent_32|log_miss'; met: > 0 with the 95% interval above 0 and the same sign in at least n−1 seeds (per-seed sign tests), and Holm p < 0.05 over the 13 variants
- Data on Drive: 1280 of 1280 variant flights, 1280 reference; 2,433,987 parameters per member
- Result: log miss vs R0 +0.081 [+0.024, +0.139] (×1.08 geometric-mean miss), holds in 5/5 seeds (p = 0.0054, Holm p = 0.0486, seeds holding 5/5)
- Checked against Drive: T05 A6_latent_32: 10 of 10 cells equal; T08 A6_latent_32: 28 of 28 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05, T08
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 A7a_size_250k: Necessary: removing 'about 250k parameters (widths scaled ~10x down)' from v2's recipe (R0) makes it miss more**

Verdict **supported** (status: met). Experiment: size curve (RQ3).

- Question: Necessary: about 250k parameters (widths scaled ~10x down)
- Design: A7a_size_250k against R0 (v2 recipe, 1 member) at 4.5 g, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4]; mean paired difference of ln(miss) (variant − reference), paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream = crc32 of the comparison key and atmosphere), stream 'abl|A7a_size_250k|log_miss'; met: > 0 with the 95% interval above 0 and the same sign in at least n−1 seeds (per-seed sign tests), and Holm p < 0.05 over the 13 variants
- Data on Drive: 1280 of 1280 variant flights, 1280 reference; 253,211 parameters per member
- Result: log miss vs R0 +0.229 [+0.151, +0.300] (×1.26 geometric-mean miss), holds in 5/5 seeds (p = 0.0001, Holm p = 0.0013, seeds holding 5/5)
- Checked against Drive: T05 A7a_size_250k: 10 of 10 cells equal; T08 A7a_size_250k: 28 of 28 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05, T08
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 A7b_size_33k: Necessary: removing 'about 33k parameters (v1's size)' from v2's recipe (R0) makes it miss more**

Verdict **supported** (status: met). Experiment: size curve (RQ3).

- Question: Necessary: about 33k parameters (v1's size)
- Design: A7b_size_33k against R0 (v2 recipe, 1 member) at 4.5 g, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4]; mean paired difference of ln(miss) (variant − reference), paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream = crc32 of the comparison key and atmosphere), stream 'abl|A7b_size_33k|log_miss'; met: > 0 with the 95% interval above 0 and the same sign in at least n−1 seeds (per-seed sign tests), and Holm p < 0.05 over the 13 variants
- Data on Drive: 1280 of 1280 variant flights, 1280 reference; 32,027 parameters per member
- Result: log miss vs R0 +0.513 [+0.407, +0.642] (×1.67 geometric-mean miss), holds in 5/5 seeds (p = 0.0001, Holm p = 0.0013, seeds holding 5/5)
- Checked against Drive: T05 A7b_size_33k: 10 of 10 cells equal; T08 A7b_size_33k: 28 of 28 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05, T08
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 A8_actions_v1: Necessary: removing 'v1's action input: 7-command window, u / sigma_max only' from v2's recipe (R0) makes it miss more**

Verdict **not supported** (status: not met). Experiment: ablations (RQ3).

- Question: Necessary: v1's action input: 7-command window, u / sigma_max only
- Design: A8_actions_v1 against R0 (v2 recipe, 1 member) at 4.5 g, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4]; mean paired difference of ln(miss) (variant − reference), paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream = crc32 of the comparison key and atmosphere), stream 'abl|A8_actions_v1|log_miss'; met: > 0 with the 95% interval above 0 and the same sign in at least n−1 seeds (per-seed sign tests), and Holm p < 0.05 over the 13 variants
- Data on Drive: 1280 of 1280 variant flights, 1280 reference; 2,453,571 parameters per member
- Result: log miss vs R0 +0.089 [-0.016, +0.196] (×1.09 geometric-mean miss), holds in 4/5 seeds (p = 0.0926, Holm p = 0.648, seeds holding 4/5)
- Checked against Drive: T05 A8_actions_v1: 10 of 10 cells equal; T08 A8_actions_v1: 28 of 28 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05, T08
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 B1_v1_plus_inputs: Sufficient: adding 'v1 + the five v2 input features' to v1 makes it miss less**

Verdict **not supported** (status: not met). Experiment: ablations (RQ3).

- Question: Sufficient: v1 + the five v2 input features
- Design: B1_v1_plus_inputs against v1 at 4.5 g, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4]; mean paired difference of ln(miss) (variant − reference), paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream = crc32 of the comparison key and atmosphere), stream 'abl|B1_v1_plus_inputs|log_miss'; met: < 0 with the 95% interval below 0 and the same sign in at least n−1 seeds (per-seed sign tests), and Holm p < 0.05 over the 13 variants; gap closed = (v1 − B1_v1_plus_inputs) / (v1 − R0), 'sufficient on its own' when ≥ 0.5 with its interval above 0
- Data on Drive: 1280 of 1280 variant flights, 1280 reference; 33,155 parameters per member
- Result: log miss vs v1 -0.127 [-0.308, +0.045], holds in 4/5 seeds; gap closed 0.08 [-0.03, 0.19] -> not sufficient on its own (p = 0.152, Holm p = 0.762, seeds holding 4/5)
- Checked against Drive: T05 B1_v1_plus_inputs: 10 of 10 cells equal; T08 B1_v1_plus_inputs: 28 of 28 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05, T08
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 B2_v1_plus_state_prober: Sufficient: adding 'v1's prober also sees the rollout's h and V' to v1 makes it miss less**

Verdict **not supported** (status: not met). Experiment: ablations (RQ3).

- Question: Sufficient: v1's prober also sees the rollout's h and V
- Design: B2_v1_plus_state_prober against v1 at 4.5 g, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4]; mean paired difference of ln(miss) (variant − reference), paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream = crc32 of the comparison key and atmosphere), stream 'abl|B2_v1_plus_state_prober|log_miss'; met: < 0 with the 95% interval below 0 and the same sign in at least n−1 seeds (per-seed sign tests), and Holm p < 0.05 over the 13 variants; gap closed = (v1 − B2_v1_plus_state_prober) / (v1 − R0), 'sufficient on its own' when ≥ 0.5 with its interval above 0
- Data on Drive: 1280 of 1280 variant flights, 1280 reference; 32,803 parameters per member
- Result: log miss vs v1 -0.094 [-0.253, +0.067], holds in 3/5 seeds; gap closed 0.06 [-0.04, 0.15] -> not sufficient on its own (p = 0.247, Holm p = 0.988, seeds holding 3/5)
- Checked against Drive: T05 B2_v1_plus_state_prober: 10 of 10 cells equal; T08 B2_v1_plus_state_prober: 28 of 28 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05, T08
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 B3_v1_plus_memory_120s: Sufficient: adding 'v1's TCNs with a 120 s receptive field' to v1 makes it miss less**

Verdict **contradicted** (status: not met). Experiment: ablations (RQ3).

- Question: Sufficient: v1's TCNs with a 120 s receptive field
- Design: B3_v1_plus_memory_120s against v1 at 4.5 g, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4]; mean paired difference of ln(miss) (variant − reference), paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream = crc32 of the comparison key and atmosphere), stream 'abl|B3_v1_plus_memory_120s|log_miss'; met: < 0 with the 95% interval below 0 and the same sign in at least n−1 seeds (per-seed sign tests), and Holm p < 0.05 over the 13 variants; gap closed = (v1 − B3_v1_plus_memory_120s) / (v1 − R0), 'sufficient on its own' when ≥ 0.5 with its interval above 0
- Data on Drive: 1280 of 1280 variant flights, 1280 reference; 40,451 parameters per member
- Result: log miss vs v1 +0.209 [+0.077, +0.339], holds in 0/5 seeds; gap closed -0.13 [-0.23, -0.05] -> not sufficient on its own (p = 0.0028, Holm p = 0.028, seeds holding 0/5)
- Checked against Drive: T05 B3_v1_plus_memory_120s: 10 of 10 cells equal; T08 B3_v1_plus_memory_120s: 28 of 28 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05, T08
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 R0-check: Retraining v2's recipe reproduces v3's v2single (within ±3 pp per atmosphere)**

Verdict **supported** (status: met). Experiment: checks.

- Question: Does retraining reproduce v3's v2single? (R0 − v2single within ±3 pp per atmosphere)
- Design: success@5km of R0 (v2's recipe retrained with one member) minus v3's v2single, per atmosphere, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4]; met when |difference| ≤ 3 pp in all four
- Data on Drive: R0 and v2single at 4.5 g
- Result: nominal +0.0 pp, thin ×0.88 +0.0 pp, dense ×1.12 +0.0 pp, ×0.78 / L/D ×0.80 +0.0 pp
- Checked against Drive: T05 R0-check: 10 of 10 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 M: Open-loop prediction error predicts closed-loop miss across the 15 models**

Verdict **estimate** (status: estimate). Experiment: mechanism (RQ3).

- Question: Mechanism: does open-loop error predict closed-loop log miss across the 15 models?
- Design: Spearman ρ across R0, the 13 variants and v1 between the open-loop median landing-point error (test split, 300 s to go; 03_open_loop) and the closed-loop mean log miss, each averaged over seeds; interval by resampling seeds (10,000 resamples, stream crc32('mechanism'))
- Data on Drive: 15 models × 5 seeds
- Result: Spearman rho +0.77 [+0.65, +0.89] over 15 models (open loop at 300 s, test split)
- Checked against Drive: T05 M: 10 of 10 cells equal; T10 and ρ: in the reproduction gate
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single.

**v4 size: Model size matters: both smaller models miss more than R0**

Verdict **supported** (status: met). Experiment: size curve (RQ3).

- Question: How does v2's recipe degrade as the model shrinks? (R0 → about 250k → about 33k parameters per member)
- Design: A7a and A7b against R0, as in the ablations (paired log miss, Holm over the 13 variants)
- Data on Drive: R0: 2,454,531; A7a_size_250k: 253,211; A7b_size_33k: 32,027 parameters per member
- Result: A7a_size_250k log miss +0.229 [+0.151, +0.300] (×1.26 miss), success@5km 96.3% (-0.4 pp); A7b_size_33k log miss +0.513 [+0.407, +0.642] (×1.67 miss), success@5km 95.9% (-0.8 pp)
- Checked against Drive: T08 A7a_size_250k, A7b_size_33k: 56 of 56 cells equal
- Source: v3 and v4 04_flights/flights.csv (= the result JSONs); analyze_v4 at 25658086 (analyze.comp, criteria); Drive tables T04, T05, T08; 02_models/&lt;variant>/seed_0/variant.json (parameter counts)
- Caveats: v4's E0b re-flight of v3's learned arms passed (outcome agreement 1.0; v1's mean paired log-miss difference +0.006, the GPU-nondeterminism floor), so v3's flights at 4.5 g stand in for v1, v2 and v2single. Parameter counts are the frozen models' own records, not recounted.

**v4 case10: Case 10 is a planner/model failure, not a test-set artefact (descriptive)**

Verdict **estimate** (status: estimate). Experiment: case 10 (RQ4).

- Question: Why do the learned planners fail on case 10? (descriptive)
- Design: T11 part by_arm: every arm's success@5km and median miss on case 10; part diag: per diagnostic flight, where it separates from classical and what the planner predicted (decision-log telemetry)
- Data on Drive: 544 flights on the case; the diag part's telemetry was not re-read
- Result: classical@own 100% of 4; mppi_nominal@4.5g 20% of 20; mppi_nominal@matched 5% of 20; mppi_truth@4.5g 50% of 20; v2@3.5g 0% of 20; v2@4.5g 60% of 20; v2@4g 0% of 20; v2@8g 100% of 4; v2@matched 35% of 20; v2single@4.5g 65% of 20
- Checked against Drive: T11 (128 rows): 384 of 384 cells equal
- Source: flights (by_arm, recomputed); T11 part diag (telemetry; Drive table only, not recomputed)
- Caveats: The diagnostic half is reported from the Drive table, not recomputed.

**v4 ensemble: The ensemble matters**

Verdict **estimate** (status: estimate). Experiment: ensemble re-score (secondary).

- Question: Does v2's 5-member ensemble beat a single member? (v3's C7 re-scored with v4's metrics)
- Design: v2 ensemble − v2 single member at 4.5 g, 64 cases × 4 atmospheres × seeds [0, 1, 2, 3, 4]; paired log miss, success@2km and @5km; paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream = crc32 of the comparison key and atmosphere), stream 'ens|&lt;metric>'; an estimate (no pass/fail)
- Data on Drive: v3's v2 and v2single flights at 4.5 g
- Result: log miss -0.039 [-0.135, +0.056]; success@5km -0.1 pp [-0.5, +0.0] (p = 0.425)
- Checked against Drive: T13 (15 rows): 60 of 60 cells equal
- Source: v3 flights; analyze_v4.ensemble_rescore; T13

#### v5

**v5 G1: v2 beats FNPEG (Lu 2014) on success@5km at 4.5 g**

Verdict **not supported** (status: not met). Experiment: E1/E2 (RQ1).

- Question: Does v2 beat FNPEG? (v2single − fnpeg)
- Design: v2 single member − FNPEG (Lu 2014), success@5km (pp) on A256 at 4.5 g, 64 cases × 4 atmospheres; MPPI arms seeds [0, 1, 2, 3, 4]; paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream crc32('v5|&lt;id>|&lt;a>|&lt;b>|&lt;metric>|&lt;seeds>|&lt;atmosphere>')), plus the interval with each case's four atmospheres resampled together; met: > 0 with the 95% interval above 0, same sign in ≥ 4 of 5 seeds (per-seed McNemar tests), B not significantly better in any atmosphere, Holm p < 0.05 over G1, G2, G4, G5; decided only when every paired flight exists
- Data on Drive: 1,280 of 1,280 paired flights (Drive's T05)
- Result: success@5km -0.2 pp [-1.3, +0.9], holds in 3/5 seeds; cases clustered across atmospheres [-1.7, +1.2]; nominal -0.9 [-3.7, +0.0], thin ×0.88 +0.0 [+0.0, +0.0], dense ×1.12 -1.2 [-4.7, +0.0], ×0.78 / L/D ×0.80 +1.6 [+0.0, +4.7]; seed-level t (5 seeds) [-0.6, +0.3] (p = 0.87, Holm p = 1, seeds holding 3/5)
- Checked against Drive: T05 G1: 16 of 16 cells equal; T04 G1 | success5 | all: 27 of 27 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. Seed-level t-test (5 seeds; a post-freeze check, v5 audit A1): [-0.6, +0.3], agrees with the bootstrap. v2single's A256 flights are v3's (flown at v3's frozen commit; v4's E0b re-flight matched them), the baselines' are v5's. On log miss the same comparison is +1.160 [+1.033, +1.287] (geometric-mean miss ×3.19), same sign in 5 of 5 seeds. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km -0.2 pp [-1.3, +0.9], holds in 3/5 seeds; cases clustered across atmospheres [-1.7, +1.2]; nominal -0.9 [-3.7, +0.0], thin ×0.88 +0.0 [+0.0, +0.0], dense ×1.12 -1.2 [-4.7, +0.0], ×0.78 / L/D ×0.80 +1.6 [+0.0, +4.7]: the same as Drive's.

**v5 G2: v2 beats PredGuid (Bairstow 2006) on success@5km at 4.5 g**

Verdict **supported** (status: met). Experiment: E1/E2 (RQ1).

- Question: Does v2 beat PredGuid? (v2single − predguid)
- Design: v2 single member − PredGuid (Bairstow 2006), success@5km (pp) on A256 at 4.5 g, 64 cases × 4 atmospheres; MPPI arms seeds [0, 1, 2, 3, 4]; paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream crc32('v5|&lt;id>|&lt;a>|&lt;b>|&lt;metric>|&lt;seeds>|&lt;atmosphere>')), plus the interval with each case's four atmospheres resampled together; met: > 0 with the 95% interval above 0, same sign in ≥ 4 of 5 seeds (per-seed McNemar tests), B not significantly better in any atmosphere, Holm p < 0.05 over G1, G2, G4, G5; decided only when every paired flight exists
- Data on Drive: 1,280 of 1,280 paired flights (Drive's T05)
- Result: success@5km +20.9 pp [+17.0, +24.8], holds in 5/5 seeds; cases clustered across atmospheres [+16.7, +25.2]; nominal -0.9 [-3.7, +0.0], thin ×0.88 +7.8 [+1.6, +14.1], dense ×1.12 +9.7 [+1.6, +18.8], ×0.78 / L/D ×0.80 +67.2 [+56.2, +78.1]; seed-level t (5 seeds) [+20.5, +21.4] (p = 0.0001, Holm p = 0.0004, seeds holding 5/5)
- Checked against Drive: T05 G2: 16 of 16 cells equal; T04 G2 | success5 | all: 27 of 27 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. Seed-level t-test (5 seeds; a post-freeze check, v5 audit A1): [+20.5, +21.4], agrees with the bootstrap. v2single's A256 flights are v3's (flown at v3's frozen commit; v4's E0b re-flight matched them), the baselines' are v5's. On log miss the same comparison is -0.632 [-0.792, -0.471] (geometric-mean miss ×0.53), same sign in 5 of 5 seeds. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km +20.9 pp [+17.0, +24.8], holds in 5/5 seeds; cases clustered across atmospheres [+16.7, +25.2]; nominal -0.9 [-3.7, +0.0], thin ×0.88 +7.8 [+1.6, +14.1], dense ×1.12 +9.7 [+1.6, +18.8], ×0.78 / L/D ×0.80 +67.2 [+56.2, +78.1]: the same as Drive's.

**v5 G4: v2 beats FNPEG at FNPEG's own realized load**

Verdict **not supported** (status: not met). Experiment: E1/E2 (RQ1).

- Question: Does v2 beat FNPEG at FNPEG's own load? (v2single@fnpeg_matched − fnpeg)
- Design: v2 single member @fnpeg_matched − FNPEG (Lu 2014), success@5km (pp) on A256 at 4.5 g, 64 cases × 4 atmospheres; MPPI arms seeds [0, 1, 2, 3, 4]; paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream crc32('v5|&lt;id>|&lt;a>|&lt;b>|&lt;metric>|&lt;seeds>|&lt;atmosphere>')), plus the interval with each case's four atmospheres resampled together; met: > 0 with the 95% interval above 0, same sign in ≥ 4 of 5 seeds (per-seed McNemar tests), B not significantly better in any atmosphere, Holm p < 0.05 over G1, G2, G4, G5; decided only when every paired flight exists
- Data on Drive: 1,280 of 1,280 paired flights (Drive's T05)
- Result: success@5km -0.3 pp [-1.3, +0.6], holds in 2/5 seeds; cases clustered across atmospheres [-1.6, +0.7]; nominal -0.3 [-1.9, +0.0], thin ×0.88 -0.3 [-1.9, +0.0], dense ×1.12 -1.2 [-4.7, +0.0], ×0.78 / L/D ×0.80 +0.6 [-1.2, +3.4]; seed-level t (5 seeds) [-0.9, +0.3] (p = 0.581, Holm p = 1, seeds holding 2/5)
- Checked against Drive: T05 G4: 16 of 16 cells equal; T04 G4 | success5 | all: 27 of 27 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. Seed-level t-test (5 seeds; a post-freeze check, v5 audit A1): [-0.9, +0.3], agrees with the bootstrap. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km -0.3 pp [-1.3, +0.6], holds in 2/5 seeds; cases clustered across atmospheres [-1.6, +0.7]; nominal -0.3 [-1.9, +0.0], thin ×0.88 -0.3 [-1.9, +0.0], dense ×1.12 -1.2 [-4.7, +0.0], ×0.78 / L/D ×0.80 +0.6 [-1.2, +3.4]: the same as Drive's.

**v5 G5: v2's learned model beats explicit parameter estimation (MPPI + filtered physics)**

Verdict **not supported** (status: not met). Experiment: E1/E2 (RQ1).

- Question: Does the learned model beat explicit estimation? (v2single − mppi_filtered)
- Design: v2 single member − MPPI + filtered physics, success@5km (pp) on A256 at 4.5 g, 64 cases × 4 atmospheres; MPPI arms seeds [0, 1, 2, 3, 4]; paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream crc32('v5|&lt;id>|&lt;a>|&lt;b>|&lt;metric>|&lt;seeds>|&lt;atmosphere>')), plus the interval with each case's four atmospheres resampled together; met: > 0 with the 95% interval above 0, same sign in ≥ 4 of 5 seeds (per-seed McNemar tests), B not significantly better in any atmosphere, Holm p < 0.05 over G1, G2, G4, G5; decided only when every paired flight exists
- Data on Drive: 1,280 of 1,280 paired flights (Drive's T05)
- Result: success@5km +0.4 pp [+0.0, +1.2], holds in 4/5 seeds; cases clustered across atmospheres [+0.0, +1.4]; nominal +0.0 [+0.0, +0.0], thin ×0.88 +0.6 [+0.0, +2.8], dense ×1.12 +0.0 [+0.0, +0.0], ×0.78 / L/D ×0.80 +0.9 [+0.0, +3.7]; seed-level t (5 seeds) [+0.0, +0.7] (DISAGREES with the bootstrap) (p = 0.295, Holm p = 0.886, seeds holding 4/5)
- Checked against Drive: T05 G5: 16 of 16 cells equal; T04 G5 | success5 | all: 27 of 27 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. Seed-level t-test (5 seeds; a post-freeze check, v5 audit A1): [+0.0, +0.7], DISAGREES with the bootstrap (the t-interval excludes 0, the bootstrap interval does not). v2single's A256 flights are v3's (flown at v3's frozen commit; v4's E0b re-flight matched them), the baselines' are v5's. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km +0.4 pp [+0.0, +1.2], holds in 4/5 seeds; cases clustered across atmospheres [+0.0, +1.4]; nominal +0.0 [+0.0, +0.0], thin ×0.88 +0.6 [+0.0, +2.8], dense ×1.12 +0.0 [+0.0, +0.0], ×0.78 / L/D ×0.80 +0.9 [+0.0, +3.7]: the same as Drive's.

**v5 G3: The load comparison is valid (FNPEG ≤ 4.6 g; the matched v2 arm ≤ FNPEG + 0.1 g)**

Verdict **supported** (status: met). Experiment: E1/E2 (RQ1).

- Question: Is the load comparison valid? (fnpeg mean peak g ≤ 4.6 g; matched arm ≤ fnpeg + 0.1 g, per atmosphere)
- Design: mean peak g per atmosphere of FNPEG (≤ 4.6 g) and of v2single flown at FNPEG's realized peak g (≤ FNPEG's + 0.1 g); decided with G4's flights
- Data on Drive: v2single@fnpeg_matched: 1,280 A256 flights
- Result: thin ×0.88: fnpeg 3.67 g, matched 3.46 g; dense ×1.12: fnpeg 3.95 g, matched 3.61 g; nominal: fnpeg 3.80 g, matched 3.50 g; ×0.78 / L/D ×0.80: fnpeg 3.64 g, matched 3.50 g
- Checked against Drive: T05 G3: 16 of 16 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): thin ×0.88: fnpeg 3.67 g, matched 3.46 g; dense ×1.12: fnpeg 3.95 g, matched 3.61 g; nominal: fnpeg 3.80 g, matched 3.50 g; ×0.78 / L/D ×0.80: fnpeg 3.64 g, matched 3.50 g: the same as Drive's.

**v5 G6: The baselines are competent (gates V1-V4 pass)**

Verdict **supported** (status: met). Experiment: E1/E2 (RQ1).

- Question: Are the baselines competent? (V1-V4 passed; fnpeg and predguid vs classical per atmosphere)
- Design: gates V1-V4 (FNPEG and PredGuid verification, 01_checks/V*.json) must pass; FNPEG − classical and PredGuid − classical per atmosphere (G6a, G6b) reported with it
- Data on Drive: gate files on Drive: S0 (pass), V1 (pass), V2 (pass), V3 (pass), V4 (pass), E0 (pass)
- Result: gates V1 pass, V2 pass, V3 pass, V4 pass, S0 pass, E0 pass; FNPEG (Lu 2014) − classical: nominal +46.9 [+34.4, +59.4], thin ×0.88 +76.6 [+65.6, +85.9], dense ×1.12 +9.4 [+3.1, +17.2], ×0.78 / L/D ×0.80 +84.4 [+75.0, +92.2]; PredGuid (Bairstow 2006) − classical: nominal +46.9 [+34.4, +59.4], thin ×0.88 +68.8 [+56.2, +79.7], dense ×1.12 -1.6 [-9.4, +6.2], ×0.78 / L/D ×0.80 +18.8 [+9.4, +29.7]
- Checked against Drive: T05 G6: 16 of 16 cells equal; T04 G6a | success5 | all, G6b | success5 | all: 54 of 54 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): gates V1 pass, V2 pass, V3 pass, V4 pass, S0 pass, E0 pass; FNPEG (Lu 2014) − classical: nominal +46.9 [+34.4, +59.4], thin ×0.88 +76.6 [+65.6, +85.9], dense ×1.12 +9.4 [+3.1, +17.2], ×0.78 / L/D ×0.80 +84.4 [+75.0, +92.2]; PredGuid (Bairstow 2006) − classical: nominal +46.9 [+34.4, +59.4], thin ×0.88 +68.8 [+56.2, +79.7], dense ×1.12 -1.6 [-9.4, +6.2], ×0.78 / L/D ×0.80 +18.8 [+9.4, +29.7]: the same as Drive's.

**v5 G7a: Exploratory variant of a baseline (no claim)**

Verdict **estimate** (status: estimate). Experiment: explore arms (RQ1).

- Question: What does the 90° handle cost FNPEG? (fnpeg_180 − fnpeg, exploratory)
- Design: FNPEG |σ| ≤ 180° − FNPEG (Lu 2014), success@5km (pp) on A256 at 4.5 g, 64 cases × 4 atmospheres; MPPI arms seeds [0, 1, 2, 3, 4]; paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream crc32('v5|&lt;id>|&lt;a>|&lt;b>|&lt;metric>|&lt;seeds>|&lt;atmosphere>')), plus the interval with each case's four atmospheres resampled together; an estimate (exploratory, no pass/fail)
- Data on Drive: 256 of 256 paired flights (Drive's T05)
- Result: success@5km +0.0 pp [+0.0, +0.0]; cases clustered across atmospheres [+0.0, +0.0]; nominal +0.0 [+0.0, +0.0], thin ×0.88 +0.0 [+0.0, +0.0], dense ×1.12 +0.0 [+0.0, +0.0], ×0.78 / L/D ×0.80 +0.0 [+0.0, +0.0]
- Checked against Drive: T05 G7a: 16 of 16 cells equal; T04 G7a | success5 | all: 27 of 27 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. On log miss the same comparison is +0.006 [-0.058, +0.074] (geometric-mean miss ×1.01); both arms are deterministic, one flight per condition. So the explore arm fnpeg_180 is not FNPEG flown again: its misses differ slightly. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km +0.0 pp [+0.0, +0.0]; cases clustered across atmospheres [+0.0, +0.0]; nominal +0.0 [+0.0, +0.0], thin ×0.88 +0.0 [+0.0, +0.0], dense ×1.12 +0.0 [+0.0, +0.0], ×0.78 / L/D ×0.80 +0.0 [+0.0, +0.0]: the same as Drive's.

**v5 G7b: Exploratory variant of a baseline (no claim)**

Verdict **estimate** (status: estimate). Experiment: explore arms (RQ1).

- Question: What does the 90° handle cost PredGuid? (predguid_180 − predguid, exploratory)
- Design: PredGuid |σ| ≤ 180° − PredGuid (Bairstow 2006), success@5km (pp) on A256 at 4.5 g, 64 cases × 4 atmospheres; MPPI arms seeds [0, 1, 2, 3, 4]; paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream crc32('v5|&lt;id>|&lt;a>|&lt;b>|&lt;metric>|&lt;seeds>|&lt;atmosphere>')), plus the interval with each case's four atmospheres resampled together; an estimate (exploratory, no pass/fail)
- Data on Drive: 256 of 256 paired flights (Drive's T05)
- Result: success@5km +0.0 pp [-1.6, +1.6]; cases clustered across atmospheres [-1.6, +1.6]; nominal +0.0 [+0.0, +0.0], thin ×0.88 +0.0 [+0.0, +0.0], dense ×1.12 +0.0 [-6.2, +6.2], ×0.78 / L/D ×0.80 +0.0 [+0.0, +0.0]
- Checked against Drive: T05 G7b: 16 of 16 cells equal; T04 G7b | success5 | all: 27 of 27 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km +0.0 pp [-1.6, +1.6]; cases clustered across atmospheres [-1.6, +1.6]; nominal +0.0 [+0.0, +0.0], thin ×0.88 +0.0 [+0.0, +0.0], dense ×1.12 +0.0 [-6.2, +6.2], ×0.78 / L/D ×0.80 +0.0 [+0.0, +0.0]: the same as Drive's.

**v5 G7c: Exploratory variant of a baseline (no claim)**

Verdict **estimate** (status: estimate). Experiment: explore arms (RQ1).

- Question: How far is FNPEG from its own ceiling? (fnpeg_oracle − fnpeg, exploratory)
- Design: FNPEG, true parameters − FNPEG (Lu 2014), success@5km (pp) on A256 at 4.5 g, 64 cases × 4 atmospheres; MPPI arms seeds [0, 1, 2, 3, 4]; paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream crc32('v5|&lt;id>|&lt;a>|&lt;b>|&lt;metric>|&lt;seeds>|&lt;atmosphere>')), plus the interval with each case's four atmospheres resampled together; an estimate (exploratory, no pass/fail)
- Data on Drive: 256 of 256 paired flights (Drive's T05)
- Result: success@5km +0.0 pp [+0.0, +0.0]; cases clustered across atmospheres [+0.0, +0.0]; nominal +0.0 [+0.0, +0.0], thin ×0.88 +0.0 [+0.0, +0.0], dense ×1.12 +0.0 [+0.0, +0.0], ×0.78 / L/D ×0.80 +0.0 [+0.0, +0.0]
- Checked against Drive: T05 G7c: 16 of 16 cells equal; T04 G7c | success5 | all: 27 of 27 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km +0.0 pp [+0.0, +0.0]; cases clustered across atmospheres [+0.0, +0.0]; nominal +0.0 [+0.0, +0.0], thin ×0.88 +0.0 [+0.0, +0.0], dense ×1.12 +0.0 [+0.0, +0.0], ×0.78 / L/D ×0.80 +0.0 [+0.0, +0.0]: the same as Drive's.

**v5 G7d: Exploratory variant of a baseline (no claim)**

Verdict **estimate** (status: estimate). Experiment: explore arms (RQ1).

- Question: What does the load relief cost or gain FNPEG? (fnpeg_norelief − fnpeg, exploratory)
- Design: FNPEG, no load relief − FNPEG (Lu 2014), success@5km (pp) on A256 at 4.5 g, 64 cases × 4 atmospheres; MPPI arms seeds [0, 1, 2, 3, 4]; paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream crc32('v5|&lt;id>|&lt;a>|&lt;b>|&lt;metric>|&lt;seeds>|&lt;atmosphere>')), plus the interval with each case's four atmospheres resampled together; an estimate (exploratory, no pass/fail)
- Data on Drive: 256 of 256 paired flights (Drive's T05)
- Result: success@5km +0.0 pp [+0.0, +0.0]; cases clustered across atmospheres [+0.0, +0.0]; nominal +0.0 [+0.0, +0.0], thin ×0.88 +0.0 [+0.0, +0.0], dense ×1.12 +0.0 [+0.0, +0.0], ×0.78 / L/D ×0.80 +0.0 [+0.0, +0.0]
- Checked against Drive: T05 G7d: 16 of 16 cells equal; T04 G7d | success5 | all: 27 of 27 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km +0.0 pp [+0.0, +0.0]; cases clustered across atmospheres [+0.0, +0.0]; nominal +0.0 [+0.0, +0.0], thin ×0.88 +0.0 [+0.0, +0.0], dense ×1.12 +0.0 [+0.0, +0.0], ×0.78 / L/D ×0.80 +0.0 [+0.0, +0.0]: the same as Drive's.

**v5 G7e: Exploratory variant of a baseline (no claim)**

Verdict **estimate** (status: estimate). Experiment: explore arms (RQ1).

- Question: Does v2 beat FNPEG flown without load relief? (v2single − fnpeg_norelief, exploratory)
- Design: v2 single member − FNPEG, no load relief, success@5km (pp) on A256 at 4.5 g, 64 cases × 4 atmospheres; MPPI arms seeds [0, 1, 2, 3, 4]; paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream crc32('v5|&lt;id>|&lt;a>|&lt;b>|&lt;metric>|&lt;seeds>|&lt;atmosphere>')), plus the interval with each case's four atmospheres resampled together; an estimate (exploratory, no pass/fail)
- Data on Drive: 1,280 of 1,280 paired flights (Drive's T05)
- Result: success@5km -0.2 pp [-1.3, +0.9]; cases clustered across atmospheres [-1.6, +1.2]; nominal -0.9 [-3.7, +0.0], thin ×0.88 +0.0 [+0.0, +0.0], dense ×1.12 -1.2 [-4.7, +0.0], ×0.78 / L/D ×0.80 +1.6 [+0.0, +4.7]; seed-level t (5 seeds) [-0.6, +0.3]
- Checked against Drive: T05 G7e: 16 of 16 cells equal; T04 G7e | success5 | all: 27 of 27 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. v2single's A256 flights are v3's (flown at v3's frozen commit; v4's E0b re-flight matched them), the baselines' are v5's. On log miss the same comparison is +1.133 [+1.006, +1.262] (geometric-mean miss ×3.10), same sign in 5 of 5 seeds. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km -0.2 pp [-1.3, +0.9]; cases clustered across atmospheres [-1.6, +1.2]; nominal -0.9 [-3.7, +0.0], thin ×0.88 +0.0 [+0.0, +0.0], dense ×1.12 -1.2 [-4.7, +0.0], ×0.78 / L/D ×0.80 +1.6 [+0.0, +4.7]: the same as Drive's.

**v5 J-mlp_direct: v2's recipe (R0) beats the E3 world model mlp_direct (it misses less)**

Verdict **contradicted** (status: not met). Experiment: E3 (RQ2).

- Question: Does R0 beat mlp_direct? (paired log miss mlp_direct − R0)
- Design: each E3 world model − R0 (v4's one-member v2 recipe) under the same MPPI at 4.5 g on A256, 64 cases × 4 atmospheres; MPPI arms seeds [0, 1, 2, 3, 4]; mean paired ln(miss); paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream crc32('v5|&lt;id>|&lt;a>|&lt;b>|&lt;metric>|&lt;seeds>|&lt;atmosphere>')), plus the interval with each case's four atmospheres resampled together; J-each met: > 0 with the 95% interval above 0, same sign in ≥ 4 of 5 seeds (per-seed McNemar tests), Holm over the four; J-equiv: r0_nojepa's 90% interval inside ±0.15; J-mech: Spearman ρ across R0, v1 and the E3 models (open-loop error at 300 s vs closed-loop log miss)
- Data on Drive: 1,280 of 1,280 paired flights (Drive's T05)
- Result: mean paired log miss -0.467 [-0.558, -0.375] (miss ratio ×0.63), holds in 5/5 seeds; cases clustered across atmospheres [-0.578, -0.355]; nominal -0.382 [-0.552, -0.209], thin ×0.88 -0.496 [-0.690, -0.288], dense ×1.12 -0.400 [-0.590, -0.222], ×0.78 / L/D ×0.80 -0.591 [-0.765, -0.418]; seed-level t (5 seeds) [-0.529, -0.405] (p = 0.0001, Holm p = 0.0004, seeds holding 5/5)
- Checked against Drive: T05 J-mlp_direct: 16 of 16 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T06; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. Seed-level t-test (5 seeds; a post-freeze check, v5 audit A1): [-0.529, -0.405], agrees with the bootstrap. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): mean paired log miss -0.467 [-0.558, -0.375] (miss ratio ×0.63), holds in 5/5 seeds; cases clustered across atmospheres [-0.578, -0.355]; nominal -0.382 [-0.552, -0.209], thin ×0.88 -0.496 [-0.690, -0.288], dense ×1.12 -0.400 [-0.590, -0.222], ×0.78 / L/D ×0.80 -0.591 [-0.765, -0.418]: the same as Drive's.

**v5 J-gru_direct: v2's recipe (R0) beats the E3 world model gru_direct (it misses less)**

Verdict **not supported** (status: not met). Experiment: E3 (RQ2).

- Question: Does R0 beat gru_direct? (paired log miss gru_direct − R0)
- Design: each E3 world model − R0 (v4's one-member v2 recipe) under the same MPPI at 4.5 g on A256, 64 cases × 4 atmospheres; MPPI arms seeds [0, 1, 2, 3, 4]; mean paired ln(miss); paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream crc32('v5|&lt;id>|&lt;a>|&lt;b>|&lt;metric>|&lt;seeds>|&lt;atmosphere>')), plus the interval with each case's four atmospheres resampled together; J-each met: > 0 with the 95% interval above 0, same sign in ≥ 4 of 5 seeds (per-seed McNemar tests), Holm over the four; J-equiv: r0_nojepa's 90% interval inside ±0.15; J-mech: Spearman ρ across R0, v1 and the E3 models (open-loop error at 300 s vs closed-loop log miss)
- Data on Drive: 1,280 of 1,280 paired flights (Drive's T05)
- Result: mean paired log miss -0.101 [-0.300, +0.102] (miss ratio ×0.90), holds in 3/5 seeds; cases clustered across atmospheres [-0.300, +0.101]; nominal +0.141 [-0.117, +0.391], thin ×0.88 -0.219 [-0.473, +0.047], dense ×1.12 +0.301 [+0.054, +0.531], ×0.78 / L/D ×0.80 -0.625 [-0.882, -0.365]; seed-level t (5 seeds) [-0.399, +0.198] (p = 0.333, Holm p = 0.333, seeds holding 3/5)
- Checked against Drive: T05 J-gru_direct: 16 of 16 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T06; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. Seed-level t-test (5 seeds; a post-freeze check, v5 audit A1): [-0.399, +0.198], agrees with the bootstrap. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): mean paired log miss -0.101 [-0.300, +0.102] (miss ratio ×0.90), holds in 3/5 seeds; cases clustered across atmospheres [-0.300, +0.101]; nominal +0.141 [-0.117, +0.391], thin ×0.88 -0.219 [-0.473, +0.047], dense ×1.12 +0.301 [+0.054, +0.531], ×0.78 / L/D ×0.80 -0.625 [-0.882, -0.365]: the same as Drive's.

**v5 J-gru_pi: v2's recipe (R0) beats the E3 world model gru_pi (it misses less)**

Verdict **supported** (status: met). Experiment: E3 (RQ2).

- Question: Does R0 beat gru_pi? (paired log miss gru_pi − R0)
- Design: each E3 world model − R0 (v4's one-member v2 recipe) under the same MPPI at 4.5 g on A256, 64 cases × 4 atmospheres; MPPI arms seeds [0, 1, 2, 3, 4]; mean paired ln(miss); paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream crc32('v5|&lt;id>|&lt;a>|&lt;b>|&lt;metric>|&lt;seeds>|&lt;atmosphere>')), plus the interval with each case's four atmospheres resampled together; J-each met: > 0 with the 95% interval above 0, same sign in ≥ 4 of 5 seeds (per-seed McNemar tests), Holm over the four; J-equiv: r0_nojepa's 90% interval inside ±0.15; J-mech: Spearman ρ across R0, v1 and the E3 models (open-loop error at 300 s vs closed-loop log miss)
- Data on Drive: 1,280 of 1,280 paired flights (Drive's T05)
- Result: mean paired log miss +0.155 [+0.104, +0.205] (miss ratio ×1.17), holds in 5/5 seeds; cases clustered across atmospheres [+0.099, +0.207]; nominal +0.172 [+0.069, +0.275], thin ×0.88 +0.133 [+0.015, +0.273], dense ×1.12 +0.159 [-0.013, +0.321], ×0.78 / L/D ×0.80 +0.155 [+0.070, +0.243]; seed-level t (5 seeds) [+0.118, +0.192] (p = 0.0001, Holm p = 0.0004, seeds holding 5/5)
- Checked against Drive: T05 J-gru_pi: 16 of 16 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T06; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. Seed-level t-test (5 seeds; a post-freeze check, v5 audit A1): [+0.118, +0.192], agrees with the bootstrap. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): mean paired log miss +0.155 [+0.104, +0.205] (miss ratio ×1.17), holds in 5/5 seeds; cases clustered across atmospheres [+0.099, +0.207]; nominal +0.172 [+0.069, +0.275], thin ×0.88 +0.133 [+0.015, +0.273], dense ×1.12 +0.159 [-0.013, +0.321], ×0.78 / L/D ×0.80 +0.155 [+0.070, +0.243]: the same as Drive's.

**v5 J-r0_nojepa: v2's recipe (R0) beats the E3 world model r0_nojepa (it misses less)**

Verdict **supported** (status: met). Experiment: E3 (RQ2).

- Question: Does R0 beat r0_nojepa? (paired log miss r0_nojepa − R0)
- Design: each E3 world model − R0 (v4's one-member v2 recipe) under the same MPPI at 4.5 g on A256, 64 cases × 4 atmospheres; MPPI arms seeds [0, 1, 2, 3, 4]; mean paired ln(miss); paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream crc32('v5|&lt;id>|&lt;a>|&lt;b>|&lt;metric>|&lt;seeds>|&lt;atmosphere>')), plus the interval with each case's four atmospheres resampled together; J-each met: > 0 with the 95% interval above 0, same sign in ≥ 4 of 5 seeds (per-seed McNemar tests), Holm over the four; J-equiv: r0_nojepa's 90% interval inside ±0.15; J-mech: Spearman ρ across R0, v1 and the E3 models (open-loop error at 300 s vs closed-loop log miss)
- Data on Drive: 1,280 of 1,280 paired flights (Drive's T05)
- Result: mean paired log miss +0.164 [+0.116, +0.210] (miss ratio ×1.18), holds in 5/5 seeds; cases clustered across atmospheres [+0.110, +0.215]; nominal +0.174 [+0.067, +0.275], thin ×0.88 +0.168 [+0.056, +0.295], dense ×1.12 +0.153 [-0.022, +0.306], ×0.78 / L/D ×0.80 +0.160 [+0.076, +0.253]; seed-level t (5 seeds) [+0.138, +0.189] (p = 0.0001, Holm p = 0.0004, seeds holding 5/5)
- Checked against Drive: T05 J-r0_nojepa: 16 of 16 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T06; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. Seed-level t-test (5 seeds; a post-freeze check, v5 audit A1): [+0.138, +0.189], agrees with the bootstrap. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): mean paired log miss +0.164 [+0.116, +0.210] (miss ratio ×1.18), holds in 5/5 seeds; cases clustered across atmospheres [+0.110, +0.215]; nominal +0.174 [+0.067, +0.275], thin ×0.88 +0.168 [+0.056, +0.295], dense ×1.12 +0.153 [-0.022, +0.306], ×0.78 / L/D ×0.80 +0.160 [+0.076, +0.253]: the same as Drive's.

**v5 J-equiv: The JEPA objective does not matter: r0_nojepa equivalent to R0 (90% interval inside the margin)**

Verdict **contradicted** (status: not met). Experiment: E3 (RQ2).

- Question: Is r0_nojepa equivalent to R0? (90% CI inside ±0.15)
- Design: each E3 world model − R0 (v4's one-member v2 recipe) under the same MPPI at 4.5 g on A256, 64 cases × 4 atmospheres; MPPI arms seeds [0, 1, 2, 3, 4]; mean paired ln(miss); paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream crc32('v5|&lt;id>|&lt;a>|&lt;b>|&lt;metric>|&lt;seeds>|&lt;atmosphere>')), plus the interval with each case's four atmospheres resampled together; J-each met: > 0 with the 95% interval above 0, same sign in ≥ 4 of 5 seeds (per-seed McNemar tests), Holm over the four; J-equiv: r0_nojepa's 90% interval inside ±0.15; J-mech: Spearman ρ across R0, v1 and the E3 models (open-loop error at 300 s vs closed-loop log miss)
- Data on Drive: 1,280 of 1,280 paired flights (Drive's T05)
- Result: 90% CI [+0.124, +0.202]: the JEPA objective matters (R0 better); seed-level t (5 seeds, 90%) [+0.144, +0.183]
- Checked against Drive: T05 J-equiv: 16 of 16 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T06; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): 90% CI [+0.124, +0.202]: the JEPA objective matters (R0 better): the same as Drive's.

**v5 J-mech: Open-loop error predicts closed-loop miss across R0, v1 and the E3 models**

Verdict **estimate** (status: estimate). Experiment: E3 (RQ2).

- Question: Does open-loop error at 300 s predict closed-loop log miss? (Spearman ρ across 6 models)
- Design: each E3 world model − R0 (v4's one-member v2 recipe) under the same MPPI at 4.5 g on A256, 64 cases × 4 atmospheres; MPPI arms seeds [0, 1, 2, 3, 4]; mean paired ln(miss); paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream crc32('v5|&lt;id>|&lt;a>|&lt;b>|&lt;metric>|&lt;seeds>|&lt;atmosphere>')), plus the interval with each case's four atmospheres resampled together; J-each met: > 0 with the 95% interval above 0, same sign in ≥ 4 of 5 seeds (per-seed McNemar tests), Holm over the four; J-equiv: r0_nojepa's 90% interval inside ±0.15; J-mech: Spearman ρ across R0, v1 and the E3 models (open-loop error at 300 s vs closed-loop log miss)
- Data on Drive: models with both open-loop and closed-loop data: 6 (R0 and v1 from v4)
- Result: ρ = +0.37 [-0.09, +0.37]
- Checked against Drive: T05 J-mech: 16 of 16 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T06; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): ρ = +0.37 [-0.09, +0.37]: the same as Drive's.

**v5 R-dagger_fnpeg: v2 beats the RL policy dagger_fnpeg**

Verdict **open** (status: not in this notebook). Experiment: E4 (RQ3).

- Question: Does v2 beat dagger_fnpeg?
- Design: v2single − each RL policy, success@5km on A256, RL training seeds [0, 1, 2, 3, 4] paired with v2's seeds; paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream crc32('v5|&lt;id>|&lt;a>|&lt;b>|&lt;metric>|&lt;seeds>|&lt;atmosphere>')), plus the interval with each case's four atmospheres resampled together; R-each met: > 0 with the 95% interval above 0, same sign in ≥ 4 of 5 seeds (per-seed McNemar tests), Holm over Tier 1 (dagger_fnpeg, bcppo_fnpeg, ppo_hist); R-imit: dagger_fnpeg − fnpeg; R-gap: fast environment − full simulator
- Data on Drive: 0 of 15 Tier-1 policies trained; no E4 flight yet
- Result: not run
- Checked against Drive: T05 R-dagger_fnpeg: 15 of 16 equal; differs in R-dagger_fnpeg status (Drive not in this notebook, ledger not run)
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T07, T07b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): not run: the same as Drive's.

**v5 R-bcppo_fnpeg: v2 beats the RL policy bcppo_fnpeg**

Verdict **open** (status: not in this notebook). Experiment: E4 (RQ3).

- Question: Does v2 beat bcppo_fnpeg?
- Design: v2single − each RL policy, success@5km on A256, RL training seeds [0, 1, 2, 3, 4] paired with v2's seeds; paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream crc32('v5|&lt;id>|&lt;a>|&lt;b>|&lt;metric>|&lt;seeds>|&lt;atmosphere>')), plus the interval with each case's four atmospheres resampled together; R-each met: > 0 with the 95% interval above 0, same sign in ≥ 4 of 5 seeds (per-seed McNemar tests), Holm over Tier 1 (dagger_fnpeg, bcppo_fnpeg, ppo_hist); R-imit: dagger_fnpeg − fnpeg; R-gap: fast environment − full simulator
- Data on Drive: 0 of 15 Tier-1 policies trained; no E4 flight yet
- Result: not run
- Checked against Drive: T05 R-bcppo_fnpeg: 15 of 16 equal; differs in R-bcppo_fnpeg status (Drive not in this notebook, ledger not run)
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T07, T07b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): not run: the same as Drive's.

**v5 R-ppo_hist: v2 beats the RL policy ppo_hist**

Verdict **open** (status: not in this notebook). Experiment: E4 (RQ3).

- Question: Does v2 beat ppo_hist?
- Design: v2single − each RL policy, success@5km on A256, RL training seeds [0, 1, 2, 3, 4] paired with v2's seeds; paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream crc32('v5|&lt;id>|&lt;a>|&lt;b>|&lt;metric>|&lt;seeds>|&lt;atmosphere>')), plus the interval with each case's four atmospheres resampled together; R-each met: > 0 with the 95% interval above 0, same sign in ≥ 4 of 5 seeds (per-seed McNemar tests), Holm over Tier 1 (dagger_fnpeg, bcppo_fnpeg, ppo_hist); R-imit: dagger_fnpeg − fnpeg; R-gap: fast environment − full simulator
- Data on Drive: 0 of 15 Tier-1 policies trained; no E4 flight yet
- Result: not run
- Checked against Drive: T05 R-ppo_hist: 15 of 16 equal; differs in R-ppo_hist status (Drive not in this notebook, ledger not run)
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T07, T07b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): not run: the same as Drive's.

**v5 R-imit: The imitation gap of DAgger behind its FNPEG expert**

Verdict **open** (status: not in this notebook). Experiment: E4 (RQ3).

- Question: Imitation gap (dagger_fnpeg − fnpeg, estimate)
- Design: v2single − each RL policy, success@5km on A256, RL training seeds [0, 1, 2, 3, 4] paired with v2's seeds; paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream crc32('v5|&lt;id>|&lt;a>|&lt;b>|&lt;metric>|&lt;seeds>|&lt;atmosphere>')), plus the interval with each case's four atmospheres resampled together; R-each met: > 0 with the 95% interval above 0, same sign in ≥ 4 of 5 seeds (per-seed McNemar tests), Holm over Tier 1 (dagger_fnpeg, bcppo_fnpeg, ppo_hist); R-imit: dagger_fnpeg − fnpeg; R-gap: fast environment − full simulator
- Data on Drive: 0 of 15 Tier-1 policies trained; no E4 flight yet
- Result: not run
- Checked against Drive: T05 R-imit: 15 of 16 equal; differs in R-imit status (Drive not in this notebook, ledger not run)
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T07, T07b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): not run: the same as Drive's.

**v5 R-gap: The RL policies' sim-to-sim gap**

Verdict **open** (status: not in this notebook). Experiment: E4 (RQ3).

- Question: Sim-to-sim gap (success@5km fast env − full simulator, same policy and A256 cases)
- Design: v2single − each RL policy, success@5km on A256, RL training seeds [0, 1, 2, 3, 4] paired with v2's seeds; paired hierarchical bootstrap (seeds, then cases within each atmosphere; 10,000 resamples; stream crc32('v5|&lt;id>|&lt;a>|&lt;b>|&lt;metric>|&lt;seeds>|&lt;atmosphere>')), plus the interval with each case's four atmospheres resampled together; R-each met: > 0 with the 95% interval above 0, same sign in ≥ 4 of 5 seeds (per-seed McNemar tests), Holm over Tier 1 (dagger_fnpeg, bcppo_fnpeg, ppo_hist); R-imit: dagger_fnpeg − fnpeg; R-gap: fast environment − full simulator
- Data on Drive: 0 of 15 Tier-1 policies trained; no E4 flight yet
- Result: not run
- Checked against Drive: T05 R-gap: 15 of 16 equal; differs in R-gap status (Drive not in this notebook, ledger not run)
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T07, T07b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): not run: the same as Drive's.

**v5 Q1-classical: classical meets the ORB-1 accuracy requirement (P(miss ≤ 10 km), 90% lower bound ≥ 0.99865)**

Verdict **contradicted** (status: not met). Experiment: ORB-1 (RQ4).

- Question: Does classical meet the accuracy requirement? (P(miss ≤ 10 km) LCB ≥ 0.99865)
- Design: ORB-1 (the frozen configs/benchmark_v5/ORB1.csv): Q1, the one-sided 90% Clopper-Pearson lower bound on P(miss ≤ 10 km) must reach 0.99865, a fail is final at 2 misses beyond 10 km; Q2, the share of flights within the crew g-duration limits (NASA-STD-3000, deconditioned crew) with its 95% interval, descriptive
- Data on Drive: 1,000 of 3,000 paired flights (Drive's T05); 1000 of 1000 block-1 cases flown (3000 in all three blocks)
- Result: 1000 of 3000 cases flown, 33 beyond 10 km, LCB 0.95853
- Checked against Drive: T05 Q1-classical: 16 of 16 cells equal; T08 ORB1 | classical | all: 10 of 10 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T08, T08b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): 1000 of 3000 cases flown, 33 beyond 10 km, LCB 0.95853: the same as Drive's. Flights are incomplete by the table's own count (1,000 of 3,000); the registry keeps this row provisional.

**v5 Q1-fnpeg: fnpeg meets the ORB-1 accuracy requirement (P(miss ≤ 10 km), 90% lower bound ≥ 0.99865)**

Verdict **contradicted** (status: not met). Experiment: ORB-1 (RQ4).

- Question: Does fnpeg meet the accuracy requirement? (P(miss ≤ 10 km) LCB ≥ 0.99865)
- Design: ORB-1 (the frozen configs/benchmark_v5/ORB1.csv): Q1, the one-sided 90% Clopper-Pearson lower bound on P(miss ≤ 10 km) must reach 0.99865, a fail is final at 2 misses beyond 10 km; Q2, the share of flights within the crew g-duration limits (NASA-STD-3000, deconditioned crew) with its 95% interval, descriptive
- Data on Drive: 1,000 of 3,000 paired flights (Drive's T05); 1000 of 1000 block-1 cases flown (3000 in all three blocks)
- Result: 1000 of 3000 cases flown, 2 beyond 10 km, LCB 0.99469
- Checked against Drive: T05 Q1-fnpeg: 16 of 16 cells equal; T08 ORB1 | fnpeg | all: 10 of 10 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T08, T08b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): 1000 of 3000 cases flown, 2 beyond 10 km, LCB 0.99469: the same as Drive's. Flights are incomplete by the table's own count (1,000 of 3,000); the registry keeps this row provisional.

**v5 Q1-mppi_filtered: mppi_filtered meets the ORB-1 accuracy requirement (P(miss ≤ 10 km), 90% lower bound ≥ 0.99865)**

Verdict **contradicted** (status: not met). Experiment: ORB-1 (RQ4).

- Question: Does mppi_filtered meet the accuracy requirement? (P(miss ≤ 10 km) LCB ≥ 0.99865)
- Design: ORB-1 (the frozen configs/benchmark_v5/ORB1.csv): Q1, the one-sided 90% Clopper-Pearson lower bound on P(miss ≤ 10 km) must reach 0.99865, a fail is final at 2 misses beyond 10 km; Q2, the share of flights within the crew g-duration limits (NASA-STD-3000, deconditioned crew) with its 95% interval, descriptive
- Data on Drive: 1,000 of 3,000 paired flights (Drive's T05); 1000 of 1000 block-1 cases flown (3000 in all three blocks)
- Result: 1000 of 3000 cases flown, 334 beyond 10 km, LCB 0.64615
- Checked against Drive: T05 Q1-mppi_filtered: 16 of 16 cells equal; T08 ORB1 | mppi_filtered | all: 10 of 10 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T08, T08b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): 1000 of 3000 cases flown, 334 beyond 10 km, LCB 0.64615: the same as Drive's. Flights are incomplete by the table's own count (1,000 of 3,000); the registry keeps this row provisional.

**v5 Q1-predguid: predguid meets the ORB-1 accuracy requirement (P(miss ≤ 10 km), 90% lower bound ≥ 0.99865)**

Verdict **contradicted** (status: not met). Experiment: ORB-1 (RQ4).

- Question: Does predguid meet the accuracy requirement? (P(miss ≤ 10 km) LCB ≥ 0.99865)
- Design: ORB-1 (the frozen configs/benchmark_v5/ORB1.csv): Q1, the one-sided 90% Clopper-Pearson lower bound on P(miss ≤ 10 km) must reach 0.99865, a fail is final at 2 misses beyond 10 km; Q2, the share of flights within the crew g-duration limits (NASA-STD-3000, deconditioned crew) with its 95% interval, descriptive
- Data on Drive: 1,000 of 3,000 paired flights (Drive's T05); 1000 of 1000 block-1 cases flown (3000 in all three blocks)
- Result: 1000 of 3000 cases flown, 195 beyond 10 km, LCB 0.78800
- Checked against Drive: T05 Q1-predguid: 16 of 16 cells equal; T08 ORB1 | predguid | all: 10 of 10 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T08, T08b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): 1000 of 3000 cases flown, 195 beyond 10 km, LCB 0.78800: the same as Drive's. Flights are incomplete by the table's own count (1,000 of 3,000); the registry keeps this row provisional.

**v5 Q1-v2single: v2single meets the ORB-1 accuracy requirement (P(miss ≤ 10 km), 90% lower bound ≥ 0.99865)**

Verdict **contradicted** (status: not met). Experiment: ORB-1 (RQ4).

- Question: Does v2single meet the accuracy requirement? (P(miss ≤ 10 km) LCB ≥ 0.99865)
- Design: ORB-1 (the frozen configs/benchmark_v5/ORB1.csv): Q1, the one-sided 90% Clopper-Pearson lower bound on P(miss ≤ 10 km) must reach 0.99865, a fail is final at 2 misses beyond 10 km; Q2, the share of flights within the crew g-duration limits (NASA-STD-3000, deconditioned crew) with its 95% interval, descriptive
- Data on Drive: 1,000 of 3,000 paired flights (Drive's T05); 1000 of 1000 block-1 cases flown (3000 in all three blocks)
- Result: 1000 of 3000 cases flown, 329 beyond 10 km, LCB 0.65122
- Checked against Drive: T05 Q1-v2single: 16 of 16 cells equal; T08 ORB1 | v2single | all: 10 of 10 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T08, T08b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): 1000 of 3000 cases flown, 329 beyond 10 km, LCB 0.65122: the same as Drive's. Flights are incomplete by the table's own count (1,000 of 3,000); the registry keeps this row provisional.

**v5 Q2-classical: classical's share of ORB-1 flights within the crew g-duration limits**

Verdict **estimate** (status: estimate). Experiment: ORB-1 (RQ4).

- Question: Does classical respect the crew g-duration limits? (descriptive)
- Design: ORB-1 (the frozen configs/benchmark_v5/ORB1.csv): Q1, the one-sided 90% Clopper-Pearson lower bound on P(miss ≤ 10 km) must reach 0.99865, a fail is final at 2 misses beyond 10 km; Q2, the share of flights within the crew g-duration limits (NASA-STD-3000, deconditioned crew) with its 95% interval, descriptive
- Data on Drive: 1000 of 1000 block-1 cases flown (3000 in all three blocks)
- Result: 99.0% of flights compliant [98.2, 99.5]
- Checked against Drive: T05 Q2-classical: 16 of 16 cells equal; T08 ORB1 | classical | all: 10 of 10 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T08, T08b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): 99.0% of flights compliant [98.2, 99.5]: the same as Drive's.

**v5 Q2-fnpeg: fnpeg's share of ORB-1 flights within the crew g-duration limits**

Verdict **estimate** (status: estimate). Experiment: ORB-1 (RQ4).

- Question: Does fnpeg respect the crew g-duration limits? (descriptive)
- Design: ORB-1 (the frozen configs/benchmark_v5/ORB1.csv): Q1, the one-sided 90% Clopper-Pearson lower bound on P(miss ≤ 10 km) must reach 0.99865, a fail is final at 2 misses beyond 10 km; Q2, the share of flights within the crew g-duration limits (NASA-STD-3000, deconditioned crew) with its 95% interval, descriptive
- Data on Drive: 1000 of 1000 block-1 cases flown (3000 in all three blocks)
- Result: 97.2% of flights compliant [96.0, 98.1]
- Checked against Drive: T05 Q2-fnpeg: 16 of 16 cells equal; T08 ORB1 | fnpeg | all: 10 of 10 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T08, T08b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): 97.2% of flights compliant [96.0, 98.1]: the same as Drive's.

**v5 Q2-mppi_filtered: mppi_filtered's share of ORB-1 flights within the crew g-duration limits**

Verdict **estimate** (status: estimate). Experiment: ORB-1 (RQ4).

- Question: Does mppi_filtered respect the crew g-duration limits? (descriptive)
- Design: ORB-1 (the frozen configs/benchmark_v5/ORB1.csv): Q1, the one-sided 90% Clopper-Pearson lower bound on P(miss ≤ 10 km) must reach 0.99865, a fail is final at 2 misses beyond 10 km; Q2, the share of flights within the crew g-duration limits (NASA-STD-3000, deconditioned crew) with its 95% interval, descriptive
- Data on Drive: 1000 of 1000 block-1 cases flown (3000 in all three blocks)
- Result: 99.2% of flights compliant [98.4, 99.7]
- Checked against Drive: T05 Q2-mppi_filtered: 16 of 16 cells equal; T08 ORB1 | mppi_filtered | all: 10 of 10 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T08, T08b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): 99.2% of flights compliant [98.4, 99.7]: the same as Drive's.

**v5 Q2-predguid: predguid's share of ORB-1 flights within the crew g-duration limits**

Verdict **estimate** (status: estimate). Experiment: ORB-1 (RQ4).

- Question: Does predguid respect the crew g-duration limits? (descriptive)
- Design: ORB-1 (the frozen configs/benchmark_v5/ORB1.csv): Q1, the one-sided 90% Clopper-Pearson lower bound on P(miss ≤ 10 km) must reach 0.99865, a fail is final at 2 misses beyond 10 km; Q2, the share of flights within the crew g-duration limits (NASA-STD-3000, deconditioned crew) with its 95% interval, descriptive
- Data on Drive: 1000 of 1000 block-1 cases flown (3000 in all three blocks)
- Result: 99.7% of flights compliant [99.1, 99.9]
- Checked against Drive: T05 Q2-predguid: 16 of 16 cells equal; T08 ORB1 | predguid | all: 10 of 10 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T08, T08b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): 99.7% of flights compliant [99.1, 99.9]: the same as Drive's.

**v5 Q2-v2single: v2single's share of ORB-1 flights within the crew g-duration limits**

Verdict **estimate** (status: estimate). Experiment: ORB-1 (RQ4).

- Question: Does v2single respect the crew g-duration limits? (descriptive)
- Design: ORB-1 (the frozen configs/benchmark_v5/ORB1.csv): Q1, the one-sided 90% Clopper-Pearson lower bound on P(miss ≤ 10 km) must reach 0.99865, a fail is final at 2 misses beyond 10 km; Q2, the share of flights within the crew g-duration limits (NASA-STD-3000, deconditioned crew) with its 95% interval, descriptive
- Data on Drive: 1000 of 1000 block-1 cases flown (3000 in all three blocks)
- Result: 99.6% of flights compliant [99.0, 99.9]
- Checked against Drive: T05 Q2-v2single: 16 of 16 cells equal; T08 ORB1 | v2single | all: 10 of 10 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T08, T08b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): 99.6% of flights compliant [99.0, 99.9]: the same as Drive's.

**v5 Q3a: v2 beats FNPEG on ORB-1 block 1**

Verdict **contradicted** (status: not met). Experiment: ORB-1 (RQ4).

- Question: Does v2 beat fnpeg on ORB-1 block 1? (v2single − fnpeg)
- Design: ORB-1 block 1: v2single − FNPEG / PredGuid, success@5km paired by case, cases resampled within training-seed strata (case mod 5); met: > 0 with the 95% interval above 0, Holm over Q3a, Q3b; '-sens': the same on the load-feasible cases, within the load limit, and per target
- Data on Drive: 1,000 of 1,000 paired flights (Drive's T05)
- Result: success@5km -30.6 pp [-33.7, -27.6] over 1000 cases (seeds, then cases within each seed, resampled); seed-level t (5 seeds) [-32.3, -28.9] (p = 0.0001, Holm p = 0.0002)
- Checked against Drive: T05 Q3a: 13 of 16 equal; differs in Q3a measured (Drive success@5km -30.6 pp [-33.7, -27.6] over 1000 cases (seeds, then cases within each seed, resampled), ledger success@5km -30.6 pp [-33.5, -27.8] over 1000 cases); Q3a ci_lo (Drive -33.7, ledger -33.5); Q3a ci_hi (Drive -27.6, ledger -27.800000000000004)
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T08, T08b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km -30.6 pp [-33.5, -27.8] over 1000 cases. The point estimates agree; the intervals differ by design: from 4c4b011 (7311be7) the study resamples seeds, then cases within each seed, where the frozen scheme resamples cases within training-seed strata.

**v5 Q3b: v2 beats PredGuid on ORB-1 block 1**

Verdict **contradicted** (status: not met). Experiment: ORB-1 (RQ4).

- Question: Does v2 beat predguid on ORB-1 block 1? (v2single − predguid)
- Design: ORB-1 block 1: v2single − FNPEG / PredGuid, success@5km paired by case, cases resampled within training-seed strata (case mod 5); met: > 0 with the 95% interval above 0, Holm over Q3a, Q3b; '-sens': the same on the load-feasible cases, within the load limit, and per target
- Data on Drive: 1,000 of 1,000 paired flights (Drive's T05)
- Result: success@5km -9.4 pp [-11.6, -7.3] over 1000 cases (seeds, then cases within each seed, resampled); seed-level t (5 seeds) [-11.3, -7.5] (p = 0.0001, Holm p = 0.0002)
- Checked against Drive: T05 Q3b: 13 of 16 equal; differs in Q3b measured (Drive success@5km -9.4 pp [-11.6, -7.3] over 1000 cases (seeds, then cases within each seed, resampled), ledger success@5km -9.4 pp [-11.2, -7.6] over 1000 cases); Q3b ci_lo (Drive -11.6, ledger -11.200000000000001); Q3b ci_hi (Drive -7.3, ledger -7.6)
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T08, T08b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km -9.4 pp [-11.2, -7.6] over 1000 cases. The point estimates agree; the intervals differ by design: from 4c4b011 (7311be7) the study resamples seeds, then cases within each seed, where the frozen scheme resamples cases within training-seed strata.

**v5 Q3a-sens: Sensitivity analysis (no claim)**

Verdict **estimate** (status: estimate). Experiment: ORB-1 (RQ4).

- Question: Is Q3a driven by target 0 or by the load limit? (v2single − fnpeg; sensitivity estimates, T08b)
- Design: ORB-1 block 1: v2single − FNPEG / PredGuid, success@5km paired by case, cases resampled within training-seed strata (case mod 5); met: > 0 with the 95% interval above 0, Holm over Q3a, Q3b; '-sens': the same on the load-feasible cases, within the load limit, and per target
- Data on Drive: v2single: 1000 ORB-1 flights; block 1 has 1000 cases
- Result: load-feasible cases (4.5 g at constant bank): -1.6 pp [-3.1, -0.4] (n 677); within 5 km and peak g <= 4.6: +0.5 pp [+0.0, +1.5] (n 1000); target 0 only: -91.6 pp [-95.5, -87.3] (n 334); target 1 only: +0.0 pp [+0.0, +0.0] (n 333); target 2 only: +0.0 pp [+0.0, +0.0] (n 333)
- Checked against Drive: T05 Q3a-sens: 15 of 16 equal; differs in Q3a-sens measured (Drive load-feasible cases (4.5 g at constant bank): -1.6 pp [-3.1, -0.4] (n 677); within 5 km and peak g <= 4.6: +0.5 pp [+0.0, +1.5] (n 1000); target 0 only: -91.6 pp [-95.5, -87.3] (n 334); target 1 only: +0.0 pp [+0.0, +0.0] (n 333); target 2 only: +0.0 pp [+0.0, +0.0] (n 333), ledger load-feasible cases (4.5 g at constant bank): -1.6 pp [-2.7, -0.7] (n 677); within 5 km and peak g <= 4.6: +0.5 pp [+0.1, +1.0] (n 1000); target 0 only: -91.6 pp [-94.3, -88.6] (n 334); target 1 only: +0.0 pp [+0.0, +0.0] (n 333); target 2 only: +0.0 pp [+0.0, +0.0] (n 333))
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T08, T08b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): load-feasible cases (4.5 g at constant bank): -1.6 pp [-2.7, -0.7] (n 677); within 5 km and peak g <= 4.6: +0.5 pp [+0.1, +1.0] (n 1000); target 0 only: -91.6 pp [-94.3, -88.6] (n 334); target 1 only: +0.0 pp [+0.0, +0.0] (n 333); target 2 only: +0.0 pp [+0.0, +0.0] (n 333). See section 3.2 for the cells that differ.

**v5 Q3b-sens: Sensitivity analysis (no claim)**

Verdict **estimate** (status: estimate). Experiment: ORB-1 (RQ4).

- Question: Is Q3b driven by target 0 or by the load limit? (v2single − predguid; sensitivity estimates, T08b)
- Design: ORB-1 block 1: v2single − FNPEG / PredGuid, success@5km paired by case, cases resampled within training-seed strata (case mod 5); met: > 0 with the 95% interval above 0, Holm over Q3a, Q3b; '-sens': the same on the load-feasible cases, within the load limit, and per target
- Data on Drive: v2single: 1000 ORB-1 flights; block 1 has 1000 cases
- Result: load-feasible cases (4.5 g at constant bank): -1.5 pp [-2.8, -0.4] (n 677); within 5 km and peak g <= 4.6: -5.8 pp [-7.6, -4.0] (n 1000); target 0 only: -28.1 pp [-34.2, -22.1] (n 334); target 1 only: +0.0 pp [+0.0, +0.0] (n 333); target 2 only: +0.0 pp [+0.0, +0.0] (n 333)
- Checked against Drive: T05 Q3b-sens: 15 of 16 equal; differs in Q3b-sens measured (Drive load-feasible cases (4.5 g at constant bank): -1.5 pp [-2.8, -0.4] (n 677); within 5 km and peak g <= 4.6: -5.8 pp [-7.6, -4.0] (n 1000); target 0 only: -28.1 pp [-34.2, -22.1] (n 334); target 1 only: +0.0 pp [+0.0, +0.0] (n 333); target 2 only: +0.0 pp [+0.0, +0.0] (n 333), ledger load-feasible cases (4.5 g at constant bank): -1.5 pp [-2.4, -0.6] (n 677); within 5 km and peak g <= 4.6: -5.8 pp [-7.3, -4.4] (n 1000); target 0 only: -28.1 pp [-32.9, -23.4] (n 334); target 1 only: +0.0 pp [+0.0, +0.0] (n 333); target 2 only: +0.0 pp [+0.0, +0.0] (n 333))
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T08, T08b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): load-feasible cases (4.5 g at constant bank): -1.5 pp [-2.4, -0.6] (n 677); within 5 km and peak g <= 4.6: -5.8 pp [-7.3, -4.4] (n 1000); target 0 only: -28.1 pp [-32.9, -23.4] (n 334); target 1 only: +0.0 pp [+0.0, +0.0] (n 333); target 2 only: +0.0 pp [+0.0, +0.0] (n 333). See section 3.2 for the cells that differ.

**v5 D1: v2 beats FNPEG under density shear (DS1)**

Verdict **not supported** (status: not met). Experiment: DS1.

- Question: Does v2 beat fnpeg under density shear? (v2single − fnpeg, DS1)
- Design: DS1 (four altitude-varying density profiles) on A256's 64 cases: v2single − FNPEG / PredGuid, success@5km paired by condition, a case's conditions averaged, cases resampled within training-seed strata; met: > 0 with the 95% interval above 0, Holm over D1 and D2
- Data on Drive: 256 of 256 paired flights (Drive's T05)
- Result: success@5km -1.6 pp [-3.8, +0.0] over 64 cases (atmospheres averaged within a case); per atmosphere {"gram_like": -4.69, "gram_like_lift": -1.56, "shear_dense_high": 0.0, "shear_dense_low": 0.0}; seed-level t (5 seeds) [-3.5, +0.5] (p = 0.117, Holm p = 0.235)
- Checked against Drive: T05 D1: 11 of 16 equal; differs in D1 measured (Drive success@5km -1.6 pp [-3.8, +0.0] over 64 cases (atmospheres averaged within a case); per atmosphere {"gram_like": -4.69, "gram_like_lift": -1.56, "shear_dense_high": 0.0, "shear_dense_low": 0.0}, ledger success@5km -1.6 pp [-3.1, -0.4] over 64 cases (atmospheres averaged within a case); per atmosphere {"gram_like": -4.69, "gram_like_lift": -1.56, "shear_dense_high": 0.0, "shear_dense_low": 0.0}); D1 ci_lo (Drive -3.8461538461538463, ledger -3.125); D1 ci_hi (Drive 0.0, ledger -0.390625); D1 p (Drive 0.1174, ledger 0.025)
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T13, T13b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km -1.6 pp [-3.1, -0.4] over 64 cases (atmospheres averaged within a case); per atmosphere {"gram_like": -4.69, "gram_like_lift": -1.56, "shear_dense_high": 0.0, "shear_dense_low": 0.0}. The point estimates agree; the intervals differ by design: from 4c4b011 (7311be7) the study resamples seeds, then cases within each seed, where the frozen scheme resamples cases within training-seed strata.

**v5 D2: v2 beats PredGuid under density shear (DS1)**

Verdict **not supported** (status: not met). Experiment: DS1.

- Question: Does v2 beat predguid under density shear? (v2single − predguid, DS1)
- Design: DS1 (four altitude-varying density profiles) on A256's 64 cases: v2single − FNPEG / PredGuid, success@5km paired by condition, a case's conditions averaged, cases resampled within training-seed strata; met: > 0 with the 95% interval above 0, Holm over D1 and D2
- Data on Drive: 256 of 256 paired flights (Drive's T05)
- Result: success@5km -0.4 pp [-2.7, +1.6] over 64 cases (atmospheres averaged within a case); per atmosphere {"gram_like": -4.69, "gram_like_lift": 3.12, "shear_dense_high": 0.0, "shear_dense_low": 0.0}; seed-level t (5 seeds) [-2.4, +1.6] (p = 0.896, Holm p = 0.896)
- Checked against Drive: T05 D2: 11 of 16 equal; differs in D2 measured (Drive success@5km -0.4 pp [-2.7, +1.6] over 64 cases (atmospheres averaged within a case); per atmosphere {"gram_like": -4.69, "gram_like_lift": 3.12, "shear_dense_high": 0.0, "shear_dense_low": 0.0}, ledger success@5km -0.4 pp [-2.0, +1.2] over 64 cases (atmospheres averaged within a case); per atmosphere {"gram_like": -4.69, "gram_like_lift": 3.12, "shear_dense_high": 0.0, "shear_dense_low": 0.0}); D2 ci_lo (Drive -2.6923076923076925, ledger -1.953125); D2 ci_hi (Drive 1.5625, ledger 1.171875); D2 p (Drive 0.8958, ledger 0.803)
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T13, T13b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km -0.4 pp [-2.0, +1.2] over 64 cases (atmospheres averaged within a case); per atmosphere {"gram_like": -4.69, "gram_like_lift": 3.12, "shear_dense_high": 0.0, "shear_dense_low": 0.0}. The point estimates agree; the intervals differ by design: from 4c4b011 (7311be7) the study resamples seeds, then cases within each seed, where the frozen scheme resamples cases within training-seed strata.

**v5 D3: Estimate (no claim)**

Verdict **estimate** (status: estimate). Experiment: DS1 (DS1 (estimate)).

- Question: Does v2 beat mppi_filtered under density shear? (v2single − mppi_filtered, DS1)
- Design: DS1 (four altitude-varying density profiles) on A256's 64 cases: v2single − FNPEG / PredGuid, success@5km paired by condition, a case's conditions averaged, cases resampled within training-seed strata; met: > 0 with the 95% interval above 0, Holm over D1 and D2
- Data on Drive: 256 of 256 paired flights (Drive's T05)
- Result: success@5km -1.2 pp [-2.7, +0.0] over 64 cases (atmospheres averaged within a case); per atmosphere {"gram_like": -4.69, "gram_like_lift": -1.56, "shear_dense_high": 1.56, "shear_dense_low": 0.0}; seed-level t (5 seeds) [-2.5, +0.2]
- Checked against Drive: T05 D3: 16 of 16 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T13, T13b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km -1.2 pp [-2.7, +0.0] over 64 cases (atmospheres averaged within a case); per atmosphere {"gram_like": -4.69, "gram_like_lift": -1.56, "shear_dense_high": 1.56, "shear_dense_low": 0.0}: the same as Drive's.

**v5 D4: Estimate (no claim)**

Verdict **estimate** (status: estimate). Experiment: DS1 (DS1 (estimate)).

- Question: Does v2 beat classical under density shear? (v2single − classical, DS1)
- Design: DS1 (four altitude-varying density profiles) on A256's 64 cases: v2single − FNPEG / PredGuid, success@5km paired by condition, a case's conditions averaged, cases resampled within training-seed strata; met: > 0 with the 95% interval above 0, Holm over D1 and D2
- Data on Drive: 256 of 256 paired flights (Drive's T05)
- Result: success@5km +53.9 pp [+41.8, +66.9] over 64 cases (atmospheres averaged within a case); per atmosphere {"gram_like": 40.62, "gram_like_lift": 75.0, "shear_dense_high": 48.44, "shear_dense_low": 51.56}; seed-level t (5 seeds) [+42.3, +66.0]
- Checked against Drive: T05 D4: 13 of 16 equal; differs in D4 measured (Drive success@5km +53.9 pp [+41.8, +66.9] over 64 cases (atmospheres averaged within a case); per atmosphere {"gram_like": 40.62, "gram_like_lift": 75.0, "shear_dense_high": 48.44, "shear_dense_low": 51.56}, ledger success@5km +53.9 pp [+43.4, +63.7] over 64 cases (atmospheres averaged within a case); per atmosphere {"gram_like": 40.62, "gram_like_lift": 75.0, "shear_dense_high": 48.44, "shear_dense_low": 51.56}); D4 ci_lo (Drive 41.79361979166667, ledger 43.359375); D4 ci_hi (Drive 66.92338709677419, ledger 63.671875)
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T13, T13b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km +53.9 pp [+43.4, +63.7] over 64 cases (atmospheres averaged within a case); per atmosphere {"gram_like": 40.62, "gram_like_lift": 75.0, "shear_dense_high": 48.44, "shear_dense_low": 51.56}. The point estimates agree; the intervals differ by design: from 4c4b011 (7311be7) the study resamples seeds, then cases within each seed, where the frozen scheme resamples cases within training-seed strata.

**v5 D-shift: How much each arm loses under density shear**

Verdict **estimate** (status: estimate). Experiment: DS1 (DS1 (estimate)).

- Question: How much does each arm lose from A256 (constant errors) to DS1 (density shear), same 64 cases? (descriptive)
- Design: each arm's success@5km on DS1 minus its success@5km on A256's same cases (all four A256 atmospheres); descriptive (the error sets differ, so this is not a paired effect)
- Data on Drive: R0: 256 DS1 flights; classical: 256 DS1 flights; fnpeg: 256 DS1 flights; gru_direct: 256 DS1 flights; gru_pi: 256 DS1 flights; mlp_direct: 256 DS1 flights; mppi_filtered: 256 DS1 flights; predguid: 256 DS1 flights; r0_nojepa: 256 DS1 flights; v2single: 256 DS1 flights
- Result: R0 -0.2 pp; classical +0.4 pp; fnpeg +1.6 pp; gru_direct +1.1 pp; gru_pi -2.0 pp; mlp_direct -2.4 pp; mppi_filtered +1.7 pp; predguid +21.5 pp; r0_nojepa +0.0 pp; v2single +0.2 pp
- Checked against Drive: T05 D-shift: 16 of 16 cells equal; T13b (10 rows): 70 of 70 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T13, T13b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): R0 -0.2 pp; classical +0.4 pp; fnpeg +1.6 pp; gru_direct +1.1 pp; gru_pi -2.0 pp; mlp_direct -2.4 pp; mppi_filtered +1.7 pp; predguid +21.5 pp; r0_nojepa +0.0 pp; v2single +0.2 pp: the same as Drive's.

**v5 A1: v2 beats FNPEG on the published Orion aerodynamics (AS1)**

Verdict **supported** (status: met). Experiment: AS1.

- Question: Does v2 beat fnpeg when the true vehicle has the published Orion aerodynamics? (v2single − fnpeg, AS1)
- Design: AS1 (the true vehicle on the published Orion trim aerodynamics) on A256's 64 cases: v2single − FNPEG / PredGuid, success@5km paired by condition, a case's conditions averaged, cases resampled within training-seed strata; met: > 0 with the 95% interval above 0, Holm over A1 and A2; '-reach': the same on the conditions whose target the true vehicle can still reach (120 of 128)
- Data on Drive: 128 of 128 paired flights (Drive's T05)
- Result: success@5km +37.5 pp [+21.9, +53.1] over 64 cases (vehicles averaged within a case); per vehicle {"bibb_ld": 39.06, "bibb_ld_cd": 35.94}; seed-level t (5 seeds) [+18.2, +56.4] (p = 0.0001, Holm p = 0.0002)
- Checked against Drive: T05 A1: 13 of 16 equal; differs in A1 measured (Drive success@5km +37.5 pp [+21.9, +53.1] over 64 cases (vehicles averaged within a case); per vehicle {"bibb_ld": 39.06, "bibb_ld_cd": 35.94}, ledger success@5km +37.5 pp [+27.3, +47.7] over 64 cases (vehicles averaged within a case); per vehicle {"bibb_ld": 39.06, "bibb_ld_cd": 35.94}); A1 ci_lo (Drive 21.87247983870968, ledger 27.34375); A1 ci_hi (Drive 53.07692307692308, ledger 47.65625)
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T14, T14b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km +37.5 pp [+27.3, +47.7] over 64 cases (vehicles averaged within a case); per vehicle {"bibb_ld": 39.06, "bibb_ld_cd": 35.94}. The point estimates agree; the intervals differ by design: from 4c4b011 (7311be7) the study resamples seeds, then cases within each seed, where the frozen scheme resamples cases within training-seed strata.

**v5 A1-reach: Sensitivity analysis (no claim)**

Verdict **estimate** (status: estimate). Experiment: AS1 (AS1 (estimate)).

- Question: A1 on the conditions whose target the true vehicle can still reach within 4.5 g (sensitivity estimate)
- Design: AS1 (the true vehicle on the published Orion trim aerodynamics) on A256's 64 cases: v2single − FNPEG / PredGuid, success@5km paired by condition, a case's conditions averaged, cases resampled within training-seed strata; met: > 0 with the 95% interval above 0, Holm over A1 and A2; '-reach': the same on the conditions whose target the true vehicle can still reach (120 of 128)
- Data on Drive: v2single: 128 AS1 flights of 128
- Result: success@5km +40.0 pp [+23.7, +55.6] (120 of 120 reachable conditions flown by both); seed-level t (5 seeds) [+20.1, +59.1]
- Checked against Drive: T05 A1-reach: 13 of 16 equal; differs in A1-reach measured (Drive success@5km +40.0 pp [+23.7, +55.6] (120 of 120 reachable conditions flown by both), ledger success@5km +40.0 pp [+29.2, +50.8] (120 of 120 reachable conditions flown by both)); A1-reach ci_lo (Drive 23.728813559322035, ledger 29.166666666666668); A1-reach ci_hi (Drive 55.64516129032258, ledger 50.83333333333333)
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T14, T14b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km +40.0 pp [+29.2, +50.8] (120 of 120 reachable conditions flown by both). The point estimates agree; the intervals differ by design: from 4c4b011 (7311be7) the study resamples seeds, then cases within each seed, where the frozen scheme resamples cases within training-seed strata.

**v5 A2: v2 beats PredGuid on the published Orion aerodynamics (AS1)**

Verdict **supported** (status: met). Experiment: AS1.

- Question: Does v2 beat predguid when the true vehicle has the published Orion aerodynamics? (v2single − predguid, AS1)
- Design: AS1 (the true vehicle on the published Orion trim aerodynamics) on A256's 64 cases: v2single − FNPEG / PredGuid, success@5km paired by condition, a case's conditions averaged, cases resampled within training-seed strata; met: > 0 with the 95% interval above 0, Holm over A1 and A2; '-reach': the same on the conditions whose target the true vehicle can still reach (120 of 128)
- Data on Drive: 128 of 128 paired flights (Drive's T05)
- Result: success@5km +28.9 pp [+13.3, +46.2] over 64 cases (vehicles averaged within a case); per vehicle {"bibb_ld": 29.69, "bibb_ld_cd": 28.12}; seed-level t (5 seeds) [+9.7, +47.6] (p = 0.0004, Holm p = 0.0004)
- Checked against Drive: T05 A2: 11 of 16 equal; differs in A2 measured (Drive success@5km +28.9 pp [+13.3, +46.2] over 64 cases (vehicles averaged within a case); per vehicle {"bibb_ld": 29.69, "bibb_ld_cd": 28.12}, ledger success@5km +28.9 pp [+18.0, +39.8] over 64 cases (vehicles averaged within a case); per vehicle {"bibb_ld": 29.69, "bibb_ld_cd": 28.12}); A2 ci_lo (Drive 13.28125, ledger 17.96875); A2 ci_hi (Drive 46.15384615384615, ledger 39.84375); A2 p (Drive 0.0004, ledger 0.0001)
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T14, T14b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km +28.9 pp [+18.0, +39.8] over 64 cases (vehicles averaged within a case); per vehicle {"bibb_ld": 29.69, "bibb_ld_cd": 28.12}. The point estimates agree; the intervals differ by design: from 4c4b011 (7311be7) the study resamples seeds, then cases within each seed, where the frozen scheme resamples cases within training-seed strata.

**v5 A2-reach: Sensitivity analysis (no claim)**

Verdict **estimate** (status: estimate). Experiment: AS1 (AS1 (estimate)).

- Question: A2 on the conditions whose target the true vehicle can still reach within 4.5 g (sensitivity estimate)
- Design: AS1 (the true vehicle on the published Orion trim aerodynamics) on A256's 64 cases: v2single − FNPEG / PredGuid, success@5km paired by condition, a case's conditions averaged, cases resampled within training-seed strata; met: > 0 with the 95% interval above 0, Holm over A1 and A2; '-reach': the same on the conditions whose target the true vehicle can still reach (120 of 128)
- Data on Drive: v2single: 128 AS1 flights of 128
- Result: success@5km +30.8 pp [+14.4, +48.4] (120 of 120 reachable conditions flown by both); seed-level t (5 seeds) [+10.1, +50.9]
- Checked against Drive: T05 A2-reach: 13 of 16 equal; differs in A2-reach measured (Drive success@5km +30.8 pp [+14.4, +48.4] (120 of 120 reachable conditions flown by both), ledger success@5km +30.8 pp [+19.2, +42.5] (120 of 120 reachable conditions flown by both)); A2-reach ci_lo (Drive 14.40677966101695, ledger 19.166666666666668); A2-reach ci_hi (Drive 48.38709677419355, ledger 42.5)
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T14, T14b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km +30.8 pp [+19.2, +42.5] (120 of 120 reachable conditions flown by both). The point estimates agree; the intervals differ by design: from 4c4b011 (7311be7) the study resamples seeds, then cases within each seed, where the frozen scheme resamples cases within training-seed strata.

**v5 A3: Estimate (no claim)**

Verdict **estimate** (status: estimate). Experiment: AS1 (AS1 (estimate)).

- Question: Does v2 beat mppi_filtered when the true vehicle has the published Orion aerodynamics? (v2single − mppi_filtered, AS1)
- Design: AS1 (the true vehicle on the published Orion trim aerodynamics) on A256's 64 cases: v2single − FNPEG / PredGuid, success@5km paired by condition, a case's conditions averaged, cases resampled within training-seed strata; met: > 0 with the 95% interval above 0, Holm over A1 and A2; '-reach': the same on the conditions whose target the true vehicle can still reach (120 of 128)
- Data on Drive: 128 of 128 paired flights (Drive's T05)
- Result: success@5km -13.3 pp [-28.1, +1.6] over 64 cases (vehicles averaged within a case); per vehicle {"bibb_ld": -10.94, "bibb_ld_cd": -15.62}; seed-level t (5 seeds) [-30.0, +3.5]
- Checked against Drive: T05 A3: 13 of 16 equal; differs in A3 measured (Drive success@5km -13.3 pp [-28.1, +1.6] over 64 cases (vehicles averaged within a case); per vehicle {"bibb_ld": -10.94, "bibb_ld_cd": -15.62}, ledger success@5km -13.3 pp [-23.4, -3.1] over 64 cases (vehicles averaged within a case); per vehicle {"bibb_ld": -10.94, "bibb_ld_cd": -15.62}); A3 ci_lo (Drive -28.125, ledger -23.4375); A3 ci_hi (Drive 1.5625, ledger -3.125)
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T14, T14b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km -13.3 pp [-23.4, -3.1] over 64 cases (vehicles averaged within a case); per vehicle {"bibb_ld": -10.94, "bibb_ld_cd": -15.62}. The point estimates agree; the intervals differ by design: from 4c4b011 (7311be7) the study resamples seeds, then cases within each seed, where the frozen scheme resamples cases within training-seed strata.

**v5 A4: Estimate (no claim)**

Verdict **estimate** (status: estimate). Experiment: AS1 (AS1 (estimate)).

- Question: Does v2 beat classical when the true vehicle has the published Orion aerodynamics? (v2single − classical, AS1)
- Design: AS1 (the true vehicle on the published Orion trim aerodynamics) on A256's 64 cases: v2single − FNPEG / PredGuid, success@5km paired by condition, a case's conditions averaged, cases resampled within training-seed strata; met: > 0 with the 95% interval above 0, Holm over A1 and A2; '-reach': the same on the conditions whose target the true vehicle can still reach (120 of 128)
- Data on Drive: 128 of 128 paired flights (Drive's T05)
- Result: success@5km +43.8 pp [+29.0, +58.5] over 64 cases (vehicles averaged within a case); per vehicle {"bibb_ld": 43.75, "bibb_ld_cd": 43.75}; seed-level t (5 seeds) [+25.9, +61.0]
- Checked against Drive: T05 A4: 13 of 16 equal; differs in A4 measured (Drive success@5km +43.8 pp [+29.0, +58.5] over 64 cases (vehicles averaged within a case); per vehicle {"bibb_ld": 43.75, "bibb_ld_cd": 43.75}, ledger success@5km +43.8 pp [+34.4, +53.1] over 64 cases (vehicles averaged within a case); per vehicle {"bibb_ld": 43.75, "bibb_ld_cd": 43.75}); A4 ci_lo (Drive 29.03225806451613, ledger 34.375); A4 ci_hi (Drive 58.46153846153847, ledger 53.125)
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T14, T14b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): success@5km +43.8 pp [+34.4, +53.1] over 64 cases (vehicles averaged within a case); per vehicle {"bibb_ld": 43.75, "bibb_ld_cd": 43.75}. The point estimates agree; the intervals differ by design: from 4c4b011 (7311be7) the study resamples seeds, then cases within each seed, where the frozen scheme resamples cases within training-seed strata.

**v5 A-shift: How much each arm loses on the published Orion aerodynamics**

Verdict **estimate** (status: estimate). Experiment: AS1 (AS1 (estimate)).

- Question: How much does each arm lose from A256's nominal atmosphere to AS1 (published Orion aerodynamics), same 64 cases? (descriptive)
- Design: each arm's success@5km on AS1 minus its success@5km on A256's same cases (A256's nominal atmosphere only); descriptive (the error sets differ, so this is not a paired effect)
- Data on Drive: R0: 128 AS1 flights; classical: 128 AS1 flights; fnpeg: 128 AS1 flights; gru_direct: 128 AS1 flights; gru_pi: 128 AS1 flights; mlp_direct: 128 AS1 flights; mppi_filtered: 128 AS1 flights; predguid: 128 AS1 flights; r0_nojepa: 128 AS1 flights; v2single: 128 AS1 flights
- Result: R0 -55.3 pp; classical -51.6 pp; fnpeg -92.2 pp; gru_direct -37.3 pp; gru_pi -49.4 pp; mlp_direct -86.1 pp; mppi_filtered -40.5 pp; predguid -83.6 pp; r0_nojepa -34.1 pp; v2single -53.8 pp
- Checked against Drive: T05 A-shift: 16 of 16 cells equal; T14b (10 rows): 70 of 70 cells equal
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T05_criteria.csv (the study's final analysis); Drive tables T14, T14b; recomputed from v3, v4 and v5 04_flights/flights.csv with analyze_v5 at f4503a7
- Caveats: v5 is finished (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The result is Drive's final table T05, written 2026-11-30 13:50:58 UTC by the study's analysis (session commit f41340e8c4), read as written, with its seed-level t clause. The ledger's own recomputation (analyze_v5 at the frozen f4503a7): R0 -55.3 pp; classical -51.6 pp; fnpeg -92.2 pp; gru_direct -37.3 pp; gru_pi -49.4 pp; mlp_direct -86.1 pp; mppi_filtered -40.5 pp; predguid -83.6 pp; r0_nojepa -34.1 pp; v2single -53.8 pp: the same as Drive's.

**v5 T15: The pre-registered answer to 'Is JEPA needed?' (T15)**

Verdict **estimate** (status: decided). Experiment: Is JEPA needed? (T15).

- Question: Is JEPA needed? The pre-registered answer
- Design: T15's outcome rows, each decided by the criteria its evidence names; the answer joins the conclusions of the outcome rows that are met with '; ', then names any still pending (analyze_v5.needed_answer)
- Data on Drive: 6 outcome rows, 20 criterion rows
- Result: A learned model is needed there; then Q-C decides whether the JEPA objective is; The JEPA objective is needed
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T15_is_jepa_needed.csv (part outcome)
- Caveats: Read from the finished v5's Drive files (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). Quoted as the table states it; 06_report/SpaceJEPA_v5_report.pdf prints it as 'Answer so far'.

**v5 T15-not_needed: Not needed: a classical law or a physics planner with filters does as well**

Verdict **not supported** (status: not met). Experiment: Is JEPA needed? (T15).

- Question: FNPEG ≥ v2 on every suite, and mppi_filtered ≈ v2
- Design: decided from G1: not met, D1: not met, A1: met, G5: not met
- Data on Drive: the criteria rows of T05 / T15
- Result: not met: G1: not met, D1: not met, A1: met, G5: not met
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T15_is_jepa_needed.csv (id not_needed)
- Caveats: Read from the finished v5's Drive files (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished).

**v5 T15-learned_needed: A learned model is needed there; then Q-C decides whether the JEPA objective is**

Verdict **supported** (status: met). Experiment: Is JEPA needed? (T15).

- Question: v2 > FNPEG on a suite where the model is wrong (AS1, DS1), or v2 > mppi_filtered (G5)
- Design: decided from D1: not met, A1: met, G5: not met
- Data on Drive: the criteria rows of T05 / T15
- Result: met: D1: not met, A1: met, G5: not met
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T15_is_jepa_needed.csv (id learned_needed)
- Caveats: Read from the finished v5's Drive files (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished).

**v5 T15-jepa_needed: The JEPA objective is needed**

Verdict **supported** (status: met). Experiment: Is JEPA needed? (T15).

- Question: Q-C: J-each passes for r0_nojepa (R0 better)
- Design: decided from J-r0_nojepa: met
- Data on Drive: the criteria rows of T05 / T15
- Result: met: J-r0_nojepa: met
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T15_is_jepa_needed.csv (id jepa_needed)
- Caveats: Read from the finished v5's Drive files (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished).

**v5 T15-jepa_not_needed: The JEPA objective is not needed (the architecture and data do the work)**

Verdict **not supported** (status: not met). Experiment: Is JEPA needed? (T15).

- Question: Q-C: J-equiv passes for r0_nojepa
- Design: decided from J-equiv: not met
- Data on Drive: the criteria rows of T05 / T15
- Result: not met: J-equiv: not met
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T15_is_jepa_needed.csv (id jepa_not_needed)
- Caveats: Read from the finished v5's Drive files (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished).

**v5 T15-inconclusive: Inconclusive (as v5_plan.md 8.2 says)**

Verdict **not supported** (status: not met). Experiment: Is JEPA needed? (T15).

- Question: Q-C: neither
- Design: decided from J-r0_nojepa: met, J-equiv: not met
- Data on Drive: the criteria rows of T05 / T15
- Result: not met: J-r0_nojepa: met, J-equiv: not met
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T15_is_jepa_needed.csv (id inconclusive)
- Caveats: Read from the finished v5's Drive files (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished).

**v5 T15-decoder_not_needed: Even the physics-informed decoder is not needed**

Verdict **not supported** (status: not met). Experiment: Is JEPA needed? (T15).

- Question: Q-C: mlp_direct / gru_direct / gru_pi ≈ R0 (read as: R0 not significantly better; there is no equivalence test for these arms)
- Design: decided from J-mlp_direct: not met, J-gru_direct: not met, J-gru_pi: met
- Data on Drive: the criteria rows of T05 / T15
- Result: not met: J-mlp_direct: not met, J-gru_direct: not met, J-gru_pi: met
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T15_is_jepa_needed.csv (id decoder_not_needed)
- Caveats: Read from the finished v5's Drive files (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished).

**v5 E3-lr: Each E3 arm's learning rate, chosen by pilot (descriptive)**

Verdict **estimate** (status: estimate). Experiment: E3 (RQ2) (E3 training).

- Question: Which learning rate did each E3 arm train at?
- Design: pilots of 3600 steps at x0.3, x1 and x3 of R0's rate; chosen on the validation open-loop state loss at T=96, lowest wins; a seed whose full training diverges is retrained at the fallback x1 (T10b)
- Data on Drive: 4 lr_choice.json files; 25 training runs in T10b
- Result: mlp_direct: x0.3 1.6847, x1 0.8611, x3 0.7534; chosen x3 (the lowest), the top of the grid; gru_direct: x0.3 4.3955, x1 1.3540, x3 0.6051; chosen x3 (the lowest), the top of the grid; gru_pi: x0.3 0.6607, x1 0.2503, x3 0.1078; chosen x3 (the lowest), the top of the grid; r0_nojepa: x0.3 0.3980, x1 0.2052, x3 0.1478; chosen x3 (the lowest), the top of the grid; mlp_direct: x3 stopped on 5 of 5 seeds (stopped (nonfinite_train), steps 3,070-3,714); the flown models train at x1
- Source: ReEntryAI_jepa_v5/02_models/mlp_direct/lr_choice.json, 02_models/gru_direct/lr_choice.json, 02_models/gru_pi/lr_choice.json, 02_models/r0_nojepa/lr_choice.json; 05_analysis/tables/T10b_e3_learning_rates.csv
- Caveats: Read from the finished v5's Drive files (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). The x10 pilot, one step beyond the grid, was not run: the user's decision of 2026-11-30 (request for ledger snapshot 6) (not a Drive record), reported as a limitation.

**v5 E3-AS1: R0 against each E3 world model on AS1 (estimate, no claim)**

Verdict **estimate** (status: estimate). Experiment: AS1 (T16).

- Question: How do R0 and each E3 arm compare on AS1? (R0 − arm)
- Design: R0 − arm, success@5km (pp; positive = R0 lands more often) and paired log miss (negative = R0's misses smaller), paired by condition, cases resampled; exploratory
- Data on Drive: mlp_direct: 128 of 128; gru_direct: 128 of 128; gru_pi: 128 of 128; r0_nojepa: 128 of 128
- Result: mlp_direct: success@5km +30.47 [+18.46, +42.31] (R0 42.19%, mlp_direct 11.72%), log miss -1.085 [-1.406, -0.763] (128 of 128 paired flights); gru_direct: success@5km -17.97 [-28.12, -7.93] (R0 42.19%, gru_direct 60.16%), log miss +0.193 [-0.156, +0.497] (128 of 128 paired flights); gru_pi: success@5km -6.25 [-15.62, +1.56] (R0 42.19%, gru_pi 48.44%), log miss +0.108 [-0.155, +0.351] (128 of 128 paired flights); r0_nojepa: success@5km -21.88 [-32.03, -11.72] (R0 42.19%, r0_nojepa 64.06%), log miss +0.303 [+0.015, +0.587] (128 of 128 paired flights)
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T16_e3_robustness.csv
- Caveats: Read from the finished v5's Drive files (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). T16 is R0 − arm, the opposite sign of J-each (arm − R0).

**v5 E3-DS1: R0 against each E3 world model on DS1 (estimate, no claim)**

Verdict **estimate** (status: estimate). Experiment: DS1 (T16).

- Question: How do R0 and each E3 arm compare on DS1? (R0 − arm)
- Design: R0 − arm, success@5km (pp; positive = R0 lands more often) and paired log miss (negative = R0's misses smaller), paired by condition, cases resampled; exploratory
- Data on Drive: mlp_direct: 256 of 256; gru_direct: 256 of 256; gru_pi: 256 of 256; r0_nojepa: 256 of 256
- Result: mlp_direct: success@5km +2.34 [-0.40, +5.08] (R0 96.48%, mlp_direct 94.14%), log miss -0.371 [-0.535, -0.225] (256 of 256 paired flights); gru_direct: success@5km -1.17 [-3.97, +0.40] (R0 96.48%, gru_direct 97.66%), log miss -0.370 [-0.615, -0.167] (256 of 256 paired flights); gru_pi: success@5km +1.56 [-1.17, +3.91] (R0 96.48%, gru_pi 94.92%), log miss -0.169 [-0.390, +0.028] (256 of 256 paired flights); r0_nojepa: success@5km -0.39 [-3.17, +1.56] (R0 96.48%, r0_nojepa 96.88%), log miss -0.091 [-0.289, +0.097] (256 of 256 paired flights)
- Source: ReEntryAI_jepa_v5/05_analysis/tables/T16_e3_robustness.csv
- Caveats: Read from the finished v5's Drive files (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished). T16 is R0 − arm, the opposite sign of J-each (arm − R0).

**v5 RQ5: v2's planner fits the decision budget (descriptive)**

Verdict **estimate** (status: estimate). Experiment: timing (RQ5).

- Question: What does a guidance decision cost? (compute per decision, median and p99 ms)
- Design: 01_checks/compute_per_decision.csv: per arm, one A256 flight in nominal air, ms per guidance decision on one CPU thread and on the GPU of record, and parameter counts
- Data on Drive: 16 rows
- Result: fnpeg (cpu): median 254.2 ms, p99 570.8 ms; predguid (cpu): median 0.5 ms, p99 0.5 ms; classical (cpu): median 93.9 ms, p99 157.1 ms; classical_noscreen (cpu): median 77.9 ms, p99 139.1 ms; mppi_filtered (cpu): median 774.8 ms, p99 809.3 ms; mppi_filtered (cuda): median 1590.1 ms, p99 1661.0 ms; v2single (cpu): median 5940.2 ms, p99 6091.8 ms; v2single (cuda): median 210.3 ms, p99 361.6 ms; mlp_direct (cpu): median 2745.0 ms, p99 2844.7 ms; mlp_direct (cuda): median 258.3 ms, p99 270.6 ms; gru_direct (cpu): median 325.8 ms, p99 692.3 ms; gru_direct (cuda): median 41.5 ms, p99 86.1 ms; gru_pi (cpu): median 425.8 ms, p99 789.9 ms; gru_pi (cuda): median 212.6 ms, p99 395.6 ms; r0_nojepa (cpu): median 5926.6 ms, p99 6035.8 ms; r0_nojepa (cuda): median 210.5 ms, p99 386.3 ms
- Source: 01_checks/compute_per_decision.csv
- Caveats: The GPU of record is an NVIDIA L4 (decided in 7311be7, 2026-11-17); the timing must say so.

**v5 legacy: The legacy RL policies are not competitive (descriptive)**

Verdict **estimate** (status: estimate). Experiment: legacy RL (section 4.6).

- Question: How do the legacy RL policies fly in v5's simulator? (descriptive)
- Design: each final legacy model flown with its own settings on heldout_testset.csv (first 256 cases, its own held-out set) and on A256 (outside its training distribution); success at 5 and 25 km, median miss, landed share
- Data on Drive: 2,560 flights of 5 models
- Result: bc_orion_entry_v1 on A256: 2.0% @5 km, 6.6% @25 km, median miss 286 km, landed 100%; bc_orion_entry_v1 on HELD256: 2.7% @5 km, 15.6% @25 km, median miss 88 km, landed 100%; ppo_ft_from_bc_v1_final on A256: 0.0% @5 km, 0.0% @25 km, median miss 542 km, landed 100%; ppo_ft_from_bc_v1_final on HELD256: 0.0% @5 km, 0.0% @25 km, median miss 423 km, landed 100%; ppo_orion_entry_final on A256: 0.0% @5 km, 0.4% @25 km, median miss 329 km, landed 100%; ppo_orion_entry_final on HELD256: 0.0% @5 km, 0.0% @25 km, median miss 470 km, landed 100%; ppo_orion_entry_v3_final on A256: 0.0% @5 km, 0.4% @25 km, median miss 272 km, landed 100%; ppo_orion_entry_v3_final on HELD256: 0.0% @5 km, 1.2% @25 km, median miss 212 km, landed 100%; ppo_orion_entry_v4_diag_final on A256: 0.0% @5 km, 0.0% @25 km, median miss 392 km, landed 100%; ppo_orion_entry_v4_diag_final on HELD256: 0.0% @5 km, 0.0% @25 km, median miss 487 km, landed 100%
- Checked against Drive: T11 (10 rows): 50 of 50 cells equal
- Source: v5 04_flights (arms rl_legacy_*); T11 part evaluation
- Caveats: Read from the finished v5's Drive files (00_study/status.json 2026-11-30 13:51:44 UTC: flights 12368/12368, trainings 20/20, 17 of 17 stages done; RUN_SUMMARY.txt: failures none; RELEASED: 2026-11-30 13:51: all cells finished).

#### v6

**v6 v5x.staged.A256: A256: r0_staged ≈ r0_nojepa, worse than R0, so the stage-1 objective with its stage-1 training gives the precision (plan_v6 section 4, row 1, read by the gap closed: section 8.3)**

Verdict **supported** (status: provisional). Experiment: v6 part A (r0_staged).

- Question: Is R0's A256 precision edge over r0_nojepa carried by stage 1 (the JEPA loss with its stage-1 training) or by R0's stage-2 recipe (freeze the world model, train a fresh prober)?
- Design: r0_staged = r0_nojepa's frozen stage-1 world model (v5 02_models/r0_nojepa, read only) + a fresh PIProberV2 trained with R0's stage-2 recipe (6,000 steps, batch 512, curriculum 16/32/48); flown on A256 (64 cases × 4 atmospheres × 5 seeds) at 4.5 g, paired with R0's and r0_nojepa's stored flights. Gap closed = (r0_nojepa − r0_staged)/(r0_nojepa − R0) on mean log miss; 'like r0_nojepa' needs its 95% CI below 0.5 and r0_staged − R0 on r0_nojepa's side in 4 of 5 seeds
- Data on Drive: 1280 paired flights per arm (ReEntryAI_jepa_v6/04_flights/results/A256/r0_staged/4.5g; R0 and r0_nojepa from v4 and v5)
- Result: r0_staged stays near r0_nojepa, worse than R0: it recovers less than half of R0's edge (gap closed -0.08 [-0.48, +0.15]); the edge r0_nojepa − R0 +0.164 [+0.109, +0.216] (5/5 seeds); r0_staged − R0 +0.176 [+0.125, +0.230] (5/5); r0_staged − r0_nojepa +0.012 [-0.028, +0.063] (3/5); log miss, positive = worse than the second arm (seeds holding 5/5)
- Checked against Drive: not on Drive: v6's analysis has not written 05_analysis. The ledger ran the study's analysis notebook unchanged at 872394c on the flights on Drive (paper/ledger/provisional/v6); its 18 tables equal, cell for cell, those of the study's own run of the same notebook on 2026-12-05 (0 differ).
- Source: paper/ledger/provisional/v6/partA_comparisons.csv, partA_decision.csv (ReEntryAI_JEPA_v6_analysis_local.ipynb@872394c cell 11)
- Caveats: exploratory: v6 was added after v5's preregistration; 'the JEPA loss' means the stage-1 objective with its stage-1 training: stage 1 differs in more than the loss: r0_nojepa trained 36,000 steps at lr 0.0018 (×3), R0 24,000 steps at lr 0.0006 (partA_stage1, every seed); the study's paper wording: "the JEPA objective" becomes allowed for the precision claim, worded as the stage-1 objective with its stage-1 training, with the share of the edge it carries

**v6 v5x.staged.AS1: AS1: r0_staged lands like r0_nojepa (high), so the stage-1 objective with its stage-1 training causes the brittleness (plan_v6 section 4, row 4, read by the gap closed on success@5km)**

Verdict **supported** (status: provisional). Experiment: v6 part A (r0_staged).

- Question: Under AS1's vehicle-aerodynamics mismatch, does r0_staged land like R0 (low) or like r0_nojepa (high)? Which difference causes R0's brittleness?
- Design: AS1 (E3_robust's case split: case i flown by training seed i mod 5), 128 flights per arm, paired; gap closed on success@5km, E3_robust bootstrap (training seeds, then cases within a seed)
- Data on Drive: 128 paired flights (ReEntryAI_jepa_v6/04_flights/results/AS1/r0_staged/4.5g)
- Result: r0_staged lands like r0_nojepa (high): it closes less than half of the landing gap (gap closed -0.04 [-0.62, +0.40]); r0_nojepa − R0 +21.88 [+11.72, +32.03] pp (5/5); r0_staged − R0 +22.66 [+11.54, +34.92] pp (5/5); r0_staged − r0_nojepa +0.78 [-9.38, +10.00] pp (3/5); success@5km, positive = lands more (seeds holding 5/5)
- Checked against Drive: not on Drive: v6's analysis has not written 05_analysis. The ledger ran the study's analysis notebook unchanged at 872394c on the flights on Drive (paper/ledger/provisional/v6); its 18 tables equal, cell for cell, those of the study's own run of the same notebook on 2026-12-05 (0 differ).
- Source: paper/ledger/provisional/v6/partA_comparisons.csv, partA_decision.csv (ReEntryAI_JEPA_v6_analysis_local.ipynb@872394c cell 11)
- Caveats: exploratory: v6 was added after v5's preregistration; 128 flights per arm; the same stage-1 caveat as v5x.staged.A256; the study's paper wording: "JEPA-trained latents are brittle under aero mismatch"

**v6 v5x.staged.other: Part A's other views: DS1 (density shear) on log miss and landing, AS1 on log miss**

Verdict **estimate** (status: provisional). Experiment: v6 part A (r0_staged).

- Question: Part A's other views: DS1 (density shear) on log miss and landing, AS1 on log miss
- Design: as v5x.staged.A256 and .AS1; no decision rule (descriptive)
- Data on Drive: DS1 256 and AS1 128 paired flights per arm
- Result: DS1 (log miss): edge r0_nojepa − R0 +0.091 [-0.099, +0.289] (3/5), r0_staged − R0 +0.194 [+0.043, +0.373] (5/5), gap closed -1.14 [-15.66, +15.59]; DS1 landing (success@5km, pp): edge r0_nojepa − R0 +0.39 [-1.56, +3.12] (1/5), r0_staged − R0 -0.39 [-1.59, +0.00] (1/5), gap closed +2.00 [-2.00, +3.00]; AS1 (log miss): edge r0_nojepa − R0 -0.303 [-0.580, -0.010] (5/5), r0_staged − R0 -0.316 [-0.608, -0.017] (5/5), gap closed -0.04 [-1.26, +0.73]
- Checked against Drive: not on Drive: v6's analysis has not written 05_analysis. The ledger ran the study's analysis notebook unchanged at 872394c on the flights on Drive (paper/ledger/provisional/v6); its 18 tables equal, cell for cell, those of the study's own run of the same notebook on 2026-12-05 (0 differ).
- Source: paper/ledger/provisional/v6/partA_comparisons.csv (ReEntryAI_JEPA_v6_analysis_local.ipynb@872394c cell 11)
- Caveats: exploratory: v6 was added after v5's preregistration; on DS1 the edge itself is not established, so the gap closed is undefined in practice

**v6.gsweep: the edge holds at every limit from 3.5 to 8 g and does not depend on it (plan_v6 section 4b, row 1: the interaction's CI covers 0, and the edge is above 0 at every limit)**

Verdict **not supported** (status: provisional). Experiment: v6 part B (g-limit sweep).

- Question: Does the JEPA edge (r0_nojepa − R0, log miss) depend on the g limit?
- Design: A256 at 3.5 and 8 g on top of the 4.5 g flights; primary arms R0, r0_nojepa, mppi_filtered and FNPEG (amax_g); secondary gru_direct, mlp_direct, gru_pi, r0_staged. Primary contrast Δ(3.5 g) − Δ(8 g) for r0_nojepa, clustered bootstrap, 4 of 5 seeds
- Data on Drive: 1,280 flights per arm and limit (FNPEG 256), every one on Drive
- Result: the interaction is not decided, or the edge does not hold at every limit (the study's reading: inconclusive); interaction Δ(3.5 g) − Δ(8 g) +0.081 [-0.034, +0.193] (3/5 seeds); Δ(3.5 g) +0.143 [+0.057, +0.226] (5/5); Δ(4.5 g) +0.164 [+0.110, +0.215] (5/5); Δ(8 g) +0.062 [-0.069, +0.186] (4/5) (seeds holding 3/5)
- Checked against Drive: not on Drive: v6's analysis has not written 05_analysis. The ledger ran the study's analysis notebook unchanged at 872394c on the flights on Drive (paper/ledger/provisional/v6); its 18 tables equal, cell for cell, those of the study's own run of the same notebook on 2026-12-05 (0 differ).
- Source: paper/ledger/provisional/v6/partB_delta.csv, partB_interaction.csv, partB_decision.csv (ReEntryAI_JEPA_v6_analysis_local.ipynb@872394c cell 13)
- Caveats: exploratory: v6 was added after v5's preregistration; the study's paper wording: report Δ per limit without a claim

**v6.gsweep.constraints: Did the limit change how the planner flies (and is 3.5 g a floor for every controller)?**

Verdict **estimate** (status: provisional). Experiment: v6 part B (g-limit sweep).

- Question: Did the limit change how the planner flies (and is 3.5 g a floor for every controller)?
- Design: per arm and limit: success@5km, mean and 95th-percentile peak g, share of flights over the limit + 0.1 g
- Data on Drive: as v6.gsweep
- Result: R0 3.5 g: success 93.3%, mean peak g 3.42, over limit + 0.1 g 13.7%; R0 4.5 g: success 96.7%, mean peak g 4.09, over limit + 0.1 g 0.1%; R0 8 g: success 97.3%, mean peak g 5.65, over limit + 0.1 g 0.0%; r0_nojepa 3.5 g: success 93.8%, mean peak g 3.46, over limit + 0.1 g 12.8%; r0_nojepa 4.5 g: success 96.9%, mean peak g 4.20, over limit + 0.1 g 1.1%; r0_nojepa 8 g: success 97.2%, mean peak g 5.71, over limit + 0.1 g 0.0%; mppi_filtered 3.5 g: success 93.3%, mean peak g 3.39, over limit + 0.1 g 11.3%; mppi_filtered 4.5 g: success 96.3%, mean peak g 4.02, over limit + 0.1 g 0.0%; mppi_filtered 8 g: success 96.9%, mean peak g 5.51, over limit + 0.1 g 0.0%; fnpeg 3.5 g: success 96.5%, mean peak g 3.65, over limit + 0.1 g 62.5%; fnpeg 4.5 g: success 96.9%, mean peak g 3.77, over limit + 0.1 g 0.8%; fnpeg 8 g: success 96.9%, mean peak g 3.79, over limit + 0.1 g 0.0%
- Checked against Drive: not on Drive: v6's analysis has not written 05_analysis. The ledger ran the study's analysis notebook unchanged at 872394c on the flights on Drive (paper/ledger/provisional/v6); its 18 tables equal, cell for cell, those of the study's own run of the same notebook on 2026-12-05 (0 differ).
- Source: paper/ledger/provisional/v6/partB_constraints.csv (ReEntryAI_JEPA_v6_analysis_local.ipynb@872394c cell 13)
- Caveats: exploratory: v6 was added after v5's preregistration

**v6.heat: Recomputed under each flight's true density, does peak heat rate or heat load change between the JEPA and no-JEPA arms (and r0_staged)?**

Verdict **estimate** (status: provisional). Experiment: v6 part C1 (heating under the true air).

- Question: Recomputed under each flight's true density, does peak heat rate or heat load change between the JEPA and no-JEPA arms (and r0_staged)?
- Design: Sutton–Graves + Tauber–Sutton stagnation heating (the simulator's own functions, nose radius 6 m) from every flight's 1 Hz telemetry under its true density; paired ratio other / reference, median (v3's C5 statistic) and geometric mean, bootstrap over training seeds then cases (2,000 draws)
- Data on Drive: 1280 pairs per A256 comparison, 128 AS1, 256 DS1
- Result: median paired ratios 0.9998 to 1.0013 across 12 comparisons; 95% CIs excluding 1: A256 4.5g r0_staged/R0 heat_load_true 1.0003 [1.0001, 1.0005] (3/5 seeds); A256 4.5g r0_staged/r0_nojepa heat_load_true 0.9998 [0.9996, 1.0000] (4/5 seeds); AS1 4.5g r0_staged/R0 heat_load_true 1.0009 [1.0000, 1.0023] (3/5 seeds); A256 8g r0_nojepa/R0 heat_load_true 1.0001 [1.0000, 1.0003] (3/5 seeds); A256 3.5g r0_nojepa/R0 heat_load_true 1.0012 [1.0010, 1.0015] (5/5 seeds)
- Checked against Drive: not on Drive: v6's analysis has not written 05_analysis. The ledger ran the study's analysis notebook unchanged at 872394c on the flights on Drive (paper/ledger/provisional/v6); its 18 tables equal, cell for cell, those of the study's own run of the same notebook on 2026-12-05 (0 differ).
- Source: paper/ledger/provisional/v6/partC1_heating.csv (ReEntryAI_JEPA_v6_analysis_local.ipynb@872394c cell 15)
- Caveats: exploratory: v6 was added after v5's preregistration; descriptive (no decision rule); heating is never in the planner's cost and never near the simulator's limit (plan_v6 section 4c)

**v6.horizon: the edge is front-loaded: at the primary level (the shortest valid, non-floor L) κ(L) > 0 with its CI excluding 0 in 4 of 5 seeds (plan_v6 section 4d, after section 8.5's dilution correction)**

Verdict **supported** (status: provisional). Experiment: v6 part D (horizon sweep).

- Question: Does the JEPA edge change with how far ahead the world model must predict?
- Design: A256 at 4.5 g; a hybrid rollout: the learned model for L steps, then mppi_filtered's physics tail (L = 0 is mppi_filtered, full is the stored flights); L = 6, 24, 48 (30 s, 2 min, 4 min). Δ(L) = r0_nojepa − R0 (log miss); ρ = Δ(L)/Δ(full); σ = ḡ(L)/ḡ(full) with ḡ the two arms' mean gain over mppi_filtered; κ = ρ − σ decides; a level counts only if its blind-planning share stays at L = 0's + 1 pp
- Data on Drive: 1,280 paired flights per arm and level for R0 and r0_nojepa (phase 5, complete)
- Result: kappa > 0 at L = 6, CI excludes 0, 4 of 5 seeds: +1.011 [+0.668, +1.629]; ρ(6) +1.036 [+0.694, +1.604], σ(6) +0.024 [-0.355, +0.280]; κ(24) +0.022 [-0.524, +0.680], κ(48) -0.144 [-0.537, +0.181]; Δ(6) +0.170 [+0.124, +0.215], Δ(full) +0.164 [+0.110, +0.216]; slope of κ against log L -0.578 [-0.959, -0.363] (seeds holding 5/5)
- Checked against Drive: not on Drive: v6's analysis has not written 05_analysis. The ledger ran the study's analysis notebook unchanged at 872394c on the flights on Drive (paper/ledger/provisional/v6); its 18 tables equal, cell for cell, those of the study's own run of the same notebook on 2026-12-05 (0 differ).
- Source: paper/ledger/provisional/v6/partD_kappa.csv, partD_delta.csv, partD_decision.csv (ReEntryAI_JEPA_v6_analysis_local.ipynb@872394c cell 17)
- Caveats: exploratory: v6 was added after v5's preregistration; the study's reading: JEPA's edge is front-loaded: relative to the learned models' effect over physics (gain or loss), more of it is reached by L, a short-lookahead edge; the study's paper wording: "long-horizon" is earned: "the JEPA objective's edge shrinks as the prediction horizon grows"; the raw contrast Δ(6) − Δ(full) is descriptive (audit M10)

**v6.horizon.noblind: no level plans blind: the share of blind decisions stays at L = 0's + 1 pp (gate 4)**

Verdict **supported** (status: provisional). Experiment: v6 part D (horizon sweep).

- Question: Did any hybrid level go blind (every sample missing the drogue crossing)?
- Design: per arm and level: decisions whose every MPPI sample carries the no-cross penalty
- Data on Drive: 11 arm-levels flown
- Result: blind decisions 0 of 1,515,502; no-cross sample share 0.61% to 0.70%; mean planning time per decision 142 to 207 ms
- Checked against Drive: not on Drive: v6's analysis has not written 05_analysis. The ledger ran the study's analysis notebook unchanged at 872394c on the flights on Drive (paper/ledger/provisional/v6); its 18 tables equal, cell for cell, those of the study's own run of the same notebook on 2026-12-05 (0 differ).
- Source: paper/ledger/provisional/v6/partD_blind_planning.csv (ReEntryAI_JEPA_v6_analysis_local.ipynb@872394c cell 17)
- Caveats: exploratory: v6 was added after v5's preregistration

**v6.horizon.secondary: Each learned model's gain over physics alone at each level (secondary arms gru_direct and r0_staged included)**

Verdict **open** (status: pending). Experiment: v6 part D (horizon sweep).

- Question: Each learned model's gain over physics alone at each level (secondary arms gru_direct and r0_staged included)
- Design: mean log miss of mppi_filtered − that of the hybrid at L, paired
- Data on Drive: phase 5 (R0, r0_nojepa) complete; phase 7 (gru_direct, r0_staged) incomplete: r0_staged at L=48 not on Drive
- Result: R0 at L=6 +0.088 [+0.043, +0.138]; R0 at L=24 +0.225 [+0.164, +0.291]; R0 at L=48 +0.211 [+0.147, +0.275]; R0 at L=full +0.203 [+0.139, +0.270]; r0_nojepa at L=6 -0.082 [-0.115, -0.042]; r0_nojepa at L=24 +0.042 [+0.000, +0.088]; r0_nojepa at L=48 +0.055 [+0.003, +0.128]; r0_nojepa at L=full +0.040 [-0.013, +0.110]; gru_direct at L=6 +0.268 [+0.202, +0.334]; gru_direct at L=24 +0.873 [+0.752, +0.984]; gru_direct at L=48 +0.283 [+0.106, +0.465]; gru_direct at L=full +0.304 [+0.114, +0.494]; r0_staged at L=6 -0.089 [-0.127, -0.045]; r0_staged at L=24 +0.040 [-0.004, +0.091]; r0_staged at L=full +0.027 [-0.021, +0.075]
- Checked against Drive: not on Drive: v6's analysis has not written 05_analysis. The ledger ran the study's analysis notebook unchanged at 872394c on the flights on Drive (paper/ledger/provisional/v6); its 18 tables equal, cell for cell, those of the study's own run of the same notebook on 2026-12-05 (0 differ).
- Source: paper/ledger/provisional/v6/partD_gain_over_filtered.csv (ReEntryAI_JEPA_v6_analysis_local.ipynb@872394c cell 17)
- Caveats: exploratory: v6 was added after v5's preregistration

**v6.horizon.mechanism: Does a model that predicts the state better at lookahead L also plan better at L?**

Verdict **estimate** (status: provisional). Experiment: v6 part D mechanism.

- Question: Does a model that predicts the state better at lookahead L also plan better at L?
- Design: per model and seed: the median open-loop state error at L (a start every 10 steps of each test episode) against the hybrid's closed-loop mean log miss at L; Spearman's ρ across model-seeds (descriptive)
- Data on Drive: 03_open_loop/lead_&lt;arm>_seed&lt;k>.csv for R0, r0_nojepa, gru_direct, r0_staged
- Result: L = 6: ρ = -0.41 over 20 model-seeds; L = 24: ρ = -0.79 over 20 model-seeds; L = 48: ρ = -0.47 over 15 model-seeds (a negative ρ: larger open-loop error went with lower closed-loop miss)
- Checked against Drive: not on Drive: v6's analysis has not written 05_analysis. The ledger ran the study's analysis notebook unchanged at 872394c on the flights on Drive (paper/ledger/provisional/v6); its 18 tables equal, cell for cell, those of the study's own run of the same notebook on 2026-12-05 (0 differ).
- Source: paper/ledger/provisional/v6/partD_mechanism.csv, partD_mechanism_spearman.csv (ReEntryAI_JEPA_v6_analysis_local.ipynb@872394c cell 19)
- Caveats: exploratory: v6 was added after v5's preregistration; 15 to 20 model-seeds, no test; r0_staged at L = 48 not flown

**v6.openloop: How far off is each model's predicted drogue point, from entry and from the last ttg seconds?**

Verdict **estimate** (status: provisional). Experiment: v6 open loop (phase 8) (part D).

- Question: How far off is each model's predicted drogue point, from entry and from the last ttg seconds?
- Design: open-loop footprint error by time to go (not paired with the hybrid's L)
- Data on Drive: 03_open_loop/footprint_&lt;arm>_seed&lt;k>.csv
- Result: R0: from entry 9.26 km, last 240 s 3.29 km, last 30 s 0.05 km; r0_nojepa: from entry 3.04 km, last 240 s 2.54 km, last 30 s 0.06 km; gru_direct: from entry 6.03 km, last 240 s 1.67 km, last 30 s 0.47 km; r0_staged: from entry 5.26 km, last 240 s 2.65 km, last 30 s 0.06 km
- Checked against Drive: not on Drive: v6's analysis has not written 05_analysis. The ledger ran the study's analysis notebook unchanged at 872394c on the flights on Drive (paper/ledger/provisional/v6); its 18 tables equal, cell for cell, those of the study's own run of the same notebook on 2026-12-05 (0 differ).
- Source: paper/ledger/provisional/v6/open_loop_footprint_ttg.csv (ReEntryAI_JEPA_v6_analysis_local.ipynb@872394c cell 19)
- Caveats: exploratory: v6 was added after v5's preregistration

**v6.gates: every phase 1 gate passes before any study flight**

Verdict **supported** (status: official). Experiment: v6 phase 1 gates (checks).

- Question: Do v6's flights reproduce the stored ones, and does the hybrid behave at its anchors?
- Design: G1 re-flies stored R0 and r0_nojepa flights (E0 tolerance); G2 the L = 0 anchor against mppi_filtered, bit for bit within a batch, and the no-blind reference; G3 the L = full anchor; G4 the hand-off state; G5 a smoke of the staged prober
- Data on Drive: 01_checks/G1-G5 (.json, .csv, .done) and their flights under 01_checks/G*_flights
- Result: G1 pass (2026-12-01 12:19:21 UTC, 3e68df8515); G2 pass (2026-12-01 12:02:00 UTC, 3e68df8515); G3 pass (2026-12-01 12:34:44 UTC, 3e68df8515); G4 pass (2026-12-01 04:33:04 UTC, a287b47c29); G5 pass (2026-12-01 04:32:11 UTC, a287b47c29); the first session stopped on gate_failed:G2_G1_G3 (2026-12-01 05:37:57 UTC, 00_study/logs/failures.log; archived as 00_study/stopped_history/STOPPED_20261201_111448_gate_failed_G2_G1_G3.json), fixed in 3e68df8 before any study flight (plan_v6 section 9)
- Checked against Drive: read from Drive as written
- Source: ReEntryAI_jepa_v6/01_checks/G1.json … G5.json
- Caveats: G1, G2, G3 written at 3e68df8515; G4, G5 written at a287b47c29 (the study config's pin is a287b47c29; the GPU sessions after the fix ran 3e68df8515)

**v6.power: Before the flights: what can 5 seeds detect, and is part D's κ identifiable?**

Verdict **estimate** (status: provisional). Experiment: v6 power check (checks).

- Question: Before the flights: what can 5 seeds detect, and is part D's κ identifiable?
- Design: from the stored A256 flights (plan_v6 section 4d, gate 5)
- Data on Drive: the stored 4.5 g flights
- Result: current edge Δ(full), log miss: 0.164; MDE of Δ at one level (80% power): 0.076; gbar(full): the learned arms' mean gain over mppi_filtered (stored, 4.5 g): 0.121; rough MDE of kappa(L) (80% power): 0.654; part A: likely 95% half-width of the gap closed (A256): 0.324
- Checked against Drive: not on Drive: v6's analysis has not written 05_analysis. The ledger ran the study's analysis notebook unchanged at 872394c on the flights on Drive (paper/ledger/provisional/v6); its 18 tables equal, cell for cell, those of the study's own run of the same notebook on 2026-12-05 (0 differ).
- Source: paper/ledger/provisional/v6/power_check.csv (ReEntryAI_JEPA_v6_analysis_local.ipynb@872394c cell 9)
- Caveats: exploratory: v6 was added after v5's preregistration

**v6.flights: every planned flight is on Drive**

Verdict **open** (status: pending). Experiment: v6 flights on Drive (checks).

- Question: Are all of v6's planned flights on Drive?
- Design: the Drive listing against 00_study/status.json's job list
- Data on Drive: 34,176 of 35,456 result files
- Result: missing or partial: phase 7 A256 r0_staged@L48 4.5g: 0 of 1280
- Checked against Drive: the Drive listing
- Source: ReEntryAI_jepa_v6/04_flights/results; ReEntryAI_jepa_v6/00_study/status.json
- Caveats: phase 7 (secondary horizon arms) did not finish; nothing in parts A-C or part D's primary decision needs its missing flights

#### legacy RL

**legacy RL legacy-eval: The legacy RL policies are far behind the classical baseline (descriptive)**

Verdict **estimate** (status: estimate). Experiment: legacy RL (training era) (descriptive).

- Question: How did the legacy RL policies do in their own evaluations? (descriptive)
- Design: the training-era evaluation files (ReEntryAI/data/*.csv): one row per test case, the simulator's success flag; 95% Clopper-Pearson intervals added here
- Data on Drive: baseline_metrics.csv 1000 rows; bc_policy_metrics.csv 1000 rows; ft_policy_metrics.csv 1000 rows; policy_metrics.csv 1000 rows
- Result: classical predictor-corrector (baseline): 99.9% [99.4, 100.0] within 25 km, 94.3% within 5 km, median miss 2.1 km; behaviour clone: 14.8% [12.7, 17.2] within 25 km, 2.2% within 5 km, median miss 91.2 km; PPO fine-tuned from the clone: 0.0% [0.0, 0.4] within 25 km, 0.0% within 5 km, median miss 438.2 km; PPO with the safety shield: 0.0% [0.0, 0.4] within 25 km, 0.0% within 5 km, median miss 478.4 km
- Checked against Drive: against git origin/jepa-variant:StochasticEntrySim/jepa/build_notebook.py: baseline_metrics.csv median miss 2.05 km, 99.9% success: equal to the quoted 2.05 km, 99.9%; bc_policy_metrics.csv median miss 91.2 km: matches the quoted ~91 km; the quoted ~1% success of PPO from scratch matches neither PPO file (ft_policy_metrics.csv 0 of 1000, policy_metrics.csv 0 of 1000)
- Source: ReEntryAI/data/*.csv
- Caveats: The files do not state the success rule; the data bracket a 25 km radius (largest successful / smallest failed miss: baseline_metrics 20.81 / 27.63 km; bc_policy_metrics 24.94 / 25.02 km; ft_policy_metrics none / 73.09 km; policy_metrics none / 77.92 km). The policy labels are read from the file names and columns (policy_metrics.csv carries the shield's columns, interval_violations and shield_intervention_rate); the files name no policy. The test set and simulator version of these runs are not recorded in the files. v5 re-flew the final models in its own simulator (entry v5 legacy).

