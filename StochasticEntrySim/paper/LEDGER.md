# SpaceJEPA results ledger

Snapshot **2026-11-18 16:04:45 Eastern Standard Time** (2026-11-18T21:04:45Z). Drive `G:\My Drive` (read only). Written by `python -m paper.ledger` (StochasticEntrySim/, repo 43705bb). Every number here is computed by `paper/ledger*.py` from the files it names; the v5 GPU pass may still be writing, so a v5 number is as of the snapshot.

Frozen commits: v3 `f0094aa6ca` (2026-10-19 19:30:12), v4 `25658086fa` (2026-10-24 18:52:40), v5 `f4503a7224` (2026-11-16 15:08:21).

## 1. Inventory

Flights per study (result flights; gate and tuning flights counted separately):

| study | expected | results | telemetry | complete |
|---|---|---|---|---|
| v3 | 5120 | 5120 | 5120 | yes |
| v4 | 27720 | 27720 | 27720 | yes |
| v5 | 23688 | 8248 | 8248 | no |

Not results (gates, tuning, learning curves): v5 gates 55, v5 tuning 3696 flights.

v5's own accounting (`00_study/status.json`, 2026-11-18 18:16:08 UTC, runtime NVIDIA L4): 8248 of 23688 flights, 0 of 35 trainings; 0 of 46 arm rows disagree with this inventory.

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
| v5 | A256 | A256 | mppi_filtered | 4.5g | 0,1,2,3,4 | 1280 | 0 | 0 | missing |  |
| v5 | A256 | A256 | v2single | fnpeg_matched | 0,1,2,3,4 | 1280 | 0 | 0 | missing |  |
| v5 | ORB1_block1 | ORB1 | classical | own | - | 1000 | 1000 | 1000 | complete | 2026-11-18 05:28 |
| v5 | ORB1_block1 | ORB1 | fnpeg | own | - | 1000 | 1000 | 1000 | complete | 2026-11-18 07:38 |
| v5 | ORB1_block1 | ORB1 | predguid | own | - | 1000 | 1000 | 1000 | complete | 2026-11-18 08:14 |
| v5 | ORB1_block1 | ORB1 | mppi_filtered | 4.5g | 0,1,2,3,4 | 1000 | 0 | 0 | missing |  |
| v5 | ORB1_block1 | ORB1 | v2single | 4.5g | 0,1,2,3,4 | 1000 | 0 | 0 | missing |  |
| v5 | E3 | A256 | mlp_direct | 4.5g | 0,1,2,3,4 | 1280 | 0 | 0 | missing |  |
| v5 | E3 | A256 | gru_direct | 4.5g | 0,1,2,3,4 | 1280 | 0 | 0 | missing |  |
| v5 | E3 | A256 | gru_pi | 4.5g | 0,1,2,3,4 | 1280 | 0 | 0 | missing |  |
| v5 | E3 | A256 | r0_nojepa | 4.5g | 0,1,2,3,4 | 1280 | 0 | 0 | missing |  |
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
| v5 | DS1 | DS1 | mppi_filtered | 4.5g | 0,1,2,3,4 | 256 | 0 | 0 | missing |  |
| v5 | DS1 | DS1 | v2single | 4.5g | 0,1,2,3,4 | 256 | 0 | 0 | missing |  |
| v5 | DS1 | DS1 | dagger_fnpeg | own | 0,1,2,3,4 | 256 | 0 | 0 | missing |  |
| v5 | DS1 | DS1 | bcppo_fnpeg | own | 0,1,2,3,4 | 256 | 0 | 0 | missing |  |
| v5 | DS1 | DS1 | ppo_hist | own | 0,1,2,3,4 | 256 | 0 | 0 | missing |  |
| v5 | AS1 | AS1 | classical | own | - | 128 | 128 | 128 | complete | 2026-11-18 10:40 |
| v5 | AS1 | AS1 | fnpeg | own | - | 128 | 128 | 128 | complete | 2026-11-18 10:54 |
| v5 | AS1 | AS1 | predguid | own | - | 128 | 128 | 128 | complete | 2026-11-18 10:56 |
| v5 | AS1 | AS1 | mppi_filtered | 4.5g | 0,1,2,3,4 | 128 | 0 | 0 | missing |  |
| v5 | AS1 | AS1 | v2single | 4.5g | 0,1,2,3,4 | 128 | 0 | 0 | missing |  |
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
| v5 | model (E3) | 02_models/gru_direct/seed_k/ckpt.pt | 5 | 0 | missing |  |  |
| v5 | model (E3) | 02_models/gru_pi/seed_k/ckpt.pt | 5 | 0 | missing |  |  |
| v5 | model (E3) | 02_models/r0_nojepa/seed_k/ckpt.pt | 5 | 0 | missing |  |  |
| v5 | policy (E4) | 02_policies/dagger_fnpeg/seed_k/policy.pt | 5 | 0 | missing |  |  |
| v5 | policy (E4) | 02_policies/bcppo_fnpeg/seed_k/policy.pt | 5 | 0 | missing |  |  |
| v5 | policy (E4) | 02_policies/ppo_hist/seed_k/policy.pt | 5 | 0 | missing |  |  |
| v5 | tuning | 03_tuning/fnpeg/chosen.json | 1 | 1 | complete | 2026-11-18 00:22 |  |
| v5 | tuning | 03_tuning/predguid/chosen.json | 1 | 1 | complete | 2026-11-18 00:22 |  |
| v5 | tuning (RL) | 03_tuning/rl_dagger_fnpeg/config_jj.json (12 configurations planned) | 12 | 4 | partial | 2026-11-18 15:46 | 4 configuration files on Drive |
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
| v5 | check | 01_checks/compute_per_decision.csv (RQ5 timing) | 1 | 0 | missing |  |  |
| v5 | study | 00_study/gpu_platform.json | 1 | 1 | complete | 2026-11-18 13:15 |  |
| v5 | study | 00_study/legacy_rl_inventory.csv | 1 | 1 | complete | 2026-11-18 13:16 |  |
| v5 | table | 05_analysis/tables/* |  | 19 | present | 2026-11-18 12:06 | T01_metrics_by_arm, T02_metrics_feasible_only, T03_gates, T04_rq1_paired_differences, T05_criteria, T06_rq2_vs_r0, T06b_open_loop, T07_rq3_rl, T07b_rl_runs, T08_rq4_orb1, T08b_rq4_q3_sensitivity, T09_rq5_compute, T10_tuning, T11_legacy_rl, T12_success_vs_threshold, T13_ds1_density_shear, T13b_ds1_vs_a256, T14_as1_aero_sensitivity, T14b_as1_vs_a256 |
| v5 | figure | 05_analysis/figures/* |  | 20 | present | 2026-11-18 12:18 | 20 files |
| v5 | report | 06_report/* |  | 1 | present | 2026-11-18 12:18 | SpaceJEPA_v5_report |
| v3 | flight table | 04_flights/flights.csv (rows vs result files) | 5120 | 5120 | complete | 2026-10-22 12:42 | 0 result files not in it (0 of them gate/tuning flights); 0 rows without a result file; 0 duplicate ids |
| v4 | flight table | 04_flights/flights.csv (rows vs result files) | 27720 | 27720 | complete | 2026-11-16 00:24 | 0 result files not in it (0 of them gate/tuning flights); 0 rows without a result file; 0 duplicate ids |
| v5 | flight table | 04_flights/flights.csv (rows vs result files) | 11999 | 11807 | complete for results | 2026-11-18 12:05 | 192 result files not in it (192 of them gate/tuning flights, e.g. DEV48/tune_dagger_fnpeg_c00/seed0/mismatch_case00); 0 rows without a result file; 0 duplicate ids |

### 1.3 Which code flew the v5 flights

From the flight records' `git_commit` (ReEntryAI_jepa_v5/04_flights/flights.csv (2026-11-18 12:05)). The study is frozen at `f4503a7`; later commits must not change a flight (checked in the entries).

| stage | suite | arm | commit | flights | is_frozen_commit |
|---|---|---|---|---|---|
| A256 | A256 | fnpeg | abbb3fc | 256 | False |
| A256 | A256 | predguid | abbb3fc | 256 | False |
| AS1 | AS1 | classical | 4c4b011 | 120 | False |
| AS1 | AS1 | classical | abbb3fc | 8 | False |
| AS1 | AS1 | fnpeg | 4c4b011 | 128 | False |
| AS1 | AS1 | predguid | 4c4b011 | 128 | False |
| DS1 | DS1 | classical | abbb3fc | 256 | False |
| DS1 | DS1 | fnpeg | abbb3fc | 256 | False |
| DS1 | DS1 | predguid | abbb3fc | 256 | False |
| ORB1 | ORB1 | classical | abbb3fc | 1000 | False |
| ORB1 | ORB1 | fnpeg | abbb3fc | 1000 | False |
| ORB1 | ORB1 | predguid | abbb3fc | 1000 | False |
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

Commits: `20daea2` 2026-11-17 v5: gate V4 amended to 10 of 12 (PredGuid's misses are rounding-sensitive); frozen-config amendments; `4c4b011` 2026-11-18 Created using Colab; `abbb3fc` 2026-11-17 v5: GPU cost measurement notebook (ReEntryAI_JEPA_v5_gpu_cost.ipynb); `eb0ad95` 2026-11-16 v5: every RL run trains on Kaggle, one platform and one GPU type for all of them; `f4503a7` 2026-11-16 v5 benchmark: hash the A256 pointer (v3_testset.csv) independent of line endings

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

### 1.6 Local copies (cross-check only)

Each CSV/JSON in the project's local results folder against the Drive file of the same name (line endings aside). Drive wins wherever they differ.

| folder | drive_folder | data_files | identical_to_drive | differ | no_drive_copy | other_files |
|---|---|---|---|---|---|---|
| SpaceJEPA/results/v2run | ReEntryAI_jepa_v2 | 6 | 6 | 0 | 0 | 11 (.pdf, .png) |
| SpaceJEPA/results/v3 run | ReEntryAI_jepa_v3 | 0 | 0 | 0 | 0 | 1 (.pdf) |
| SpaceJEPA/results/V4 run | ReEntryAI_jepa_v4 | 14 | 14 | 0 | 0 | 16 (.pdf, .png, .zip) |

### 1.7 Changes since the previous run

| study | stage | suite | arm | load | field | before | after | previous_snapshot_utc |
|---|---|---|---|---|---|---|---|---|
| v5 | tuning | DEV48 | tune_dagger_fnpeg_c02 | own | expected |  | 0 | 2026-11-18T20:02:27Z |
| v5 | tuning | DEV48 | tune_dagger_fnpeg_c02 | own | results |  | 48 | 2026-11-18T20:02:27Z |
| v5 | tuning | DEV48 | tune_dagger_fnpeg_c02 | own | telemetry |  | 48 | 2026-11-18T20:02:27Z |
| v5 | tuning | DEV48 | tune_dagger_fnpeg_c02 | own | status |  | not_a_result | 2026-11-18T20:02:27Z |
| v5 | tuning | DEV48 | tune_dagger_fnpeg_c03 | own | expected |  | 0 | 2026-11-18T20:02:27Z |
| v5 | tuning | DEV48 | tune_dagger_fnpeg_c03 | own | results |  | 48 | 2026-11-18T20:02:27Z |
| v5 | tuning | DEV48 | tune_dagger_fnpeg_c03 | own | telemetry |  | 48 | 2026-11-18T20:02:27Z |
| v5 | tuning | DEV48 | tune_dagger_fnpeg_c03 | own | status |  | not_a_result | 2026-11-18T20:02:27Z |

## 2. Reproduction gate

**13 of 13 headline numbers reproduced; 2,843 of 2,843 cells of the source tables equal.**

The ledger recomputed each number from the per-flight records with the pre-registered statistics, replaying the frozen code's random streams, and compared it with the study's own table on Drive (at the precision the table was written) and with the published report (at the precision it prints). Nothing was adjusted.

Inputs, each study's `04_flights/flights.csv`, read the way each analysis read its inputs: a study's own flights with pandas' round-trip float parser (its analysis took them from the result JSONs, which these values equal exactly, below), an earlier study's table with pandas' default parser: v3 5,120 result rows used (2026-10-22 12:42); v4 27,720 result rows used (2026-11-16 00:24); v5 2,816 A256 result rows used (2026-11-18 12:05).

flights.csv against the result JSONs, on the columns used here (controller, load, seed, mppi_rep, case, atmosphere, outcome, miss_km, success_5km, peak_g), read with pandas' round-trip float parser: v3: 5,120 of 5,120 rows checked, 0 differ; v4: 27,720 of 27,720 rows checked, 0 differ; v5: 11,807 of 11,807 rows checked, 0 differ.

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

