# Changes between ledger snapshots

Newest first. Written by `python -m paper.refresh` on every refresh.

## 2026-11-26 02:17:18 Eastern Standard Time (2026-11-26T07:17:18Z)

Newest Drive file read: 2026-11-26 06:58:33 UTC. Registry: 26,221 numbers (provisional 13,453, official 12,703, pending 65).

Since the previous snapshot: 2 values changed, 0 status transitions, 0 verdicts flipped, 0 numbers added, 0 removed.

### Values that changed (2; the first 2, criteria first)

| id | old | new | status |
|---|---|---|---|
| v5.train.gru_direct.seed4.active_h | 0.23 | 0.31 | pending |
| v5.train.gru_direct.seed4.last_val | 0.5436 | 1.0490 | pending |


## 2026-11-26 02:12:40 Eastern Standard Time (2026-11-26T07:12:40Z)

Newest Drive file read: 2026-11-26 06:58:33 UTC. Registry: 26,221 numbers (provisional 13,453, official 12,703, pending 65).

Since the previous snapshot: 3 values changed, 0 status transitions, 0 verdicts flipped, 0 numbers added, 0 removed.

### Values that changed (3; the first 3, criteria first)

| id | old | new | status |
|---|---|---|---|
| v5.T10b.gru_direct.seed4.state | train | partial | pending |
| v5.train.gru_direct.seed4.active_h | 0.07 | 0.23 | pending |
| v5.train.gru_direct.seed4.last_val | 0.4897 | 0.5436 | pending |


## 2026-11-26 02:02:56 Eastern Standard Time (2026-11-26T07:02:56Z)

Newest Drive file read: 2026-11-26 06:04:21 UTC. Registry: 26,221 numbers (provisional 13,453, official 12,703, pending 65).

First snapshot of the numbers registry: no earlier registry to compare values with. Criteria verdicts against the previous ledger's entries (`paper/ledger/entries.csv` as last committed: the 2026-11-18 numbers, re-run unchanged on 2026-11-26):

| criterion | previous ledger | now (status) | value now |
|---|---|---|---|
| v5.G4 | not run | not met (provisional) | -0.31 [-1.33, +0.62] |
| v5.G5 | not run | not met (provisional) | +0.39 [+0.00, +1.17] |
| v5.G3 | not run | met (provisional) | met |
| v5.J-r0_nojepa | not run | met (provisional) | +0.164 [+0.116, +0.210] |
| v5.J-equiv | not run | not met (provisional) | +0.164 [+0.124, +0.202] |
| v5.R-dagger_fnpeg | not run | not in this notebook (pending) | not in this notebook |
| v5.R-bcppo_fnpeg | not run | not in this notebook (pending) | not in this notebook |
| v5.R-ppo_hist | not run | not in this notebook (pending) | not in this notebook |
| v5.R-imit | not run | not in this notebook (pending) | not in this notebook |
| v5.R-gap | not run | not in this notebook (pending) | not in this notebook |
| v5.Q3a | not run | not met (provisional) | -30.60 [-33.70, -27.60] |
| v5.Q3b | not run | not met (provisional) | -9.40 [-11.60, -7.30] |
| v5.Q3a-sens | not run | estimate (provisional) | estimate |
| v5.Q3b-sens | not run | estimate (provisional) | estimate |
| v5.D1 | not run | not met (provisional) | -1.56 [-3.85, +0.00] |
| v5.D2 | not run | not met (provisional) | -0.39 [-2.69, +1.56] |
| v5.A1 | not run | met (provisional) | +37.50 [+21.87, +53.08] |
| v5.A2 | not run | met (provisional) | +28.91 [+13.28, +46.15] |

### Flights and artifacts since 2026-11-26T05:58:01Z (inventory, 136 changes; the first 80)

| study | stage | suite | arm | load | field | before | after |
|---|---|---|---|---|---|---|---|
| v5 | E3_robust | AS1 | R0 | 4.5g | expected | nan | 128.0 |
| v5 | E3_robust | AS1 | R0 | 4.5g | results | nan | 128.0 |
| v5 | E3_robust | AS1 | R0 | 4.5g | telemetry | nan | 128.0 |
| v5 | E3_robust | AS1 | R0 | 4.5g | status | nan | complete |
| v5 | E3_robust | AS1 | gru_direct | 4.5g | expected | nan | 128.0 |
| v5 | E3_robust | AS1 | gru_direct | 4.5g | results | nan | 0.0 |
| v5 | E3_robust | AS1 | gru_direct | 4.5g | telemetry | nan | 0.0 |
| v5 | E3_robust | AS1 | gru_direct | 4.5g | status | nan | missing |
| v5 | E3_robust | AS1 | gru_pi | 4.5g | expected | nan | 128.0 |
| v5 | E3_robust | AS1 | gru_pi | 4.5g | results | nan | 0.0 |
| v5 | E3_robust | AS1 | gru_pi | 4.5g | telemetry | nan | 0.0 |
| v5 | E3_robust | AS1 | gru_pi | 4.5g | status | nan | missing |
| v5 | E3_robust | AS1 | mlp_direct | 4.5g | expected | nan | 128.0 |
| v5 | E3_robust | AS1 | mlp_direct | 4.5g | results | nan | 0.0 |
| v5 | E3_robust | AS1 | mlp_direct | 4.5g | telemetry | nan | 0.0 |
| v5 | E3_robust | AS1 | mlp_direct | 4.5g | status | nan | missing |
| v5 | E3_robust | AS1 | r0_nojepa | 4.5g | expected | nan | 128.0 |
| v5 | E3_robust | AS1 | r0_nojepa | 4.5g | results | nan | 128.0 |
| v5 | E3_robust | AS1 | r0_nojepa | 4.5g | telemetry | nan | 128.0 |
| v5 | E3_robust | AS1 | r0_nojepa | 4.5g | status | nan | complete |
| v5 | E3_robust | DS1 | R0 | 4.5g | expected | nan | 256.0 |
| v5 | E3_robust | DS1 | R0 | 4.5g | results | nan | 256.0 |
| v5 | E3_robust | DS1 | R0 | 4.5g | telemetry | nan | 256.0 |
| v5 | E3_robust | DS1 | R0 | 4.5g | status | nan | complete |
| v5 | E3_robust | DS1 | gru_direct | 4.5g | expected | nan | 256.0 |
| v5 | E3_robust | DS1 | gru_direct | 4.5g | results | nan | 0.0 |
| v5 | E3_robust | DS1 | gru_direct | 4.5g | telemetry | nan | 0.0 |
| v5 | E3_robust | DS1 | gru_direct | 4.5g | status | nan | missing |
| v5 | E3_robust | DS1 | gru_pi | 4.5g | expected | nan | 256.0 |
| v5 | E3_robust | DS1 | gru_pi | 4.5g | results | nan | 0.0 |
| v5 | E3_robust | DS1 | gru_pi | 4.5g | telemetry | nan | 0.0 |
| v5 | E3_robust | DS1 | gru_pi | 4.5g | status | nan | missing |
| v5 | E3_robust | DS1 | mlp_direct | 4.5g | expected | nan | 256.0 |
| v5 | E3_robust | DS1 | mlp_direct | 4.5g | results | nan | 0.0 |
| v5 | E3_robust | DS1 | mlp_direct | 4.5g | telemetry | nan | 0.0 |
| v5 | E3_robust | DS1 | mlp_direct | 4.5g | status | nan | missing |
| v5 | E3_robust | DS1 | r0_nojepa | 4.5g | expected | nan | 256.0 |
| v5 | E3_robust | DS1 | r0_nojepa | 4.5g | results | nan | 256.0 |
| v5 | E3_robust | DS1 | r0_nojepa | 4.5g | telemetry | nan | 256.0 |
| v5 | E3_robust | DS1 | r0_nojepa | 4.5g | status | nan | complete |
| v5 | legacy | A256 | rl_legacy_bc_orion_entry_v1 | own | expected | nan | 256.0 |
| v5 | legacy | A256 | rl_legacy_bc_orion_entry_v1 | own | results | nan | 256.0 |
| v5 | legacy | A256 | rl_legacy_bc_orion_entry_v1 | own | telemetry | nan | 256.0 |
| v5 | legacy | A256 | rl_legacy_bc_orion_entry_v1 | own | status | nan | complete |
| v5 | legacy | A256 | rl_legacy_ppo_ft_from_bc_v1_final | own | expected | nan | 256.0 |
| v5 | legacy | A256 | rl_legacy_ppo_ft_from_bc_v1_final | own | results | nan | 256.0 |
| v5 | legacy | A256 | rl_legacy_ppo_ft_from_bc_v1_final | own | telemetry | nan | 256.0 |
| v5 | legacy | A256 | rl_legacy_ppo_ft_from_bc_v1_final | own | status | nan | complete |
| v5 | legacy | A256 | rl_legacy_ppo_orion_entry_final | own | expected | nan | 256.0 |
| v5 | legacy | A256 | rl_legacy_ppo_orion_entry_final | own | results | nan | 256.0 |
| v5 | legacy | A256 | rl_legacy_ppo_orion_entry_final | own | telemetry | nan | 256.0 |
| v5 | legacy | A256 | rl_legacy_ppo_orion_entry_final | own | status | nan | complete |
| v5 | legacy | A256 | rl_legacy_ppo_orion_entry_v3_final | own | expected | nan | 256.0 |
| v5 | legacy | A256 | rl_legacy_ppo_orion_entry_v3_final | own | results | nan | 256.0 |
| v5 | legacy | A256 | rl_legacy_ppo_orion_entry_v3_final | own | telemetry | nan | 256.0 |
| v5 | legacy | A256 | rl_legacy_ppo_orion_entry_v3_final | own | status | nan | complete |
| v5 | legacy | A256 | rl_legacy_ppo_orion_entry_v4_diag_final | own | expected | nan | 256.0 |
| v5 | legacy | A256 | rl_legacy_ppo_orion_entry_v4_diag_final | own | results | nan | 256.0 |
| v5 | legacy | A256 | rl_legacy_ppo_orion_entry_v4_diag_final | own | telemetry | nan | 256.0 |
| v5 | legacy | A256 | rl_legacy_ppo_orion_entry_v4_diag_final | own | status | nan | complete |
| v5 | legacy | HELD256 | rl_legacy_bc_orion_entry_v1 | own | expected | nan | 256.0 |
| v5 | legacy | HELD256 | rl_legacy_bc_orion_entry_v1 | own | results | nan | 256.0 |
| v5 | legacy | HELD256 | rl_legacy_bc_orion_entry_v1 | own | telemetry | nan | 256.0 |
| v5 | legacy | HELD256 | rl_legacy_bc_orion_entry_v1 | own | status | nan | complete |
| v5 | legacy | HELD256 | rl_legacy_ppo_ft_from_bc_v1_final | own | expected | nan | 256.0 |
| v5 | legacy | HELD256 | rl_legacy_ppo_ft_from_bc_v1_final | own | results | nan | 256.0 |
| v5 | legacy | HELD256 | rl_legacy_ppo_ft_from_bc_v1_final | own | telemetry | nan | 256.0 |
| v5 | legacy | HELD256 | rl_legacy_ppo_ft_from_bc_v1_final | own | status | nan | complete |
| v5 | legacy | HELD256 | rl_legacy_ppo_orion_entry_final | own | expected | nan | 256.0 |
| v5 | legacy | HELD256 | rl_legacy_ppo_orion_entry_final | own | results | nan | 256.0 |
| v5 | legacy | HELD256 | rl_legacy_ppo_orion_entry_final | own | telemetry | nan | 256.0 |
| v5 | legacy | HELD256 | rl_legacy_ppo_orion_entry_final | own | status | nan | complete |
| v5 | legacy | HELD256 | rl_legacy_ppo_orion_entry_v3_final | own | expected | nan | 256.0 |
| v5 | legacy | HELD256 | rl_legacy_ppo_orion_entry_v3_final | own | results | nan | 256.0 |
| v5 | legacy | HELD256 | rl_legacy_ppo_orion_entry_v3_final | own | telemetry | nan | 256.0 |
| v5 | legacy | HELD256 | rl_legacy_ppo_orion_entry_v3_final | own | status | nan | complete |
| v5 | legacy | HELD256 | rl_legacy_ppo_orion_entry_v4_diag_final | own | expected | nan | 256.0 |
| v5 | legacy | HELD256 | rl_legacy_ppo_orion_entry_v4_diag_final | own | results | nan | 256.0 |
| v5 | legacy | HELD256 | rl_legacy_ppo_orion_entry_v4_diag_final | own | telemetry | nan | 256.0 |
| v5 | legacy | HELD256 | rl_legacy_ppo_orion_entry_v4_diag_final | own | status | nan | complete |

