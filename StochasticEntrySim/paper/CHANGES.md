# Changes between ledger snapshots

Newest first. Written by `python -m paper.refresh` on every refresh.

## 2026-12-08 08:11:31 Eastern Standard Time (2026-12-08T13:11:31Z)

Newest Drive file read: 2026-12-04 09:51:37 UTC. Registry: 31,223 numbers (final 17,798, official 12,690, provisional 720, pending 15).

Since the previous snapshot: 0 values changed, 0 status transitions, 0 verdicts flipped, 1 numbers added, 1 removed. Every one, with old and new value, status and verdict: `paper/ledger/changes_vs_previous.csv` (2 rows).

### Numbers added

`v6.run*` 1

### Numbers removed

`v6.run*` 1


## 2026-12-08 07:57:52 Eastern Standard Time (2026-12-08T12:57:52Z)

Newest Drive file read: 2026-12-04 09:51:37 UTC. Registry: 31,223 numbers (final 17,798, official 12,690, provisional 720, pending 15).

Since the previous snapshot: 0 values changed, 0 status transitions, 0 verdicts flipped, 687 numbers added, 0 removed. Every one, with old and new value, status and verdict: `paper/ledger/changes_vs_previous.csv` (687 rows).

### Numbers added

`v6.horizon*` 245; `v6.gsweep*` 189; `v5x.staged*` 97; `v6.read*` 48; `v6.openloop*` 36; `v6.flights*` 32; `v6.heat*` 24; `v6.power*` 10; `v6.gate*` 5; `v6.run*` 1


## 2026-11-30 23:09:56 Eastern Standard Time (2026-12-01T04:09:56Z)

Newest Drive file read: 2026-11-30 13:52:01 UTC. Registry: 30,536 numbers (final 17,798, official 12,618, provisional 113, pending 7).

Since the previous snapshot: 0 values changed, 0 status transitions, 0 verdicts flipped, 0 numbers added, 0 removed. Every one, with old and new value, status and verdict: `paper/ledger/changes_vs_previous.csv` (0 rows).


## 2026-11-30 09:34:11 Eastern Standard Time (2026-11-30T14:34:11Z)

Newest Drive file read: 2026-11-30 13:52:01 UTC. Registry: 30,536 numbers (final 17,798, official 12,618, provisional 113, pending 7).

Since the previous snapshot: 51 values changed, 14,001 status transitions, 3 verdicts flipped, 3,810 numbers added, 0 removed. Every one, with old and new value, status and verdict: `paper/ledger/changes_vs_previous.csv` (17,811 rows).

### Verdicts that flipped

| id | old | new | status | value |
|---|---|---|---|---|
| v5.J-mlp_direct | not run | not met | final | -0.467 [-0.558, -0.375] |
| v5.J-gru_pi | not run | met | final | +0.155 [+0.104, +0.205] |
| v5.J-mech | not run | estimate | final | +0.37 [-0.09, +0.37] |

### Status transitions

provisional → final: 13,862; official → final: 91; pending → final: 48

| id | old | new |
|---|---|---|
| v5.G1 | provisional | final |
| v5.G2 | provisional | final |
| v5.G4 | provisional | final |
| v5.G5 | provisional | final |
| v5.G3 | provisional | final |
| v5.G6 | provisional | final |
| v5.G7a | provisional | final |
| v5.G7b | provisional | final |
| v5.G7c | provisional | final |
| v5.G7d | provisional | final |
| v5.G7e | provisional | final |
| v5.J-mlp_direct | pending | final |
| v5.J-gru_direct | provisional | final |
| v5.J-gru_pi | pending | final |
| v5.J-r0_nojepa | provisional | final |
| v5.J-equiv | provisional | final |
| v5.J-mech | pending | final |
| v5.Q2-classical | provisional | final |
| v5.Q2-fnpeg | provisional | final |
| v5.Q2-mppi_filtered | provisional | final |
| v5.Q2-predguid | provisional | final |
| v5.Q2-v2single | provisional | final |
| v5.Q3a | provisional | final |
| v5.Q3b | provisional | final |
| v5.Q3a-sens | provisional | final |
| v5.Q3b-sens | provisional | final |
| v5.D1 | provisional | final |
| v5.D2 | provisional | final |
| v5.D3 | provisional | final |
| v5.D4 | provisional | final |
| v5.D-shift | provisional | final |
| v5.A1 | provisional | final |
| v5.A1-reach | provisional | final |
| v5.A2 | provisional | final |
| v5.A2-reach | provisional | final |
| v5.A3 | provisional | final |
| v5.A4 | provisional | final |
| v5.A-shift | provisional | final |

### Values that changed (51; the first 51, criteria first)

| id | old | new | status |
|---|---|---|---|
| v5.J-gru_pi | not run | +0.155 [+0.104, +0.205] | final |
| v5.J-mech | not run | +0.37 [-0.09, +0.37] | final |
| v5.J-mlp_direct | not run | -0.467 [-0.558, -0.375] | final |
| v5.T06.J-gru_direct.ol_err.ttg100.a | nan | 0.78 | final |
| v5.T06.J-gru_direct.ol_err.ttg200.a | nan | 1.30 | final |
| v5.T06.J-gru_direct.ol_err.ttg300.a | nan | 2.28 | final |
| v5.T06.J-gru_direct.ol_err.ttg400.a | nan | 4.00 | final |
| v5.T06.J-gru_direct.ol_err.ttg50.a | nan | 0.54 | final |
| v5.T06.J-r0_nojepa.ol_err.ttg100.a | nan | 0.68 | final |
| v5.T06.J-r0_nojepa.ol_err.ttg200.a | nan | 2.18 | final |
| v5.T06.J-r0_nojepa.ol_err.ttg300.a | nan | 2.30 | final |
| v5.T06.J-r0_nojepa.ol_err.ttg400.a | nan | 1.97 | final |
| v5.T06.J-r0_nojepa.ol_err.ttg50.a | nan | 0.14 | final |
| v5.T10b.gru_pi.seed0.state | train | finished | final |
| v5.T10b.gru_pi.seed1.state | train | finished | final |
| v5.T10b.gru_pi.seed2.state | train | finished | final |
| v5.T10b.gru_pi.seed3.state | train | finished | final |
| v5.T10b.gru_pi.seed4.state | train | finished | final |
| v5.T10b.mlp_direct.seed1.lr_x1.state | partial | finished | final |
| v5.T10b.mlp_direct.seed1.state | partial | finished | final |
| v5.T10b.mlp_direct.seed2.state | stopped (nonfinite_train) | finished | final |
| v5.T10b.mlp_direct.seed3.state | stopped (nonfinite_train) | finished | final |
| v5.T10b.mlp_direct.seed4.state | stopped (nonfinite_train) | finished | final |
| v5.T15.J-gru_pi | pending | met | final |
| v5.T15.J-mech | pending | estimate | final |
| v5.T15.J-mlp_direct | pending | not met | final |
| v5.T15.decoder_not_needed | pending | not met | final |
| v5.T16.AS1.gru_pi.log_miss | nan | +0.108 [-0.155, +0.351] | final |
| v5.T16.AS1.gru_pi.log_miss.R0 | nan | 1.682 | final |
| v5.T16.AS1.gru_pi.log_miss.arm | nan | 1.574 | final |
| v5.T16.AS1.gru_pi.success5 | nan | -6.25 [-15.62, +1.56] | final |
| v5.T16.AS1.gru_pi.success5.R0 | nan | 42.19 | final |
| v5.T16.AS1.gru_pi.success5.arm | nan | 48.44 | final |
| v5.T16.AS1.mlp_direct.log_miss | nan | -1.085 [-1.406, -0.763] | final |
| v5.T16.AS1.mlp_direct.log_miss.R0 | nan | 1.682 | final |
| v5.T16.AS1.mlp_direct.log_miss.arm | nan | 2.768 | final |
| v5.T16.AS1.mlp_direct.success5 | nan | +30.47 [+18.46, +42.31] | final |
| v5.T16.AS1.mlp_direct.success5.R0 | nan | 42.19 | final |
| v5.T16.AS1.mlp_direct.success5.arm | nan | 11.72 | final |
| v5.T16.DS1.gru_pi.log_miss | nan | -0.169 [-0.390, +0.028] | final |
| v5.T16.DS1.gru_pi.log_miss.R0 | nan | -0.014 | final |
| v5.T16.DS1.gru_pi.log_miss.arm | nan | 0.155 | final |
| v5.T16.DS1.gru_pi.success5 | nan | +1.56 [-1.17, +3.91] | final |
| v5.T16.DS1.gru_pi.success5.R0 | nan | 96.48 | final |
| v5.T16.DS1.gru_pi.success5.arm | nan | 94.92 | final |
| v5.T16.DS1.mlp_direct.log_miss | nan | -0.371 [-0.535, -0.225] | final |
| v5.T16.DS1.mlp_direct.log_miss.R0 | nan | -0.014 | final |
| v5.T16.DS1.mlp_direct.log_miss.arm | nan | 0.357 | final |
| v5.T16.DS1.mlp_direct.success5 | nan | +2.34 [-0.40, +5.08] | final |
| v5.T16.DS1.mlp_direct.success5.R0 | nan | 96.48 | final |
| v5.T16.DS1.mlp_direct.success5.arm | nan | 94.14 | final |

### Numbers added

`v5.T06b*` 2,665; `v5.T01*` 546; `v5.T02*` 336; `v5.train*` 101; `v5.T06*` 72; `v5.T09*` 48; `v5.T13b*` 14; `v5.T14b*` 14; `v5.T10b*` 9; `v5.J-gru_pi*` 2; `v5.J-mlp_direct*` 2; `v5.T15*` 1


### Flights and artifacts since 2026-11-26T14:11:40Z (inventory, 18 changes; the first 80)

| study | stage | suite | arm | load | field | before | after |
|---|---|---|---|---|---|---|---|
| v5 | E3 | A256 | gru_pi | 4.5g | results | 0 | 1280 |
| v5 | E3 | A256 | gru_pi | 4.5g | telemetry | 0 | 1280 |
| v5 | E3 | A256 | gru_pi | 4.5g | status | missing | complete |
| v5 | E3 | A256 | mlp_direct | 4.5g | results | 0 | 1280 |
| v5 | E3 | A256 | mlp_direct | 4.5g | telemetry | 0 | 1280 |
| v5 | E3 | A256 | mlp_direct | 4.5g | status | missing | complete |
| v5 | E3_robust | AS1 | gru_pi | 4.5g | results | 0 | 128 |
| v5 | E3_robust | AS1 | gru_pi | 4.5g | telemetry | 0 | 128 |
| v5 | E3_robust | AS1 | gru_pi | 4.5g | status | missing | complete |
| v5 | E3_robust | AS1 | mlp_direct | 4.5g | results | 0 | 128 |
| v5 | E3_robust | AS1 | mlp_direct | 4.5g | telemetry | 0 | 128 |
| v5 | E3_robust | AS1 | mlp_direct | 4.5g | status | missing | complete |
| v5 | E3_robust | DS1 | gru_pi | 4.5g | results | 0 | 256 |
| v5 | E3_robust | DS1 | gru_pi | 4.5g | telemetry | 0 | 256 |
| v5 | E3_robust | DS1 | gru_pi | 4.5g | status | missing | complete |
| v5 | E3_robust | DS1 | mlp_direct | 4.5g | results | 0 | 256 |
| v5 | E3_robust | DS1 | mlp_direct | 4.5g | telemetry | 0 | 256 |
| v5 | E3_robust | DS1 | mlp_direct | 4.5g | status | missing | complete |

## 2026-11-26 09:11:40 Eastern Standard Time (2026-11-26T14:11:40Z)

Newest Drive file read: 2026-11-26 12:32:51 UTC. Registry: 26,726 numbers (provisional 13,962, official 12,709, pending 55).

Since the previous snapshot: 2 values changed, 1 status transitions, 0 verdicts flipped, 6 numbers added, 2 removed.

### Status transitions

provisional → pending: 1

### Values that changed (2; the first 2, criteria first)

| id | old | new | status |
|---|---|---|---|
| v5.T10b.mlp_direct.seed0.state | stopped (nonfinite_train) | finished | provisional |
| v5.T10b.mlp_direct.seed1.state | stopped (nonfinite_train) | partial | pending |

### Numbers added

`v5.T10b*` 6

### Numbers removed

`v5.T10b*` 2


## 2026-11-26 09:01:50 Eastern Standard Time (2026-11-26T14:01:50Z)

Newest Drive file read: 2026-11-26 12:32:51 UTC. Registry: 26,722 numbers (provisional 13,959, official 12,709, pending 54).

Since the previous snapshot: 17 values changed, 17 status transitions, 1 verdicts flipped, 501 numbers added, 0 removed.

### Verdicts that flipped

| id | old | new | status | value |
|---|---|---|---|---|
| v5.J-gru_direct | not run | not met | provisional | -0.101 [-0.300, +0.102] |

### Status transitions

pending → provisional: 17

| id | old | new |
|---|---|---|
| v5.J-gru_direct | pending | provisional |

### Values that changed (17; the first 17, criteria first)

| id | old | new | status |
|---|---|---|---|
| v5.J-gru_direct | not run | -0.101 [-0.300, +0.102] | provisional |
| v5.T10b.gru_direct.seed4.state | partial | finished | provisional |
| v5.T15.J-gru_direct | pending | not met | provisional |
| v5.T16.AS1.gru_direct.log_miss | nan | +0.193 [-0.156, +0.497] | provisional |
| v5.T16.AS1.gru_direct.log_miss.R0 | nan | 1.682 | provisional |
| v5.T16.AS1.gru_direct.log_miss.arm | nan | 1.489 | provisional |
| v5.T16.AS1.gru_direct.success5 | nan | -17.97 [-28.12, -7.93] | provisional |
| v5.T16.AS1.gru_direct.success5.R0 | nan | 42.19 | provisional |
| v5.T16.AS1.gru_direct.success5.arm | nan | 60.16 | provisional |
| v5.T16.DS1.gru_direct.log_miss | nan | -0.370 [-0.615, -0.167] | provisional |
| v5.T16.DS1.gru_direct.log_miss.R0 | nan | -0.014 | provisional |
| v5.T16.DS1.gru_direct.log_miss.arm | nan | 0.356 | provisional |
| v5.T16.DS1.gru_direct.success5 | nan | -1.17 [-3.97, +0.40] | provisional |
| v5.T16.DS1.gru_direct.success5.R0 | nan | 96.48 | provisional |
| v5.T16.DS1.gru_direct.success5.arm | nan | 97.66 | provisional |
| v5.train.gru_direct.seed4.active_h | 0.31 | 0.84 | provisional |
| v5.train.gru_direct.seed4.last_val | 1.0490 | 0.1321 | provisional |

### Numbers added

`v5.T01*` 273; `v5.T02*` 168; `v5.T06*` 36; `v5.T13b*` 7; `v5.T14b*` 7; `v5.train*` 6; `v5.J-gru_direct*` 2; `v5.T10b*` 2


### Flights and artifacts since 2026-11-26T07:17:18Z (inventory, 9 changes; the first 80)

| study | stage | suite | arm | load | field | before | after |
|---|---|---|---|---|---|---|---|
| v5 | E3 | A256 | gru_direct | 4.5g | results | 0 | 1280 |
| v5 | E3 | A256 | gru_direct | 4.5g | telemetry | 0 | 1280 |
| v5 | E3 | A256 | gru_direct | 4.5g | status | missing | complete |
| v5 | E3_robust | AS1 | gru_direct | 4.5g | results | 0 | 128 |
| v5 | E3_robust | AS1 | gru_direct | 4.5g | telemetry | 0 | 128 |
| v5 | E3_robust | AS1 | gru_direct | 4.5g | status | missing | complete |
| v5 | E3_robust | DS1 | gru_direct | 4.5g | results | 0 | 256 |
| v5 | E3_robust | DS1 | gru_direct | 4.5g | telemetry | 0 | 256 |
| v5 | E3_robust | DS1 | gru_direct | 4.5g | status | missing | complete |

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

