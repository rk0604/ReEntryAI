# ReEntryJEPA v6 analysis (full), 2026-12-08 03:29

Drive: G:/My Drive; v6 phases: 1=pass, 2=pass, 3=pass, 4=pass, 5=pass, 6=pass, 7=todo, 8=pass

Rules: jepa/plan_v6.md sections 4, 4b, 4d and the changes of 2026-11-30 (section 8); code jepa/analysis_v6.py.

## Power check

| quantity                                                                   |     value | note                                                                                                                                                                                                                                       |
|:---------------------------------------------------------------------------|----------:|:-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| current edge Δ(full), log miss                                             | 0.163739  | 95% CI [+0.109, +0.215], 1280/1280 pairs                                                                                                                                                                                                   |
| SE of Δ at one level (clustered bootstrap)                                 | 0.0270328 | seeds, then entry cases                                                                                                                                                                                                                    |
| MDE of Δ at one level (80% power)                                          | 0.0757347 | 2.80 x SE                                                                                                                                                                                                                                  |
| MDE of Δ(6) - Δ(full) (80% power)                                          | 0.107105  | the two levels taken as independent (conservative). Descriptive since 2026-11-30 (audit M10): under dilution this raw contrast is near -Δ(full) whatever the mechanism, so it decides nothing                                              |
| MDE of Δ(6) - Δ(full), seed level (t, 5 seeds)                             | 0.0481931 | per-seed SD of Δ 0.020; the 4-of-5 rule needs the seeds to agree                                                                                                                                                                           |
| gbar(full): the learned arms' mean gain over mppi_filtered (stored, 4.5 g) | 0.12139   | 95% CI [+0.067, +0.184], 1280/1280 pairs; positive: the learned models beat physics alone. sigma's denominator                                                                                                                             |
| part D's kappa identifiable (Δ(full) above 0, gbar(full) away from 0)      | 1         | yes. The same stored flights as part D's denominators, so this is the answer part D will get                                                                                                                                               |
| rough MDE of kappa(L) (80% power)                                          | 0.65412   | part D's decision. If Δ(L) were as noisy as Δ(full) and independent of it, with sigma's noise ignored. At a short L both arms share the physics tail, so Δ(L) is likely less noisy; the real interval comes with the flights (partD_kappa) |
| part A: likely 95% half-width of the gap closed (A256)                     | 0.323584  | if r0_staged - R0 is as noisy as r0_nojepa - R0; the rule needs the CI clear of 0.5, so the point must be at least this far from it                                                                                                        |
| half the current effect (plan: 0.164 / 2)                                  | 0.082     | the plan's threshold for the raw contrast                                                                                                                                                                                                  |

## Part A

| question       | result                                                                                                                   | reading                                                                                        | paper wording                                                                                                                                                  |
|:---------------|:-------------------------------------------------------------------------------------------------------------------------|:-----------------------------------------------------------------------------------------------|:---------------------------------------------------------------------------------------------------------------------------------------------------------------|
| A256 precision | r0_staged stays near r0_nojepa, worse than R0: it recovers less than half of R0's edge (gap closed -0.08 [-0.48, +0.15]) | the JEPA loss gives most of the precision (the stage-1 objective with its stage-1 training)    | "the JEPA objective" becomes allowed for the precision claim, worded as the stage-1 objective with its stage-1 training, with the share of the edge it carries |
| AS1 landing    | r0_staged lands like r0_nojepa (high): it closes less than half of the landing gap (gap closed -0.04 [-0.62, +0.40])     | the JEPA loss (the stage-1 objective with its stage-1 training) causes most of the brittleness | "JEPA-trained latents are brittle under aero mismatch"                                                                                                         |

## Part A: stage 1 of each frozen world model

|   seed |   r0_nojepa lr x |   r0_nojepa lr |   r0_nojepa steps | r0_nojepa run   | fallback run   |   R0 lr |   R0 steps | data stats equal R0's   | val fell (vs first evaluation)   |
|-------:|-----------------:|---------------:|------------------:|:----------------|:---------------|--------:|-----------:|:------------------------|:---------------------------------|
|      0 |                3 |         0.0018 |             36000 | seed_0          | False          |  0.0006 |      24000 | True                    | True                             |
|      1 |                3 |         0.0018 |             36000 | seed_1          | False          |  0.0006 |      24000 | True                    | True                             |
|      2 |                3 |         0.0018 |             36000 | seed_2          | False          |  0.0006 |      24000 | True                    | True                             |
|      3 |                3 |         0.0018 |             36000 | seed_3          | False          |  0.0006 |      24000 | True                    | True                             |
|      4 |                3 |         0.0018 |             36000 | seed_4          | False          |  0.0006 |      24000 | True                    | True                             |

## Part B

| result                                                                   | reading      | paper wording                      |
|:-------------------------------------------------------------------------|:-------------|:-----------------------------------|
| the interaction is not decided, or the edge does not hold at every limit | inconclusive | report Δ per limit without a claim |

## Part D

| result                                                                   | reading                                                                                                                                             | paper wording                                                                                 |
|:-------------------------------------------------------------------------|:----------------------------------------------------------------------------------------------------------------------------------------------------|:----------------------------------------------------------------------------------------------|
| kappa > 0 at L = 6, CI excludes 0, 4 of 5 seeds: +1.011 [+0.668, +1.629] | JEPA's edge is front-loaded: relative to the learned models' effect over physics (gain or loss), more of it is reached by L, a short-lookahead edge | "long-horizon" is earned: "the JEPA objective's edge shrinks as the prediction horizon grows" |

## Part D: kappa and its parts

| quantity                                                             | L     |        diff |      ci_lo |      ci_hi | seeds positive   |   n_pairs |   n_expected | status   |   valid for both arms |
|:---------------------------------------------------------------------|:------|------------:|-----------:|-----------:|:-----------------|----------:|-------------:|:---------|----------------------:|
| rho = Δ(L) / Δ(full)                                                 | 6     |  1.03565    |  0.694128  |  1.60377   | 5/5              |      1280 |         1280 | decided  |                     1 |
| sigma = gbar(L) / gbar(full)                                         | 6     |  0.0244736  | -0.354559  |  0.280043  | 1/5              |      1280 |         1280 | decided  |                     1 |
| kappa = rho - sigma (decides)                                        | 6     |  1.01117    |  0.668148  |  1.62867   | 5/5              |      1280 |         1280 | decided  |                     1 |
| raw Δ(L) - Δ(full) (descriptive: below 0 under the null)             | 6     |  0.00583697 | -0.0638156 |  0.0707664 | 2/5              |      1280 |         1280 | decided  |                     1 |
| rho = Δ(L) / Δ(full)                                                 | 24    |  1.11803    |  0.775143  |  1.6991    | 5/5              |      1280 |         1280 | decided  |                     1 |
| sigma = gbar(L) / gbar(full)                                         | 24    |  1.09613    |  0.843262  |  1.56271   | 5/5              |      1280 |         1280 | decided  |                     1 |
| kappa = rho - sigma (decides)                                        | 24    |  0.0218919  | -0.523592  |  0.680434  | 2/5              |      1280 |         1280 | decided  |                     1 |
| raw Δ(L) - Δ(full) (descriptive: below 0 under the null)             | 24    |  0.0193256  | -0.0451505 |  0.0910465 | 3/5              |      1280 |         1280 | decided  |                     1 |
| rho = Δ(L) / Δ(full)                                                 | 48    |  0.950655   |  0.615599  |  1.26798   | 5/5              |      1280 |         1280 | decided  |                     1 |
| sigma = gbar(L) / gbar(full)                                         | 48    |  1.09449    |  0.841991  |  1.48943   | 5/5              |      1280 |         1280 | decided  |                     1 |
| kappa = rho - sigma (decides)                                        | 48    | -0.143831   | -0.537132  |  0.181325  | 1/5              |      1280 |         1280 | decided  |                     1 |
| raw Δ(L) - Δ(full) (descriptive: below 0 under the null)             | 48    | -0.00807972 | -0.0635614 |  0.0386567 | 2/5              |      1280 |         1280 | decided  |                     1 |
| Δ(full): rho's denominator                                           | full  |  0.163739   |  0.110335  |  0.215897  | 5/5              |      1280 |         1280 | decided  |                   nan |
| gbar(full): sigma's denominator                                      | full  |  0.12139    |  0.0671868 |  0.183784  | 5/5              |      1280 |         1280 | decided  |                   nan |
| slope of kappa against log L (valid levels; full left out, audit M3) | slope | -0.578037   | -0.959232  | -0.363331  | 0/5              |      1280 |         1280 | decided  |                   nan |
