# SpaceJEPA: the source of truth for numbers

This file is for the user and for any session that answers questions about SpaceJEPA's results. Every number about
the study comes from the study data on Google Drive (`G:\My Drive`, read-only), through the ledger in this folder.
Each number has an ID, a source and a status.

## Query rules

Follow these for every answer:

- give every number with its ledger ID, status and source
- never take a number from memory, chat or other sessions
- if a number isn't in the ledger, add an entry and refresh, or label it "ad hoc, not in ledger"
- refresh first if Drive is newer than the snapshot
- answer methodology questions from the notebook and plan at the commit that produced the data (`git show <commit>:<path>`), not from today's files
- say when a number is provisional and may still change

## Where things are

| file | what it holds |
|---|---|
| `paper/ledger/numbers.csv` | **the registry**: one row per number. Columns: `id`, `label`, value (`value`, `ci_lo`, `ci_hi`, `ci_level`, `ci_method`, `p`, `p_holm`, `n`), `verdict`, `status`, `origin`, the strings to quote (`display`, `display_ci`, `unit`), the source (`source_file`, `source_filter`, `computation`, `code_commit`, `source_time_utc`), `read_utc` and `note` |
| `paper/numbers.tex` | LaTeX macros for the registry's headline numbers: `\ledger{id}` (value), `\ledgerci{id}` (interval), `\ledgerstatus{id}`. The status is also in a comment on each line |
| `paper/EXPERIMENTS.md` | one row per study and per experiment, plus a table per E3 arm: the question, Drive folder, notebook, builder, plan section (with the commit), tables, ID prefixes and the count of numbers by status |
| `paper/RUNS.md` | which notebooks actually ran, rebuilt from Drive evidence only: date, notebook, commit, runtime, stages, outputs |
| `paper/CHANGES.md` | for each snapshot: values that changed, status transitions, verdicts that flipped, flights that landed |
| `paper/RECONCILIATION.md` | numbers quoted in chat before the ledger existed, each checked against the ledger |
| `paper/LEDGER.md`, `paper/LEDGER.pdf` | the verified ledger: inventory, reproduction gate and one entry per pre-registered claim. Once v5 is finished and Drive's v5 tables are current, each v5 entry reports Drive's final table as written (T05; plus T15's answer and outcomes, the E3 learning rates from `lr_choice.json` and T10b, and T16), and keeps the ledger's own recomputation at the frozen commit as a check |
| `paper/ledger/snapshot.json` | when the snapshot was taken, what it read, the gate result, and the Drive check |
| `paper/ledger/provisional/v5/` | the provisional v5 tables (the study's own analysis code, run on today's flights) and `extras.csv` (ledger computations with the study's functions) |
| `paper/ledger/drive_check.csv` | every Drive file that changed during the last refresh, and who changed it |

## Statuses

- **final** (v5 only, from snapshot 6): an official number (below) from the finished study, whose flights are all
  flown. v5 is finished when `00_study/status.json` has every flight and training done (`flights_done` equals
  `flights_total`, `trainings_done` equals `trainings_total`, and every stage is done) and Drive's analysis saw every
  flight on Drive. A row whose own table reports fewer flights than its design stays **provisional**, with the count in
  its note: `n_pairs` below `n_expected`, `complete` False, or "N of M cases flown" (the ORB-1 requirement criteria
  `v5.Q1-*`, 1,000 of 3,000 cases). Ledger computations stay provisional (`x.*` from the study's functions, the log
  parses), except exact arithmetic on two final numbers (`x.A256.feasible.*`), which takes their status. A final number
  will not change. Three cross-checks run on each refresh, and the refresh report gives their counts:
  - the same analysis code, run by the ledger on the same flights, gives the same table rows (a differing row says so
    in its note);
  - T06b is rebuilt from the `03_open_loop` footprint files;
  - T09 is compared with `01_checks/compute_per_decision.csv`.
- **official**: a study's own output on Drive, read as written. This covers two cases:
  - a `05_analysis/tables` cell whose analysis saw today's flights. For v5, Drive's `05_analysis/inputs.json`
    flight count must equal what the same code reads today, and no flight result may be newer than that analysis. For
    v3 and v4, which are closed, no flight result may be newer than the newest table.
  - a finished record the study never rewrites: `model.json`, `failed.json`, `lr_choice.json`, a cost-probe JSON,
    v2's summary tables, v1's printed table (git), or the RL study's tables when no gate, policy or flight file is
    newer than its analysis.
- **provisional**: computed by the ledger, so it may change. Either:
  - v5's own analysis (`analyze_v5.analyze(exclude_e4=True)`) at the commit of the notebook now writing the folder
    (`f41340e8c4`, from `00_study/RUN_SUMMARY.txt`), run on every flight on Drive in a local scratch copy, because
    Drive's tables predate today's flights; or
  - a ledger computation for a number that no study table reports: `x.*` (the study's functions, for example
    `analyze_v5.orb_paired`), the arithmetic `x.A256.feasible.*`, or the training-log parses `v5.train.*.active_h`
    and `last_val`.
- **pending**: the flights, models or folder it needs are not on Drive yet. Its value is empty or a state
  (`not run`, `train`); `\ledger{}` prints **[pending]**.

While v5's Drive tables were older than its flights (snapshots 1-5), each provisional v5 row's `note` said whether
Drive's last official table (2026-11-18) had the same value, a different one (and which), or did not have the cell.

## ID families

| family | example | what |
|---|---|---|
| `<study>.<criterion>` | `v5.G5`, `v5.J-r0_nojepa`, `v5.J-equiv`, `v4.M`, `v3.C1` | pre-registered criteria and estimates (T05): value, the criterion's own interval, `verdict` |
| `<study>.<criterion>.clustered`, `.t` | `v5.J-r0_nojepa.clustered` | the same comparison with cases clustered across atmospheres, or the seed-level t interval |
| `<study>.<table>.<key>.<metric>.<atmosphere>` | `v5.T04.G5.log_miss.all`, `v5.T06.J-r0_nojepa.success5.nominal` | paired differences (A − B); `.ci90`, `.clustered` and `.t` variants |
| `<study>.T01.<suite>.<arm>.<group>.<metric>` | `v5.T01.A256.v2single.all.success_5km` | metrics by arm (rates in %) |
| `v5.T08b.<Q3a/Q3b>.<subset>[.a/.b]` | `v5.T08b.Q3a.target_0.b` | ORB-1 Q3 sensitivity; `.a` and `.b` are the two arms' rates |
| `v5.T13.<id>`, `v5.T14.<id>[.a/.b/.t/.per.<atm>]` | `v5.T14.A3`, `v5.T14.A3.a` | DS1 and AS1 shift estimates |
| `v5.T16.<suite>.<arm>.<metric>[.R0/.arm]` | `v5.T16.AS1.r0_nojepa.log_miss` | E3 arms on AS1/DS1, R0 − arm |
| `v5.T10b.<arm>.seed<k>.state` | `v5.T10b.mlp_direct.seed0.state` | E3 training states and divergence steps |
| `v5.T15.<outcome>`, `v5.T15.<criterion>`, `v5.T15.answer` | `v5.T15.jepa_needed`, `v5.T15.answer` | the "Is JEPA needed?" decision table, each row as written (value = status, label = conclusion, quantity = question, note = evidence); `answer` is the one-line answer by the study's own rule (`analyze_v5.needed_answer`), checked against the report's "Answer so far" |
| `v5.train.<arm>.<...>` | `v5.train.r0_nojepa.seed0.val_open_loop_T96`, `v5.train.r0_nojepa.lr_chosen`, `v5.train.mlp_direct.seed0.lr_x1.params` | E3 training records (final once v5 is finished; official before), a seed's retrain at the fallback rate (`.seed<k>.lr_x<m>.*`), R0's parameter count as each model.json records it (`.r0_params`), and log parses (`active_h`, `last_val`; provisional) |
| `v5.train.lr_pilot_x10` | | the x10 learning-rate pilot: not run (the user's decision, 2026-11-30), reported as a limitation; the note cites the `lr_choice.json` files |
| `v4.T10.<model>.ttg<s>`, `v5.T06b...`, `v3.T09...` | `v4.T10.R0.ttg300` | open-loop error, median km, mean of the seeds, test split; the interval is the seed range |
| `v5.T06b.<model>.ttg<s>.p90`, `v5.T06b.<model>.seed<k>.<split>.ttg<s>[.p90/.n]` | `v5.T06b.gru_pi.seed0.test.ttg300` | v5's open-loop table cell by cell (each seed and split: median, p90, cases), checked against the footprint files |
| `v5.T09.<arm>.<device>.<metric>` | `v5.T09.gru_direct.cuda.ms_median` | compute per guidance decision (ms, median and p99) and parameters, checked against `01_checks/compute_per_decision.csv` |
| `rl5.<...>` | `rl5.gate.RP.liu_track` | the RL study (notebook 2, `ReEntryAI_rl_v5`) |
| `cost.gpu.<hardware>.<...>`, `cost.rl.<hardware>.<...>` | `cost.rl.Tesla_T4.measured.bcppo_fnpeg_ppo.decisions_per_s` | the two cost probes (each JSON's fields, by path) |
| `x.<...>` | `x.DS1.v2single-mppi_filtered.log_miss`, `x.ORB1b1.target0.v2single.median_miss_km` | ledger computations for numbers quoted in chat that no table reports (provisional) |
| `v1.printed.<atmosphere>.<controller>.<metric>` | `v1.printed.mismatch.jepa.success` | v1's printed table (git; v1 has no Drive folder) |
| `v2.<table>.<key>.<column>` | `v2.closed_loop_summary.mismatch.v2.miss_med_km` | v2's summary tables on Drive |
| `v2.v2-<k>`, `legacy.legacy-eval` | `v2.v2-5` | the ledger's verified v1/v2/legacy entries (verdicts) |
| `orb1diag.<...>` | `orb1diag.folder` | the ORB-1 target-0 diagnostic, pending until `ReEntryAI_orb1_diag` exists |

## Answering a question about a number

1. Check freshness: `python -m paper.refresh --check` (under a minute). If it says STALE, refresh before answering
   (below). If only status and log files moved, the results are current; refresh only before quoting a log-derived
   training number.
2. Look the number up: `python -m paper.query <id or text>` (or filter `paper/ledger/numbers.csv`). Quote `display`
   and `display_ci` with the unit, then give the ID, status, `source_file`, `source_filter`, `computation` and
   `code_commit`. Read the `label` for a difference's direction. The tables differ: J-each (T05/T06) is arm − R0, but
   T16 is R0 − arm.
3. If it is provisional, say so and that it may change. Say why too: the official analysis has not run on the
   current flights, its flights are incomplete (the note gives the count), or it is a ledger computation.
4. If it is pending, say what is missing: the arm, the flights or the folder.
5. If the number is not in the registry, either add it and refresh, or compute it once and label it "ad hoc, not
   in ledger" with the computation. To add it:
   - a table cell is covered automatically once the study writes the table;
   - a paired comparison with the study's statistics goes in `EXTRA_PAIRS` in `paper/ledger_live_worker.py`;
   - anything else gets a row builder in `paper/ledger_numbers.py`.
6. Numbers quoted in chat are not ground truth. `paper/RECONCILIATION.md` lists the ones checked so far.

## Answering a methodology question

Read the method at the commit that produced the data, not today's files: `git show <commit>:<path>`.

| data | commit | plan | notebook / builder | analysis |
|---|---|---|---|---|
| v1 | `origin/jepa-variant` | `StochasticEntrySim/jepa/PLAN.md` §6 | `ReEntryAI_JEPA.ipynb` (executed copy `jepa_runs/full/ReEntryAI_JEPA_full_executed.ipynb`) | in the notebook |
| v2 | `origin/jepa-v2` | `jepa/PLAN.md` §11.5 | `ReEntryAI_JEPA_v2.ipynb`, `jepa/build_notebook_v2.py` | in the notebook |
| v3 | `f0094aa6ca` (frozen) | `jepa/v3_plan.md` | `ReEntryAI_JEPA_v3_*.ipynb`, `jepa/build_notebooks_v3.py` | `jepa/analyze_v3.py` |
| v4 | `25658086fa` (frozen) | `jepa/v4_plan.md` | `ReEntryAI_JEPA_v4.ipynb`, `jepa/build_notebook_v4.py` | `jepa/analyze_v4.py` |
| v5 main notebook | `f4503a7224` (frozen) plus the session commits in `RUNS.md` (eb0ad95, 20daea2, abbb3fc, 4c4b011, 417409f) | `jepa/v5_plan.md` (§15: deviations) | `ReEntryAI_JEPA_v5.ipynb`, `jepa/build_notebook_v5.py` | `jepa/analyze_v5.py` |
| v5 "Is JEPA needed?" | `f41340e8c4` | `jepa/plan_jepa_needed_v5.md` (§0: the decision table) | `ReEntryAI_JEPA_v5_needed.ipynb`, `jepa/build_notebook_v5_needed.py` | `jepa/analyze_v5.py` at that commit (the provisional tables run it) |
| v5 RL (notebook 2) | `c7a8a12b0e` | `jepa/plan_rl_v5.md` | `ReEntryAI_RL_v5.ipynb`, `jepa/build_notebook_v5_rl.py` | in the RL study code at that commit |
| v5 GPU cost probe | `abbb3fc2d1` (the probe JSON's `git`) | `jepa/v5_plan.md` §4.9 | `ReEntryAI_JEPA_v5_gpu_cost.ipynb`, `jepa/build_notebook_v5_gpucost.py` | `jepa/gpucost_v5.py` |
| v5 RL cost probe | `a1250cb5e6` (the probe JSON's `git`) | `jepa/v5_plan.md` §4.9 | `ReEntryAI_JEPA_v5_rl_cost.ipynb`, `jepa/build_notebook_v5_rlcost.py` | `jepa/rlcost_v5.py` |

Each registry row's `code_commit` names the commit for that number. Paths are under `StochasticEntrySim/`.

## Refreshing

From `StochasticEntrySim/`:

- `python -m paper.refresh --check`: freshness only. It lists Drive and compares the newest result and log files
  with what the snapshot read.
- `python -m paper.refresh`: a full refresh. It takes about 4 minutes on a warm cache. A cold cache, or many newly
  landed flights or ORB-1 telemetry files, take longer (a full first read of the v5 flights takes about 10 minutes),
  so run it in the background. It produces the ledger, the registry, the five documents and `numbers.tex`. It exits non-zero if the gate fails, Drive changed unexpectedly, or the provisional
  analysis failed.
- `python -m paper.refresh --commit`: the same, then a commit of the snapshot on the current branch. It never
  pushes, and it refuses `main`, the study branches and other sessions' branches. `--label "snapshot 6 (v5 final)"`
  names the snapshot in `snapshot.json` and the commit subject.
- Each refresh compares the registry with the last committed one and writes every difference (value, status,
  verdict; numbers added and removed) to `paper/ledger/changes_vs_previous.csv`; `CHANGES.md` has the counts.

A refresh never writes to Drive, and the code enforces this:

- `paper/ledger_guard.py` refuses every write under the Drive root from inside the process.
- The study's analysis runs in a subprocess under the same guard, on a local scratch copy.
- Drive is listed before and after, and every change is attributed in `paper/ledger/drive_check.csv`. Files the
  running Colab session writes are expected.

The local cache (`paper/ledger/.cache/`, git-ignored) keys flight records by path, size and mtime, so reruns read
only what changed. Deleting it is safe; the next refresh rebuilds it from Drive.

## What the ledger does not cover

- The Artemis I flight-reconstruction check is a git result (branch `claude/great-pascal-3a6496`, `b88b17e`), not a
  Drive number. `RECONCILIATION.md` checks its quote against that commit's `check_results.json`.
- v1 has no Drive folder. Its numbers come from the executed notebook in git.
- The paper draft (`claude/nostalgic-chaum-5ece81`) is not edited from here. Whether it uses `numbers.tex` is the
  user's decision.
