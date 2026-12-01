"""
Build ReEntryAI_JEPA_v6_objective_or_recipe.ipynb, the v6 study's Colab notebook (jepa/plan_v6.md, approved
2026-11-28, C2 off). Edit this builder, never the .ipynb:

    python jepa/build_notebook_v6.py          (from StochasticEntrySim/)

The notebook only flies and trains (phases S, 1-8 of plan 5b) and releases the GPU as soon as that work is done; every
decision table is computed by the local analysis notebook (build_notebook_v6_analysis.py). The run standard is the
needed notebook's (build_notebook_v5_needed.py): the same auto-disconnect code (the v3 builder's, imported, CLAUDE.md),
runguard_v5's watchdog, stop rules and summary, study_v5's runner and layout.

PINNED_COMMIT is the commit of space-jepa6 the notebook checks out in Colab; the full study refuses to run at any
other commit. Order of a release: commit the code, set PINNED_COMMIT to that commit, rebuild, commit the notebook.

Smoke mode (jepa/smoke_v6.py): JEPA_V6_MODE=smoke with JEPA_V6_DRIVE (a folder holding ReEntryAI_jepa_v3_smoke,
_v4_smoke, _v5_smoke) and JEPA_WIDE_DATA; JEPA_V6_STALL_MIN, JEPA_V6_WATCHDOG_CHECK_S, JEPA_V6_ACK_STOP and
JEPA_V6_FAULT are smoke-test hooks.
"""
import os
import sys

import nbformat as nbf

HERE = os.path.dirname(os.path.abspath(__file__))
SIM = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from build_notebooks_v3 import AUTO_DISCONNECT_CODE, DONE, DONE_MD  # noqa: E402

NAME = "ReEntryAI_JEPA_v6_objective_or_recipe.ipynb"
BRANCH = "space-jepa6"
PINNED_COMMIT = "3e68df85152b30fc4ad123bc0a9a4032873a2e93"   # set to space-jepa6's code commit before the notebook is committed
BADGE = ("[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)]"
         f"(https://colab.research.google.com/github/rk0604/ReEntryAI/blob/{BRANCH}/StochasticEntrySim/{NAME})")

_V3_LINE = "AUTO_DISCONNECT = IN_COLAB      # set to False to keep the runtime (e.g. to explore results by hand)"
assert _V3_LINE in AUTO_DISCONNECT_CODE, "build_notebooks_v3.AUTO_DISCONNECT_CODE changed: update this builder"
AUTO_DISCONNECT_V6 = AUTO_DISCONNECT_CODE.replace(
    _V3_LINE, "AUTO_DISCONNECT = AUTO_DISCONNECT   # set in the Settings cell (section 0)")

INTRO = f"""
# ReEntryJEPA v6 · Objective or recipe?

{BADGE}

**The questions** (`jepa/plan_v6.md`, approved 2026-11-28). **A:** is R0's edge over `r0_nojepa` the JEPA objective,
or R0's two-stage recipe? `r0_staged` freezes `r0_nojepa`'s world model and trains R0's stage-2 prober on it, with
R0's exact settings. **B:** does the edge depend on how tight the load limit is? Every arm flies again at 8 g and
3.5 g (only the limit changes). **D:** does the edge depend on how far ahead the world model must predict? A hybrid
rollout predicts the first L = 6, 24 or 48 steps with the learned model and the rest with `mppi_filtered`'s physics.
The decision tables were written before any flight (with the dated changes of 2026-11-30 after a code audit, also
before any flight: plan §8); the **local analysis notebook** (`ReEntryAI_JEPA_v6_analysis_local.ipynb`, on your
laptop, free) fills them in from Drive.

**How to run.** Start it after E3's `gru_pi` has finished (v6 needs every E3 checkpoint). Open in Colab (badge
above); it opens on an **L4 GPU** runtime: **Runtime → Run all**. Nothing needs editing. **After any disconnect,
crash or release, Run all again**: everything resumes from Drive (finished flights, gates and models are skipped,
training resumes from its last checkpoint). The work takes about 31–33 L4-hours (about 72–77 units at 2.33 units
per L4-hour), so at least two sessions; the status cell prints what is left per phase at the start of each.

**The notebook disconnects itself**, so it never idles on paid compute units: when the GPU phases are done, when
every phase was already done at Setup, when a cell fails, when the watchdog sees no progress for `STALL_MIN` (45)
minutes, when the optional unit budget (`MAX_SESSION_UNITS`) is used up, and when a **stop rule** fires. Set
`AUTO_DISCONNECT = False` in the Settings cell to keep the runtime.

**Stop rules and invalid phases** (plan §5b). A run that more compute will not fix stops and releases the runtime:
a failed gate, a broken `r0_staged` training criterion, an MPPI arm whose first flights fail, 3 failure records in
one session, any phase that raises. It writes **`00_study/STOPPED.json`**; the next Run all stops at Setup until you
set `ACK_STOP = "<the trigger id>"` in the Settings cell. A phase whose design check fails (the load limit does not
act; a horizon level plans blind) is marked **invalid** in `00_study/RUN_SUMMARY.txt` and left out of the analysis;
the notebook goes on. Nothing is retuned or scaled down.

**Drive.** Every write goes to `MyDrive/ReEntryAI_jepa_v6/` and the code refuses any other path.
`ReEntryAI_jepa_v3/`, `_v4/`, `_v5/` and `ReEntryAI_jepa_data/` are read only.
"""

SETTINGS = r"""
import os, sys
IN_COLAB = "google.colab" in sys.modules
MODE = os.environ.get("JEPA_V6_MODE", "full")     # "full": the study | "smoke": tiny, numbers meaningless
AUTO_DISCONNECT = IN_COLAB      # release the runtime when the GPU work is done or a cell fails; False keeps it
GPU_TYPE = "L4" if MODE == "full" else None   # the study's one GPU type (v5's 00_study/gpu_platform.json)
CPU_WORKERS = None              # CPU workers for FNPEG's flights (None = every core)
GPU_WORKERS = None              # MPPI flights sharing the GPU (None = 6 GB each, 2 GB spare, at most 4)
# Unattended runs (runguard_v5)
STALL_MIN = 45                  # release the runtime after this many minutes without progress (None: watchdog off)
MAX_SESSION_UNITS = None        # e.g. 40: start no model or flight group that would not fit in this many units
UNITS_PER_HOUR = 2.33           # your measured L4 rate (2026-11-28)
STOP_RULES = True               # plan 5b: stop and release when a run is failing (00_study/STOPPED.json)
ACK_STOP = os.environ.get("JEPA_V6_ACK_STOP") or None   # after a stop rule: its trigger id, e.g. "gate_failed:G2"
if os.environ.get("JEPA_V6_STALL_MIN"):                 # smoke test 12 only
    STALL_MIN = float(os.environ["JEPA_V6_STALL_MIN"])
WATCHDOG_CHECK_S = float(os.environ.get("JEPA_V6_WATCHDOG_CHECK_S") or 30)
"""

SETUP_HEAD = r"""
BRANCH = "space-jepa6"
PINNED_COMMIT = "@PINNED_COMMIT@"   # the commit this notebook runs (the full study refuses any other)
if IN_COLAB:
    REPO = "/content/ReEntryAI_v6"
    if not os.path.exists(REPO):
        !git clone -q -b {BRANCH} https://github.com/rk0604/ReEntryAI.git {REPO}
    !git -C {REPO} fetch -q origin {BRANCH} && git -C {REPO} checkout -q --detach {PINNED_COMMIT}
    %pip install -q pymsis
    os.chdir(f"{REPO}/StochasticEntrySim")
    from google.colab import drive
    drive.mount("/content/drive")
    DRIVE = "/content/drive/MyDrive"
    DATA_CANDIDATES = [f"{DRIVE}/ReEntryAI_jepa_data/wide_6000/episodes_wide_6000.pkl",
                       f"{DRIVE}/ReEntryAI_jepa_data/wide_6000"]
    LOCAL_DATA = "/content/data"
else:
    DRIVE = os.environ.get("JEPA_V6_DRIVE", "G:/My Drive")
    DATA_CANDIDATES = [os.environ.get("JEPA_WIDE_DATA", ""), f"{DRIVE}/ReEntryAI_jepa_data/wide_6000"]
    import tempfile
    LOCAL_DATA = os.environ.get("JEPA_V6_LOCAL_DATA") or os.path.join(tempfile.gettempdir(), "jepa_v6_data")
"""

SETUP_TAIL = r"""
import json, time
from pathlib import Path
SIM_DIR = Path.cwd()
assert (SIM_DIR / "rl_env.py").exists(), "start Jupyter in StochasticEntrySim/"
sys.path.insert(0, str(SIM_DIR))
import numpy as np, pandas as pd, torch
from IPython.display import display
from jepa import study_v5 as S5, study_v6 as S6, runguard_v5 as RG, train_v2 as T2, ablate_v4 as AB

CFG = S6.StudyConfigV6.smoke() if MODE == "smoke" else S6.StudyConfigV6()
DATA_DIRS = [c if os.path.isdir(c) else os.path.dirname(c) for c in DATA_CANDIDATES if c and os.path.exists(c)]
R = S6.make_run(CFG, DRIVE, data_dirs=DATA_DIRS)     # MyDrive/ReEntryAI_jepa_v6/; v3, v4, v5 and the data read only
L = R.L
LOG = L.logger("setup")
S6.use_summary_v6()

# ---- Unattended runs: summary, stop rules, session budget, watchdog (runguard_v5) ----
_release_plain = release_runtime

def release_runtime(reason):
    # RUN_SUMMARY.txt says why the runtime was released, then the auto-disconnect release (CLAUDE.md).
    if str(reason).startswith("a cell failed"):
        if RG.STATE.get("stopped"):           # a stop rule released the runtime already (00_study/STOPPED.json)
            print(f"[release] already released by stop rule {RG.STATE['stopped']}")
            return
        RG.SUMMARY.failure("cell", "notebook", reason)
    RG.SUMMARY.released(reason)
    RG.SUMMARY.write()
    _release_plain(reason)

def _watchdog_off_on_stop(result):
    if isinstance(result.error_in_exec, KeyboardInterrupt):       # you pressed stop: you are here
        RG.start_watchdog(None, None, log=print)
        print("watchdog off because you pressed stop; run Setup again to turn it back on")

for _cb in list(_ip.events.callbacks["post_run_cell"]):
    if getattr(_cb, "__name__", "") == "_watchdog_off_on_stop":
        _ip.events.unregister("post_run_cell", _cb)
_ip.events.register("post_run_cell", _watchdog_off_on_stop)
ACKED = RG.check_stopped(L, ACK_STOP, LOG)   # an earlier stop rule: refuse until ACK_STOP names its trigger
DEVICE = "cuda" if torch.cuda.is_available() else "cpu"
RUNTIME = torch.cuda.get_device_name(0) if DEVICE == "cuda" else "cpu"
RATE = RG.units_per_hour(RUNTIME, os.cpu_count() or 2, S6.UNITS_PER_HOUR, UNITS_PER_HOUR)
LIMIT = S5.SessionLimit(deadline=RG.deadline(MAX_SESSION_UNITS, RATE))
S5.set_session_limit(LIMIT)
RG.configure(L, {"notebook": S6.NOTEBOOK_NAME, "runtime": RUNTIME, "mode": MODE, "git": S5._GIT.get()[:10],
                 "pinned": PINNED_COMMIT[:10], "stop rules": STOP_RULES,
                 **({"acknowledged stop": ACKED.get("trigger")} if ACKED else {})}, RATE, release_runtime, LIMIT,
             MAX_SESSION_UNITS, False, next_note=lambda: S6.next_note(R), stop_rules=STOP_RULES)
WATCHDOG = RG.start_watchdog(STALL_MIN, RG.stall_action(L, release_runtime), check_s=WATCHDOG_CHECK_S, log=LOG)
LOG(f"session: {RATE:g} units/h" + (f", budget {MAX_SESSION_UNITS:g} units (deadline "
    f"{time.strftime('%H:%M', time.localtime(LIMIT.deadline))})" if LIMIT.deadline else ", no unit budget")
    + f"; STOP_RULES={STOP_RULES}; summary in 00_study/RUN_SUMMARY.txt")

# ---- Phase S: the pinned commit, the GPU, the inputs, the frozen config ----
GIT = S5._GIT.get()
if GIT != PINNED_COMMIT:
    _msg = f"the code is at commit {GIT[:10]}, not the pinned {PINNED_COMMIT[:10]}"
    if MODE == "full":
        raise RuntimeError(_msg + ": open this notebook from GitHub (branch space-jepa6, badge above) and Run all")
    LOG(f"[smoke] {_msg} (smoke mode: logged only)")
if DEVICE == "cuda":                       # one GPU type: the one v5's GPU work ran on (an L4)
    S6.check_v5_gpu(R, RUNTIME)
    GPU_PLATFORM = S5.check_gpu_platform(L, RUNTIME, GPU_TYPE, {"torch": torch.__version__, "cuda": torch.version.cuda},
                                         LOG)
elif MODE == "full":
    raise RuntimeError("this runtime has no GPU: v6's phases run on an L4 (Runtime -> Change runtime type -> L4, "
                       "then Run all). The analysis runs on your laptop (ReEntryAI_JEPA_v6_analysis_local.ipynb).")
REPAIR = S5.repair(L, LOG)                 # stale .tmp, unreadable flights, broken .done
INPUTS = S6.check_inputs(R, log=LOG)
if INPUTS["missing"]:
    raise RuntimeError("v6's inputs are not all there (phase S): " + "; ".join(INPUTS["missing"][:20])
                       + ". v6 starts after E3's gru_pi has finished.")
FROZEN = S6.freeze_config_v6(R, INPUTS)   # raises on a change of settings or inputs
CPUS = os.cpu_count() or 2
GPU_MEM_GB = torch.cuda.get_device_properties(0).total_memory / 1e9 if DEVICE == "cuda" else 0.0
R.device = DEVICE
R.cpu_workers = CPU_WORKERS or (CPUS if MODE == "full" else min(2, CPUS))
R.gpu_workers = GPU_WORKERS or (max(1, min(4, CPUS, int((GPU_MEM_GB - 2) // 6))) if DEVICE == "cuda" else 1)
R.can_gpu = DEVICE == "cuda" or MODE == "smoke"     # in smoke mode the CPU stands in for the GPU
os.environ.setdefault("PYTORCH_CUDA_ALLOC_CONF", "expandable_segments:True")
if DEVICE == "cuda":
    torch.backends.cuda.matmul.allow_tf32 = True
    torch.backends.cudnn.allow_tf32 = True
torch.set_num_threads(1 if DEVICE == "cuda" else max(1, CPUS // 2))
DATA = None

def need_data():
    # The 6,000 flights (v4's split and stats: r0_staged's training and the open loop), loaded once.
    global DATA, DATA_PATH
    if DATA is None:
        t0 = time.time()
        with RG.allow("copying and loading the 6,000 flights", 60):     # long and silent: the watchdog waits
            DATA_PATH = T2.local_copy(T2.find_wide_dataset(DATA_CANDIDATES, download_dir=LOCAL_DATA), LOCAL_DATA)
            DATA = AB.load_data_v4(R.cfg4, DATA_PATH, DEVICE)
        LOG(f"{DATA['n_episodes']} flights: train/val/test = {len(DATA['train'])}/{len(DATA['val'])}/"
            f"{len(DATA['test'])} episodes ({time.time() - t0:.0f}s)")
    return DATA

R.data_fn = need_data
LOG(f"MODE={MODE} v6 folder={L.root} device={DEVICE} ({RUNTIME}) cpus={CPUS} workers: {R.cpu_workers} CPU, "
    f"{R.gpu_workers} GPU; git={GIT[:10]}; frozen config of {FROZEN['created']}; repair: {REPAIR}")
if not S6.phases_left(L):                  # a stray Run all costs about a minute
    print(RG.SUMMARY.text())
    release_runtime("every phase was already done at Setup: nothing to do (run the local analysis notebook)")
"""

STATUS = r"""
STATUS = S6.status_v6(R, RUNTIME)
pd.set_option("display.max_rows", 80)
display(pd.DataFrame(STATUS["phases"]))
display(pd.DataFrame(STATUS["r0_staged"]))
print(f"{STATUS['flights_done']}/{STATUS['flights_total']} flights; ~{STATUS['hours_left']:.1f} L4-hours "
      f"(~{STATUS['units_left']:.0f} units at {STATUS['units_per_hour_L4']}/h) left; measured rates (flights/h): "
      f"{STATUS['rates_by_type']}; phases left: {STATUS['phases_left']}")
"""

END = r"""
STATUS = S6.status_v6(R, RUNTIME)
LEFT = S6.phases_left(L)
print(RG.SUMMARY.text())
if LEFT:
    release_runtime(f"GPU phases of this session finished; phases left for the next Run all: {', '.join(LEFT)}")
else:
    release_runtime("all GPU phases finished")
"""


def _phase_md(ph: str) -> str:
    return {
        "1": """
## 3. Phase 1: gates G1–G5

Before any study flight (conditions spread over seeds, cases and atmospheres): **G1** 32 stored R0 and 32 stored
`r0_nojepa` A256 flights re-fly to the same result (v5's E0 rule: bit for bit, else the E0b tolerance), and each
seed's checkpoint is the file v5 flew (v5's path, not written since its first stored flight); **G2** on 64
conditions, the hybrid at L = 0 equals `mppi_filtered` bit for bit when both fly in the same batch and chunks, and the re-flown
`mppi_filtered` flights match their stored ones under the E0 rule, where a mean log-miss shift within ±0.05 also
passes (a re-flight in another batch can differ in the last float32 bit, and v5's batches are not recorded); these
64 L = 0 flights are phase 5's no-blind reference; **G3** 32 hybrid flights at L = full equal the stored R0 and
`r0_nojepa` flights (E0 rule; it also reports each arm's full-horizon no-cross share); **G4** at the hand-off the
physics tail starts exactly at the learned model's predicted state and bank; **G5** an 8 g or 3.5 g job differs from
the 4.5 g job only in `g_limit` (`amax_g` for FNPEG). The share of bit-identical flights is reported for G1, G2's
stored half and G3. `01_checks/G<k>.json`, `.csv`, `.done`. **Any gate failing is a stop rule.**
""",
        "2": """
## 4. Phase 2: train `r0_staged` (part A, 5 seeds)

Stage 1 is `r0_nojepa`'s world model, frozen; stage 2 is R0's prober recipe (`study_v4.r0_pi`) exactly. Checked in
code: parameter count equals R0's (2,454,531); the stage-2 config equals `r0_pi` and R0's own checkpoint field by
field; the world model's weights hash the same before and after; every loss finite; the final validation loss below
the first logged evaluation's (both at the curriculum's first length). Recorded per seed: whether the data stats
equal R0's checkpoint's, and how `r0_nojepa`'s stage 1 was trained (learning-rate multiplier, steps, run).
`train_state.pt` (and `.prev`) every 5 minutes and at each curriculum switch; `ckpt.pt` last. **A broken criterion is
a stop rule** (no retuning).
""",
        "3": """
## 5. Phase 3: fly `r0_staged` at 4.5 g

A256 (5 seeds × 256, paired with R0's and `r0_nojepa`'s flights) and AS1/DS1 (one flight per condition, training
seed case mod 5, as E3_robust). One JSON + `.npz` per flight; a rerun skips finished flights.
""",
        "4": """
## 6. Phase 4: g-limit sweep, primary arms (part B)

R0, `r0_nojepa`, `mppi_filtered` and FNPEG on A256 at 8 g and 3.5 g; each job is its 4.5 g job with only the load
limit changed (same noise seeds, paired). **The limit must act:** `mppi_filtered`'s mean peak g higher at 8 g and
lower at 3.5 g than at 4.5 g, else the phase is **invalid** (design failure) and the notebook goes on.
""",
        "5": """
## 7. Phase 5: horizon sweep, primary arms (part D)

R0 and `r0_nojepa` with the hybrid rollout at L = 6, 24 and 48 learned steps (then `mppi_filtered`'s physics to the
drogue crossing), A256 at 4.5 g. Each record carries its no-cross counts, in total and per decision. **No blind
planning:** paired on G2's 64 L = 0 conditions, a level's share of samples taking the no-cross penalty, and its share
of blind decisions (at least half of a decision's samples never cross), may each exceed the L = 0 flights' (physics
only) by at most 1 percentage point; otherwise the level is **invalid** for that arm, and the analysis reports it. The
full-horizon share (G3) is reported but does not raise the limit, since an arm that plans blind at full horizon would
otherwise let any level pass.
""",
        "6": """
## 8. Phase 6: g-limit sweep, secondary arms

`gru_direct`, `mlp_direct`, `gru_pi` and `r0_staged` on A256 at 8 g and 3.5 g.
""",
        "7": """
## 9. Phase 7: horizon sweep, secondary arms

`gru_direct` and `r0_staged` at L = 6, 24, 48. Same rule as phase 5 (their full-horizon no-cross shares are
reported: 8 hybrid flights at L = full each, `01_checks/noblind_ref_<arm>.json`).
""",
        "8": """
## 10. Phase 8: open loop

On the test split, for R0, `r0_staged`, `r0_nojepa` and `gru_direct`: the state error at part D's lookaheads (L = 6,
24 and 48 steps), from a start every 10 steps of each episode, which is the state a hybrid at L hands to its physics
tail (`03_open_loop/lead_<arm>_seed<k>.csv`); and the drogue-point footprint error from the last 30, 120 and 240 s,
stage 9's times to go and from entry ("full") (`footprint_<arm>_seed<k>.csv`). A non-finite error marks the phase
**invalid**.
""",
    }[ph]


CELLS = [
    ("md", INTRO),
    ("md", r"""
## 0. Settings

Nothing needs editing: resuming after a disconnect is Run all. **The notebook disconnects itself** when the GPU
phases are done, when every phase was already done at Setup, when a cell fails, when the watchdog sees no progress
for `STALL_MIN` minutes, when the budget (`MAX_SESSION_UNITS`) is used up, or when a stop rule fires;
**`AUTO_DISCONNECT = False` turns that off** (and `STALL_MIN = None` the watchdog alone). After a stop rule, read
`00_study/STOPPED.json`, then set `ACK_STOP` to its trigger id to continue.
"""),
    ("code", SETTINGS),
    ("md", r"""
## 1. Setup (phase S)

Clones `space-jepa6` at the pinned commit, mounts Drive, registers the auto-disconnect hook first (CLAUDE.md), so a
failure anywhere releases the runtime. **Stops** if an earlier session ended on a stop rule and `ACK_STOP` does not
name it, if the code is not at the pinned commit, if the GPU is not the L4 v5 ran on, if any input is missing
(R0, `r0_nojepa`, `gru_direct`, `mlp_direct`, `gru_pi`: 5 checkpoints each that load, their stored 4.5 g flights,
`mppi_filtered`'s and FNPEG's), or if the frozen `00_study/study_config_v6.json` differs. Starts the watchdog.
**If every phase is already done, it releases the runtime at once.**
"""),
    ("code", SETUP_HEAD + AUTO_DISCONNECT_V6 + SETUP_TAIL),
    ("md", r"""
## 2. Status: what is left, per phase

Done / total flights per phase and arm, projected L4-hours and units at 2.33 units per L4-hour (each arm type's
measured rate once it has flown 20 flights, else v5's), and `r0_staged`'s seeds. `00_study/status.json` and
`status_history.csv` are rewritten after every phase.
"""),
    ("code", STATUS),
]
for _ph in ("1", "2", "3", "4", "5", "6", "7", "8"):
    CELLS += [("md", _phase_md(_ph)), ("code", f'S6.run_phase(R, "{_ph}")')]
CELLS += [
    ("md", r"""
## 11. End of the GPU work: release

Writes the status and `RUN_SUMMARY.txt` (every phase as done, invalid or todo), then **releases the runtime**:
`release_runtime("all GPU phases finished")`, or, if a session budget left phases for later, with the phases left.
The analysis never runs here: open `ReEntryAI_JEPA_v6_analysis_local.ipynb` on your laptop.
"""),
    ("code", END),
    ("md", DONE_MD.replace("in the setup cell", "in the Settings cell")),
    ("code", DONE),
]


def build(pinned: str = PINNED_COMMIT) -> str:
    nb = nbf.v4.new_notebook()
    cells = [(k, t.replace("@PINNED_COMMIT@", pinned)) for k, t in CELLS]
    nb["cells"] = [nbf.v4.new_markdown_cell(t.strip("\n")) if k == "md" else nbf.v4.new_code_cell(t.strip("\n"))
                   for k, t in cells]
    for i, c in enumerate(nb["cells"]):
        c["id"] = f"v6-cell-{i:02d}"                # stable ids: rebuilding gives the same file
    nb["metadata"] = {"kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
                      "language_info": {"name": "python"}, "accelerator": "GPU",
                      "colab": {"gpuType": "L4", "provenance": []}}
    path = os.path.join(SIM, NAME)
    nbf.validate(nb)
    nbf.write(nb, path)
    print(f"wrote {path} ({len(cells)} cells, pinned {pinned[:10]})")
    return path


if __name__ == "__main__":
    build(os.environ.get("JEPA_V6_PIN") or PINNED_COMMIT)
