"""
jepa/staging_v6.py

Part A of the v6 study (jepa/plan_v6.md sections 1-4, option A): r0_staged, the missing cell "no JEPA loss, R0's
two-stage schedule".

    Stage 1 (reused, read only)   r0_nojepa's world model (WorldModelV2, one member) from its v5 checkpoint
                                  (<r0_nojepa_root>/seed_<k>/ckpt.pt, or the seed's learning-rate fallback run).
    Stage 2 (new)                 the world model frozen (requires_grad_(False), eval()); a freshly initialized
                                  PIProberV2 trained with R0's stage-2 recipe exactly (study_v4.r0_pi):
                                  ablate_v4.train_prober_v4's seeding (seed + 1, validation generator seed 2) and
                                  ablate_v4.train_stage_v4's arithmetic (AdamW betas (0.9, 0.98), warmup + cosine,
                                  AMP, clip, curriculum), on ablate_v4.load_data_v4's windows (R0's own data path).
                                  The prober's initial weights are R0's for the same seed: torch.manual_seed(seed),
                                  then ablate_v4.build_v2 (world model first, prober second), as v4 built R0.

The loop (train_prober_v6) is train_stage_v4's, with the v5 run standard around it: train_state.pt (and .prev)
every save_every_s seconds and at every curriculum switch (models_v5.save_state, atomic, large-file path), the full
RNG state, a bit-exact resume, the smoke test's simulated disconnect (models_v5.fail_point), and every training and
validation loss checked to be finite. ckpt.pt (a models_v2 checkpoint, like r0_nojepa's, so r0_staged flies with
fly_v4's V2 adapter unchanged) is written last.

The phase-2 criteria (plan 5b) are checked here and returned in the summary: parameter count equals R0's
(2,454,531 at v2's defaults, and the R0 checkpoint's own count); the stage-2 config equals study_v4.r0_pi field by
field (and R0's recorded pi_cfg); the world model's weights hash-identical before and after; every loss finite; the
final validation loss below the first evaluation's: the first logged evaluation (after log_every steps) at the first
curriculum horizon, against the trained prober on the same fixed validation batch at that horizon (audit M2,
2026-11-30: before, the untrained prober at step 0, which any training beats). A broken criterion raises
StagingCheckFailed; the notebook turns it into a stop rule.

Recorded, not stop rules (audit W1): whether the training data's normalization also equals R0's checkpoint's (so
"same data, split and normalization" is checked for all three models), and how r0_nojepa's stage 1 was trained (its
learning-rate multiplier and step count, from its model.json), for the ledger next to the result: the comparison
r0_staged vs R0 changes the stage-1 objective together with its stage-1 training.
"""

from __future__ import annotations

import hashlib
import io
import json
import math
import time
from dataclasses import asdict
from pathlib import Path
from typing import Dict, Optional

import torch

from jepa import ablate_v4 as AB
from jepa import data as D
from jepa import models_v2 as V
from jepa import models_v5 as M5

STAGED = "r0_staged"
R0_PARAMS_FULL = 2_454_531          # R0's parameters per member at v2's defaults (models_v5.r0_param_count)
FAIL_STAGE = "v6_staged"            # models_v5.fail_point stage name (JEPA_V5_FAIL_AT=v6_staged:<step>)


class StagingCheckFailed(RuntimeError):
    """A phase-2 criterion failed (plan 5b): a stop rule, never retuned."""

    def __init__(self, what: str, detail: str):
        super().__init__(f"{what}: {detail}")
        self.what, self.detail = what, detail


def _norm(o):
    return json.loads(json.dumps(o, default=lambda x: list(x) if isinstance(x, tuple) else str(x)))


def nojepa_ckpt(root, seed: int) -> Optional[Path]:
    """r0_nojepa's checkpoint for one seed: the seed folder's, else its learning-rate fallback run's (study_v5.e3_runs'
    order), None if no run finished."""
    d = Path(root) / f"seed_{int(seed)}"
    if (d / "ckpt.pt").exists():
        return d / "ckpt.pt"
    if d.exists():
        for x in sorted(p for p in d.glob("lr_x*") if p.is_dir()):
            if (x / "ckpt.pt").exists():
                return x / "ckpt.pt"
    return None


def file_sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def state_hash(module: torch.nn.Module) -> str:
    """sha256 over every tensor of the state dict (names, dtypes, shapes and bytes)."""
    h = hashlib.sha256()
    for k, v in sorted(module.state_dict().items()):
        t = v.detach().cpu().contiguous()
        h.update(k.encode())
        h.update(str(t.dtype).encode())
        h.update(str(tuple(t.shape)).encode())
        h.update(t.numpy().tobytes() if t.dtype != torch.bfloat16 else t.view(torch.int16).numpy().tobytes())
    return h.hexdigest()


def n_params(*mods) -> int:
    return int(sum(p.numel() for m in mods for p in m.parameters()))


def r0_spec(cfg4) -> dict:
    return AB.variant_spec(cfg4, "R0")


def stage1_record(cfg4, nojepa_path, ck: dict) -> dict:
    """How each frozen world model's stage 1 was trained: r0_nojepa's run (its model.json next to the checkpoint,
    else the checkpoint's extra) and R0's (study_v4.r0_wm). For the ledger (audit W1)."""
    p = Path(nojepa_path)
    info = {}
    if (p.parent / "model.json").exists():
        try:
            info = json.loads((p.parent / "model.json").read_text())
        except (OSError, ValueError):
            info = {}
    ex = ck.get("extra") or {}
    pick = {k: info.get(k, ex.get(k)) for k in ("lr_mult", "lr", "steps")}
    tc = info.get("train_cfg") or ex.get("train_cfg") or {}
    r0wm = dict(cfg4.r0_wm)
    return {"r0_nojepa": {**pick, "run": p.parent.name, "fallback_run": p.parent.name.startswith("lr_x"),
                          "curriculum": tc.get("curriculum"), "batch": tc.get("batch"),
                          "weight_decay": tc.get("weight_decay"), "loss": "e3_loss (state, joint with its prober)"},
            "R0": {"lr": r0wm.get("lr"), "steps": r0wm.get("steps"), "batch": r0wm.get("batch"),
                   "curriculum": _norm(r0wm.get("curriculum")), "loss": "JEPA (latent prediction + SIGReg)"}}


def stage2_cfg(cfg4, seed: int) -> V.TrainCfgV2:
    """R0's stage-2 TrainCfgV2, as ablate_v4._train_v2_family builds it."""
    return V.TrainCfgV2(**{**r0_spec(cfg4)["pi_train"], "seed": int(seed), "save_every_s": cfg4.save_every_s})


def config_check(cfg4, tc: V.TrainCfgV2, r0_extra: Optional[dict]) -> dict:
    """Plan 5b phase 2: the stage-2 config equals study_v4.r0_pi field by field, and R0's recorded pi_cfg (every
    field except save_every_s, a checkpoint cadence that never changes the arithmetic)."""
    have = _norm(asdict(tc))
    diff = {k: (have.get(k), v) for k, v in _norm(dict(cfg4.r0_pi)).items() if have.get(k) != v}
    r0 = (r0_extra or {}).get("pi_cfg")
    diff_r0 = {}
    if r0 is not None:
        r0 = _norm(r0)
        diff_r0 = {k: (have.get(k), r0.get(k)) for k in set(have) | set(r0)
                   if k != "save_every_s" and have.get(k) != r0.get(k)}
    return {"ok": not diff and not diff_r0 and r0 is not None, "diff_r0_pi": diff, "diff_r0_ckpt": diff_r0,
            "r0_pi_cfg_found": r0 is not None, "fields": sorted(dict(cfg4.r0_pi))}


def build_staged(cfg4, seed: int, nojepa_path, device="cpu"):
    """(world model with r0_nojepa's weights, fresh prober with R0's initialization, r0_nojepa's stats, checkpoint)."""
    spec = r0_spec(cfg4)
    torch.manual_seed(int(seed))
    wm, pi = AB.build_v2(spec, device)
    ck = torch.load(nojepa_path, map_location="cpu", weights_only=False)
    if ck.get("version") != 2:
        raise StagingCheckFailed("r0_nojepa checkpoint", f"{nojepa_path} is not a models_v2 checkpoint")
    if _norm(ck["wm"][0]) != _norm(wm.hparams):
        raise StagingCheckFailed("world-model architecture", f"r0_nojepa's {_norm(ck['wm'][0])} differs from R0's "
                                                             f"{_norm(wm.hparams)}")
    wm.load_state_dict(ck["wm"][1])
    return wm, pi, V.StatsV2(**ck["stats"]), ck


@torch.no_grad()
def _val(wm, pi, vb, device, dt_amp) -> float:
    pi.eval()
    with torch.autocast(device.type, dtype=dt_amp, enabled=dt_amp is not None):
        v = V.prober_loss_v2(wm, pi, vb, D.MACRO_DT_S, 2, 0.0)[1]["state"]
    return float(v)


def train_prober_v6(wm: V.WorldModelV2, pi: V.PIProberV2, ds_tr, ds_va, cfg: V.TrainCfgV2, device, L, state_path,
                    label: str = "r0_staged", log=print, stage: str = FAIL_STAGE) -> Dict[str, object]:
    """ablate_v4.train_prober_v4 + train_stage_v4 (same seeding and arithmetic) with the v5 run standard."""
    device = torch.device(device)
    wm.eval()
    for p in wm.parameters():
        p.requires_grad_(False)
    g = torch.Generator(device=ds_va.device).manual_seed(2)
    vbs = {T: ds_va.sample((pi.M, 256), T, g) for _, T in cfg.curriculum}

    def loss_fn(step, T):
        return V.prober_loss_v2(wm, pi, ds_tr.sample((pi.M, cfg.batch), T), D.MACRO_DT_S, 2, 1.0)

    torch.manual_seed(cfg.seed + 1)
    opt = torch.optim.AdamW(V._param_groups(pi, cfg.weight_decay), lr=cfg.lr, betas=(0.9, 0.98))
    dt_amp = V.amp_dtype(device) if cfg.amp else None
    scaler = torch.amp.GradScaler(device.type, enabled=dt_amp == torch.float16)
    hist: Dict[str, list] = {"step": [], "T": [], "val": [], "sec": []}
    start, elapsed = 0, 0.0
    acc: Dict[str, float] = {}
    n_acc = 0
    T_first = cfg.curriculum[0][1]
    st = M5.load_state(state_path, log) if state_path else None
    if st is not None:
        pi.load_state_dict(st["module"])
        opt.load_state_dict(st["opt"])
        scaler.load_state_dict(st["scaler"])
        start, hist, elapsed = int(st["step"]), st["hist"], float(st.get("elapsed", 0.0))
        acc, n_acc = dict(st.get("acc", {})), int(st.get("n_acc", 0))
        val0 = float(st["val0"])
        M5.set_rng_state(st["rng"])
        log(f"  [{label}] resumed at step {start}/{cfg.steps}")
    else:
        val0 = _val(wm, pi, vbs[T_first], device, dt_amp)       # the untrained prober (no random numbers)
    if not math.isfinite(val0):
        raise StagingCheckFailed("non-finite loss", f"[{label}] validation loss of the untrained prober is {val0}")

    def save(step: int):
        if state_path:
            M5.save_state(L, {"module": pi.state_dict(), "opt": opt.state_dict(), "scaler": scaler.state_dict(),
                              "step": step, "hist": hist, "elapsed": elapsed, "acc": acc, "n_acc": n_acc,
                              "rng": M5.rng_state(), "cfg": asdict(cfg), "val0": val0}, state_path)

    params = [p for gr in opt.param_groups for p in gr["params"]]
    t_log, t_save = time.time(), time.time()
    pi.train()
    for step in range(start, cfg.steps):
        for gr in opt.param_groups:
            gr["lr"] = V._lr(step, cfg)
        T = V.horizon_at(step, cfg)
        with torch.autocast(device.type, dtype=dt_amp, enabled=dt_amp is not None):
            loss, logs = loss_fn(step, T)
        if not torch.isfinite(loss.detach()):
            raise StagingCheckFailed("non-finite loss", f"[{label}] training loss is {float(loss.detach())} at "
                                                        f"step {step + 1}")
        opt.zero_grad(set_to_none=True)
        scaler.scale(loss).backward()
        scaler.unscale_(opt)
        torch.nn.utils.clip_grad_norm_(params, cfg.clip)
        scaler.step(opt)
        scaler.update()
        for k, v in logs.items():
            if isinstance(v, float):
                acc[k] = acc.get(k, 0.0) + v
        n_acc += 1
        last = step + 1 == cfg.steps
        if (step + 1) % cfg.log_every == 0 or last:
            if device.type == "cuda":
                torch.cuda.synchronize()
            now = time.time()
            elapsed += now - t_log
            per = (now - t_log) / max(n_acc, 1)
            t_log = now
            hist["step"].append(step + 1)
            hist["T"].append(T)
            hist["sec"].append(round(elapsed, 1))
            for k, v in acc.items():
                hist.setdefault(k, []).append(v / n_acc)
            vs = _val(wm, pi, vbs[T], device, dt_amp)
            pi.train()
            hist["val"].append({"state": vs})
            if not math.isfinite(vs):
                save(step + 1)
                raise StagingCheckFailed("non-finite loss", f"[{label}] validation loss is {vs} at step {step + 1}")
            msg = " ".join(f"{k}={v / n_acc:.4g}" for k, v in acc.items())
            log(f"  [{label}] step {step + 1:>6}/{cfg.steps} T={T:<3} {msg} val_state={vs:.4g} "
                f"({per * 1000:.0f} ms/step, ~{per * (cfg.steps - step - 1) / 60:.0f} min left)")
            acc, n_acc = {}, 0
        switch = not last and V.horizon_at(step + 1, cfg) != T
        due = state_path and time.time() - t_save > cfg.save_every_s
        if last or switch or due:
            save(step + 1)
            t_save = time.time()
            M5.fail_point(stage, step + 1)
    val_end = _val(wm, pi, vbs[T_first], device, dt_amp)
    pi.eval()
    for p in wm.parameters():
        p.requires_grad_(True)
    wm.eval()
    return {"hist": hist, "val0_T_first": val0, "val_end_T_first": val_end, "T_first": T_first}


def train_staged_seed(cfg4, data: dict, L, seed: int, nojepa_path, r0_ckpt, device="cpu", log=print,
                      stage: str = FAIL_STAGE) -> dict:
    """Train (or resume, or skip) r0_staged for one seed; checks plan 5b's phase-2 criteria (StagingCheckFailed)."""
    d = L.model_dir(STAGED, seed)
    ckpt = d / "ckpt.pt"
    if ckpt.exists():
        info = json.loads((d / "model.json").read_text()) if (d / "model.json").exists() else {}
        return {**info, "cached": True}
    L.guard(d).mkdir(parents=True, exist_ok=True)
    device = torch.device(device)
    wm, pi, stats, ck = build_staged(cfg4, seed, nojepa_path, device)
    # ---- parameter count (R0's) ----
    want = M5.r0_param_count(cfg4.r0_arch)
    r0 = V.load_checkpoint_v2(str(r0_ckpt), "cpu")
    have, r0_have = n_params(wm, pi), n_params(r0["wm"], r0["pi"])
    if have != want or have != r0_have or (cfg4.mode == "full" and have != R0_PARAMS_FULL):
        raise StagingCheckFailed("parameter count", f"r0_staged has {have:,}, R0 {r0_have:,} (checkpoint), "
                                                    f"{want:,} (models_v5.r0_param_count)")
    # ---- stage-2 config (study_v4.r0_pi, R0's recorded pi_cfg) ----
    tc = stage2_cfg(cfg4, seed)
    cc = config_check(cfg4, tc, r0.get("extra"))
    if not cc["ok"]:
        raise StagingCheckFailed("stage-2 config", json.dumps(cc, default=str))
    # ---- the data's normalization equals the frozen world model's (a stop rule) and R0's (recorded) ----
    if _norm(data["stats"].to_dict()) != _norm(ck["stats"]):
        raise StagingCheckFailed("normalization stats", "the training windows' stats differ from r0_nojepa's")
    stats_r0 = _norm(data["stats"].to_dict()) == _norm(r0["stats"].to_dict())
    if not stats_r0:
        log(f"  [r0_staged seed {seed}] NOTE: the training data's normalization differs from R0's checkpoint's "
            "(recorded in model.json; r0_staged and r0_nojepa share theirs)")
    ds_tr, ds_va = AB.windows_for(data, wm.rf)
    h0 = state_hash(wm)
    t0 = time.time()
    out = train_prober_v6(wm, pi, ds_tr, ds_va, tc, device, L, L.guard(d / "train_state.pt"),
                          label=f"r0_staged seed {seed}", log=log, stage=stage)
    h1 = state_hash(wm)
    if h1 != h0:
        raise StagingCheckFailed("frozen world model", f"seed {seed}: world-model hash {h0[:16]} -> {h1[:16]}")
    hist = out["hist"]
    first = (hist["val"][0] or {}).get("state") if hist["val"] else None
    final = (hist["val"][-1] or {}).get("state") if hist["val"] else None
    # the first logged evaluation at the first curriculum horizon (same batch as val_end_T_first)
    at_first = [(v or {}).get("state") for T, v in zip(hist["T"], hist["val"]) if int(T) == int(out["T_first"])]
    val_first_eval = at_first[0] if at_first else None
    ref = val_first_eval if val_first_eval is not None else out["val0_T_first"]
    ref_what = "the first logged evaluation" if val_first_eval is not None else "the untrained prober (no logged " \
                                                                                 "evaluation at the first horizon)"
    if not out["val_end_T_first"] < ref:
        raise StagingCheckFailed("validation loss did not fall",
                                 f"seed {seed}: {out['val_end_T_first']:.4g} after training vs {ref:.4g} at {ref_what} "
                                 f"(T={out['T_first']}, same validation batch)")
    extra = {"variant": STAGED, "seed": int(seed), "recipe": "r0_nojepa world model (frozen) + R0's stage 2",
             "r0_nojepa_ckpt": str(nojepa_path), "r0_nojepa_sha256": file_sha256(nojepa_path),
             "r0_ckpt": str(r0_ckpt), "pi_cfg": asdict(tc), "wm_sha256_before": h0, "wm_sha256_after": h1,
             "params": have, "train_s": round(time.time() - t0), "n_train_episodes": len(data["train"]),
             "val0_T_first": out["val0_T_first"], "val_end_T_first": out["val_end_T_first"],
             "val_first_eval_T_first": val_first_eval, "val_fell_reference": ref_what,
             "val_first_logged": first, "val_final_logged": final, "stats_equal_r0": stats_r0,
             "stage1": stage1_record(cfg4, nojepa_path, ck)}
    buf = io.BytesIO()
    torch.save({"version": 2, "wm": (wm.hparams, {k: v.cpu() for k, v in wm.state_dict().items()}),
                "pi": (pi.hparams, {k: v.cpu() for k, v in pi.state_dict().items()}),
                "stats": stats.to_dict(), "extra": extra}, buf)
    import pandas as pd
    rows = [{"step": s, "T": t, "sec": sec, "val_state": (v or {}).get("state"),
             **{k: hist[k][i] for k in hist if k not in ("step", "T", "val", "sec") and i < len(hist[k])}}
            for i, (s, t, sec, v) in enumerate(zip(hist["step"], hist["T"], hist["sec"], hist["val"]))]
    L.write_csv(pd.DataFrame(rows), d / "train_log.csv")
    info = {**extra, "config_check": cc, "criteria": {
        "param_count": have, "param_count_r0": r0_have, "config_equal": cc["ok"], "wm_hash_identical": h1 == h0,
        "losses_finite": True, "val_fell": out["val_end_T_first"] < ref, "val_fell_vs_untrained":
        out["val_end_T_first"] < out["val0_T_first"], "stats_equal_r0_nojepa": True, "stats_equal_r0": stats_r0}}
    L.write_json(d / "model.json", info)
    L.save_large(buf.getvalue(), ckpt)               # written last: its presence marks the seed done
    return {**info, "cached": False}
