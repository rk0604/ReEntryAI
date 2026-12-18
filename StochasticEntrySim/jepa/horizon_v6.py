"""
jepa/horizon_v6.py

Part D of the v6 study (jepa/plan_v6.md section 4d): the hybrid learned-then-physics rollout.

    HybridAdapter   fly_v4.run_lockstep_v4's adapter interface. Each plan predicts the first L steps with a learned
                    world model (any v5 adapter: V2AdapterV4 for R0, r0_nojepa and r0_staged, models_v5.E3Adapter for
                    gru_direct) and continues to the drogue crossing with mppi_filtered's physics model
                    (fly_v5.FilteredPhysicsAdapter, with that flight's filter estimates at the time), starting from
                    the learned model's predicted state at step L. MPPI's cost is unchanged and sees the stitched
                    trajectory.
                    L = 0 is mppi_filtered (the physics rollout is called directly); L >= the horizon is the learned
                    model alone (the learned rollout is returned as it is). In between, the learned segment stops
                    early when every sample has crossed (near the end of a flight the whole rollout is learned).
    replay_bank     the realized bank after the first L commands, from the bank now, with rollout_physics's own rate
                    limiter arithmetic (float64, same device), so the tail starts with the bank the physics model
                    would have reached.
    load_hybrid     one hybrid adapter per batch of flights: the learned adapter from fly_v5's cache, a fresh
                    FilteredPhysicsAdapter (its filters start at 1, as fly_v5.load_adapter_v5 resets them).

Nothing here changes mppi.py, the adapters, the models or the simulator: HybridAdapter only composes the existing
adapters. The context it returns is [M, E, D + 6] float64 on the learned model's device: the learned context
(D columns, exact as float64), the physics context (5 columns: realized bank, roll rate, K_D, K_L/K_D, 1) and the
flight's index in this batch (1 column, for the per-flight no-cross count). fly_v4's runner only slices and repeats
it per sample, so every column reaches rollout() unchanged.

Per flight it counts the samples (rollout rows) that take MPPI's no-cross penalty (no state at or below the drogue
altitude in the stitched trajectory, the cost's own test), for plan 5b's "no blind planning" criterion, in total and
per decision (audit W2, 2026-11-30): every context() call opens a decision for the flights it serves, and the
rollouts of that decision's MPPI iterations add to it. A decision is "blind" when at least BLIND_SHARE of its samples
take the penalty (the planner then steers on what little still crosses), "fully blind" when all of them do. With
check=True it also records the hand-off (G4): the physics tail's first state must equal the learned model's
predicted state at step L exactly.
"""

from __future__ import annotations

from typing import Dict, List, Optional

import numpy as np
import torch

from jepa import fly_v3 as F
from jepa import fly_v5 as F5
from jepa import physics_v4 as PH

N_PHYS = 5                     # FilteredPhysicsAdapter.context columns
BLIND_SHARE = 0.5              # a decision is blind when at least half of its samples never cross (audit W2)


@torch.no_grad()
def replay_bank(sigma0: torch.Tensor, u: torch.Tensor, substeps=PH.SUBSTEPS_S, rate: float = PH.RATE_MAX_RPS):
    """rollout_physics's bank update over every substep of the commands u [B, L] (float64, sigma0's device)."""
    sig = sigma0.to(torch.float64).clone()
    u = u.to(sig.device, torch.float64)
    for k in range(u.shape[1]):
        cmd = u[:, k]
        for ds in substeps:
            sig = sig + (cmd - sig).clamp(-rate * ds, rate * ds)
    return sig


class HybridAdapter:
    """The learned model for L steps, then mppi_filtered's physics model to the drogue crossing (module docstring)."""

    def __init__(self, learned, L: int, device="cpu", beta: float = 0.9, check: bool = False):
        self.learned = learned
        self.L = int(L)
        self.phys = F5.FilteredPhysicsAdapter(device, beta=beta)
        self.rf = int(learned.rf) if learned is not None else int(self.phys.rf)
        self.M = int(learned.M) if learned is not None else 1
        self.dev = torch.device(device)
        self.check = bool(check)
        self.D: Optional[int] = None
        self.index: Dict[str, int] = {}                      # v3 flight id -> index in this batch
        self.counts: Dict[int, List[int]] = {}              # index -> [rows, no-cross rows, rollouts, hand-offs]
        self.dec: Dict[int, List[List[int]]] = {}           # index -> per decision [rows, no-cross rows]
        self.handoff = {"n": 0, "max_abs": 0.0, "rows": 0}  # G4

    # ---- context ----
    def context(self, y_hists, jobs):
        pc = self.phys.context(y_hists, jobs)                # [1, E, 5] float64 (the filters update once here)
        E = pc.shape[1]
        ids = [self.index.setdefault(F.flight_id(j), len(self.index)) for j in jobs]
        for i in ids:                                        # one context() per decision of these flights
            self.dec.setdefault(int(i), []).append([0, 0])
        idx = torch.tensor([float(i) for i in ids], dtype=torch.float64)
        if self.L > 0 and self.learned is not None:
            lc = self.learned.context(y_hists, jobs)         # [M, E, D] float32 on the learned device
            dev = lc.device
            self.D = int(lc.shape[-1])
            parts = [lc.to(torch.float64)]
        else:
            dev = self.dev
            self.D = 0
            parts = []
        parts += [pc.to(dev).expand(self.M, E, N_PHYS), idx.to(dev)[None, :, None].expand(self.M, E, 1)]
        return torch.cat(parts, -1)

    # ---- rollout ----
    def _split(self, s0):
        D = int(self.D or 0)
        s_l = s0[..., :D].float().contiguous() if D else None
        s_p = s0[:1, :, D:D + N_PHYS].to(self.phys.dev, torch.float64)
        idx = s0[0, :, D + N_PHYS].long().cpu()
        return s_l, s_p, idx

    def _count(self, idx: torch.Tensor, y6: torch.Tensor, h_stop: float, handoffs: int = 0) -> None:
        """No-cross rows per flight: no state at or below h_stop in any member's stitched trajectory row."""
        crossed = (y6[..., 0] <= h_stop).any(-1)             # [B, M]
        nocross = (~crossed).sum(1)                          # per sample row, members counted separately
        for i in torch.unique(idx).tolist():
            sel = idx == i
            rows, nc = int(sel.sum()) * int(y6.shape[1]), int(nocross[sel].sum())
            c = self.counts.setdefault(int(i), [0, 0, 0, 0])
            c[0] += rows
            c[1] += nc
            c[2] += 1
            c[3] += handoffs
            d = self.dec.setdefault(int(i), [])
            if not d:                                        # a rollout without a context() call (G4's probe)
                d.append([0, 0])
            d[-1][0] += rows
            d[-1][1] += nc

    def rollout(self, s0, y0, uh, u, n_sub, h_stop):
        s_l, s_p, idx = self._split(s0)
        K = int(u.shape[1])
        if self.L <= 0 or self.learned is None:
            y6, gl = self.phys.rollout(s_p, y0, uh, u, n_sub, h_stop)
            self._count(idx, y6, h_stop)
            return y6, gl
        if self.L >= K:
            y6, gl = self.learned.rollout(s_l, y0, uh, u, n_sub, h_stop)
            self._count(idx, y6, h_stop)
            return y6, gl
        L = self.L
        y6_l, gl_l = self.learned.rollout(s_l, y0, uh, u[:, :L], n_sub, h_stop)     # [B, M, K'+1, 6], [B, M, K']
        if y6_l.shape[2] - 1 < L:                    # every sample crossed in the learned segment (early stop)
            self._count(idx, y6_l, h_stop)
            return y6_l, gl_l
        B, M = y6_l.shape[:2]
        y_hand = y6_l[:, :, L].reshape(B * M, 6)                                   # the learned state at step L
        sig_L = replay_bank(s_p[0, :, 0], u[:, :L].to(s_p.device))                  # [B], float64
        c = s_p[0].clone()
        c[:, 0] = sig_L
        c = c.repeat_interleave(M, 0)[None]                                        # [1, B*M, 5]
        u_t = u[:, L:].repeat_interleave(M, 0)
        uh_t = uh.repeat_interleave(M, 0)
        y6_t, gl_t = self.phys.rollout(c, y_hand, uh_t, u_t, n_sub, h_stop)         # [B*M, 1, K''+1, 6]
        y6_t = y6_t[:, 0].reshape(B, M, -1, 6)
        gl_t = gl_t[:, 0].reshape(B, M, -1)
        if self.check:
            d = float((y6_t[:, :, 0].to(y_hand.dtype) - y6_l[:, :, L]).abs().max())
            self.handoff["n"] += 1
            self.handoff["rows"] += int(B * M)
            self.handoff["max_abs"] = max(self.handoff["max_abs"], d)
        y6 = torch.cat([y6_l, y6_t[:, :, 1:].to(y6_l.dtype)], 2)
        gl = torch.cat([gl_l, gl_t.to(gl_l.dtype)], 2)
        self._count(idx, y6, h_stop, handoffs=1)
        return y6, gl

    # ---- per-flight record fields ----
    def decision_shares(self, v3_flight_id: str) -> np.ndarray:
        """The no-cross share of every decision of one flight (decisions with no rollout left out), in order."""
        i = self.index.get(v3_flight_id)
        d = self.dec.get(i, []) if i is not None else []
        return np.array([nc / r for r, nc in d if r > 0], dtype=np.float64)

    def fields(self, v3_flight_id: str) -> dict:
        i = self.index.get(v3_flight_id)
        c = self.counts.get(i, [0, 0, 0, 0]) if i is not None else [0, 0, 0, 0]
        sh = self.decision_shares(v3_flight_id)
        return {"v6_horizon_L": self.L, "v6_nocross_rows": int(c[0]), "v6_nocross_samples": int(c[1]),
                "v6_nocross_share": (c[1] / c[0]) if c[0] else float("nan"), "v6_rollouts": int(c[2]),
                "v6_handoffs": int(c[3]), "v6_decisions": int(len(sh)),
                "v6_blind_decisions": int((sh >= BLIND_SHARE).sum()),
                "v6_fully_blind_decisions": int((sh >= 1.0).sum()),
                "v6_decision_share_max": float(sh.max()) if len(sh) else float("nan")}

    def telemetry(self, v3_flight_id: str) -> dict:
        """Telemetry arrays added to the flight's .npz: the per-decision no-cross share."""
        return {"v6_decision_nocross_share": self.decision_shares(v3_flight_id).astype(np.float32)}


def load_hybrid(model: dict, device="cpu", chunk: int = 512, check: bool = False) -> HybridAdapter:
    """model = {"kind": "hybrid", "learned": <a v5 model dict>, "L": steps, "beta": mppi_filtered's beta}."""
    lm = model.get("learned")
    learned = None
    if lm is not None:
        learned = F5.load_adapter_v5(lm["kind"], lm.get("ckpt"), device, lm.get("members"), chunk, keep_only=True)
    return HybridAdapter(learned, int(model["L"]), device, float(model["beta"]), check)
