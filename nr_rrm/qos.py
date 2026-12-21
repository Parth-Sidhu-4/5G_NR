"""QoS model (report §10): 5QI characteristics (TS 23.501 Table 5.7.4-1 as transcribed in report §10.2),
GFBR/MFBR as EXPLICIT experiment inputs [A] (never inferred from 5QI), priority->weight mapping [A],
and the service-deficit / averaging-window accounting (§10.4, §17.2)."""
from dataclasses import dataclass, field
from typing import Dict, Optional, List
import numpy as np


@dataclass(frozen=True)
class FiveQI:
    qi: int
    resource: str                 # "GBR" | "Non-GBR" | "Delay-critical GBR"
    priority: int                 # default priority level (lower = higher priority)
    pdb_s: float
    cn_pdb_s: float               # static CN-PDB (notes 13 / 4)
    an_pdb_s: float               # 5G-AN PDB = PDB - CN-PDB
    per: float
    avg_window_s: Optional[float]  # None for Non-GBR

    @property
    def is_gbr(self):
        return self.resource != "Non-GBR"


def _q(qi, res, prio, pdb_ms, cn_ms, an_ms, per, win):
    q = FiveQI(qi, res, prio, pdb_ms * 1e-3, cn_ms * 1e-3, an_ms * 1e-3, per, win)
    assert abs((q.pdb_s - q.cn_pdb_s) - q.an_pdb_s) < 1e-9, f"5G-AN PDB inconsistent for 5QI {qi}"
    return q


# report §10.2 (values copied; the TS 23.501 PDF itself was not re-read in this build)
FIVEQI: Dict[int, FiveQI] = {
    1: _q(1, "GBR", 20, 100, 20, 80, 1e-2, 2.0),
    2: _q(2, "GBR", 40, 150, 20, 130, 1e-3, 2.0),
    3: _q(3, "GBR", 30, 50, 20, 30, 1e-3, 2.0),
    4: _q(4, "GBR", 50, 300, 20, 280, 1e-6, 2.0),
    9: _q(9, "Non-GBR", 90, 300, 20, 280, 1e-6, None),
    82: _q(82, "Delay-critical GBR", 19, 10, 1, 9, 1e-4, 2.0),
}


@dataclass(frozen=True)
class FlowClass:
    """One simulated QoS flow class. Traffic model, GFBR/MFBR and 5QI are separate fields (report §10.6)."""
    name: str
    qi: int
    model: str                     # "cbr" | "gaming" | "video" | "poisson" | "full_buffer"
    gfbr_bps: float = 0.0
    mfbr_bps: Optional[float] = None
    params: dict = field(default_factory=dict)


# [A] defaults chosen inside the ranges the report suggests (§10.6); all are sweepable inputs.
DEFAULT_CLASSES: Dict[int, FlowClass] = {
    1: FlowClass("voice", 1, "cbr", gfbr_bps=16e3, mfbr_bps=24e3, params={"rate_bps": 16e3, "period_s": 0.02}),
    3: FlowClass("gaming", 3, "gaming", gfbr_bps=20e3, mfbr_bps=48e3,
                 params={"pps": 40.0, "min_bytes": 50, "max_bytes": 100, "jitter": 0.2}),
    4: FlowClass("video", 4, "video", gfbr_bps=2e6, mfbr_bps=6e6,
                 params={"rate_bps": 3e6, "fps": 30.0, "cov": 0.3, "mtu_bits": 12000}),
    9: FlowClass("best_effort", 9, "poisson", gfbr_bps=0.0, mfbr_bps=None, params={"pkt_bits": 12000}),
}
DEFAULT_MIX = {1: 0.2, 3: 0.2, 4: 0.3, 9: 0.3}      # report §23.1


def assign_classes(n_ue: int, mix: Dict[int, float], rng) -> List[int]:
    """Largest-remainder allocation of UEs to 5QI classes, then a random permutation (per seed)."""
    keys = list(mix)
    raw = np.array([mix[k] for k in keys]) * n_ue
    cnt = np.floor(raw).astype(int)
    for i in np.argsort(-(raw - cnt))[: n_ue - cnt.sum()]:
        cnt[i] += 1
    lst = [k for k, c in zip(keys, cnt) for _ in range(c)]
    rng.shuffle(lst)
    return lst


def priority_weights(qis: List[int]) -> np.ndarray:
    """phi_i in [1,2], monotone in the ordinal priority level (lower level -> higher weight) [A].
    Rank-based: rank 1 = highest priority among the classes present."""
    levels = sorted({FIVEQI[q].priority for q in qis})
    R = len(levels)
    rank = {lv: i for i, lv in enumerate(levels)}
    if R == 1:
        return np.ones(len(qis))
    return np.array([1.0 + (R - 1 - rank[FIVEQI[q].priority]) / (R - 1) for q in qis])


class DeficitState:
    """Per-flow GFBR service-deficit state (report §10.4/§17.2). Bits.
       Goff(t) = min(GFBR*Ts, B(t));  g(t) = min(B, Goff + D);  D(t+1) = max(0, D + Goff - T)."""

    def __init__(self, gfbr_bps: np.ndarray, is_gbr: np.ndarray, slot_s: float):
        self.quota = np.where(is_gbr, gfbr_bps * slot_s, 0.0)
        self.is_gbr = is_gbr
        self.D = np.zeros_like(self.quota)
        self.Goff = np.zeros_like(self.quota)

    def target(self, B: np.ndarray) -> np.ndarray:
        self.Goff = np.minimum(self.quota, B)
        return np.where(self.is_gbr, np.minimum(B, self.Goff + self.D), 0.0)

    def update(self, served: np.ndarray):
        self.D = np.where(self.is_gbr, np.maximum(0.0, self.D + self.Goff - served), 0.0)

    def reset(self):
        self.D[:] = 0.0


class WindowAccounting:
    """GFBR compliance over aligned 2000 ms windows (+ sliding-window sensitivity). A window is ELIGIBLE when the
    offered traffic (carry-in backlog + arrivals) is at least GFBR*W; empty-queue periods are not scheduler failures."""

    def __init__(self, n_ue, gfbr_bps, is_gbr, window_slots, slot_s):
        self.W, self.Ts = window_slots, slot_s
        self.gfbr, self.is_gbr = gfbr_bps, is_gbr
        self.reset(np.zeros(n_ue))
        self.records = []        # (window_idx, ue, offered, delivered, eligible, compliant)
        self.k = 0
        self.slot_in = 0
        self._hist = []          # per-slot (arrivals, delivered) for sliding window
        self.keep_slot_hist = False

    def reset(self, carry_backlog):
        n = len(carry_backlog)
        self.offered = carry_backlog.astype(float).copy()
        self.delivered = np.zeros(n)

    def add(self, arrivals, delivered, queue_after):
        self.offered += arrivals
        self.delivered += delivered
        if self.keep_slot_hist:
            self._hist.append((arrivals.copy(), delivered.copy()))
        self.slot_in += 1
        if self.slot_in == self.W:
            need = self.gfbr * self.W * self.Ts
            elig = self.is_gbr & (self.offered >= need - 1e-9)
            comp = self.delivered >= need - 1e-9
            for u in np.where(self.is_gbr)[0]:
                self.records.append((self.k, u, self.offered[u], self.delivered[u], bool(elig[u]), bool(comp[u])))
            self.k += 1
            self.slot_in = 0
            self.reset(queue_after)
            return True
        return False

    def compliance(self):
        """-> (ratio over eligible windows, n_eligible, per-flow dict)."""
        el = [r for r in self.records if r[4]]
        if not el:
            return float("nan"), 0, {}
        ratio = float(np.mean([r[5] for r in el]))
        per = {}
        for r in el:
            per.setdefault(r[1], []).append(r[5])
        return ratio, len(el), {u: float(np.mean(v)) for u, v in per.items()}

    def sliding(self):
        """Sliding-window GFBR compliance (stride = W/4), eligibility same rule, using per-slot history."""
        if not self._hist:
            return float("nan"), 0
        A = np.array([h[0] for h in self._hist]); D = np.array([h[1] for h in self._hist])
        cA, cD = np.cumsum(A, 0), np.cumsum(D, 0)
        need = self.gfbr * self.W * self.Ts
        ok, n = 0, 0
        for s in range(0, len(A) - self.W, max(1, self.W // 4)):
            off = cA[s + self.W - 1] - (cA[s - 1] if s > 0 else 0)
            dl = cD[s + self.W - 1] - (cD[s - 1] if s > 0 else 0)
            for u in np.where(self.is_gbr)[0]:
                if off[u] >= need[u] - 1e-9:
                    n += 1
                    ok += dl[u] >= need[u] - 1e-9
        return (ok / n if n else float("nan")), n
