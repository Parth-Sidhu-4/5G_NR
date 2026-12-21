"""Baseline schedulers (report §22). Per-RBG decisions on identical CSI/queue/deficit state.

Documented deviations from the textbook rules (report: "any other deviation ... is logged"):
 D1  grant-feasibility filter: an RBG is only assigned to a UE whose weakest PRB in that RBG supports >= MCS 0
     (same a_ig^m rule the single-MCS optimisation uses). Otherwise the whole PDSCH has no valid MCS.
 D2  buffer-aware stopping (buffer_aware=True): once the UE's estimated capacity (sum of r_ig assigned so far)
     covers its queue B_i, it receives no further RBGs. Standard practice; avoids granting unusable resources.
Owner vector: gene 0 = idle, i+1 = UE i."""
import numpy as np


class Scheduler:
    name = "base"
    needs_hol = False

    def allocate(self, ctx):
        raise NotImplementedError

    def post_slot(self, ctx, owner, served):
        pass

    info = None


def _eligible(ctx, u_cap):
    """(U,G) bool: UE has data, RBG usable, cap not yet exhausted handled by caller."""
    return (ctx.B[:, None] > 0) & (ctx.mmax >= 0) & (ctx.rg > 0)


class _PerRbgMetric(Scheduler):
    buffer_aware = True

    def metric(self, ctx):
        raise NotImplementedError

    def allocate(self, ctx):
        U, G = ctx.rg.shape
        owner = np.zeros(G, dtype=int)
        elig = _eligible(ctx, None)
        met = self.metric(ctx)                              # (U,G), higher is better
        est = np.zeros(U)
        for g in range(G):
            ok = elig[:, g].copy()
            if self.buffer_aware:
                ok &= est < ctx.B
            if not ok.any():
                continue
            m = np.where(ok, met[:, g], -np.inf)
            u = int(np.argmax(m))
            if not np.isfinite(m[u]):
                continue
            owner[g] = u + 1
            est[u] += ctx.rg[u, g]
        return owner, None


class MaxCQI(_PerRbgMetric):
    name = "MaxCQI"

    def metric(self, ctx):
        return ctx.rg


class ProportionalFair(_PerRbgMetric):
    name = "PF"

    def metric(self, ctx):
        return ctx.rg / np.maximum(ctx.wbar, 1.0)[:, None]          # pre-slot EWMA, updated by the simulator


class MaxWeight(_PerRbgMetric):
    name = "MaxWeight"

    def metric(self, ctx):
        return ctx.B[:, None] * ctx.rg


class MLWDF(_PerRbgMetric):
    """a_i W_i r_ig / wbar_i with a_i = -ln(delta_i)/PDB_i, delta_i = 0.02 (98% criterion, report §10.5)."""
    name = "M-LWDF"
    needs_hol = True

    def __init__(self, delta=0.02):
        self.delta = delta

    def metric(self, ctx):
        a = -np.log(self.delta) / ctx.pdb_s
        W = np.maximum(ctx.hol_delay_s, ctx.slot_s)
        return (a * W)[:, None] * ctx.rg / np.maximum(ctx.wbar, 1.0)[:, None]


class MLWDFCap(MLWDF):
    """EXTRA variant (not in the default sweep): M-LWDF with the HOL-delay term capped at the PDB. Textbook M-LWDF
    assumes packets are discarded after their deadline; this simulator keeps expired packets (no PDB discard), so the
    uncapped HOL delay lets already-hopeless backlog dominate. See OPEN_ITEMS.md."""
    name = "M-LWDF-capPDB"

    def metric(self, ctx):
        a = -np.log(self.delta) / ctx.pdb_s
        W = np.minimum(np.maximum(ctx.hol_delay_s, ctx.slot_s), ctx.pdb_s)
        return (a * W)[:, None] * ctx.rg / np.maximum(ctx.wbar, 1.0)[:, None]


class QoSPF(Scheduler):
    """Serve GBR deficits first (PF among GBR flows whose soft target g_i is still unmet), PF for the rest."""
    name = "QoS-PF"

    def allocate(self, ctx):
        U, G = ctx.rg.shape
        owner = np.zeros(G, dtype=int)
        elig = _eligible(ctx, None)
        pf = ctx.rg / np.maximum(ctx.wbar, 1.0)[:, None]
        est = np.zeros(U)
        for g in range(G):
            ok = elig[:, g] & (est < ctx.B)
            if not ok.any():
                continue
            need = ok & ctx.is_gbr & (est < ctx.g)
            pool = need if need.any() else ok
            m = np.where(pool, pf[:, g], -np.inf)
            u = int(np.argmax(m))
            owner[g] = u + 1
            est[u] += ctx.rg[u, g]
        return owner, None


class RoundRobin(Scheduler):
    """Assign indivisible RBGs greedily to the eligible UE with the lowest cumulative PRB count (this and past
    slots), ties broken cyclically from a rotating start index (report §22)."""
    name = "RR"

    def __init__(self):
        self.cum = None
        self.ptr = 0

    def allocate(self, ctx):
        U, G = ctx.rg.shape
        if self.cum is None:
            self.cum = np.zeros(U)
        owner = np.zeros(G, dtype=int)
        elig = _eligible(ctx, None)
        est = np.zeros(U)
        order = (np.arange(U) + self.ptr) % U                  # cyclic tie-break order
        for g in range(G):
            ok = elig[:, g] & (est < ctx.B)
            if not ok.any():
                continue
            cand = order[ok[order]]
            u = int(cand[np.argmin(self.cum[cand])])           # first minimum in cyclic order
            owner[g] = u + 1
            self.cum[u] += ctx.pg[g]
            est[u] += ctx.rg[u, g]
        self.ptr = (self.ptr + 1) % U
        return owner, None


BASELINES = {"RR": RoundRobin, "MaxCQI": MaxCQI, "PF": ProportionalFair, "M-LWDF": MLWDF, "M-LWDF-capPDB": MLWDFCap,
             "MaxWeight": MaxWeight, "QoS-PF": QoSPF}
