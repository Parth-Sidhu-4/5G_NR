"""One-slot scheduling problem shared by MILP-A/B, GA and SA (report §13, §15, §18.4, §19.4):

    max  sum_i w_i T_i  -  M_s * sum_{i in GBR} s_i
    s.t. one owner per RBG;  T_i <= min(B_i, cap_i(x));  T_i + s_i >= g_i  (GBR);  [optional PRB cap]

rate model ("additive", MILP-A):  cap_i = sum_g r_ig x_ig                       (per-PRB CQI efficiencies summed)
rate model ("single_mcs", MILP-B): cap_i = n_i * b_{m*}, n_i = sum_g p_g x_ig, m* = canonical feasible MCS of the
                                   weakest assigned RBG (conservative min-SINR rule; b_m nominal bits per PRB)
Owner vector convention (report §18.2): gene 0 = idle, gene i in 1..U = UE i-1."""
import numpy as np
from .link_adaptation import LinkAdaptation


class SlotProblem:
    def __init__(self, rg, mmax, pg, B, g, omega, gbr, Ms, la: LinkAdaptation, mode="single_mcs",
                 kmax=None, grant_filter=True):
        self.rg = np.asarray(rg, float)                 # (U,G) additive rate coefficient r_ig (bits)
        self.mmax = np.asarray(mmax, int)               # (U,G) highest feasible MCS (-1 none)
        self.pg = np.asarray(pg, float)                 # (G,) PRBs per RBG
        self.B = np.asarray(B, float)
        self.g = np.asarray(g, float)
        self.omega = np.asarray(omega, float)
        self.gbr = np.asarray(gbr, bool)
        self.Ms = float(Ms)
        self.la = la
        self.mode = mode
        self.kmax = None if kmax is None else np.asarray(kmax, float)
        self.U, self.G = self.rg.shape
        self.evals = 0
        # feasibility of (u,g) pairs
        if mode == "additive":
            # grant_filter (deviation D1, same as every baseline): the weakest PRB of the RBG must support >= MCS 0,
            # otherwise the UE's whole PDSCH has no valid MCS. grant_filter=False = literal additive model.
            self.feas = (self.rg > 0) & (self.B[:, None] > 0)
            if grant_filter:
                self.feas &= self.mmax >= 0
        else:
            self.feas = (self.mmax >= 0) & (self.B[:, None] > 0)
        self._mmaxT = np.where(self.mmax >= 0, self.mmax, -1).T            # (G,U)
        self._bestb = la.bestb_by_mmax1                                    # indexed by mmax+1

    # ---------- vectorised population evaluation ----------
    def capacity(self, pop):
        pop = np.atleast_2d(pop)
        oh = pop[:, :, None] == (np.arange(self.U)[None, None, :] + 1)      # (q,G,U)
        if self.mode == "additive":
            return np.einsum("qgu,ug->qu", oh.astype(np.float32), self.rg.astype(np.float32)).astype(float)
        n = np.einsum("qgu,g->qu", oh.astype(np.float32), self.pg.astype(np.float32)).astype(float)
        mm = np.where(oh, self._mmaxT[None], 99).min(axis=1)
        mm = np.where(mm == 99, -1, mm)
        return n * self._bestb[mm + 1]

    def served(self, pop):
        return np.minimum(self.B[None], self.capacity(pop))

    def objective(self, pop):
        pop = np.atleast_2d(pop)
        self.evals += pop.shape[0]
        T = self.served(pop)
        short = np.where(self.gbr[None] & (self.g[None] > 0), np.maximum(0.0, self.g[None] - T), 0.0)
        return (self.omega[None] * T).sum(1) - self.Ms * short.sum(1)

    def objective_one(self, owner):
        return float(self.objective(np.asarray(owner)[None])[0])

    # ---------- repair (report §18.4: documented repair operator, no hidden penalties) ----------
    def repair(self, pop):
        pop = np.atleast_2d(pop).copy()
        ue = pop - 1
        bad = (pop > 0) & ~self.feas[np.clip(ue, 0, self.U - 1), np.arange(self.G)[None, :]]
        pop[bad] = 0
        if self.kmax is not None:
            for q in range(pop.shape[0]):
                for u in range(self.U):
                    own = np.where(pop[q] == u + 1)[0]
                    while own.size and self.pg[own].sum() > self.kmax[u]:
                        pop[q, own[np.argmin(self.rg[u, own])]] = 0
                        own = np.where(pop[q] == u + 1)[0]
        return pop

    def random_population(self, q, rng):
        pop = rng.integers(0, self.U + 1, size=(q, self.G))
        return self.repair(pop)

    # ---------- convenience ----------
    def per_ue(self, owner):
        pop = np.asarray(owner)[None]
        T = self.served(pop)[0]
        return T

    def prb_count(self, owner):
        o = np.asarray(owner)
        return np.array([self.pg[o == u + 1].sum() for u in range(self.U)])


def make_problem(ctx, la, solver_cfg, mode="single_mcs", objective="weighted_sum", kmax=None, grant_filter=True):
    """Build the slot problem from a simulator context (same inputs for every optimiser)."""
    phi = ctx.phi
    if objective == "pf_weights":                  # slot-level PF weights ~ 1/EWMA throughput (report §16)
        w = np.maximum(ctx.wbar, 1.0)
        omega = phi * (w.mean() / w)
    elif objective == "weighted_sum":
        omega = phi
    else:
        raise ValueError(objective)
    Ms = solver_cfg.shortfall_kappa * float(np.max(omega))
    return SlotProblem(ctx.rg, ctx.mmax, ctx.pg, ctx.B, ctx.g, omega, ctx.is_gbr, Ms, la, mode, kmax, grant_filter)
