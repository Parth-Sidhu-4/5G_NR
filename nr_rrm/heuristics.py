"""GA (report §18) and SA (report §19) on the shared SlotProblem, plus closed-loop Scheduler wrappers for
MILP / GA / SA.  Every optimiser uses the SAME objective, rate model and feasibility rule (§18.4, §19.4).

GA : chromosome = owner per RBG (0 idle, i = UE i), one-point crossover, fitness-proportional selection on the
     shifted objective, replacement = best current individual + best (q-1) offspring (Lima et al. 2007 style),
     documented repair (infeasible (UE,RBG) pairs -> idle).  Mutation mode explicit.
SA : single solution, three moves (reassign / swap / QoS-aware deficit<-surplus), geometric cooling, T0 chosen so that
     the initial acceptance of worsening moves is ~target (calibrated, not copied from literature).
Budgets: max_evals and/or time_limit_s for equal-budget comparisons (an 'evaluation' = one objective computation)."""
import math
import time
import numpy as np

from .config import GAConfig, SAConfig, SolverConfig
from .problem import SlotProblem, make_problem
from .baselines import Scheduler, MaxCQI, ProportionalFair, QoSPF, MaxWeight


# ------------------------------------------------------------------ GA
def run_ga(prob: SlotProblem, cfg: GAConfig, rng, time_limit_s=None, max_evals=None, seeds=None):
    q, G, U = cfg.population, prob.G, prob.U
    t0 = time.perf_counter()
    e0 = prob.evals
    pop = prob.random_population(q, rng)
    if seeds is not None and cfg.seeded_fraction > 0:
        ns = min(len(seeds), int(round(cfg.seeded_fraction * q)))
        for i in range(ns):
            pop[i] = seeds[i % len(seeds)]
        pop = prob.repair(pop)
    fit = prob.objective(pop)
    best_i = int(np.argmax(fit))
    best, best_f = pop[best_i].copy(), float(fit[best_i])
    hist = [best_f]
    stall = 0
    gen = 0
    for gen in range(1, cfg.generations + 1):
        f = fit - fit.min()
        tot = f.sum()
        p = f / tot if tot > 1e-12 else np.full(q, 1.0 / q)
        i1 = rng.choice(q, size=q, p=p)
        i2 = rng.choice(q, size=q, p=p)
        cut = rng.integers(1, max(G, 2), size=q)
        child = np.where(np.arange(G)[None, :] < cut[:, None], pop[i1], pop[i2])
        if cfg.mutation_mode == "per_gene":
            mm = rng.random((q, G)) < cfg.mutation_rate
            child[mm] = rng.integers(0, U + 1, size=int(mm.sum()))
        else:
            sel = np.where(rng.random(q) < cfg.mutation_rate)[0]
            child[sel, rng.integers(0, G, size=len(sel))] = rng.integers(0, U + 1, size=len(sel))
        child = prob.repair(child)
        cfit = prob.objective(child)
        keep = int(np.argmax(fit))
        order = np.argsort(-cfit)[: q - 1]
        pop = np.vstack([pop[keep][None], child[order]])
        fit = np.concatenate([[fit[keep]], cfit[order]])
        bi = int(np.argmax(fit))
        if fit[bi] > best_f + 1e-9:
            best_f, best, stall = float(fit[bi]), pop[bi].copy(), 0
        else:
            stall += 1
        hist.append(best_f)
        if cfg.stagnation_limit and stall >= cfg.stagnation_limit:
            break
        if max_evals is not None and prob.evals - e0 >= max_evals:
            break
        if time_limit_s is not None and time.perf_counter() - t0 >= time_limit_s:
            break
    return best, {"obj_val": best_f, "evals": prob.evals - e0, "generations": gen,
                  "runtime": time.perf_counter() - t0, "hist": hist}


# ------------------------------------------------------------------ SA
class _Inc:
    """Pure-python incremental evaluator (fast for single-move changes)."""

    def __init__(self, prob: SlotProblem):
        self.p = prob
        self.rg = prob.rg.tolist()
        self.mm = prob.mmax.tolist()
        self.pg = prob.pg.tolist()
        self.B = prob.B.tolist()
        self.gt = prob.g.tolist()
        self.om = prob.omega.tolist()
        self.gbr = (prob.gbr & (prob.g > 0)).tolist()
        self.bb = prob.la.bestb_by_mmax1.tolist()
        self.single = prob.mode != "additive"
        self.Ms = prob.Ms
        self.U, self.G = prob.U, prob.G
        self.feas = prob.feas.tolist()

    def ue_T(self, u, owner):
        tag = u + 1
        if not self.single:
            cap = 0.0
            for g in range(self.G):
                if owner[g] == tag:
                    cap += self.rg[u][g]
        else:
            n = 0.0
            mn = 99
            for g in range(self.G):
                if owner[g] == tag:
                    n += self.pg[g]
                    if self.mm[u][g] < mn:
                        mn = self.mm[u][g]
            cap = n * self.bb[mn + 1] if n > 0 else 0.0
        return cap if cap < self.B[u] else self.B[u]

    def ue_val(self, u, owner):
        T = self.ue_T(u, owner)
        v = self.om[u] * T
        if self.gbr[u] and T < self.gt[u]:
            v -= self.Ms * (self.gt[u] - T)
        return v

    def total(self, owner):
        return sum(self.ue_val(u, owner) for u in range(self.U))


def run_sa(prob: SlotProblem, cfg: SAConfig, rng, time_limit_s=None, max_evals=None, init=None):
    inc = _Inc(prob)
    U, G = prob.U, prob.G
    t0 = time.perf_counter()
    feas = inc.feas
    cand_ue = [[u for u in range(U) if feas[u][g]] for g in range(G)]
    if init is None:
        owner = [0] * G
        for g in range(G):
            if cand_ue[g] and rng.random() < 0.7:
                owner[g] = cand_ue[g][int(rng.integers(len(cand_ue[g])))] + 1
    else:
        owner = [int(v) for v in init]
    vals = [inc.ue_val(u, owner) for u in range(U)]
    cur = sum(vals)
    evals = 0

    def propose(owner, vals):
        """returns (changes: dict g->new_owner) or None"""
        r = rng.random()
        c0, c1, _ = cfg.move_probs
        if r < c0 or r >= c0 + c1:                                            # reassign (also QoS-move entry)
            if r >= c0 + c1:                                                  # QoS-aware: surplus -> deficit
                deficit = [u for u in range(U) if inc.gbr[u] and inc.ue_T(u, owner) < inc.gt[u] - 1e-9]
                if deficit:
                    u2 = deficit[int(rng.integers(len(deficit)))]
                    gs = [g for g in range(G) if feas[u2][g] and owner[g] != u2 + 1]
                    if gs:
                        g = gs[int(rng.integers(len(gs)))]
                        return {g: u2 + 1}
            g = int(rng.integers(G))
            if not cand_ue[g]:
                return None
            k = int(rng.integers(len(cand_ue[g]) + 1))
            new = 0 if k == len(cand_ue[g]) else cand_ue[g][k] + 1
            return None if new == owner[g] else {g: new}
        g1, g2 = int(rng.integers(G)), int(rng.integers(G))                   # swap
        if g1 == g2 or owner[g1] == owner[g2]:
            return None
        a, b = owner[g1], owner[g2]
        if (a and not feas[a - 1][g2]) or (b and not feas[b - 1][g1]):
            return None
        return {g1: b, g2: a}

    def delta(ch):
        aff = set()
        for g, new in ch.items():
            if owner[g]:
                aff.add(owner[g] - 1)
            if new:
                aff.add(new - 1)
        old = {g: owner[g] for g in ch}
        for g, new in ch.items():
            owner[g] = new
        nv = {u: inc.ue_val(u, owner) for u in aff}
        d = sum(nv[u] - vals[u] for u in aff)
        for g, o in old.items():
            owner[g] = o
        return d, nv

    # T0 from sampled worsening moves (energy E = -objective; worsening = obj decrease)
    worse = []
    for _ in range(300):
        ch = propose(owner, vals)
        if ch:
            d, _ = delta(ch)
            evals += 1
            if d < -1e-9:
                worse.append(-d)
    T = (-np.mean(worse) / math.log(cfg.target_initial_acceptance)) if worse else 1.0
    T0 = T
    best, best_v = owner[:], cur
    mpt = cfg.moves_per_temperature or 4 * G
    levels = 0
    frozen = 0
    for levels in range(1, cfg.max_levels + 1):
        acc = 0
        for _ in range(mpt):
            ch = None
            for _try in range(10):                     # invalid proposals are retried, not counted
                ch = propose(owner, vals)
                if ch:
                    break
            if not ch:
                continue
            d, nv = delta(ch)
            evals += 1
            if d >= 0 or rng.random() < math.exp(d / T):
                for g, new in ch.items():
                    owner[g] = new
                for u, v in nv.items():
                    vals[u] = v
                cur += d
                if d != 0:
                    acc += 1
                if cur > best_v + 1e-9:
                    best_v, best = cur, owner[:]
        T *= cfg.cooling
        frozen = frozen + 1 if acc / mpt < cfg.min_acceptance else 0
        if frozen >= cfg.patience:
            break
        if max_evals is not None and evals >= max_evals:
            break
        if time_limit_s is not None and time.perf_counter() - t0 >= time_limit_s:
            break
    prob.evals += evals
    return np.array(best), {"obj_val": float(best_v), "evals": evals, "levels": levels, "T0": float(T0),
                            "runtime": time.perf_counter() - t0}


# ------------------------------------------------------------------ schedulers
def greedy_seeds(ctx):
    out = []
    for cl in (MaxCQI(), ProportionalFair(), QoSPF(), MaxWeight()):
        out.append(cl.allocate(ctx)[0])
    return out


class MILPScheduler(Scheduler):
    def __init__(self, variant="B", solver_cfg=SolverConfig(), objective="weighted_sum", la=None, env=None,
                 prune_mcs=True, name=None):
        from .gurobi_env import make_env
        self.variant, self.cfg, self.objective, self.la, self.prune = variant, solver_cfg, objective, la, prune_mcs
        self.env = env or make_env()[0]
        self.name = name or f"MILP-{variant}"

    def allocate(self, ctx):
        from .milp import solve_slot
        mode = "additive" if self.variant == "A" else "single_mcs"
        prob = make_problem(ctx, self.la, self.cfg, mode, self.objective)
        owner, info = solve_slot(prob, self.env, self.cfg, self.variant, prune_mcs=self.prune)
        return owner, info


class GAScheduler(Scheduler):
    def __init__(self, ga_cfg=GAConfig(), solver_cfg=SolverConfig(), mode="single_mcs", objective="weighted_sum",
                 la=None, time_limit_s=None, max_evals=None, name=None):
        self.ga, self.sc, self.mode, self.objective, self.la = ga_cfg, solver_cfg, mode, objective, la
        self.tl, self.me = time_limit_s, max_evals
        self.name = name or "GA"

    def allocate(self, ctx):
        prob = make_problem(ctx, self.la, self.sc, self.mode, self.objective)
        rng = np.random.default_rng([self.ga.seed, int(ctx.t)])
        seeds = greedy_seeds(ctx) if self.ga.seeded_fraction > 0 else None
        owner, info = run_ga(prob, self.ga, rng, self.tl, self.me, seeds)
        info.pop("hist", None)
        return owner, info


class SAScheduler(Scheduler):
    def __init__(self, sa_cfg=SAConfig(), solver_cfg=SolverConfig(), mode="single_mcs", objective="weighted_sum",
                 la=None, time_limit_s=None, max_evals=None, name=None):
        self.sa, self.sc, self.mode, self.objective, self.la = sa_cfg, solver_cfg, mode, objective, la
        self.tl, self.me = time_limit_s, max_evals
        self.name = name or "SA"

    def allocate(self, ctx):
        prob = make_problem(ctx, self.la, self.sc, self.mode, self.objective)
        rng = np.random.default_rng([self.sa.seed, int(ctx.t)])
        owner, info = run_sa(prob, self.sa, rng, self.tl, self.me)
        return owner, info
