"""Synthetic / extracted one-slot snapshots for optimiser validation (report §23.3 small instances, §25 item 7)."""
import itertools
import numpy as np
from .simulator import Ctx
from . import qos as Q


def snapshot_ctx(inst, t, rng, backlog_scale=3.0, n_ue=None):
    """Context at slot t of an instance with random backlogs; GBR targets from GFBR quota (+ random deficit)."""
    U = inst.rg.shape[1] if n_ue is None else n_ue
    ctx = Ctx()
    ctx.t = t
    ctx.rg, ctx.smin, ctx.mmax = inst.rg[t][:U], inst.smin[t][:U], inst.mmax[t][:U].astype(int)
    ctx.pg, ctx.phi, ctx.is_gbr = inst.pg, inst.phi[:U], inst.is_gbr[:U]
    ctx.pdb_s, ctx.slot_s = inst.pdb_s[:U], inst.cfg.slot_s
    typical = np.maximum(inst.rg[t][:U].mean(1), 100.0)
    ctx.B = np.where(rng.random(U) < 0.85, typical * backlog_scale * rng.lognormal(0, 0.8, U), 0.0)
    quota = np.where(ctx.is_gbr, inst.gfbr[:U] * inst.cfg.slot_s, 0.0)
    D = np.where(ctx.is_gbr, quota * rng.integers(0, 40, U), 0.0)
    ctx.D = D
    ctx.g = np.where(ctx.is_gbr, np.minimum(ctx.B, np.minimum(quota, ctx.B) + D), 0.0)
    ctx.wbar = np.maximum(rng.lognormal(np.log(max(typical.mean() * 0.5, 1.0)), 0.5, U), 1.0)
    ctx.hol_delay_s = rng.uniform(0, 0.05, U)
    return ctx


def brute_force(prob, max_states=2_000_000):
    """Exhaustive optimum of the shared slot model (only for tiny U,G)."""
    n = (prob.U + 1) ** prob.G
    assert n <= max_states, n
    best, best_o = -np.inf, None
    allp = np.array(list(itertools.product(range(prob.U + 1), repeat=prob.G)))
    allp = prob.repair(allp)
    obj = prob.objective(allp)
    i = int(np.argmax(obj))
    return allp[i], float(obj[i])


def prb_level_ctx(inst, t, ctx_rbg, la):
    """PRB-granularity (G1) version of an RBG context: same B, g, weights; per-PRB rates and per-PRB feasibility."""
    sinr = inst.trace.sinr_db_chunk(t // inst.trace.ch.chunk_slots)[t % inst.trace.ch.chunk_slots]   # (U,K)
    U = ctx_rbg.rg.shape[0]
    c = Ctx()
    for k, v in ctx_rbg.__dict__.items():
        setattr(c, k, v)
    c.rg = la.rate_prb(sinr[:U]).astype(float)
    c.smin = sinr[:U]
    c.mmax = la.mmax(sinr[:U]).astype(int)
    c.pg = np.ones(sinr.shape[1])
    return c
