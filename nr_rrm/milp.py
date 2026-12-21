"""Gurobi MILP models (report §15): MILP-A (additive per-PRB CQI rates) and MILP-B (single MCS per UE per slot, exact
linearisation of n_i * b_m with auxiliary w_im), at RBG (G2) or PRB (G1) granularity, plus the multi-objective
variants of §16 (max-min, PWL-log PF, epsilon-constraint, lexicographic).

Units: bits are scaled to kbit inside the solver (numerical conditioning); reported objectives are in bits.

MILP-B candidate-MCS pruning (exact, `prune_mcs=True`): a UE's best MCS for any grant equals the canonical MCS of
its weakest RBG, so only MCS values {best_m_upto[mmax_ig]} over its feasible RBGs can be optimal; dominated MCS
(e.g. 17 vs 16, whose nominal bits are lower) are never needed. The optimum is unchanged (unit-tested against the
full 29-MCS formulation). Set prune_mcs=False for the literal report formulation."""
import time
import numpy as np
import gurobipy as gp
from gurobipy import GRB

from .problem import SlotProblem


def _optimize_with_retry(m, max_wait_s=6 * 3600, step_s=30):
    """WLS licences refresh a token over the network during optimize(). A transient network drop/sleep raises
    GurobiError ('Could not resolve host'). Retry the SAME solve until the network is back (up to max_wait_s);
    any other Gurobi error is raised immediately."""
    import time as _t
    waited = 0
    while True:
        try:
            return m.optimize()
        except gp.GurobiError as e:
            txt = str(e).lower()
            transient = ("resolve host" in txt) or ("token" in txt and "connect" in txt) or ("timeout" in txt and "token" in txt)
            if not transient or waited >= max_wait_s:
                raise
            print(f"[gurobi] licence-server unreachable ({e}); retrying in {step_s}s (waited {waited}s)", flush=True)
            _t.sleep(step_s); waited += step_s
from .gurobi_env import solver_record

SC = 1e-3      # bits -> kbit


class SlotMILP:
    def __init__(self, prob: SlotProblem, env, solver_cfg, variant: str = "B", prune_mcs: bool = True):
        self.p, self.cfg, self.variant = prob, solver_cfg, variant
        p = prob
        U, G = p.U, p.G
        self.active = [u for u in range(U) if p.B[u] > 0 and p.feas[u].any()]
        m = gp.Model("slot", env=env)
        m.Params.OutputFlag = 0
        m.Params.MIPGap = solver_cfg.mip_gap
        m.Params.TimeLimit = solver_cfg.time_limit_s
        m.Params.Threads = solver_cfg.threads
        m.Params.Seed = solver_cfg.seed
        self.m = m
        self.x, self.T, self.s, self.z, self.w = {}, {}, {}, {}, {}
        la = p.la
        for u in self.active:
            for g in range(G):
                if p.feas[u, g]:
                    self.x[u, g] = m.addVar(vtype=GRB.BINARY, name=f"x_{u}_{g}")
            self.T[u] = m.addVar(lb=0.0, ub=p.B[u] * SC if np.isfinite(p.B[u]) and p.B[u] < 1e11 else 1e6,
                                 name=f"T_{u}")
            if p.gbr[u] and p.g[u] > 0:
                self.s[u] = m.addVar(lb=0.0, name=f"s_{u}")
        m.update()
        for g in range(G):
            us = [u for u in self.active if (u, g) in self.x]
            if us:
                m.addConstr(gp.quicksum(self.x[u, g] for u in us) <= 1, name=f"one_{g}")
        self.n = {}
        for u in self.active:
            gs = [g for g in range(G) if (u, g) in self.x]
            if variant == "A":
                m.addConstr(self.T[u] <= gp.quicksum(p.rg[u, g] * SC * self.x[u, g] for g in gs), name=f"cap_{u}")
            else:
                nu = m.addVar(lb=0.0, name=f"n_{u}")
                self.n[u] = nu
                m.addConstr(nu == gp.quicksum(p.pg[g] * self.x[u, g] for g in gs), name=f"nprb_{u}")
                if prune_mcs:
                    cands = sorted({int(la.best_m_upto[p.mmax[u, g]]) for g in gs})
                else:
                    cands = list(range(int(max(p.mmax[u, g] for g in gs)) + 1))
                nmax = float(min(sum(p.pg[g] for g in gs), p.kmax[u] if p.kmax is not None else 1e9))
                for mm in cands:
                    self.z[u, mm] = m.addVar(vtype=GRB.BINARY, name=f"z_{u}_{mm}")
                    self.w[u, mm] = m.addVar(lb=0.0, name=f"w_{u}_{mm}")
                zs = gp.quicksum(self.z[u, mm] for mm in cands)
                xs = gp.quicksum(self.x[u, g] for g in gs)
                m.addConstr(zs <= 1)
                m.addConstr(zs <= xs)
                m.addConstr(xs <= G * zs)
                for g in gs:                       # x_ig <= sum_m a_ig^m z_im, a_ig^m = [mmax_ig >= m]
                    m.addConstr(self.x[u, g] <= gp.quicksum(self.z[u, mm] for mm in cands if p.mmax[u, g] >= mm))
                for mm in cands:
                    z, w = self.z[u, mm], self.w[u, mm]
                    m.addConstr(w <= nmax * z)
                    m.addConstr(w <= nu)
                    m.addConstr(w >= nu - nmax * (1 - z))
                m.addConstr(self.T[u] <= gp.quicksum(la.b_m[mm] * SC * self.w[u, mm] for mm in cands),
                            name=f"cap_{u}")
            if p.kmax is not None:
                m.addConstr(gp.quicksum(p.pg[g] * self.x[u, g] for g in gs) <= p.kmax[u], name=f"kmax_{u}")
        for u, s in self.s.items():
            m.addConstr(self.T[u] + s >= p.g[u] * SC, name=f"qos_{u}")
        # constant shortfall of GBR UEs that cannot be served at all (excluded from the model, counted in prob.objective)
        self.const = -p.Ms * float(sum(p.g[u] for u in range(U) if p.gbr[u] and p.g[u] > 0 and u not in self.active
                                       and p.B[u] >= 0))
        self._base_obj()

    def _base_obj(self):
        p = self.p
        self.shortfall_expr = gp.quicksum(self.s.values()) if self.s else gp.LinExpr(0.0)
        self.thr_expr = gp.quicksum(p.omega[u] * self.T[u] for u in self.active) if self.active else gp.LinExpr(0.0)
        self.obj_expr = self.thr_expr - p.Ms * self.shortfall_expr

    # ----- objective variants (report §16) -----
    def _ratio_var(self):
        t = self.m.addVar(lb=0.0, ub=1.0, name="tmin")
        for u in self.active:
            if self.p.B[u] < 1e11:
                self.m.addConstr(t * (self.p.B[u] * SC) <= self.T[u])
            else:
                self.m.addConstr(t * 1e3 <= self.T[u])
        return t

    def solve(self, kind="weighted_sum", **kw):
        p, m = self.p, self.m
        t0 = time.perf_counter()
        if not self.active:
            return np.zeros(p.G, int), {"status": 2, "runtime": 0.0, "obj_val": 0.0, "mip_gap": 0.0, "num_vars": 0,
                                        "num_constrs": 0, "node_count": 0}
        extra = {}
        if kind == "weighted_sum":
            m.setObjective(self.obj_expr, GRB.MAXIMIZE)
        elif kind == "maxmin":
            t = self._ratio_var()
            m.setObjective(t - 1e-3 * 0, GRB.MAXIMIZE)
            extra["t"] = t
        elif kind == "eps_constraint":
            t = self._ratio_var()
            t.LB = float(kw["eps"])
            m.setObjective(self.obj_expr, GRB.MAXIMIZE)
            extra["t"] = t
        elif kind == "pf_pwl":
            u_vars = {}
            for u in self.active:
                Bu = min(p.B[u], 1e6 / SC) * SC
                bp = np.unique(np.concatenate([[0.0], Bu * np.geomspace(1e-3, 1.0, kw.get("n_seg", 8))]))
                eps = kw.get("eps_pf", 1e-3 * max(Bu, 1e-3))
                f = np.log(bp + eps)
                uv = m.addVar(lb=-GRB.INFINITY, name=f"u_{u}")
                for j in range(len(bp) - 1):         # chord of ln(T+eps) between breakpoints: concave PWL underestimator
                    sl = (f[j + 1] - f[j]) / (bp[j + 1] - bp[j])
                    m.addConstr(uv <= f[j] + sl * (self.T[u] - bp[j]))
                u_vars[u] = uv
            m.setObjective(gp.quicksum(p.omega[u] * u_vars[u] for u in self.active)
                           - (p.Ms / max(p.omega.max(), 1e-9)) * self.shortfall_expr, GRB.MAXIMIZE)
        elif kind == "lexicographic":
            m.ModelSense = GRB.MAXIMIZE
            m.setObjectiveN(-self.shortfall_expr, index=0, priority=2, reltol=kw.get("reltol", 0.0), name="short")
            m.setObjectiveN(self.thr_expr, index=1, priority=1, name="thr")
        else:
            raise ValueError(kind)
        _optimize_with_retry(m)
        info = solver_record(m)
        info["wall"] = time.perf_counter() - t0
        owner = np.zeros(p.G, int)
        if m.SolCount > 0:
            for (u, g), v in self.x.items():
                if v.X > 0.5:
                    owner[g] = u + 1
            info["obj_model_bits"] = float(p.objective_one(owner))      # recomputed from the shared model
            if "obj_val" in info and kind in ("weighted_sum", "eps_constraint"):
                info["obj_val"] = info["obj_val"] / SC + self.const
                if "obj_bound" in info:
                    info["obj_bound"] = info["obj_bound"] / SC + self.const
            if "t" in extra:
                info["t_min_ratio"] = extra["t"].X
        else:
            info["no_incumbent"] = True
        return owner, info


def solve_slot(prob, env, solver_cfg, variant="B", kind="weighted_sum", prune_mcs=True, **kw):
    return SlotMILP(prob, env, solver_cfg, variant, prune_mcs).solve(kind, **kw)