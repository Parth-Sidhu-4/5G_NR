"""Fluid LP relaxation and its explicit dual (report §14).  Window-average inputs rbar_ik (bits/slot), d_i, g_i.

Primal  max sum phi_i T_i - Ms sum s_i
  (1) sum_i x_ik <= 1                  [pi_k >= 0]
  (2) T_i - sum_k rbar_ik x_ik <= 0    [alpha_i >= 0]
  (3) T_i <= d_i                       [beta_i >= 0]
  (4) T_i + s_i >= g_i  (GBR)          [mu_i >= 0]
  (5) sum_k x_ik <= Kmax_i  (optional) [delta_i >= 0]
Dual    min sum_k pi_k + sum_i beta_i d_i - sum_i mu_i g_i + sum_i delta_i Kmax_i
  s.t.  pi_k + delta_i - alpha_i rbar_ik >= 0   (x_ik)
        alpha_i + beta_i - mu_i >= phi_i         (T_i)
        mu_i <= Ms  (GBR)                         (s_i)
Strong duality, dual feasibility of Gurobi's multipliers, and complementary slackness are verified in code."""
import numpy as np
import gurobipy as gp
from gurobipy import GRB


def solve_fluid_lp(rbar, d, g, phi, gbr, Ms, env, kmax=None):
    """rbar (U,K) bits/slot; d,g,phi (U,); gbr bool (U,). Everything in bits (scaled to kbit inside)."""
    SC = 1e-3
    U, K = rbar.shape
    m = gp.Model("fluid", env=env)
    m.Params.OutputFlag = 0
    m.Params.Method = 1                     # dual simplex: clean duals
    x = m.addVars(U, K, lb=0.0, name="x")
    T = m.addVars(U, lb=0.0, name="T")
    s = m.addVars([u for u in range(U) if gbr[u]], lb=0.0, name="s")
    c1 = [m.addConstr(gp.quicksum(x[u, k] for u in range(U)) <= 1) for k in range(K)]
    c2 = [m.addConstr(T[u] - gp.quicksum(rbar[u, k] * SC * x[u, k] for k in range(K)) <= 0) for u in range(U)]
    c3 = [m.addConstr(T[u] <= d[u] * SC) for u in range(U)]
    c4 = {u: m.addConstr(T[u] + s[u] >= g[u] * SC) for u in s}
    c5 = [m.addConstr(gp.quicksum(x[u, k] for k in range(K)) <= kmax[u]) for u in range(U)] if kmax is not None else None
    m.setObjective(gp.quicksum(phi[u] * T[u] for u in range(U)) - Ms * gp.quicksum(s[u] for u in s), GRB.MAXIMIZE)
    m.optimize()
    assert m.Status == GRB.OPTIMAL, m.Status
    xv = np.array([[x[u, k].X for k in range(K)] for u in range(U)])
    dual = {"pi": np.array([c.Pi for c in c1]), "alpha": np.array([c.Pi for c in c2]),
            "beta": np.array([c.Pi for c in c3]), "mu": np.zeros(U)}
    for u, c in c4.items():
        dual["mu"][u] = -c.Pi               # Gurobi: (>=) constraint in a max problem has Pi <= 0
    dual["delta"] = np.array([c.Pi for c in c5]) if c5 else np.zeros(U)
    return {"obj": m.ObjVal / SC, "x": xv, "T": np.array([T[u].X for u in range(U)]) / SC, "dual": dual}


def solve_dual_lp(rbar, d, g, phi, gbr, Ms, env, kmax=None):
    """Explicitly constructed dual (min); returns its optimal value (bits) and multipliers."""
    SC = 1e-3
    U, K = rbar.shape
    m = gp.Model("dual", env=env)
    m.Params.OutputFlag = 0
    pi = m.addVars(K, lb=0.0)
    al = m.addVars(U, lb=0.0)
    be = m.addVars(U, lb=0.0)
    mu = m.addVars([u for u in range(U) if gbr[u]], lb=0.0, ub=Ms)
    de = m.addVars(U, lb=0.0)
    for u in range(U):
        for k in range(K):
            m.addConstr(pi[k] + de[u] - al[u] * rbar[u, k] * SC >= 0)
        m.addConstr(al[u] + be[u] - (mu[u] if u in mu else 0.0) >= phi[u])
    obj = gp.quicksum(pi[k] for k in range(K)) + gp.quicksum(be[u] * d[u] * SC for u in range(U)) \
        - gp.quicksum(mu[u] * g[u] * SC for u in mu)
    if kmax is not None:
        obj = obj + gp.quicksum(de[u] * kmax[u] for u in range(U))
    else:
        for u in range(U):
            de[u].UB = 0.0
    m.setObjective(obj, GRB.MINIMIZE)
    m.optimize()
    assert m.Status == GRB.OPTIMAL, m.Status
    return {"obj": m.ObjVal / SC}


def check_duality(rbar, d, g, phi, gbr, Ms, env, kmax=None, tol=1e-5):
    """Returns dict of diagnostics; raises AssertionError on any violation."""
    SC = 1e-3
    P = solve_fluid_lp(rbar, d, g, phi, gbr, Ms, env, kmax)
    D = solve_dual_lp(rbar, d, g, phi, gbr, Ms, env, kmax)
    out = {"primal": P["obj"], "dual": D["obj"], "gap_rel": abs(P["obj"] - D["obj"]) / max(1.0, abs(P["obj"]))}
    dv = P["dual"]
    U, K = rbar.shape
    # dual feasibility of Gurobi's multipliers (scaled units as in the model)
    v1 = (dv["pi"][None, :] + dv["delta"][:, None] - dv["alpha"][:, None] * rbar * SC).min()
    v2 = (dv["alpha"] + dv["beta"] - dv["mu"] - phi).min()
    v3 = (Ms - dv["mu"][gbr]).min() if gbr.any() else 0.0
    out["dual_feas_min_slack"] = float(min(v1, v2, v3))
    # complementary slackness: x_ik (pi_k + delta_i - alpha_i r_ik) = 0
    cs = np.abs(P["x"] * (dv["pi"][None, :] + dv["delta"][:, None] - dv["alpha"][:, None] * rbar * SC)).max()
    out["comp_slack_x"] = float(cs)
    out["frac_x_entries"] = int(((P["x"] > 1e-6) & (P["x"] < 1 - 1e-6)).sum())
    assert out["gap_rel"] < tol, out
    assert out["dual_feas_min_slack"] > -1e-6, out
    assert out["comp_slack_x"] < 1e-6, out
    out["x"] = P["x"]
    out["T"] = P["T"]
    out["dual"] = dv
    return out
