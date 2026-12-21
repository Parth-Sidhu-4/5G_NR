"""Item 7: optimisation validation on one-slot snapshots (report §18-§22, §23.3).
Sub-studies: (a) tiny exactness vs brute force, (b) baseline-size equal-eval / equal-wall-clock arms, (c) pruning equivalence,
(d) fluid LP + explicit dual + integrality gap, (e) PRB vs RBG granularity, (f) TU / non-TU checks, (g) Hungarian micro-experiment,
(h) multi-objective Pareto, (i) GA/SA tuning on DISJOINT seeds (1000+i) frozen to tuned_params.json, (j) Gurobi statistics,
time-limit and kappa sensitivity."""
import copy, time
from dataclasses import replace
import numpy as np, pandas as pd
from scipy.optimize import linear_sum_assignment, linprog, milp as sp_milp, LinearConstraint, Bounds
from ..config import SolverConfig, GAConfig, SAConfig
from ..link_adaptation import LinkAdaptation
from ..simulator import build_instance
from ..problem import make_problem
from ..milp import solve_slot
from ..lp_dual import solve_fluid_lp, check_duality
from ..heuristics import run_ga, run_sa, greedy_seeds
from ..snapshots import snapshot_ctx, brute_force, prb_level_ctx
from ..runner import scenario_for, gurobi_ready, save_df, save_json, TUNED_FILE
from ..plots import scatter_pareto

EQ_EVALS = 20000


def _tiny(ctx, U, G):
    c = copy.copy(ctx)
    c.rg, c.smin, c.mmax, c.pg = ctx.rg[:U, :G].copy(), ctx.smin[:U, :G].copy(), ctx.mmax[:U, :G].copy(), ctx.pg[:G]
    for k in ("phi", "is_gbr", "pdb_s", "B", "D", "g", "wbar", "hol_delay_s"):
        setattr(c, k, getattr(ctx, k)[:U])
    return c


def _snaps(prof, la, seeds, n, U=None, short=True):
    out = []
    for i, sd in enumerate(seeds[:n] if len(seeds) >= n else seeds):
        sc = scenario_for(prof, n_ue=U, horizon="short")
        inst = build_instance(sc, sd, la)
        rng = np.random.default_rng(sd)
        t = int(rng.integers(0, inst.rg.shape[0]))
        out.append((inst, snapshot_ctx(inst, t, rng, n_ue=U), rng))
    return out


def _gap(ref, v):
    return (ref - v) / max(abs(ref), 1e-9)


def run(prof, out):
    env, kind = gurobi_ready()
    if env is None:
        raise RuntimeError("Gurobi is required for stage 7 (see gurobi_env.py / README)")
    la = LinkAdaptation()
    sc_cfg = SolverConfig(time_limit_s=prof.milp_time_limit)
    ga0 = GAConfig(population=prof.ga_pop, generations=prof.ga_gens)
    sa0 = SAConfig()
    summ = {"gurobi_license": kind}
    # ---------------- (a) tiny exactness
    rows = []
    for inst, ctx, rng in _snaps(prof, la, list(range(2000, 2000 + prof.tiny_snapshots)), prof.tiny_snapshots, U=4):
        c = _tiny(ctx, 4, 6)
        for mode, var in (("single_mcs", "B"), ("additive", "A")):
            p = make_problem(c, la, sc_cfg, mode)
            bo, bv = brute_force(p)
            ow, info = solve_slot(p, env, sc_cfg, var)
            r = {"snap": inst.seed, "mode": mode, "brute": bv, "milp": p.objective_one(ow), "milp_status": info["status"]}
            for nm, fn in (("GA", lambda: run_ga(p, ga0, np.random.default_rng(1))),
                           ("SA", lambda: run_sa(p, sa0, np.random.default_rng(1)))):
                o2, i2 = fn()
                r[nm] = p.objective_one(o2)
            rows.append(r)
    df = pd.DataFrame(rows)
    for k in ("milp", "GA", "SA"):
        df[f"gap_{k}"] = (df.brute - df[k]) / df.brute.abs().clip(lower=1e-9)
    save_df(df, out, "s07a_tiny_exactness.csv")
    summ["tiny_max_gap"] = {k: float(df[f"gap_{k}"].max()) for k in ("milp", "GA", "SA")}
    assert df.gap_milp.max() < 1e-6 + 1e-4, "MILP is not exact vs brute force on tiny cases"
    # ---------------- (b) baseline-size arms, (c) pruning equivalence
    rows, prow = [], []
    for inst, ctx, rng in _snaps(prof, la, list(range(3000, 3000 + prof.snapshots)), prof.snapshots):
        p = make_problem(ctx, la, sc_cfg, "single_mcs")
        t0 = time.perf_counter(); ow, info = solve_slot(p, env, sc_cfg, "B"); wall = time.perf_counter() - t0
        ref = p.objective_one(ow)
        bound = info.get("obj_bound", np.nan)
        r = {"snap": inst.seed, "milpB": ref, "milpB_wall": wall, "milpB_gap": info.get("mip_gap", np.nan),
             "milpB_bound": bound, "milpB_status": info["status"]}
        seeds = greedy_seeds(ctx)
        for nm, run_fn in (("GA", run_ga), ("SA", run_sa)):
            for arm, kw in (("eq", dict(max_evals=EQ_EVALS)), ("wall", dict(time_limit_s=max(wall, 0.05)))):
                q = make_problem(ctx, la, sc_cfg, "single_mcs")
                rg_ = np.random.default_rng(7)
                if nm == "GA":
                    o2, i2 = run_ga(q, replace(ga0, generations=10**6), rg_, **kw)   # budget (not generations) must bind
                else:
                    o2, i2 = run_sa(q, replace(sa0, max_levels=10**6, patience=10**6, min_acceptance=0.0), rg_, **kw)
                r[f"{nm}_{arm}"] = q.objective_one(o2); r[f"{nm}_{arm}_rt"] = i2["runtime"]; r[f"{nm}_{arm}_evals"] = i2["evals"]
        pa = make_problem(ctx, la, sc_cfg, "additive")
        t0 = time.perf_counter(); oa, ia = solve_slot(pa, env, sc_cfg, "A"); r["milpA_wall"] = time.perf_counter() - t0
        r["milpA_obj_additive"] = pa.objective_one(oa)
        r["milpA_obj_single_mcs"] = p.objective_one(oa)         # what MILP-A's allocation is really worth
        rows.append(r)
        # (c) pruning on/off must give the same optimum
        ow2, i2 = solve_slot(p, env, sc_cfg, "B", prune_mcs=False)
        prow.append({"snap": inst.seed, "obj_pruned": ref, "obj_full": p.objective_one(ow2),
                     "vars_pruned": info["num_vars"], "vars_full": i2["num_vars"],
                     "wall_pruned": wall, "wall_full": i2["wall"], "status_full": i2["status"]})
    db = pd.DataFrame(rows)
    for c in [c for c in db.columns if c in ("GA_eq", "GA_wall", "SA_eq", "SA_wall")]:
        db[f"gap_{c}"] = (db.milpB - db[c]) / db.milpB.abs().clip(lower=1e-9)
    db["gap_milpA_realised"] = (db.milpB - db.milpA_obj_single_mcs) / db.milpB.abs().clip(lower=1e-9)
    save_df(db, out, "s07b_baseline_size.csv")
    dp = pd.DataFrame(prow)
    dp["abs_diff"] = (dp.obj_pruned - dp.obj_full).abs() / dp.obj_full.abs().clip(lower=1e-9)
    dp["comparable"] = dp.status_full == 2          # full model proved optimal within the time limit (else timeout artefact)
    save_df(dp, out, "s07c_pruning.csv")
    summ["pruning_max_rel_diff_where_both_optimal"] = float(dp[dp.comparable].abs_diff.max()) if dp.comparable.any() else None
    summ["pruning_unpruned_timeouts"] = int((~dp.comparable).sum())
    assert summ["pruning_max_rel_diff_where_both_optimal"] in (None,) or summ["pruning_max_rel_diff_where_both_optimal"] < 1e-6, "pruning changed the optimum"
    summ["arms_mean_gap"] = {c: float(db[c].mean()) for c in db.columns if c.startswith("gap_")}
    # ---------------- (d) fluid LP / dual, (e) PRB vs RBG, (g) Hungarian
    drow, grow, hrow = [], [], []
    for inst, ctx, rng in _snaps(prof, la, list(range(4000, 4000 + prof.snapshots)), prof.snapshots):
        p = make_problem(ctx, la, sc_cfg, "additive", grant_filter=False)
        try:
            chk = check_duality(ctx.rg, ctx.B, ctx.g, ctx.phi, ctx.is_gbr, p.Ms, env)
            ow, info = solve_slot(p, env, sc_cfg, "A")
            mil = p.objective_one(ow)
            drow.append({"snap": inst.seed, "fluid": chk["primal"], "dual": chk["dual"], "gap_rel": chk["gap_rel"],
                         "dual_feas_slack": chk["dual_feas_min_slack"], "comp_slack": chk["comp_slack_x"],
                         "frac_entries": chk["frac_x_entries"], "milpA": mil,
                         "integrality_gap_rel": (chk["primal"] - mil) / max(abs(chk["primal"]), 1e-9)})
        except AssertionError as e:
            drow.append({"snap": inst.seed, "error": str(e)[:200]})
        # PRB vs RBG
        pr = prb_level_ctx(inst, ctx.t, ctx, la)
        pp = make_problem(pr, la, sc_cfg, "additive")
        pa = make_problem(ctx, la, sc_cfg, "additive")
        orb, _ = solve_slot(pa, env, sc_cfg, "A"); opr, ipr = solve_slot(pp, env, sc_cfg, "A")
        grow.append({"snap": inst.seed, "obj_rbg": pa.objective_one(orb), "obj_prb": pp.objective_one(opr),
                     "prb_vars": ipr["num_vars"], "prb_wall": ipr["wall"], "prb_status": ipr["status"]})
        # Hungarian: no GBR, <=1 RBG per UE (kmax = 4 PRB), additive
        h = copy.copy(ctx); h.is_gbr = np.zeros_like(ctx.is_gbr); h.g = np.zeros_like(ctx.g)
        ph = make_problem(h, la, sc_cfg, "additive", kmax=np.full(h.rg.shape[0], 4.0))
        val = np.where(ph.feas, ph.omega[:, None] * np.minimum(ph.B[:, None], ph.rg), 0.0)
        ri, ci = linear_sum_assignment(-val)
        oh = np.zeros(ph.G, int)
        for u, g in zip(ri, ci):
            if val[u, g] > 0:
                oh[g] = u + 1
        om, im = solve_slot(ph, env, sc_cfg, "A")
        hrow.append({"snap": inst.seed, "hungarian": ph.objective_one(oh), "milpA": ph.objective_one(om),
                     "rel_diff": abs(ph.objective_one(oh) - ph.objective_one(om)) / max(abs(ph.objective_one(om)), 1e-9)})
    save_df(pd.DataFrame(drow), out, "s07d_fluid_dual.csv")
    save_df(pd.DataFrame(grow), out, "s07e_prb_vs_rbg.csv")
    dh = pd.DataFrame(hrow); save_df(dh, out, "s07g_hungarian.csv")
    summ["duality_failures"] = int(sum("error" in r for r in drow))
    summ["hungarian_max_rel_diff"] = float(dh.rel_diff.max())
    # ---------------- (f) TU / non-TU
    rng = np.random.default_rng(11)
    frac_prb = 0
    for _ in range(60):                                 # PRB-level b-matching (equal weights): must be integral
        U, K = int(rng.integers(3, 7)), int(rng.integers(6, 14))
        r = rng.integers(1, 50, (U, K)).astype(float); cap = rng.integers(1, K, U)
        A_ub = [np.eye(K)[k].repeat(1) for k in range(0)]
        rows_ = []
        for k in range(K):
            a = np.zeros(U * K); a[k::K] = 1; rows_.append(a)
        for u in range(U):
            a = np.zeros(U * K); a[u * K:(u + 1) * K] = 1; rows_.append(a)
        res = linprog(-r.ravel(), A_ub=np.array(rows_), b_ub=np.r_[np.ones(K), cap], bounds=(0, 1), method="highs-ds")
        frac_prb += int(np.any((res.x > 1e-7) & (res.x < 1 - 1e-7)))
    ntu_frac, ntu_gap = 0, []
    for _ in range(300):                                # RBG-level with unequal sizes and a PRB cap: not TU
        U, K = int(rng.integers(2, 5)), int(rng.integers(3, 7))
        sz = rng.choice([3, 4], K).astype(float); r = rng.integers(10, 80, (U, K)).astype(float)
        cap = rng.integers(4, int(sz.sum()), U).astype(float)
        rows_ = []
        for k in range(K):
            a = np.zeros(U * K); a[k::K] = 1; rows_.append(a)
        for u in range(U):
            a = np.zeros(U * K); a[u * K:(u + 1) * K] = sz; rows_.append(a)
        A = np.array(rows_); b = np.r_[np.ones(K), cap]
        lp = linprog(-r.ravel(), A_ub=A, b_ub=b, bounds=(0, 1), method="highs-ds")
        ip = sp_milp(-r.ravel(), constraints=LinearConstraint(A, -np.inf, b), integrality=np.ones(U * K), bounds=Bounds(0, 1))
        if ip.success and (-lp.fun) > (-ip.fun) + 1e-7:
            ntu_frac += 1; ntu_gap.append(((-lp.fun) - (-ip.fun)) / (-ip.fun))
    summ["tu_check"] = {"prb_level_instances": 60, "prb_level_fractional_vertices": frac_prb,
                        "rbg_unequal_cap_instances": 300, "rbg_unequal_cap_lp_gt_ip": ntu_frac,
                        "max_rel_lp_ip_gap": float(max(ntu_gap)) if ntu_gap else 0.0}
    # ---------------- (h) Pareto
    prow = []
    for inst, ctx, rng in _snaps(prof, la, list(range(5000, 5000 + max(2, prof.snapshots // 2))), max(2, prof.snapshots // 2)):
        p = make_problem(ctx, la, sc_cfg, "single_mcs")

        def rec(label, o, info, **ex):
            T = p.per_ue(o)
            act = p.B > 0
            sf = float(np.sum(np.where(p.gbr & (p.g > 0), np.maximum(0, p.g - T), 0)))
            prow.append({"snap": inst.seed, "method": label, "throughput_bits": float(T.sum()), "weighted": float((p.omega * T).sum()),
                         "shortfall_bits": sf, "min_ratio": float(np.min(T[act] / p.B[act])) if act.any() else np.nan,
                         "status": info.get("status"), "wall": info.get("wall"), **ex})
        for kd in ("weighted_sum", "maxmin", "pf_pwl", "lexicographic"):
            try:
                o, i = solve_slot(p, env, sc_cfg, "B", kind=kd); rec(kd, o, i)
            except Exception as e:      # noqa: BLE001
                prow.append({"snap": inst.seed, "method": kd, "status": f"ERR {str(e)[:80]}"})
        for eps in (0.0, 0.05, 0.1, 0.2, 0.3):
            o, i = solve_slot(p, env, sc_cfg, "B", kind="eps_constraint", eps=eps)
            if not i.get("no_incumbent"):
                rec("eps_constraint", o, i, eps=eps)
            else:
                prow.append({"snap": inst.seed, "method": "eps_constraint", "eps": eps, "status": "infeasible/no incumbent"})
    dpar = pd.DataFrame(prow); save_df(dpar, out, "s07h_pareto.csv")
    if "throughput_bits" in dpar:
        d2 = dpar[dpar.method == "eps_constraint"].dropna(subset=["throughput_bits"]).groupby("eps", as_index=False).mean(numeric_only=True)
        d2["curve"] = "eps-constraint"
        scatter_pareto(d2, "min_ratio", "throughput_bits", "curve", "Fairness-throughput frontier (mean over snapshots)", out, "fig_pareto.png")
    # ---------------- (j) time-limit & kappa sensitivity
    srow = []
    snaps = _snaps(prof, la, list(range(6000, 6000 + max(2, prof.snapshots // 2))), max(2, prof.snapshots // 2))
    for tl in (0.05, 0.5, prof.milp_time_limit):
        for kap in (1.0, 10.0, 100.0):
            scx = SolverConfig(time_limit_s=tl, shortfall_kappa=kap)
            for inst, ctx, rng in snaps:
                p = make_problem(ctx, la, scx, "single_mcs")
                o, i = solve_slot(p, env, scx, "B")
                T = p.per_ue(o)
                srow.append({"time_limit": tl, "kappa": kap, "snap": inst.seed, "status": i["status"], "gap": i.get("mip_gap"),
                             "wall": i["wall"], "nodes": i.get("node_count"), "vars": i["num_vars"], "constrs": i["num_constrs"],
                             "throughput_bits": float(T.sum()),
                             "shortfall_bits": float(np.sum(np.where(p.gbr & (p.g > 0), np.maximum(0, p.g - T), 0)))})
    save_df(pd.DataFrame(srow), out, "s07j_gurobi_stats_sensitivity.csv")
    # ---------------- (i) tuning on disjoint seeds
    vs = list(range(1000, 1000 + prof.tune_seeds))
    vsn = _snaps(prof, la, vs, len(vs))
    refs = []
    for inst, ctx, rng in vsn:
        p = make_problem(ctx, la, sc_cfg, "single_mcs"); o, i = solve_slot(p, env, sc_cfg, "B"); refs.append(p.objective_one(o))
    trow = []
    for (pop, gens) in prof.tune_ga:
        for mu in (0.05, 0.10):
            cfg = replace(ga0, population=pop, generations=gens, mutation_rate=mu); gaps, rts = [], []
            for (inst, ctx, rng), rf in zip(vsn, refs):
                q = make_problem(ctx, la, sc_cfg, "single_mcs"); o, i = run_ga(q, cfg, np.random.default_rng(3))
                gaps.append(_gap(rf, q.objective_one(o))); rts.append(i["runtime"])
            trow.append({"algo": "GA", "population": pop, "generations": gens, "mutation_rate": mu, "cooling": np.nan,
                         "mean_gap": float(np.mean(gaps)), "mean_rt": float(np.mean(rts))})
    for cl in prof.tune_sa:
        cfg = replace(sa0, cooling=cl); gaps, rts = [], []
        for (inst, ctx, rng), rf in zip(vsn, refs):
            q = make_problem(ctx, la, sc_cfg, "single_mcs"); o, i = run_sa(q, cfg, np.random.default_rng(3))
            gaps.append(_gap(rf, q.objective_one(o))); rts.append(i["runtime"])
        trow.append({"algo": "SA", "population": np.nan, "generations": np.nan, "mutation_rate": np.nan, "cooling": cl,
                     "mean_gap": float(np.mean(gaps)), "mean_rt": float(np.mean(rts))})
    dt = pd.DataFrame(trow); save_df(dt, out, "s07i_tuning.csv")
    bg = dt[dt.algo == "GA"].sort_values(["mean_gap", "mean_rt"]).iloc[0]
    bs = dt[dt.algo == "SA"].sort_values(["mean_gap", "mean_rt"]).iloc[0]
    tuned = {"ga": {"population": int(bg.population), "generations": int(bg.generations), "mutation_rate": float(bg.mutation_rate)},
             "sa": {"cooling": float(bs.cooling)},
             "note": f"selected on validation seeds {vs[0]}..{vs[-1]} (disjoint from test seeds), then frozen"}
    save_json(tuned, out, TUNED_FILE)
    summ["tuned"] = tuned
    return summ
