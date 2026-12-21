"""Item 8: closed-loop comparison (report §23.1-23.4): common random numbers (same instance per seed for every scheduler),
paired statistics, and the §23.4 ablations. Optimisation-based schedulers run on the shorter `opt_meas` horizon, paired
with the baselines on that same horizon (see profiles.py)."""
import os
import time
import numpy as np, pandas as pd
from ..config import ChannelConfig, CH
from ..link_adaptation import LinkAdaptation
from ..simulator import build_instance
from .. import qos as Q
from ..runner import (scenario_for, run_one, gurobi_ready, load_tuned, save_df, save_json, BASELINE_NAMES, OPT_NAMES)
from ..stats import paired_diff
from ..plots import bar_compare

def _log(msg, t0=[None]):
    import time as _t
    if t0[0] is None: t0[0] = _t.time()
    print(f"[s08 +{(_t.time()-t0[0])/60:6.1f} min] {msg}", flush=True)


KEY_METRICS = ["goodput_bps", "gfbr_compliance", "pdb_compliance", "jain_norm_thr", "thr_p5_bps", "prb_utilization",
               "first_tx_bler"]


def _paired_table(df, ref, group_cols, metrics=KEY_METRICS):
    rows = []
    for keys, g in df.groupby(group_cols):
        keys = keys if isinstance(keys, tuple) else (keys,)
        piv = {m: g.pivot_table(index="seed", columns="scheduler", values=m) for m in metrics if m in g}
        for m, pv in piv.items():
            if ref not in pv:
                continue
            for s in pv.columns:
                if s == ref:
                    continue
                r = paired_diff(pv[s].values, pv[ref].values)
                rows.append({**dict(zip(group_cols, keys)), "metric": m, "scheduler": s, "reference": ref, **r})
    return pd.DataFrame(rows)


def _short_unit(prof, load, seed, opt_names, tuned, out, env=None, la=None):
    """One (load, seed) instance: all baselines + optimisers on identical channel (common random numbers)."""
    if env is None:
        env, _ = gurobi_ready()   # each worker process opens its own Gurobi environment
    la = la or LinkAdaptation()
    inst = build_instance(scenario_for(prof, load=load, horizon="short"), seed, la)
    rows = []
    ck = os.path.join(str(out), "s08_ckpt"); os.makedirs(ck, exist_ok=True)
    for nm in BASELINE_NAMES + opt_names:
        f = os.path.join(ck, f"short_load{load}_seed{seed}_{nm}.csv")
        if os.path.exists(f):                      # resume: this (load,seed,scheduler) already finished
            rows += pd.read_csv(f).to_dict("records")
            continue
        _log(f"short horizon (optimisers): load={load} seed={seed} scheduler={nm}")
        r = run_one(inst, [nm], la, prof, tuned, env, extra={"horizon": "short"})
        pd.DataFrame(r).to_csv(f + ".tmp", index=False); os.replace(f + ".tmp", f)
        rows += r
    return rows


def run(prof, out):
    env, kind = gurobi_ready()
    la = LinkAdaptation()
    tuned = load_tuned(out)
    summ = {"gurobi_license": kind, "tuned_used": bool(tuned), "threshold_status": la.status}
    # ---------------- main: baselines, long horizon, sweep of loads x UE counts
    rows = []
    ue_list = prof.ue_sweep or (prof.n_ue,)
    t0 = time.time()
    _bl = os.path.join(str(out), "s08_main_baselines_long.csv")
    _reuse = os.path.exists(_bl) and not os.environ.get("NR_RRM_FORCE_BASELINES")
    if _reuse:
        _log("reusing existing s08_main_baselines_long.csv (set NR_RRM_FORCE_BASELINES=1 to recompute)")
    for nue in (() if _reuse else ue_list):
        for load in prof.loads:
            for seed in range(prof.seeds):
                _log(f"baselines long horizon: n_ue={nue} load={load} seed={seed}")
                inst = build_instance(scenario_for(prof, n_ue=nue, load=load), seed, la)
                rows += run_one(inst, BASELINE_NAMES, la, prof, tuned, env)
    dlong = pd.read_csv(_bl) if _reuse else pd.DataFrame(rows)
    if not _reuse:
        save_df(dlong, out, "s08_main_baselines_long.csv")
    summ["baseline_long_secs"] = time.time() - t0
    # ---------------- optimisers vs baselines, short horizon, same instances
    rows = []
    opt_names = [n for n in OPT_NAMES if prof.run_milp_b_closed_loop or n != "MILP-B"]
    t0 = time.time()
    n_opt_seeds = int(os.environ.get('NR_RRM_OPT_SEEDS', prof.opt_seeds))  # override; logged below
    _log(f'optimiser seeds per load: {n_opt_seeds} (profile default {prof.opt_seeds})')
    summ['opt_seeds_used'] = n_opt_seeds
    units = [(load, seed) for load in prof.loads for seed in range(n_opt_seeds)]
    workers = int(os.environ.get("NR_RRM_WORKERS", "1"))
    if workers <= 1:
        for load, seed in units:
            rows += _short_unit(prof, load, seed, opt_names, tuned, out, env, la)
    else:
        from concurrent.futures import ProcessPoolExecutor, as_completed
        _log(f"short horizon: {len(units)} (load,seed) units on {workers} worker processes")
        with ProcessPoolExecutor(max_workers=workers) as ex:
            futs = {ex.submit(_short_unit, prof, l, s, opt_names, tuned, out): (l, s) for l, s in units}
            for f in as_completed(futs):
                rows += f.result()  # re-raises worker errors loudly
                _log(f"finished unit load={futs[f][0]} seed={futs[f][1]}")
    dshort = pd.DataFrame(rows)
    save_df(dshort, out, "s08_main_optimisers_short.csv")
    summ["optimiser_short_secs"] = time.time() - t0
    # ---------------- paired statistics
    pl = _paired_table(dlong, "PF", ["n_ue", "load"])
    ps = pd.concat([_paired_table(dshort, "PF", ["load"]), _paired_table(dshort, "MILP-B", ["load"])]) if len(dshort) else pd.DataFrame()
    save_df(pl, out, "s08_paired_long_vs_PF.csv")
    save_df(ps, out, "s08_paired_short.csv")
    # per-scheduler means
    mean_cols = [c for c in dlong.columns if dlong[c].dtype.kind in "fi" and c not in ("seed",)]
    save_df(dlong.groupby(["n_ue", "load", "scheduler"], as_index=False)[mean_cols].mean(), out, "s08_means_long.csv")
    if len(dshort):
        mc = [c for c in dshort.columns if dshort[c].dtype.kind in "fi" and c != "seed"]
        save_df(dshort.groupby(["load", "scheduler"], as_index=False)[mc].mean(), out, "s08_means_short.csv")
    d0 = dlong[(dlong.n_ue == (prof.n_ue)) & (dlong.load == prof.loads[0])]
    bar_compare(d0, "goodput_bps", "Goodput (long horizon)", out, "fig_goodput.png", "bit/s")
    bar_compare(d0, "pdb_compliance", "PDB compliance", out, "fig_pdb.png")
    bar_compare(d0, "gfbr_compliance", "GFBR compliance (eligible windows)", out, "fig_gfbr.png")
    if len(dshort):
        bar_compare(dshort, "goodput_bps", "Goodput incl. optimisers (short horizon)", out, "fig_goodput_opt.png", "bit/s")
    # ---------------- ablations (report §23.4)
    abl = [("baseline", {}, {}, 0.0)]
    abl += [("interference_off", {}, dict(include_interference=False), 0.0)]
    abl += [(f"csi_delay_{d}", {}, dict(csi_delay_slots=d), 0.0) for d in (2, 8)]
    abl += [(f"threshold_shift_{s:+.0f}dB", {}, {}, float(s)) for s in (-2, 2)]
    abl += [(f"prb_avail_{n}rbg", dict(rbg_avail=n), {}, 0.0) for n in (10, 6)]
    abl += [(f"impl_loss_{x}dB_thresholds_rederived", dict(impl_loss_db=x), {}, x) for x in (1.0, 3.0)]   # loss = dB offset, LA re-derived
    abl += [("impl_loss_1dB_LA_mismatched", dict(impl_loss_db=1.0), {}, 0.0)]                          # LA not told about the loss
    abl += [("harq_none", dict(harq_mode="none"), {}, 0.0)]
    abl += [(f"tau_pf_{t}", dict(tau_pf=float(t)), {}, 0.0) for t in (100, 1000)]
    abl += [("mix_skew_gbr_heavy", dict(mix={1: 0.4, 3: 0.3, 4: 0.2, 9: 0.1}), {}, 0.0),
            ("mix_skew_be_heavy", dict(mix={1: 0.1, 3: 0.1, 4: 0.2, 9: 0.6}), {}, 0.0)]
    rows = []
    names = ["PF", "M-LWDF", "MaxWeight", "QoS-PF"]
    for tag, skw, chkw, shift in abl:
        _log(f"ablation: {tag}")
        la_a = LinkAdaptation(shift_db=shift) if shift else la
        ch = ChannelConfig(**{**CH.__dict__, **chkw}) if chkw else CH
        for seed in range(prof.ablation_seeds):
            sc = scenario_for(prof, **skw); sc.meas_slots = prof.ablation_meas
            inst = build_instance(sc, seed, la_a, ch=ch)
            rows += run_one(inst, names, la_a, prof, tuned, env, extra={"ablation": tag})
    da = pd.DataFrame(rows)
    save_df(da, out, "s08_ablations.csv")
    base = da[da.ablation == "baseline"].set_index("scheduler")["goodput_bps"].groupby(level=0).mean()
    summ["ablation_goodput_rel_to_baseline"] = {
        t: {s: float(g.goodput_bps.mean() / base[s] - 1) for s, g in da[da.ablation == t].groupby("scheduler")}
        for t in da.ablation.unique() if t != "baseline"}
    summ["max_raw_over_exact_ratio"] = float(dlong.raw_over_exact.max())
    summ["total_infeasible_grants"] = {s: int(v) for s, v in dlong.groupby("scheduler").infeasible_grants.sum().items()}
    return summ