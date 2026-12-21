"""Shared experiment plumbing: scheduler factory, scenario construction from a profile, result I/O."""
import json
import os
import time
import warnings
import numpy as np
import pandas as pd

from .config import CFG, CH, ChannelConfig, SolverConfig, GAConfig, SAConfig
from .simulator import Scenario, build_instance, simulate
from .metrics import compute_metrics
from .baselines import BASELINES
from .heuristics import MILPScheduler, GAScheduler, SAScheduler
from .link_adaptation import LinkAdaptation
from .gurobi_env import make_env

BASELINE_NAMES = ["RR", "MaxCQI", "PF", "M-LWDF", "MaxWeight", "QoS-PF"]
OPT_NAMES = ["MILP-A", "MILP-B", "GA", "SA"]
TUNED_FILE = "tuned_params.json"


def outdir(profile_name, root=None):
    root = root or os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
    d = os.path.join(root, profile_name)
    os.makedirs(d, exist_ok=True)
    return d


def save_df(df, out, name):
    p = os.path.join(out, name)
    df.to_csv(p, index=False)
    return p


def save_json(obj, out, name):
    p = os.path.join(out, name)
    with open(p, "w") as f:
        json.dump(obj, f, indent=2, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    return p


def load_tuned(out):
    p = os.path.join(out, TUNED_FILE)
    if os.path.exists(p):
        return json.load(open(p))
    return {}


def scenario_for(prof, n_ue=None, load=None, horizon="long", **kw):
    if horizon == "long":
        d = dict(n_ue=n_ue or prof.n_ue, load=load if load is not None else prof.loads[0], meas_slots=prof.meas_slots,
                 warmup_slots=prof.warmup_slots, window_slots=prof.window_slots)
    else:
        d = dict(n_ue=n_ue or prof.n_ue, load=load if load is not None else prof.loads[0], meas_slots=prof.opt_meas,
                 warmup_slots=prof.opt_warmup, window_slots=prof.opt_window)
    d.update(kw)
    return Scenario(**d)


def make_scheduler(name, la, prof, tuned=None, env=None, time_limit=None, max_evals=None, objective="weighted_sum"):
    tuned = tuned or {}
    sc = SolverConfig(time_limit_s=prof.milp_time_limit)
    if name in BASELINES:
        return BASELINES[name]()
    if name in ("MILP-A", "MILP-B"):
        return MILPScheduler(name[-1], sc, objective, la, env, name=name)
    ga = GAConfig(**{**dict(population=prof.ga_pop, generations=prof.ga_gens), **tuned.get("ga", {})})
    sa = SAConfig(**{**{}, **tuned.get("sa", {})})
    if name in ("GA", "GA-A"):
        return GAScheduler(ga, sc, "additive" if name == "GA-A" else "single_mcs", objective, la, time_limit, max_evals,
                           name=name)
    if name in ("SA", "SA-A"):
        return SAScheduler(sa, sc, "additive" if name == "SA-A" else "single_mcs", objective, la, time_limit, max_evals,
                           name=name)
    raise ValueError(name)


def run_one(inst, names, la, prof, tuned=None, env=None, n_slots=None, extra=None):
    rows = []
    for n in names:
        s = make_scheduler(n, la, prof, tuned, env)
        r = simulate(inst, s, n_slots=n_slots, name=n)
        m = compute_metrics(r)
        if extra:
            m.update(extra)
        rows.append(m)
    return rows


def gurobi_ready():
    try:
        env, kind = make_env()
        return env, kind
    except Exception as e:                 # noqa: BLE001
        warnings.warn(f"Gurobi unavailable: {e}")
        return None, "NONE"
