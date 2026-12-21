"""Gurobi WLS licence handling. Credentials are never stored in source.

Lookup order:
  1. Environment variables WLSACCESSID, WLSSECRET, LICENSEID
  2. A local, git-ignored file `gurobi_credentials.py` defining `options = {...}`
  3. (only if allow_restricted=True) Gurobi's size-limited pip licence (<= 2000 variables/constraints) -- fine for
     the unit tests and small snapshots, NOT for the 20-UE MILP-B models of the final runs.
"""
import os
import sys
import warnings

REQUIRED = ("WLSACCESSID", "WLSSECRET", "LICENSEID")
_HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)


def load_options() -> dict:
    opts = {}
    if all(os.environ.get(k, "").strip() for k in REQUIRED):
        opts = {k: os.environ[k].strip() for k in REQUIRED}
    else:
        try:
            from gurobi_credentials import options as file_opts  # local, git-ignored
            opts = dict(file_opts)
        except ImportError:
            pass
    missing = [k for k in REQUIRED if str(opts.get(k, "")).strip() in ("", "0")]
    if missing:
        raise RuntimeError(f"Gurobi WLS options missing/empty: {missing}. Set env vars or fill gurobi_credentials.py")
    opts = {k: (opts[k].strip() if isinstance(opts[k], str) else opts[k]) for k in REQUIRED}
    opts["LICENSEID"] = int(opts["LICENSEID"])
    return opts


_ENV_CACHE = {}


def make_env(output_flag: int = 0, allow_restricted: bool = True):
    """Return (env, licence_kind) with licence_kind in {"WLS", "RESTRICTED"}."""
    key = (output_flag, allow_restricted)
    if key in _ENV_CACHE:
        return _ENV_CACHE[key]
    import gurobipy as gp
    try:
        opts = load_options()
        env = gp.Env(empty=True)
        for k, v in opts.items():
            env.setParam(k, v)
        env.setParam("OutputFlag", output_flag)
        env.start()
        res = (env, "WLS")
    except RuntimeError:
        if not allow_restricted:
            raise
        warnings.warn("No WLS credentials found: using Gurobi's restricted licence (<=2000 vars/constraints).")
        env = gp.Env(empty=True)
        env.setParam("OutputFlag", output_flag)
        env.start()
        res = (env, "RESTRICTED")
    _ENV_CACHE[key] = res
    return res


def solver_record(model) -> dict:
    """Per-solve reporting fields required by report §15.3 / §21."""
    import gurobipy as gp
    rec = {"status": model.Status, "runtime": model.Runtime,
           "num_vars": model.NumVars, "num_constrs": model.NumConstrs,
           "num_bin_vars": model.NumBinVars, "node_count": getattr(model, "NodeCount", None)}
    if model.SolCount > 0:
        rec["obj_val"] = model.ObjVal
    if model.IsMIP:
        if model.SolCount > 0:
            rec["obj_bound"] = model.ObjBound
            rec["mip_gap"] = model.MIPGap
    rec["gurobi_version"] = ".".join(map(str, gp.gurobi.version()))
    return rec
