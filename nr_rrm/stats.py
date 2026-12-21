"""Statistics (report §23.2): paired differences over seeds with t-based and bootstrap CIs, Clopper-Pearson
intervals, rule-of-three sample sizes."""
import numpy as np
from scipy import stats as st


def paired_diff(a, b, conf=0.95, n_boot=4000, seed=0):
    """Differences d = a - b over paired seeds. Returns mean, t-CI, bootstrap-CI, n, cohen_dz."""
    d = np.asarray(a, float) - np.asarray(b, float)
    d = d[np.isfinite(d)]
    n = len(d)
    if n == 0:
        return {"n": 0, "mean": np.nan, "t_lo": np.nan, "t_hi": np.nan, "b_lo": np.nan, "b_hi": np.nan, "dz": np.nan}
    m = d.mean()
    if n > 1 and d.std(ddof=1) > 0:
        se = d.std(ddof=1) / np.sqrt(n)
        h = st.t.ppf(0.5 + conf / 2, n - 1) * se
        dz = m / d.std(ddof=1)
    else:
        h, dz = 0.0, np.nan
    rng = np.random.default_rng(seed)
    bm = rng.choice(d, size=(n_boot, n), replace=True).mean(1) if n > 1 else np.array([m])
    lo, hi = np.percentile(bm, [100 * (1 - conf) / 2, 100 * (1 + conf) / 2])
    return {"n": n, "mean": m, "t_lo": m - h, "t_hi": m + h, "b_lo": lo, "b_hi": hi, "dz": dz}


def mean_ci(x, conf=0.95):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    n = len(x)
    if n == 0:
        return np.nan, np.nan, np.nan
    m = x.mean()
    if n < 2:
        return m, m, m
    h = st.t.ppf(0.5 + conf / 2, n - 1) * x.std(ddof=1) / np.sqrt(n)
    return m, m - h, m + h


def clopper_pearson(k, n, conf=0.95):
    a = 1 - conf
    lo = 0.0 if k == 0 else st.beta.ppf(a / 2, k, n - k + 1)
    hi = 1.0 if k == n else st.beta.ppf(1 - a / 2, k + 1, n - k)
    return lo, hi


def rule_of_three_n(p_target, conf=0.95):
    """Number of error-free trials needed to claim p < p_target at `conf` (3/p for 95%)."""
    return int(np.ceil(-np.log(1 - conf) / p_target))


def holm(pvals):
    p = np.asarray(pvals, float)
    o = np.argsort(p)
    adj = np.empty_like(p)
    run = 0.0
    for r, i in enumerate(o):
        run = max(run, (len(p) - r) * p[i])
        adj[i] = min(1.0, run)
    return adj
