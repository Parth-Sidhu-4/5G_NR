"""Item 5: SINR->CQI/MCS thresholds (PROVISIONAL unless replaced) and BLER curves."""
import numpy as np, pandas as pd
from ..link_adaptation import LinkAdaptation, generate_provisional_thresholds, THRESH_PATH
from ..reliability import bler_curves
from ..runner import save_df
from ..plots import plot_bler


def run(prof, out):
    la = LinkAdaptation()
    rows = [{"kind": "CQI", "index": i + 1, "sinr_db": float(v)} for i, v in enumerate(la.thr_cqi)] + \
           [{"kind": "MCS", "index": i, "sinr_db": float(v)} for i, v in enumerate(la.thr_mcs)]
    save_df(pd.DataFrame(rows), out, "s05_thresholds_used.csv")
    curves = pd.DataFrame(bler_curves(la=la), columns=["n_prb", "mcs", "sinr_db", "bler"])
    save_df(curves, out, "s05_bler_curves.csv")
    plot_bler(curves, out)
    # threshold sensitivity to the reference allocation used when they were generated (provisional model only)
    sens = {}
    if la.status.startswith("PROVISIONAL"):
        import tempfile, os
        for n in (4, 13, 51):
            p = os.path.join(tempfile.gettempdir(), f"thr_ref{n}.csv")
            generate_provisional_thresholds(ref_n_prb=n, path=p)
            l2 = LinkAdaptation(path=p)
            sens[f"ref_{n}PRB_mean_shift_dB"] = float(np.mean(l2.thr_mcs - la.thr_mcs))
    return {"status": la.status, "WARNING": "thresholds are NOT calibrated" if la.status.startswith("PROVISIONAL") else "",
            "cqi1_dB": float(la.thr_cqi[0]), "cqi15_dB": float(la.thr_cqi[-1]), **sens}
