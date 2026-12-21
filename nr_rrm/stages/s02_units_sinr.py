"""Item 2: unit handling, link budget, SINR statistics (serving-only SNR vs six-cell SINR)."""
import numpy as np, pandas as pd
from ..config import CFG, CH, ChannelConfig
from ..channel import ChannelTrace
from ..units import dbm_to_mw, mw_to_dbm, sinr_db
from .. import pathloss as pl
from ..runner import save_df, save_json


def run(prof, out):
    # unit-handling guards (also in the unit tests)
    assert abs(float(mw_to_dbm(2 * dbm_to_mw(-90.0))) + 90.0 - 3.0103) < 1e-3
    lb = {"per_prb_tx_dbm": CFG.per_prb_tx_dbm, "noise_per_prb_dbm": CFG.noise_per_prb_dbm,
          "occupied_bw_MHz": CFG.occupied_bw_hz / 1e6, "guard_per_side_MHz": CFG.guard_per_side_hz / 1e6,
          "uma_breakpoint_m": float(pl.breakpoint_m(CFG.fc_ghz, CFG.h_bs_m, CFG.h_ut_m))}
    rows = []
    for d in (35, 100, 250, 289, 500):
        rows.append({"d2d_m": d, "PL_LOS_dB": float(pl.uma_los_pl_db(d, CFG.fc_ghz, CFG.h_bs_m, CFG.h_ut_m)),
                     "PL_NLOS_dB": float(pl.uma_nlos_pl_db(d, CFG.fc_ghz, CFG.h_bs_m, CFG.h_ut_m)),
                     "P_LOS": float(pl.uma_p_los(d))})
    save_df(pd.DataFrame(rows), out, "s02_pathloss_check.csv")
    snr, sinr, snr_ni = [], [], []
    for seed in range(max(prof.seeds, 3)):
        tr = ChannelTrace(CFG, CH, prof.n_ue, 5000 + seed)
        s = tr.sinr_db_chunk(0)
        tr2 = ChannelTrace(CFG, ChannelConfig(include_interference=False), prof.n_ue, 5000 + seed)
        sinr.append(s.ravel()[::7]); snr.append(tr2.sinr_db_chunk(0).ravel()[::7])
    sinr, snr = np.concatenate(sinr), np.concatenate(snr)
    pct = [1, 5, 25, 50, 75, 95, 99]
    df = pd.DataFrame({"percentile": pct, "SNR_noise_only_dB": np.percentile(snr, pct),
                       "SINR_6cell_dB": np.percentile(sinr, pct)})
    save_df(df, out, "s02_sinr_percentiles.csv")
    lb["median_interference_penalty_dB"] = float(np.median(snr) - np.median(sinr))
    save_json(lb, out, "s02_link_budget.json")
    return lb
