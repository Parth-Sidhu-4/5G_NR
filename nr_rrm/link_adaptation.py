"""Link adaptation: SINR -> CQI (additive per-PRB rates, MILP-A) and SINR -> max feasible MCS (single-MCS, MILP-B).

Thresholds live in data/sinr_thresholds.csv (columns: kind,index,sinr_db). kind in {CQI, MCS}.
The header comment records STATUS. If the file is absent, `ensure_thresholds()` generates a PROVISIONAL file
from nr_rrm/bler.py (clearly labelled); replace it with calibrated values for any real result."""
import os
import re
import numpy as np
import pandas as pd

from .config import NRConfig, CFG
from .nr_tables import CQI_TABLE_1, MCS_TABLE_1, efficiency
from .pdsch import tbs_bits_qr, tbs_bits, n_re_total
from . import bler as blermod

DATA_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")
THRESH_PATH = os.path.join(DATA_DIR, "sinr_thresholds.csv")


def generate_provisional_thresholds(cfg: NRConfig = CFG, ref_n_prb: int = 4, bler_target: float = 0.1,
                                    impl_loss_db: float = 0.0, path: str = THRESH_PATH) -> str:
    """PROVISIONAL thresholds from the theoretical BLER model at a reference allocation (default one 4-PRB RBG).
    Both CQI (BLER target 0.1 by the TS 38.214 CQI-Table-1 definition) and MCS use `bler_target`."""
    rows = []
    for c, (qm, r) in CQI_TABLE_1.items():
        tbs = tbs_bits_qr(ref_n_prb, qm, r, cfg.n_symb_sh, cfg.n_dmrs_prb, cfg.n_oh_prb, cfg.layers)
        nre = n_re_total(ref_n_prb, cfg.n_symb_sh, cfg.n_dmrs_prb, cfg.n_oh_prb)
        rows.append(("CQI", c, blermod.solve_threshold_db(qm, tbs, nre, bler_target, impl_loss_db)))
    for m, (qm, r) in MCS_TABLE_1.items():
        tbs = tbs_bits(ref_n_prb, m, cfg.n_symb_sh, cfg.n_dmrs_prb, cfg.n_oh_prb, cfg.layers)
        nre = n_re_total(ref_n_prb, cfg.n_symb_sh, cfg.n_dmrs_prb, cfg.n_oh_prb)
        rows.append(("MCS", m, blermod.solve_threshold_db(qm, tbs, nre, bler_target, impl_loss_db)))
    df = pd.DataFrame(rows, columns=["kind", "index", "sinr_db"])
    for k in ("CQI", "MCS"):                      # enforce monotone non-decreasing thresholds
        sel = df.kind == k
        df.loc[sel, "sinr_db"] = np.maximum.accumulate(df.loc[sel, "sinr_db"].to_numpy())
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write("# STATUS: PROVISIONAL_THEORETICAL_NOT_CALIBRATED\n")
        f.write("# Source: nr_rrm/bler.py normal-approximation BLER, constellation-constrained capacity, AWGN,\n")
        f.write(f"# reference allocation {ref_n_prb} PRB, BLER target {bler_target}, implementation loss "
                f"{impl_loss_db} dB.\n")
        f.write("# Ideal-coding bound: real receivers need more SINR. Replace with link-level / cited curves\n")
        f.write("# (report 9.2) and keep this file's schema: kind,index,sinr_db (kind = CQI 1..15, MCS 0..28)\n")
        f.write("# Set the first comment line to '# STATUS: CALIBRATED' or '# STATUS: CITED_PROVISIONAL' when replaced.\n")
        df.to_csv(f, index=False)
    return path


def read_status(path: str = THRESH_PATH) -> str:
    with open(path) as f:
        first = f.readline().strip()
    return first.replace("# STATUS:", "").strip() if first.startswith("# STATUS:") else "UNKNOWN"


def ensure_thresholds(path: str = THRESH_PATH, cfg: NRConfig = CFG) -> str:
    if not os.path.exists(path):
        generate_provisional_thresholds(cfg, path=path)
    return path


class LinkAdaptation:
    @staticmethod
    def _bler_offsets(path, thr_mcs_file, cfg):
        """Per-MCS SINR offset (dB) between the file's thresholds and the theoretical model at the file's reference
        allocation / BLER target, so that the simulator's BLER equals the target exactly at each file threshold.
        Zero for PROVISIONAL files (they ARE the theoretical model). Documented modelling choice: the real-receiver
        BLER curve is represented by the theoretical curve shifted per MCS (slope/TB-size dependence from theory)."""
        if read_status(path).startswith("PROVISIONAL"):
            return np.zeros(29)
        head = "".join(open(path).readlines()[:8])
        m1 = re.search(r"ref(?:erence)? allocation (\d+) PRB", head)
        m2 = re.search(r"BLER target ([0-9.]+)", head)
        ref = int(m1.group(1)) if m1 else 4
        tgt = float(m2.group(1).rstrip(".")) if m2 else 0.1
        th = []
        for mi, (qm, r) in MCS_TABLE_1.items():
            tbs = tbs_bits(ref, mi, cfg.n_symb_sh, cfg.n_dmrs_prb, cfg.n_oh_prb, cfg.layers)
            nre = n_re_total(ref, cfg.n_symb_sh, cfg.n_dmrs_prb, cfg.n_oh_prb)
            th.append(blermod.solve_threshold_db(qm, tbs, nre, tgt))
        return np.asarray(thr_mcs_file, float) - np.asarray(th)

    def __init__(self, cfg: NRConfig = CFG, path: str = THRESH_PATH, shift_db: float = 0.0):
        ensure_thresholds(path, cfg)
        self.cfg = cfg
        self.status = read_status(path)
        df = pd.read_csv(path, comment="#")
        cq = df[df.kind == "CQI"].sort_values("index")
        mc = df[df.kind == "MCS"].sort_values("index")
        if list(cq["index"]) != list(range(1, 16)) or list(mc["index"]) != list(range(0, 29)):
            raise ValueError("threshold file must contain CQI 1..15 and MCS 0..28")
        self.thr_cqi = cq["sinr_db"].to_numpy(float) + shift_db
        self.thr_mcs = mc["sinr_db"].to_numpy(float) + shift_db
        self.bler_offset_db = self._bler_offsets(path, mc["sinr_db"].to_numpy(float), cfg)
        if np.any(np.diff(self.thr_cqi) < -1e-9) or np.any(np.diff(self.thr_mcs) < -1e-9):
            raise ValueError("thresholds must be non-decreasing in index")
        self.shift_db = shift_db
        # CQI -> spectral efficiency (index 0 = out of range -> 0)
        self.eta = np.array([0.0] + [efficiency(CQI_TABLE_1[c]) for c in range(1, 16)])
        self.n_re_prb = cfg.n_re_prb
        # nominal bits per PRB per MCS: b_m = N_RE,PRB * Qm * R   (MILP-B coefficient, no TBS quantisation)
        self.b_m = np.array([self.n_re_prb * efficiency(MCS_TABLE_1[m]) for m in range(29)])
        # best nominal bits among MCS <= m  (dominance: MCS17 < MCS16 in efficiency)
        self.best_m_upto = np.zeros(29, dtype=int)
        for m in range(29):
            self.best_m_upto[m] = int(np.argmax(self.b_m[: m + 1]))
        # indexed by (mmax + 1): index 0 means "no MCS feasible"
        self.bestb_by_mmax1 = np.concatenate([[0.0], self.b_m[self.best_m_upto]])
        self.bestm_by_mmax1 = np.concatenate([[-1], self.best_m_upto])

    # ---- per-PRB CQI ----
    def cqi(self, sinr_db):
        return np.searchsorted(self.thr_cqi, np.asarray(sinr_db), side="right")

    def rate_prb(self, sinr_db):
        """r_ik (bits/slot) = N_RE,PRB * eta(CQI(SINR))"""
        return self.n_re_prb * self.eta[self.cqi(sinr_db)]

    # ---- single-MCS ----
    def mmax(self, sinr_min_db):
        """Highest MCS whose threshold is <= SINR (-1 if none)."""
        return np.searchsorted(self.thr_mcs, np.asarray(sinr_min_db), side="right") - 1

    def select_mcs(self, mmax):
        """Canonical MCS choice: argmax nominal bits among feasible MCS (identical for MILP-B, GA, SA, eval)."""
        return self.bestm_by_mmax1[np.asarray(mmax) + 1]

    def nominal_bits_per_prb(self, mmax):
        return self.bestb_by_mmax1[np.asarray(mmax) + 1]
