"""Reliability study (report §9.3, §23.5): BLER curves, HARQ residual error and deadline expiry by Monte Carlo, with
explicit confidence statements. This is a PROVISIONAL link model (bler.py); all HARQ parameters are [A] inputs:
  * block-fading Rayleigh channel, HARQ attempts see the SAME fading (conservative; coherence >> HARQ RTT) or
    independent fading (`corr=False`),
  * chase combining: effective SINR = sum of per-attempt linear SINRs,
  * the MCS is chosen from the instantaneous SINR (+ Gaussian CSI error `csi_err_db`) by the same threshold rule.
`rtt_slots` and `max_tx` are assumptions, not values from TS 38.214 timing."""
import numpy as np
from . import bler as blermod
from .config import NRConfig, CFG
from .nr_tables import MCS_TABLE_1
from .pdsch import tbs_bits, n_re_total
from .stats import clopper_pearson, rule_of_three_n
from . import qos as Q


def bler_curves(cfg: NRConfig = CFG, n_prbs=(4, 13, 51), sinr_db=None, la=None):
    sinr_db = np.arange(-10, 30.01, 0.5) if sinr_db is None else sinr_db
    rows = []
    for n in n_prbs:
        nre = n_re_total(n, cfg.n_symb_sh, cfg.n_dmrs_prb, cfg.n_oh_prb)
        for m, (qm, r) in MCS_TABLE_1.items():
            tbs = tbs_bits(n, m, cfg.n_symb_sh, cfg.n_dmrs_prb, cfg.n_oh_prb)
            b = blermod.bler(qm, tbs, nre, sinr_db - (0.0 if la is None else la.bler_offset_db[m]))
            for s, v in zip(sinr_db, np.atleast_1d(b)):
                rows.append((n, m, float(s), float(v)))
    return rows


def harq_mc(la, mean_sinr_db, n_prb=13, n_packets=100_000, max_tx=4, rtt_slots=8, corr=True, csi_err_db=1.0,
            pdb_s=0.05, slot_s=0.5e-3, cfg: NRConfig = CFG, seed=0, impl_loss_db=0.0):
    """Returns dict with first-tx BLER, residual BLER after HARQ, deadline-expiry probability and counts."""
    rng = np.random.default_rng(seed)
    nre = n_re_total(n_prb, cfg.n_symb_sh, cfg.n_dmrs_prb, cfg.n_oh_prb)
    g0 = 10 ** (mean_sinr_db / 10)
    fade = rng.exponential(1.0, n_packets)                          # |h|^2
    s_inst_db = 10 * np.log10(g0 * fade)
    s_est = s_inst_db + rng.normal(0, csi_err_db, n_packets)
    mm = la.mmax(s_est)
    ok = mm >= 0                                                    # otherwise no valid MCS: packet not sent (outage)
    m = la.select_mcs(mm)
    tbs = np.zeros(n_packets)
    qm = np.zeros(n_packets, int)
    for mi in np.unique(m[ok]):
        sel = ok & (m == mi)
        tbs[sel] = tbs_bits(n_prb, int(mi), cfg.n_symb_sh, cfg.n_dmrs_prb, cfg.n_oh_prb)
        qm[sel] = MCS_TABLE_1[int(mi)][0]
    off = np.where(ok, la.bler_offset_db[np.clip(m, 0, 28)], 0.0)    # per-packet BLER-curve offset (calibrated receiver)
    acc = np.zeros(n_packets)                                       # accumulated linear SINR
    done = ~ok
    fail_first = np.zeros(n_packets, bool)
    n_tx = np.zeros(n_packets, int)
    for a in range(max_tx):
        active = ~done
        if not active.any():
            break
        f = fade if corr else rng.exponential(1.0, n_packets)
        acc[active] += g0 * f[active]
        s_eff = 10 * np.log10(np.maximum(acc, 1e-12))
        p_err = np.ones(n_packets)
        for q in (2, 4, 6):
            sel = active & (qm == q)
            if sel.any():
                p_err[sel] = blermod.bler(q, tbs[sel], nre, s_eff[sel] - off[sel], impl_loss_db)
        err = rng.random(n_packets) < p_err
        n_tx[active] += 1
        if a == 0:
            fail_first = active & err
        done = done | (active & ~err)
    sent = ok
    resid = sent & ~done
    delay = (n_tx - 1) * rtt_slots * slot_s + slot_s
    expired = sent & done & (delay > pdb_s)
    n_s = int(sent.sum())
    out = {"mean_sinr_db": mean_sinr_db, "packets": n_packets, "outage_no_mcs": int((~ok).sum()), "sent": n_s,
           "first_tx_bler": float(fail_first.sum() / max(n_s, 1)), "residual_fail": int(resid.sum()),
           "residual_bler": float(resid.sum() / max(n_s, 1)), "expired": int(expired.sum()),
           "avg_tx": float(n_tx[sent].mean()) if n_s else np.nan}
    lo, hi = clopper_pearson(int(resid.sum()), max(n_s, 1))
    out["resid_cp_lo"], out["resid_cp_hi"] = lo, hi
    return out


def per_claims(resid_fail, n_sent):
    """For each 5QI PER target: demonstrated / violated / inconclusive at 95% confidence (report §9.3)."""
    rows = []
    lo, hi = clopper_pearson(resid_fail, n_sent)
    for qi, q in sorted(Q.FIVEQI.items()):
        need = rule_of_three_n(q.per)
        if hi < q.per:
            status = "target demonstrated (upper 95% bound below target)"
        elif lo > q.per:
            status = "target VIOLATED (lower 95% bound above target)"
        else:
            status = "inconclusive"
        rows.append({"5QI": qi, "PER_target": q.per, "n_needed_rule_of_three": need, "n_sent": n_sent,
                     "resid_fail": resid_fail, "cp_lo": lo, "cp_hi": hi, "status": status,
                     "sample_sufficient": n_sent >= need})
    return rows
