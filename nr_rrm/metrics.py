"""Metrics (report §24). Individual components are reported separately; no single 'QoS satisfied' bit."""
import numpy as np
from .simulator import SimResult
from . import qos as Q


def jain(x) -> float:
    x = np.asarray(x, float)
    s2 = (x ** 2).sum()
    return float(x.sum() ** 2 / (len(x) * s2)) if s2 > 0 else float("nan")


def compute_metrics(r: SimResult) -> dict:
    inst, cfg = r.inst, r.inst.cfg
    dur = r.meas_slots * cfg.slot_s
    thr = r.delivered / dur                                             # per-flow throughput (bit/s)
    m = {"scheduler": r.name, "seed": inst.seed, "n_ue": len(thr), "load": inst.scen.load}
    m["goodput_bps"] = float(thr.sum())                                 # expected first-transmission goodput
    m["thr_p5_bps"] = float(np.percentile(thr, 5))
    m["thr_median_bps"] = float(np.median(thr))
    m["se_occupied_bps_hz"] = m["goodput_bps"] / cfg.occupied_bw_hz
    m["se_channel_bps_hz"] = m["goodput_bps"] / cfg.channel_bw_hz
    m["jain_all"] = jain(thr)
    # fairness among flows that were not offered-load limited
    offered = r.arrivals / dur
    sat = thr / np.maximum(offered, 1e-9)
    m["jain_norm_thr"] = jain(np.minimum(sat, 1.0))                     # delivered/offered, capped at 1
    m["offered_bps"] = float(offered.sum())
    m["delivered_over_offered"] = float(thr.sum() / max(offered.sum(), 1e-9))
    # GFBR compliance
    m["gfbr_compliance"] = r.gfbr["ratio"]
    m["gfbr_eligible_windows"] = r.gfbr["n_eligible"]
    m["gfbr_windows_total"] = r.gfbr["n_windows"]
    if r.gfbr_sliding[0] is not None:
        m["gfbr_sliding"] = r.gfbr_sliding[0]
    # PDB / delay
    qis = inst.qis
    pdb_ok_num = pdb_den = 0
    p95, p99 = [], []
    per_class = {}
    for u, d in enumerate(r.delays):
        if not d:
            continue
        dl = np.array([x[0] for x in d])
        ok = int((dl <= inst.pdb_s[u]).sum())
        pdb_ok_num += ok; pdb_den += len(dl)
        c = per_class.setdefault(qis[u], [0, 0, []])
        c[0] += ok; c[1] += len(dl); c[2].append(dl)
    m["pdb_compliance"] = pdb_ok_num / pdb_den if pdb_den else float("nan")
    for q, (ok, n, dls) in sorted(per_class.items()):
        a = np.concatenate(dls)
        m[f"pdb_comp_5qi{q}"] = ok / n
        m[f"delay_p95_ms_5qi{q}"] = float(np.percentile(a, 95) * 1e3)
        m[f"delay_p99_ms_5qi{q}"] = float(np.percentile(a, 99) * 1e3)
        m[f"pdb_98pct_met_5qi{q}"] = bool(ok / n >= 0.98)
        if Q.FIVEQI[q].is_gbr:
            pass
    # deadline expiry ratio (PDB-expired packets / packets offered): offered = completed + still queued + dropped (approx.)
    expired = sum(int((np.array([x[0] for x in d]) > inst.pdb_s[u]).sum()) for u, d in enumerate(r.delays) if d)
    m["pdb_expired_pkts"] = expired
    m["congestion_drop_pkts"] = int(r.drops_pkts.sum())
    m["congestion_drop_bits"] = float(r.drops_bits.sum())
    # BLER / residual
    m["first_tx_bler"] = r.bler_sum / r.tb_count if r.tb_count else float("nan")
    m["infeasible_grants"] = r.infeasible_grants
    m["radio_per_proxy"] = m["first_tx_bler"]          # no HARQ in this layer: BLER is a PER PROXY, not 5QI PER
    # queue and utilisation
    m["queue_avg_bits_mean"] = float(r.queue_avg_bits.mean())
    m["queue_avg_bits_max"] = float(r.queue_avg_bits.max())
    m["prb_utilization"] = r.prb_assigned / r.prb_available
    # model vs exact (ablation iv)
    m["model_raw_bits"] = r.model_bits
    m["exact_tbs_bits"] = r.exact_sent_bits
    m["raw_over_exact"] = r.model_bits / r.exact_sent_bits if r.exact_sent_bits else float("nan")
    # runtime
    m["runtime_total_s"] = r.runtime_s
    m["decision_ms_mean"] = float(r.decision_times.mean() * 1e3) if len(r.decision_times) else float("nan")
    m["decision_ms_p95"] = float(np.percentile(r.decision_times, 95) * 1e3) if len(r.decision_times) else float("nan")
    # optimality gap (MILP) / solver stats
    if r.solver_log:
        gaps = [x.get("mip_gap") for x in r.solver_log if x.get("mip_gap") is not None]
        m["mip_gap_mean"] = float(np.mean(gaps)) if gaps else float("nan")
        m["mip_gap_max"] = float(np.max(gaps)) if gaps else float("nan")
        m["solver_status_nonoptimal"] = int(sum(1 for x in r.solver_log if x.get("status") not in (None, 2)))
        m["solver_runtime_ms_mean"] = float(np.mean([x["runtime"] for x in r.solver_log if "runtime" in x]) * 1e3)
        m["model_obj_mean"] = float(np.mean([x["obj_val"] for x in r.solver_log if "obj_val" in x]))
    return m
