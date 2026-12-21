"""Item 6: 5QI table, traffic generators, GFBR/deficit accounting, offered-load calibration, M/D/1 check."""
import numpy as np, pandas as pd
from ..config import CFG
from .. import qos as Q
from .. import traffic as TR
from ..analytics import md1_sojourn_slots, md1_slot_sim
from ..simulator import Scenario, build_instance
from ..link_adaptation import LinkAdaptation
from ..runner import save_df


def run(prof, out):
    rows = [{"5QI": q.qi, "resource": q.resource, "priority": q.priority, "PDB_ms": q.pdb_s * 1e3,
             "CN_PDB_ms": q.cn_pdb_s * 1e3, "AN_PDB_ms": q.an_pdb_s * 1e3, "PER": q.per, "avg_window_s": q.avg_window_s}
            for q in Q.FIVEQI.values()]
    save_df(pd.DataFrame(rows), out, "s06_5qi_table.csv")
    rng = np.random.default_rng(1)
    T = 200_000
    stats = []
    for qi, fc in Q.DEFAULT_CLASSES.items():
        ev, off = TR.generate([fc], T, CFG.slot_s, rng, 1e6)
        nom = TR.nominal_rate_bps(fc, 1e6)
        stats.append({"class": fc.name, "5QI": qi, "nominal_bps": nom, "generated_bps": float(off[0]),
                      "rel_err": float(off[0] / nom - 1) if nom else 0.0, "packets": int(len(ev[0][0])),
                      "GFBR_bps": fc.gfbr_bps, "MFBR_bps": fc.mfbr_bps})
    save_df(pd.DataFrame(stats), out, "s06_traffic_stats.csv")
    la = LinkAdaptation()
    inst = build_instance(Scenario(n_ue=prof.n_ue, load=prof.loads[0], meas_slots=200, warmup_slots=400,
                                   window_slots=prof.window_slots), 0, la)
    md1 = []
    for lam, S in ((0.05, 4.0), (0.10, 4.0), (0.15, 4.0)):
        sim = md1_slot_sim(lam, 4000.0, 1000.0, n_slots=150_000 if prof.name != "smoke" else 40_000)
        md1.append({"lambda_per_slot": lam, "service_slots": S, "md1_theory_slots": md1_sojourn_slots(lam, S),
                    "slot_sim_slots": sim, "diff_slots": sim - md1_sojourn_slots(lam, S)})
    save_df(pd.DataFrame(md1), out, "s06_md1_check.csv")
    return {"capacity_est_Mbps(PF full buffer)": inst.cap_est_bps / 1e6, "BE_rate_per_UE_Mbps": inst.be_rate_bps / 1e6,
            "offered_total_Mbps": float(inst.offered_bps.sum() / 1e6), "classes": inst.qis,
            "max_traffic_rel_err": float(max(abs(s["rel_err"]) for s in stats)),
            "md1_max_abs_diff_slots": float(max(abs(r["diff_slots"]) for r in md1))}
