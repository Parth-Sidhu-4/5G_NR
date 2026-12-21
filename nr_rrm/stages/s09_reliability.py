"""Item 9: reliability (report §9.3, §23.5). PROVISIONAL link model + assumed HARQ parameters (max_tx, RTT, CSI error).
Claims are made only via Clopper-Pearson / rule-of-three; no 1e-6 PER claim without >=3e6 error-free samples."""
import pandas as pd
from ..link_adaptation import LinkAdaptation
from ..reliability import harq_mc, per_claims
from ..runner import save_df, save_json


def run(prof, out):
    la = LinkAdaptation()
    rows, claims = [], []
    for s in (5, 10, 15, 20):
        for mx in (1, 4):
            r = harq_mc(la, s, n_packets=prof.harq_packets, max_tx=mx, seed=s * 10 + mx)
            r["max_tx"] = mx
            rows.append(r)
            for c in per_claims(r["residual_fail"], r["sent"]):
                c.update({"mean_sinr_db": s, "max_tx": mx}); claims.append(c)
    d = pd.DataFrame(rows); save_df(d, out, "s09_harq_mc.csv")
    c = pd.DataFrame(claims); save_df(c, out, "s09_per_claims.csv")
    n6 = int(c[c["5QI"] == c["5QI"].max()]["n_needed_rule_of_three"].max())
    return {"WARNING": "provisional BLER model; HARQ max_tx/RTT/CSI-error are assumptions [A]",
            "packets_per_point": prof.harq_packets,
            "claims_demonstrated": int(c.status.str.startswith("target demonstrated").sum()),
            "claims_violated": int(c.status.str.startswith("target VIOLATED").sum()),
            "claims_inconclusive": int((c.status == "inconclusive").sum()),
            "min_samples_for_1e-6": int(c.n_needed_rule_of_three.max())}
