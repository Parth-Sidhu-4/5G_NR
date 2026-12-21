"""Item 4: PDSCH RE count and exact TBS."""
import pandas as pd
from ..config import CFG
from ..pdsch import n_re_prime, n_re_total, tbs_bits
from ..nr_tables import MCS_TABLE_1, efficiency
from ..runner import save_df


def run(prof, out):
    c = CFG
    assert n_re_prime(c.n_symb_sh, c.n_dmrs_prb, c.n_oh_prb) == 132 and c.n_dmrs_prb == 12
    rows = []
    for m in MCS_TABLE_1:
        r = {"mcs": m, "Qm": MCS_TABLE_1[m][0], "R_x1024": MCS_TABLE_1[m][1], "eff": efficiency(MCS_TABLE_1[m])}
        for n in (1, 4, 13, 26, 51):
            r[f"TBS_{n}PRB"] = tbs_bits(n, m, c.n_symb_sh, c.n_dmrs_prb, c.n_oh_prb)
        r["raw_Ninfo_51PRB"] = n_re_total(51, c.n_symb_sh, c.n_dmrs_prb, c.n_oh_prb) * r["eff"]
        rows.append(r)
    df = pd.DataFrame(rows)
    save_df(df, out, "s04_tbs_table.csv")
    top = df.iloc[-1]
    return {"N_RE_per_PRB": 132, "N_RE_51PRB": n_re_total(51, c.n_symb_sh, c.n_dmrs_prb, c.n_oh_prb),
            "peak_TBS_bits": int(top["TBS_51PRB"]), "peak_rate_Mbps": top["TBS_51PRB"] / c.slot_s / 1e6,
            "raw_bound_Mbps": top["raw_Ninfo_51PRB"] / c.slot_s / 1e6, "dmrs_re_per_prb": c.n_dmrs_prb,
            "dmrs_config": "type1, 1 CDM group w/o data, 2 DM-RS symbols (derived; see VERIFICATION.md)"}
