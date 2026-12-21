"""Item 3: RBG layout for the configured BWP and for the PRB-availability masks (report §6.2, §23.1)."""
import pandas as pd
from ..config import CFG
from ..rbg import nominal_rbg_size, build_rbgs
from ..runner import save_df


def run(prof, out):
    p = nominal_rbg_size(CFG.n_prb, CFG.rbg_config)
    sizes = build_rbgs(CFG.bwp_start_prb, CFG.n_prb, p)
    assert sizes == [4] * 12 + [3] and len(sizes) == 13
    rows = [{"availability": "51 PRB (all)", "n_rbg": 13, "rbg_sizes": str(sizes)},
            {"availability": "40 PRB (first 10 RBGs)", "n_rbg": 10, "rbg_sizes": str(sizes[:10])},
            {"availability": "24 PRB (first 6 RBGs)", "n_rbg": 6, "rbg_sizes": str(sizes[:6])},
            {"availability": "unaligned start=2 (illustration)", "n_rbg": len(build_rbgs(2, 51, 4)),
             "rbg_sizes": str(build_rbgs(2, 51, 4))}]
    save_df(pd.DataFrame(rows), out, "s03_rbg_layouts.csv")
    return {"P": p, "n_rbg": len(sizes), "sizes": sizes}
