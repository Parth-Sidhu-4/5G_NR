"""Extra experiment: M-LWDF vs M-LWDF capped at PDB vs PF (paired seeds). Usage: python extra_mlwdf_cap.py [profile] [seeds]
Writes results/<profile>/extra_mlwdf_cap.csv. Not part of run_all.py (does not change any reported result)."""
import sys, warnings; warnings.filterwarnings("ignore")
import pandas as pd
from nr_rrm.profiles import PROFILES
from nr_rrm.link_adaptation import LinkAdaptation
from nr_rrm.simulator import build_instance
from nr_rrm.runner import scenario_for, run_one
prof = PROFILES[sys.argv[1] if len(sys.argv) > 1 else "submission"]
n_seeds = int(sys.argv[2]) if len(sys.argv) > 2 else 10
la, rows = LinkAdaptation(), []
for load in prof.loads:
    for seed in range(n_seeds):
        inst = build_instance(scenario_for(prof, n_ue=prof.n_ue, load=load), seed, la)
        rows += run_one(inst, ["PF", "M-LWDF", "M-LWDF-capPDB"], la, prof, {}, None)
        print("load", load, "seed", seed, flush=True)
df = pd.DataFrame(rows)
import os; os.makedirs(f"results/{prof.name}", exist_ok=True)
df.to_csv(f"results/{prof.name}/extra_mlwdf_cap.csv", index=False)
print(df.groupby(["load", "scheduler"])[["goodput_bps", "gfbr_compliance", "pdb_compliance"]].mean())
