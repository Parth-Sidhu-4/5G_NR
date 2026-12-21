"""Item 10: assemble RESULTS.md from the stage outputs (numbers are read from files, none typed in)."""
import json, os
import pandas as pd


def _md(df, n=40):
    return df.head(n).to_markdown(index=False, floatfmt=".4g") if len(df) else "_empty_"


def run(prof, out):
    L = [f"# Results ({prof.name} profile)", "",
         "> Thresholds are PROVISIONAL (theoretical, uncalibrated). See VERIFICATION.md / OPEN_ITEMS.md. "
         "Smoke/pilot numbers are wiring checks, not conclusions.", ""]
    def sec(title, f, n=40):
        p = os.path.join(out, f)
        L.extend([f"## {title}", ""])
        L.append(_md(pd.read_csv(p), n) if os.path.exists(p) else f"_missing: {f}_")
        L.append("")
    sec("Main comparison (means, long horizon)", "s08_means_long.csv")
    sec("Optimisers vs baselines (means, short horizon)", "s08_means_short.csv")
    sec("Paired differences vs PF (long)", "s08_paired_long_vs_PF.csv", 60)
    sec("Paired differences (short)", "s08_paired_short.csv", 80)
    sec("Tiny exactness vs brute force", "s07a_tiny_exactness.csv", 20)
    sec("Pruning equivalence", "s07c_pruning.csv")
    sec("Fluid LP / dual", "s07d_fluid_dual.csv")
    sec("Hungarian micro-experiment", "s07g_hungarian.csv")
    sec("Ablations", "s08_ablations.csv", 60)
    sec("HARQ / PER claims", "s09_per_claims.csv", 40)
    for f in sorted(os.listdir(out)):
        if f.endswith(".png"):
            L.append(f"![{f}]({f})")
    open(os.path.join(out, "RESULTS.md"), "w").write("\n".join(L))
    return {"report": os.path.join(out, "RESULTS.md")}
