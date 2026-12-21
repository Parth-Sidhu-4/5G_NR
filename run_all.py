"""Master runner: executes every stage in report §25 order and FAILS LOUDLY on anything undefined or broken.

  python run_all.py --profile smoke      # minutes: end-to-end wiring check
  python run_all.py --profile pilot      # tens of minutes to hours
  python run_all.py --profile submission # reduced final for a deadline (10 seeds, 3 UE counts, 2 loads)
  python run_all.py --profile final      # report design (>=100k slots, 30 seeds): many hours
  options: --skip-tests  --only s07,s08  --allow-restricted-gurobi (default: allowed with a loud warning)

Preflight (any failure aborts): dependencies, unit tests, verification flags, threshold file, Gurobi test solve.
Thresholds that are PROVISIONAL are reported prominently in every summary; they never block the run silently.
"""
import argparse, importlib, json, os, subprocess, sys, time, traceback

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
STAGES = ["s01_specs", "s02_units_sinr", "s03_rbg", "s04_pdsch_tbs", "s05_link_adaptation", "s06_traffic_qos",
          "s07_optimisation", "s08_closed_loop", "s09_reliability", "s10_report"]


def preflight(skip_tests):
    errs, warns = [], []
    for mod in ("numpy", "scipy", "pandas", "matplotlib", "tabulate", "pytest", "gurobipy"):
        try:
            importlib.import_module(mod)
        except ImportError:
            errs.append(f"missing dependency: {mod}  (pip install -r requirements.txt)")
    if errs:
        return errs, warns
    if not skip_tests:
        r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-x", "tests"], cwd=ROOT, capture_output=True, text=True)
        if r.returncode != 0:
            errs.append("unit tests failed:\n" + (r.stdout + r.stderr)[-2000:])
    from nr_rrm import verification as v
    for flag in ("TABLES_VERIFIED", "DMRS_CONFIRMED"):
        if not getattr(v, flag, False):
            errs.append(f"nr_rrm/verification.py: {flag} is not True")
    from nr_rrm.link_adaptation import LinkAdaptation
    la = LinkAdaptation()
    if la.status.startswith("PROVISIONAL"):
        warns.append("SINR->MCS thresholds are PROVISIONAL (theoretical, uncalibrated): results are NOT final science. "
                     "Replace data/sinr_thresholds.csv with link-level/cited curves (see OPEN_ITEMS.md).")
    try:
        from nr_rrm.gurobi_env import make_env
        import gurobipy as gp
        env, kind = make_env()
        m = gp.Model(env=env); m.Params.OutputFlag = 0
        x = m.addVar(vtype=gp.GRB.BINARY); m.setObjective(x, gp.GRB.MAXIMIZE); m.optimize()
        assert m.Status == 2 and abs(x.X - 1) < 1e-9
        if kind != "WLS":
            warns.append("Gurobi RESTRICTED licence (<=2000 vars/constraints): no WLS credentials found. Set env vars "
                         "WLSACCESSID/WLSSECRET/LICENSEID or fill gurobi_credentials.py. Larger instances will fail.")
    except Exception as e:      # noqa: BLE001
        errs.append(f"Gurobi test solve failed: {e}")
    return errs, warns


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--profile", default="smoke", choices=["smoke", "pilot", "submission", "final"])
    ap.add_argument("--skip-tests", action="store_true")
    ap.add_argument("--only", default="")
    ap.add_argument("--preflight-only", action="store_true")
    a = ap.parse_args()
    errs, warns = preflight(a.skip_tests)
    for w in warns:
        print("WARNING:", w)
    if errs:
        print("\nPREFLIGHT FAILED:")
        for e in errs:
            print(" -", e)
        sys.exit(2)
    print("preflight OK")
    if a.preflight_only:
        return
    from nr_rrm.profiles import PROFILES
    from nr_rrm.runner import outdir, save_json
    prof, out = PROFILES[a.profile], outdir(a.profile)
    only = [s for s in a.only.split(",") if s]
    summary, failed = {"profile": a.profile, "warnings": warns}, []
    for st in STAGES:
        if only and st.split("_")[0] not in only:
            continue
        t0 = time.time()
        print(f"\n=== {st} ===", flush=True)
        try:
            res = importlib.import_module(f"nr_rrm.stages.{st}").run(prof, out)
            summary[st] = {"status": "ok", "secs": round(time.time() - t0, 1), "result": res}
            print(json.dumps(res, indent=1, default=str)[:1500])
        except Exception as e:      # noqa: BLE001
            traceback.print_exc()
            summary[st] = {"status": "FAILED", "error": repr(e)}
            failed.append(st)
            break                    # later stages depend on earlier ones
        save_json(summary, out, "summary.json")
    save_json(summary, out, "summary.json")
    print("\nOutputs:", out)
    if failed:
        print("FAILED stages:", failed); sys.exit(1)
    print("ALL STAGES OK;", len(warns), "warning(s) above.")


if __name__ == "__main__":
    main()