"""Item 1: specification register, verification status, environment record, optional file hashes."""
import hashlib, json, os, platform, sys
import numpy as np
from ..runner import save_json
from .. import verification as V

SPECS = {
    "TS 38.211": "V18.10.0 (2026-09)", "TS 38.214": "V18.11.0 (2026-09)", "TS 38.104": "V18.15.0 (2026-09)",
    "TS 23.501": "V18.12.0 (2026-01)", "TR 38.901": "V18.1.0 (2026-02)",
}


def run(prof, out):
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    hashes = {}
    sd = os.path.join(root, "specs")
    if os.path.isdir(sd):
        for f in sorted(os.listdir(sd)):
            if f.lower().endswith(".pdf"):
                hashes[f] = hashlib.sha256(open(os.path.join(sd, f), "rb").read()).hexdigest()
    env = {"python": sys.version.split()[0], "platform": platform.platform(), "numpy": np.__version__}
    try:
        import scipy, pandas; env["scipy"] = scipy.__version__; env["pandas"] = pandas.__version__
    except Exception:
        pass
    try:
        import gurobipy as gp; env["gurobipy"] = ".".join(map(str, gp.gurobi.version()))
    except Exception:
        env["gurobipy"] = "missing"
    rec = {"pinned_specs": SPECS, "spec_file_sha256": hashes or "NOT COMPUTED: place the PDFs in ./specs/ and rerun",
           "verification": {k: {"level": v[0], "note": v[1]} for k, v in V.STATUS.items()}, "environment": env}
    save_json(rec, out, "spec_register.json")
    unver = [k for k, v in V.STATUS.items() if v[0] in ("unverified",)]
    return {"hashes_present": bool(hashes), "unverified_items": unver}
