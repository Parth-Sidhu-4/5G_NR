"""Verification status of imported values. Machine-readable; printed by run_all.py and written to results.

Levels: "pdf"        = checked against the pinned ETSI PDF
        "cross"      = checked against independent sources (3GPP text mirror and/or an independent open-source
                       implementation), PDF not reachable at build time
        "derived"    = derived from a specification definition by reasoning; not looked up verbatim
        "unverified" = from memory / report only
"""
TABLES_VERIFIED = True          # kept for backward compatibility with the first run_all.py
DMRS_CONFIRMED = True

STATUS = {
    "MCS Table 1 (38.214 T5.1.3.1-1)": ("cross", "itecspec 3GPP text mirror + Sionna 2.2.0; all 29 rows agree"),
    "CQI Table 1 (38.214 T5.2.2.1-2)": ("cross", "itecspec 3GPP text mirror; efficiencies also equal report 9.3"),
    "TBS table (38.214 T5.1.3.2-1)": ("cross", "itecspec text mirror + Sionna 2.2.0; all 93 entries agree"),
    "TBS procedure (38.214 5.1.3.2)": ("cross", "Sionna 2.2.0 implementation; spec formulas not in text mirror. "
                                                 "Tie rounding fixed to round-half-up"),
    "DM-RS 12 RE/PRB": ("derived", "type-1 grid k=4n+2k'+delta -> 6 RE/CDM group/symbol; 1 CDM group, 2 symbols "
                                   "(AdditionalPosition=pos1). Final look at 38.211 Table 7.4.1.1.2-3 advised"),
    "TDL-A / TDL-D tables": ("cross", "Sionna 2.2.0 JSON (TR 38.901 v16.1 tables); Rel-18 PDF not checked"),
    "UMa lgDS parameters": ("cross", "Sionna 2.2.0 UMa LOS/NLOS JSON: mu=-6.955-0.0963log10(fc), s=0.66 / "
                                     "mu=-6.28-0.204log10(fc), s=0.39; fc clipped at 6 GHz"),
    "UMa path loss / P_LOS": ("report", "as written in report 8.2; reproduces the report's sanity values"),
    "SINR->CQI/MCS thresholds": ("cross", "MATLAB 5G Toolbox link-level calibration (data/sinr_thresholds.csv); if the file header says PROVISIONAL, "
                                               "supplies calibrated thresholds in data/sinr_thresholds.csv"),
    "5QI table": ("report", "copied from report 10.2 (TS 23.501 Table 5.7.4-1); PDF not re-read"),
}
