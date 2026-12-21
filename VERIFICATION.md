# Verification status (generated from nr_rrm/verification.py STATUS, plus notes)

| Item | Level | Basis |
|---|---|---|
| MCS Table 1, CQI Table 1, TBS table | cross-checked | independent 3GPP text mirror + Sionna; all rows agree |
| TBS procedure (38.214 §5.1.3.2) | cross-checked | Sionna implementation; spec formulas not in the text mirror. Tie rounding is round-half-up |
| DM-RS = 12 RE/PRB | **derived** | type-1 grid, 1 CDM group without data, 2 DM-RS symbols (additional position 1). Please confirm against 38.211 Table 7.4.1.1.2-3 |
| TDL-A / TDL-D tables | cross-checked | Sionna JSON = TR 38.901 **v16.1** tables; Rel-18 PDF not read |
| UMa lgDS parameters | cross-checked | Sionna UMa JSON; fc clipped at 6 GHz |
| UMa path loss / P_LOS | from report | reproduces the report's sanity values |
| 5QI table | from report | not re-read against TS 23.501 PDF |
| **SINR -> CQI/MCS thresholds** | **calibrated (link-level)** | MATLAB 5G Toolbox, AWGN, DM-RS CE, MMSE, LDPC; CQI/MCS runs with equal (Qm,R) agree within 0.04 dB; all thresholds 1.6-4.1 dB above Shannon. Receiver choices are assumptions [A] |

Code-level verification (tests + stage outputs): MILP, GA, SA vs brute force on tiny cases; pruning equivalence;
LP duality + complementary slackness; Hungarian == MILP on the assignment special case; PRB-level b-matching LP is integral
and the unequal-RBG PRB-cap LP is not (counter-examples counted in `s07` summary); M/D/1 check (`s06_md1_check.csv`).
Not verified: spec PDF hashes (put PDFs in `./specs/` and rerun s01), Gurobi WLS (no credentials supplied).
