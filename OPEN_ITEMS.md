# Open items: values/decisions YOU need to check or supply

1. **SINR->CQI/MCS thresholds: NOW CALIBRATED** (MATLAB R2024a 5G Toolbox, `matlab/calibrate_sinr_thresholds.m`; AWGN,
   DM-RS channel estimation, MMSE, layered-BP LDPC 25 it, BLER 10 %, 4-PRB reference grant, 100 errors/point). Raw values,
   BLER points and the original provisional file are in `data/calibration/` and `data/sinr_thresholds_provisional_backup.csv`.
   Still open: thresholds depend on grant size (rerun with RefNPRB=13/51 to quantify), and on the receiver choices.
   **Deviation D3 (BLER model):** the simulator's BLER is the theoretical curve shifted per MCS by (measured 10 %-BLER
   SINR - theoretical one), 0.5-2.0 dB (`LinkAdaptation.bler_offset_db`). It equals 10 % exactly at each threshold
   (reference grant) but the slope and transport-block-size dependence are the theory's, not measured.
2. **DM-RS 12 RE/PRB**: derived, confirm in 38.211.
3. **TDL tables** come from TR 38.901 v16.1 (via Sionna); the report pins Rel-18.
4. **Gurobi WLS credentials**: not supplied; restricted licence used.
5. **[A] assumptions** in `nr_rrm/config.py`, `nr_rrm/qos.py` (traffic rates, GFBR/MFBR, class mix 20/20/30/30, buffer 1 s,
   UE speed 3 km/h, ISD 500 m, power, noise figure). They are inputs, not measurements.
6. HARQ study (`s09`) uses assumed max_tx, RTT, CSI error and the provisional BLER model. No 1e-6 PER claim is made
   without >= ~3e6 error-free samples (see `s09_per_claims.csv`).
7. Spec PDF SHA-256 hashes not computed (no PDFs available here).
8. `smoke` results are wiring checks only. Use `pilot`/`final` for conclusions, and note that optimisers are
   closed-loop on a shorter horizon than baselines.

## Findings that look like bugs but are algorithm properties (checked against report §22 definitions)
- **MaxWeight** (`argmax Q_i r_ig`, unnormalised queue bits): 5QI 1/3 flows (tiny queues) get delivered/offered = 0 while
  the 28 Mbps best-effort flows dominate. Textbook max-weight behaviour; shows why it is not QoS-aware.
- **QoS-PF** (GBR deficit first, then PF): GBR UEs on weak channels take RBGs first, so total goodput drops (~17 vs ~24 Mbps)
  and 5QI-9 delivered/offered falls (0.52 vs 0.91 for PF, seed 0). Deficit state D carries over windows, which amplifies this.
- Closed-loop first-transmission BLER is ~0.5 % (not 10 %): link adaptation picks the highest MCS whose threshold is below
  the SINR, so it operates with margin. 10 % is the worst case at the threshold.
- The +-2 dB threshold-shift / `impl_loss_1dB_LA_mismatched` ablations lose most goodput (mismatched link adaptation).
- 600-slot ablations (smoke) are noisy; use pilot/final.
- MILP-A's allocation, re-evaluated under the exact single-MCS model, is much worse than MILP-B's (additive model
  over-credits multi-RBG grants), quantified in `s07b`.
