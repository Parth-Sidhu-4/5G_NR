# Standards-Informed QoS-Aware Radio Resource Management in 5G NR Networks
## A Comparative Study of Operations Research Optimization Techniques — Technical Problem Specification and Mathematical Modelling Framework

*Report date: 4 November 2026. Stage: research, validation and mathematical formulation (no code, no schedule).*

---

## 0. Read This First: Verification Status and Honest Limitations

This revision corrects the seven technical areas identified in the review. It preserves the original project direction and distinguishes source-backed facts from implementation choices.

| Tag | Meaning |
|---|---|
| **[V]** | Verified against an identified standards document, publisher record, institutional repository, or accessible paper full text. The text states whether full text or only metadata/abstract was inspected. |
| **[M]** | Established technical knowledge not independently checked against the cited primary document in this revision. Do not use as a final citation until checked. |
| **[A]** | Explicit simulation or modelling assumption selected for this project. It is not a 3GPP requirement. |
| **[C]** | Requires link-level calibration, statistical validation, or parameter tuning. |
| **[D]** | Mathematically derived from stated assumptions or values. |

### Verification status

1. **Standards.** The principal Release 18 references were checked against ETSI-published copies or official ETSI/3GPP records. The editions used for this revision are listed in §5.1. The checked copies include TS 38.214 V18.11.0 (2026-09), TS 38.104 V18.15.0 (2026-09), TS 23.501 V18.12.0 (2026-01), and TR 38.901 V18.1.0 (2026-02). TS 38.211 is pinned to Release 18 V18.10.0 in the version register. Before implementation freeze, re-check the 3GPP archive for any later Release 18 maintenance version and record the exact downloaded file hash.
2. **Literature.** The original bibliography remains useful, but bibliographic verification is not the same as reading every paper in full. The GA implementation details in §18 are now grounded in the accessible full text of Lima et al. (2007). The SA cooling and iteration structure in §19 is grounded in the accessible full text of Kwan, Aydin and Leung (2012). Aydin et al. (2013) confirms the use of GA and SA for LTE downlink scheduling and reports the qualitative complexity/performance trade-off, but the accessible publisher/repository record does not expose all numeric operators or tuning values. Those values are therefore not attributed to that paper.
3. **Channel and link adaptation.** The 3GPP propagation equations and CQI/MCS/TBS procedures are distinguished from receiver-specific SINR thresholds. A standards table does not provide a universal SINR-to-CQI threshold curve. That mapping remains [C].
4. **QoS.** 5QI supplies standardized QoS characteristics; GFBR and MFBR are separate QoS-flow parameters. The selected GFBR values are not inferred from 5QI and must be explicitly configured as experiment inputs.
5. **Reliability.** PER, first-transmission BLER, and deadline expiry are separate outcomes. The report does not claim that selecting a CQI table or allocating more PRBs by itself meets a 5QI PER target.
6. **Solver licensing.** No model-size limit is assumed in the formulation. Check the actual Gurobi licence and installed version before deciding experiment scale.

## Executive Summary of Findings (corrected baseline)

| # | Finding | Consequence |
|---|---|---|
| 1 | 20 MHz / 30 kHz SCS / 51 PRBs is a valid FR1 configuration. The occupied PRB bandwidth is 51 × 12 × 30 kHz = **18.36 MHz** [D]. | Retain the baseline. Check the 805 kHz minimum guard-band requirement against the 820 kHz per-side margin when centred. |
| 2 | NR type-0 downlink allocation is expressed as an RBG bitmap. For a 51-PRB BWP, configuration 1 uses nominal RBG size P=4, yielding 13 groups only when the BWP start/alignment is fixed as stated. | Use a 13-RBG implementable abstraction, with 12 four-PRB groups and one three-PRB group for the chosen aligned BWP. |
| 3 | A PDSCH transport block uses a single MCS for that scheduled PDSCH. The exact TBS depends on allocated PRBs, PDSCH symbols, DM-RS, overhead, MCS and the TS 38.214 TBS quantization procedure. | Keep MILP-A as an idealized per-PRB rate upper-bound model; keep MILP-B as a conservative single-MCS approximation; compute exact TBS in the evaluation layer. |
| 4 | A dBm power cannot be divided by a linear interference-plus-noise quantity. SINR must be computed using consistent linear power units. | Convert desired power, each interferer and noise to mW (or W), sum interference in linear units, then form the ratio. |
| 5 | 5QI PDB and PER are distinct. For 5QI 1–4, the standardized static CN-PDB note is 20 ms; 5QI 82 uses 1 ms. The default averaging window for 5QI 1–4 and 82 is 2000 ms. | Use the specified 5G-AN PDB and a two-second GFBR accounting window. Do not subtract an arbitrary extra processing allowance twice. |
| 6 | GFBR is a separately signalled QoS-flow parameter, not a rate embedded in the 5QI row. | Treat GFBR as an explicit experiment input; use a deficit-aware per-slot scheduler and evaluate the actual averaging window. |
| 7 | The LP dual can be derived exactly for the stated fluid model. | Report complete dual variables and interpret resource and QoS shadow prices. |
| 8 | Published GA/SA papers support the use of these methods for OFDMA/LTE scheduling, but algorithm settings differ by model. | Reuse documented operators and parameters only as starting points; tune them on separate validation seeds. |
| 9 | A zero-error test needs approximately 3/p independent packet trials for a one-sided 95% upper bound at target error probability p. | A 10,000-slot system-level run cannot establish a 10^-6 PER target. Use a separate large-sample reliability experiment. |

# PART I — RESEARCH FOUNDATION

## 1. Project Overview, Problem Statement, Motivation

**Engineering problem.** In each 0.5 ms slot of a single-cell FR1 NR downlink, a gNB must decide which UEs receive which time-frequency resources (PRBs/RBGs) and at what MCS, given per-UE, per-PRB channel quality, per-flow QoS (5QI-based), and queue backlogs, so that throughput, fairness and QoS satisfaction are jointly acceptable.

**Why OR.** The decision is a constrained combinatorial assignment with competing objectives. OR provides (i) exact formulations whose structure (TU, relaxations, duality) explains *when* simple rules are optimal; (ii) metaheuristics for cases where exactness is expensive; (iii) queueing theory for delay analysis.

**Central research question** (retained from the brief): how can different OR techniques be applied to allocate limited NR radio resources while balancing throughput, fairness and heterogeneous QoS?

**Refined sub-questions.**
- RQ1: When do coupling constraints (GBR minimums, queue caps, same-MCS) make exact MILP solutions materially better than PF/Max-CQI/RR?
- RQ2: How close do GA and SA get to the exact optimum per unit of compute, and does the answer depend on problem size?
- RQ3: What is the throughput–fairness–QoS Pareto frontier and how far are classical schedulers from it?
- RQ4: How do model-fidelity choices (PRB vs RBG; per-PRB vs single-MCS rates; static vs no interference) change the ranking?

## 2. Literature Review (summary; matrix in §5)

The literature now supports the project in three distinct ways. Do not treat all papers as if they supply the same level of implementation detail.

1. **OFDMA/LTE scheduling as optimization.** Kwan, Leung and Zhang (2008, 2009) provide an optimization-based LTE downlink scheduling foundation and a proportional-fair variant. Fan et al. (2011) explicitly study block-level resource allocation with a same-MCS-per-user constraint. Shen, Andrews and Evans (2005) study proportional-rate constraints in multiuser OFDM. These papers support the allocation structure and the distinction between sum-rate, fairness and QoS-constrained scheduling.
2. **Genetic algorithms.** Lima et al. (2007) provide an accessible full-text OFDMA downlink study. Their chromosome is an integer assignment vector with one gene per subcarrier and one user identifier per gene; their fitness first rewards the number of users meeting a rate requirement and then uses normalized aggregate rate as a tie-breaker. The paper reports a population of 200, 800 generations, one-point crossover, 10% mutation rate and elitism. Those values are specific to their 150-subcarrier, 2 GHz, full-buffer OFDMA scenario, not universal 5G NR settings. They are used as a documented starting point in §18 and must be retuned for 13 RBGs and heterogeneous QoS.
3. **Simulated annealing.** Aydin et al. (2011, 2013) apply SA and GA to LTE downlink resource scheduling and report near-optimal results with reduced complexity relative to exact optimization. The accessible Aydin et al. (2013) record confirms the qualitative result but does not expose enough full-text detail to attribute exact temperature or neighborhood parameters to that paper. Kwan, Aydin and Leung (2012) provide an accessible full-text mobile-scheduling SA treatment. It describes geometric cooling, a cooling coefficient in (0,1), multiple moves at each temperature, and the need to determine practical parameters experimentally. Its worked application is HSDPA, so the move structure must be adapted to NR RBG assignment.
4. **5G-specific QoS and URLLC.** Pocovi, Pedersen and Mogensen (2018), Karimi et al. (2019/2020), and Anand, de Veciana and Shakkottai (2020) provide 5G mixed-traffic and URLLC scheduling context. These are useful for link adaptation, reliability and deadline modelling, but they do not automatically validate the particular simplified MILP in this project. Full-text claims should be made only where the paper has been read.

The new algorithm sections therefore distinguish (a) a published design element, (b) our adaptation to the NR RBG model, and (c) a parameter that still needs calibration. This prevents conventional GA/SA defaults from being presented as published wireless-scheduler settings.

## 3. Research Gap

Published LTE/OFDMA optimisation papers typically (a) use simplified channels, (b) treat QoS generically, and (c) compare to Max-rate/PF only. 5G URLLC papers focus on eMBB/URLLC multiplexing rather than a clean OR comparison. **Gap addressed here (to be confirmed by a fuller search):** a *reproducible*, standards-parameterised (TS 38.211/214/23.501/TR 38.901) comparison of exact MILP, GA, SA and RR/Max-CQI/PF under identical channel and traffic realisations, with explicit modelling-fidelity ablations (PRB vs RBG, additive vs single-MCS), plus an analysis of when the exact problem is polynomial (TU) versus NP-hard. I have not exhaustively proven the absence of a prior paper doing exactly this; the claim must be phrased as "to our knowledge" after the extended search.

## 4. Objectives and Contribution

**Objectives:** (O1) build a standards-parameterised slot-level downlink simulator; (O2) formulate LP, MILP-A, MILP-B and multi-objective variants; (O3) implement GA/SA with literature-based designs; (O4) compare with RR/Max-CQI/PF (+ M-LWDF/max-weight); (O5) evaluate throughput, JFI, QoS satisfaction, delay, runtime, optimality gap.

**Defensible contributions:** (i) the TU/decoupling characterisation of when exact optimisation is unnecessary; (ii) the fidelity ablation; (iii) a reproducible benchmark. **Not** claimed: 3GPP compliance, real-time feasibility, field-validated numbers.

---

# PART II — STANDARDS AND SYSTEM SPECIFICATION

## 5. Applicable 3GPP Standards

### 5.1 Release 18 specification register

The following versions are the source editions used for this revision. TS 38.211 V18.10.0 was confirmed in the ETSI/3GPP version register. The core procedure/QoS/propagation editions TS 38.214 V18.11.0, TS 38.104 V18.15.0, TS 23.501 V18.12.0 and TR 38.901 V18.1.0 were checked against their ETSI-published PDFs. Supplementary specifications listed below remain to be pinned if those features are implemented. Version pinning is part of reproducibility. If a later Release 18 maintenance version is available at the project freeze date, record it and re-check any affected tables or procedures rather than silently mixing versions.

| Spec | Release 18 edition used | Governs in this project | Clauses / tables to consult |
|---|---|---|---|
| **TS 38.211** | V18.10.0 (2026-09) [V, version register] | Numerology, slot structure, resource grid, RB definition, physical channels and reference signals | §4.2, §4.3.2, §4.4, §7.4 |
| **TS 38.214** | V18.11.0 (2026-09) [V] | PDSCH resource allocation type 0/1, RBG sizing, MCS tables, CQI interpretation and TBS determination | §5.1.2.2.1, §5.1.2.2.2, §5.1.3.1, §5.1.3.2, §5.2.2.1 |
| **TS 38.104** | V18.15.0 (2026-09) [V] | FR1 channel bandwidth and transmission bandwidth configuration; minimum guard bands | §5.3.2 Table 5.3.2-1; §5.3.3 |
| **TS 38.101-1** | Release 18 version to be pinned at implementation freeze | UE RF/bandwidth cross-check only | §5.3.2 and applicable band tables |
| **TS 38.306** | Release 18 version to be pinned at implementation freeze | Optional peak-data-rate sanity check | §4.1.2 |
| **TS 23.501** | V18.12.0 (2026-01) [V] | QoS flows, 5QI characteristics, GFBR/MFBR, PDB, CN-PDB and averaging window | §5.7.1, §5.7.2.5, §5.7.3.2–§5.7.3.7, §5.7.4 Table 5.7.4-1 |
| **TR 38.901** | V18.1.0 (2026-02) [V] | UMa path loss, LOS probability, shadow fading, large-scale parameters and TDL/CDL channel models | §7.4.1, §7.4.2, §7.5, §7.7 |
| **TS 38.212** | Release 18 version to be pinned if BLER/HARQ coding is implemented | LDPC coding and code-block procedures | Relevant coding clauses |
| **TS 38.213** | Release 18 version to be pinned if control-channel overhead is modelled in detail | PDCCH/CORESET and physical-layer procedures for control | Relevant PDCCH/CORESET clauses |
| **TS 38.331** | Release 18 version to be pinned if configuration signalling is represented | RRC configuration fields such as PDSCH and CSI reporting configuration | PDSCH-Config and CSI-ReportConfig information elements |

**Primary Release 18 source copies used:**

- [ETSI TS 138 214 V18.11.0 PDF](https://www.etsi.org/deliver/etsi_ts/138200_138299/138214/18.11.00_60/ts_138214v181100p.pdf)
- [ETSI TS 138 104 V18.15.0 PDF](https://www.etsi.org/deliver/etsi_ts/138100_138199/138104/18.15.00_60/ts_138104v181500p.pdf)
- [ETSI TS 123 501 V18.12.0 PDF](https://www.etsi.org/deliver/etsi_ts/123500_123599/123501/18.12.00_60/ts_123501v181200p.pdf)
- [ETSI TR 138 901 V18.1.0 PDF](https://www.etsi.org/deliver/etsi_tr/138900_138999/138901/18.01.00_60/tr_138901v180100p.pdf)
- [3GPP TS 38.211 Release 18 status page](https://www.3gpp.org/DynaReport/38211.htm)

### 5.2 Standardized quantities versus project choices

| Item | Classification | Project treatment |
|---|---|---|
| μ=1, SCS=30 kHz, normal CP, 14 symbols/slot, 0.5 ms slot | Specified by NR numerology and frame structure | Fixed baseline |
| 20 MHz FR1 channel, 51 PRBs at 30 kHz, including the n78 channel-bandwidth combination | Specified by TS 38.104 Tables 5.3.2-1 and 5.3.5-1 | Fixed baseline |
| RBG size P and type-0 bitmap rules | Specified by TS 38.214 for configured BWP size and RBG configuration | Set BWP start and size explicitly; use type-0 configuration 1 |
| CQI/MCS tables and TBS procedure | Specified by TS 38.214 | Use the selected table version exactly |
| SINR-to-CQI thresholds | Not universally specified as a single dB lookup | Calibrate with link-level BLER curves or a cited matching receiver curve |
| GFBR/MFBR values for each QoS flow | Signalled QoS-flow parameters, not inferred from 5QI | Declare as traffic-scenario inputs |
| BS power, antenna gains, NF, ISD, UE placement, traffic mix | Simulation assumptions | Label [A] and run sensitivity analysis |
| Scheduler, HARQ timing, CSI age, OLLA | Implementation choices | State explicitly; do not call them 3GPP-mandated |

## 6. NR Configuration Validation

| Quantity | Value | Basis |
|---|---:|---|
| Carrier/channel bandwidth | 20 MHz | Project configuration [A] |
| Frequency range | FR1, 3.5 GHz (within n78 operating range) | Project configuration [A]; verify exact band deployment assumptions against TS 38.101-1 |
| SCS / numerology | 30 kHz / μ=1 | TS 38.211 |
| Subcarriers per PRB | 12 | TS 38.211 resource-block definition |
| Transmission bandwidth configuration | 51 PRBs | TS 38.104 Table 5.3.2-1 |
| Occupied PRB bandwidth | 51 × 12 × 30 kHz = **18.36 MHz** | [D] |
| Nominal remaining channel bandwidth | 20 − 18.36 = **1.64 MHz** | [D] |
| Centred guard margin | 0.82 MHz per side | [D]; compare with the 805 kHz minimum guard-band requirement in TS 38.104 §5.3.3 |
| OFDM symbols per slot | 14 (normal CP) | TS 38.211 |
| Slot duration | 1 ms / 2^μ = **0.5 ms** | TS 38.211 / [D] |
| Useful symbol duration | 1/30 kHz = **33.33 μs** | [D] |
| Nominal REs per PRB per 14-symbol slot | 12 × 14 = **168** | [D], before all overhead |
| Nominal REs in 51-PRB grid per slot | 51 × 168 = **8568** | [D], before all overhead |

The 20 MHz / 30 kHz / 51-PRB configuration is valid for the relevant FR1 bandwidth configuration, including the selected n78 operating band. The guard-band check is important: the nominal 820 kHz per-side margin when the 18.36 MHz occupied grid is centred is slightly above the 805 kHz minimum listed for this configuration. The exact carrier placement and channel raster are not simulated here.

### 6.1 PDSCH data-bearing resource elements

Do not assign a universal fixed payload count to a PRB. TS 38.214 §5.1.3.2 first determines the number of REs available for PDSCH in a PRB:

\[
N'_{RE}=12N^{sh}_{symb}-N^{PRB}_{DMRS}-N^{PRB}_{oh}
\]

and then applies the per-PRB cap:

\[
N_{RE}=\min(156,N'_{RE})\,N_{PRB}.
\]

Here, `N_DMRS^PRB` includes the REs occupied by DM-RS and the overhead of DM-RS CDM groups without data; `N_oh^PRB` is the configured PDSCH overhead. The intermediate information-bit quantity is based on `N_info=N_RE Q_m R_m ν` (with `ν=1` in the SISO baseline and `R_m` the normalized code rate, i.e. the MCS-table code-rate value divided by 1024), after which the full TS 38.214 TBS quantization procedure is applied. Do not assume that every nominal RE carries a fractional payload bit or that `N_info` itself is the final TBS.

**Illustrative baseline only [A]:**

| Element | Assumption | Consequence |
|---|---|---|
| Slot | 14 normal-CP symbols | Standard slot structure |
| Control region | First 2 symbols reserved as a simplified cell-wide control region | Leaves 12 PDSCH symbols in this abstraction; not a universal PDCCH allocation |
| PDSCH mapping | Mapping type A, 12-symbol allocation | `N_symb^sh = 12` |
| DM-RS | Configuration selected so that one CDM group without data occupies 6 RE/PRB in each of 2 DM-RS symbols | `N_DMRS^PRB = 12`; verify the precise TS 38.211/38.214 DM-RS configuration before implementation |
| `xOverhead` | 0 RE/PRB | `N_oh^PRB = 0` |
| Illustrative `N'_RE` | 12 × 12 − 12 − 0 = **132 RE/PRB** | [D] for this particular configuration only |
| Excluded in first model | SSB, CSI-RS, PT-RS, additional control occupancy, puncturing and other configured overhead | Must be documented as omitted or added in sensitivity tests |

Under this illustrative configuration, CQI-table spectral efficiency 5.5547 bit/RE gives a raw information-bit approximation of 132 × 5.5547 = 733.2 bits per PRB per slot. Across 51 PRBs this is approximately 74.8 Mbit/s before TBS quantization and any further overhead. **This is not an exact NR TBS or a guaranteed cell throughput.** The exact evaluation must calculate TBS from the selected MCS, number of allocated PRBs, `N_RE`, and TS 38.214 §5.1.3.2.

### 6.2 Scheduling granularity and RBG construction

The downlink type-0 resource allocation in TS 38.214 §5.1.2.2.1 uses a bitmap of RBGs. For a downlink BWP of 37–72 PRBs, configuration 1 has nominal RBG size P=4.

For this experiment, fix the BWP to 51 PRBs with its start aligned so that the first RBG is full. The baseline scheduling opportunity is one slot (0.5 ms), with one scheduled PDSCH per UE per slot, one spatial layer, no MU-MIMO and no mini-slot scheduling [A]. These are deliberate scope choices, not general NR limitations.

The resulting groups are:

- RBG 0–11: 12 groups × 4 PRBs = 48 PRBs.
- RBG 12: 3 PRBs.
- Total: 13 RBGs and 51 PRBs.

For a general BWP, TS 38.214 gives the first group size as `P − (N_BWP,start mod P)` and the last group size as `(N_BWP,start + N_BWP,size) mod P` when that remainder is non-zero, otherwise P; all intermediate groups have size P. If the BWP start is not aligned, recalculate both edge groups using these rules. The 13-group layout is therefore a configured experiment assumption, not a universal property of every 51-PRB BWP.

For this simplified channel-to-resource mapping, assume non-interleaved VRB-to-PRB mapping so that each RBG maps to the corresponding contiguous PRB group. If interleaving is enabled, map the RBG bitmap to the actual PRBs first, then calculate the rate coefficient from those mapped PRBs.

Use two granularities:

- **G1, PRB-level idealization:** one binary decision per UE and PRB. This is a useful upper-bound model, not the implementable type-0 grant abstraction.
- **G2, RBG-level:** one binary decision per UE and RBG, with each RBG carrying its actual PRB count `p_g` (4 for the first 12 groups, 3 for the last group). This is the primary implementable abstraction.

The rate of a four-PRB RBG must not be assumed equal to the rate of the final three-PRB RBG. In the additive idealization, define its rate by summing the PRB coefficients. In the single-MCS model, use the total allocated PRB count and the exact TBS procedure in evaluation.

## 7. Network Topology and Link Budget

| Parameter | Baseline | Status | Note |
|---|---|---|---|
| Layout | Central hexagonal cell plus six first-tier co-channel interferers | [A] | Only the central cell is scheduled; neighbours transmit at full load |
| Inter-site distance | 500 m | [A] | A scenario choice, not a universal UMa requirement |
| Central-cell hexagon circumradius | 500/√3 = 288.7 m | [D] | For a regular hexagonal layout |
| Carrier frequency | 3.5 GHz | [A] | FR1/n78 mid-band scenario |
| BS / UE height | 25 m / 1.5 m | [A] | Chosen to fit UMa macro geometry |
| UE placement | Uniform over central hexagon, outdoor, 2D distance ≥10 m | [A] | 10 m is the lower distance applicability bound for the selected UMa path-loss expression; a larger exclusion radius can be a sensitivity case |
| BS antenna | One transmit antenna, 8 dBi gain | [A] | SISO; no beamforming or MIMO |
| UE antenna | One receive antenna, 0 dBi gain | [A] | [A] |
| BS reference power | 44 dBm conducted total across 51 PRBs when all are active | [A] | Antenna gains are added separately; a simulation assumption, not a TS 38.104 requirement |
| Per-PRB power | 44 − 10log10(51) = **26.92 dBm** | [D] | Fixed power per active PRB; total radiated power falls when fewer PRBs are active |
| UE noise figure | 9 dB | [A] | Sensitivity parameter |
| PRB bandwidth | 12 × 30 kHz = 360 kHz | [D] | |
| Thermal noise per PRB | −174 + 10log10(360000) + 9 = **−109.44 dBm** | [D] | Uses −174 dBm/Hz thermal-noise density |
| Interference | Six neighbouring cells, full-buffer/full-load on the same PRBs | [A] | Interferer powers summed in linear units; fixed independently of central-cell decisions |

The per-PRB transmit power is held fixed when a central-cell PRB is scheduled. Do not renormalize power over only the currently allocated PRBs in the base model, because that would make the rate coefficients depend on the allocation decision. Neighbouring cells are assumed fully loaded and use the same per-PRB power. This is a controlled static-interference abstraction, not a multi-cell scheduler.

## 8. Channel and Propagation Model (TR 38.901)

### 8.1 Scenario: UMa

Use the Urban Macro (UMa) scenario from TR 38.901 for the central macro cell. UMi may be a sensitivity case. The chosen geometry (25 m BS height, 1.5 m UE height, 3.5 GHz carrier and 500 m ISD) is a simulation scenario; do not describe every value as mandated by the standard.

### 8.2 UMa path loss and LOS probability

Use the UMa outdoor path-loss model in TR 38.901 §7.4.1 and LOS probability in §7.4.2. The specification defines `f_c` in GHz and distances in metres. For this project, `h_BS=25 m` and `h_UT=1.5 m`; the UMa effective environment height is therefore `h_E=1 m` under the applicable rule, so `h'_BS=h_BS−h_E` and `h'_UT=h_UT−h_E`.

The breakpoint distance is:

\[
d'_{BP}=\frac{4h'_{BS}h'_{UT}f_c\,10^9}{c},\qquad c=3.0\times10^8\text{ m/s}.
\]

For LOS:

\[
PL_{UMa,LOS}=\begin{cases}
PL_1,&10\text{ m}\leq d_{2D}\leq d'_{BP},\\
PL_2,&d'_{BP}<d_{2D}\leq5\text{ km},
\end{cases}
\]

\[
PL_1=28.0+22\log_{10}(d_{3D})+20\log_{10}(f_c),
\]

\[
PL_2=28.0+40\log_{10}(d_{3D})+20\log_{10}(f_c)
-9\log_{10}\left((d'_{BP})^2+(h_{BS}-h_{UT})^2\right).
\]

For NLOS:

\[
PL'_{UMa,NLOS}=13.54+39.08\log_{10}(d_{3D})+20\log_{10}(f_c)
-0.6(h_{UT}-1.5),
\]

\[
PL_{UMa,NLOS}=\max(PL_{UMa,LOS},PL'_{UMa,NLOS}).
\]

The UMa shadow-fading standard deviation is 4 dB for LOS and 6 dB for NLOS in the selected table entry. Treat shadow fading as a signed Gaussian dB offset `SF_i~N(0,σ_SF²)` added to path loss, not as a non-negative quantity.

For the selected UE height `h_UT≤13 m`, the UMa LOS probability simplifies to:

\[
P_{LOS}=\begin{cases}
1,&d_{2D}\leq18\text{ m},\\
\frac{18}{d_{2D}}+e^{-d_{2D}/63}\left(1-\frac{18}{d_{2D}}\right),&d_{2D}>18\text{ m}.
\end{cases}
\]

**Numerical sanity check [D]:** with `f_c=3.5 GHz`, `h_BS=25 m`, `h_UT=1.5 m`, and the UMa NLOS branch, approximate path loss is 87.9 dB at 35 m, 103.0 dB at 100 m, 118.2 dB at 250 m, 120.6 dB at 289 m and 129.9 dB at 500 m. At 250 m, `P_LOS≈9.1%`. These values are equation checks, not measured propagation data.

### 8.3 Large-scale and small-scale fading

Use one of two explicitly named modelling levels:

- **Baseline tractable model [A]:** UMa path loss and shadow fading from TR 38.901, combined with a frequency-selective TDL small-scale fading profile. Draw the delay-spread scale consistently with the UMa large-scale-parameter distribution, then scale the TDL profile. Use TDL-D for LOS and TDL-A for NLOS only as the selected simplified profile mapping; this hybrid is a project model, not a claim that TDL-A/TDL-D alone fully implement the UMa spatial channel model.
- **Higher-fidelity extension [A]:** implement the full UMa spatial channel model from TR 38.901, including its large-scale parameter correlations and antenna assumptions. This is not required for the first optimization comparison.

Generate time-correlated fading. At 3 km/h and 3.5 GHz, the maximum Doppler is approximately 9.7 Hz and the rough coherence-time estimate `0.423/f_D` is about 43 ms, or 86–87 slots [D]. Do not draw an independent fading sample for every UE/PRB/slot. Use a Doppler-consistent process and retain the same channel trace across all schedulers in a paired experiment.

Frequency selectivity is generated from the channel impulse response and its frequency response across the PRBs. Do not assume a universal 0.4 μs delay spread; sample or specify the delay-spread parameter from the selected UMa scenario and record it.

### 8.4 SINR with consistent power units

For UE `i`, PRB `k`, and slot `t`, first calculate desired received power in dBm:

\[
P^{dBm}_{rx,ik}(t)=P^{dBm}_{tx,PRB}+G_{BS}+G_{UE}-PL_i-SF_i+10\log_{10}|h_{ik}(t)|^2.
\]

Here `SF_i~N(0,σ_SF²)` is a signed shadow-fading offset in dB added to path loss; a positive draw increases path loss and a negative draw reduces it. Normalize the small-scale channel so that the intended mean-power convention for `|h|²` is explicit. Convert to milliwatts:

\[
P^{mW}_{rx,ik}(t)=10^{P^{dBm}_{rx,ik}(t)/10}.
\]

For each neighbouring cell `c`, calculate its received co-channel power in dBm using that cell's per-PRB transmit power, antenna gains, path loss, shadowing and fading, then convert each interferer separately to mW and sum:

\[
I^{mW}_{ik}(t)=\sum_{c=1}^{6}10^{P^{dBm}_{I,ic,k}(t)/10}.
\]

Convert thermal noise to the same unit:

\[
N^{mW}_{PRB}=10^{(-109.44/10)}.
\]

Then calculate:

\[
\mathrm{SINR}_{ik}(t)=\frac{P^{mW}_{rx,ik}(t)}{I^{mW}_{ik}(t)+N^{mW}_{PRB}},
\qquad
\mathrm{SINR}^{dB}_{ik}(t)=10\log_{10}(\mathrm{SINR}_{ik}(t)).
\]

**Critical implementation rule:** never divide a dBm value by an mW value. Convert every power to the same linear unit before summing or forming the SINR ratio.

The fixed-neighbour full-load model makes the interference coefficients independent of the central-cell assignment decision, so the per-UE/per-PRB channel-rate coefficients can be precomputed for an optimization slot. Allocation-dependent inter-cell interference and joint power control are outside the core linear model.

## 9. Link Adaptation and Achievable Rates

### 9.1 What the standards specify, and what they do not

TS 38.214 specifies CQI interpretations, MCS tables and the TBS procedure. It does **not** provide one universal SINR-in-dB threshold for each CQI that is valid for every receiver, channel model, antenna configuration and implementation.

For the selected baseline:

- Use CQI Table 1 (TS 38.214 Table 5.2.2.1-2) as the 64-QAM maximum baseline. The specification defines the CQI report as the highest CQI whose hypothetical PDSCH in the CSI reference resource meets the table-specific transport-block error probability condition. For CQI Table 1 that condition is 0.1.
- CQI Table 3 (Table 5.2.2.1-4) uses a 0.00001 target error probability. It is a low-error-target CQI table option, not a blanket guarantee that a 5QI PER target is met.
- Use the configured PDSCH MCS table (baseline MCS Table 1, TS 38.214 Table 5.1.3.1-1). CQI and MCS are related through channel-quality reporting and link adaptation, but their indices are not interchangeable and should not be treated as a one-to-one identical table.
- Compute TBS using TS 38.214 §5.1.3.2, including the RE count, MCS modulation order and target code rate, allocated PRBs and the specified quantization steps.

### 9.2 Calibrating SINR-to-CQI/MCS

The mapping `SINR → CQI` is an implementation/calibration object [C]. Establish it by one of these methods:

1. Generate link-level BLER-versus-SINR curves for the selected receiver, TDL profile, MCS table, PDSCH allocation and antenna assumptions; or
2. Use a published NR link-level curve only if its numerology, channel, receiver, MCS, number of layers and target BLER are sufficiently close to this model. Record any mismatch.

For each MCS, define a threshold `θ_m` as the SINR at which the selected link-level BLER curve crosses the chosen target. Do not fill `θ_m` using an arbitrary generic dB lookup or an LTE attenuation coefficient and then describe it as 3GPP standardized.

If a link-level simulator is not built in the first phase, the project may use a published, configuration-matched curve as a provisional input. In that case the threshold remains a cited assumption, and sensitivity analysis must vary it. It must not be called calibrated.

### 9.3 CQI and MCS table values

The CQI Table 1 efficiency values below are standardized table entries. The final two columns are only a raw-bit illustration under the particular `N'_RE=132` assumption in §6.1; they are not exact TBS values.

| CQI | Modulation | Efficiency (bit/RE) | Raw bits/PRB/slot at 132 RE | Raw Mbit/s per PRB at 0.5 ms |
|---|---|---:|---:|---:|
| 1 | QPSK | 0.1523 | 20.1 | 0.040 |
| 2 | QPSK | 0.2344 | 30.9 | 0.062 |
| 3 | QPSK | 0.3770 | 49.8 | 0.100 |
| 4 | QPSK | 0.6016 | 79.4 | 0.159 |
| 5 | QPSK | 0.8770 | 115.8 | 0.232 |
| 6 | QPSK | 1.1758 | 155.2 | 0.310 |
| 7 | 16QAM | 1.4766 | 194.9 | 0.390 |
| 8 | 16QAM | 1.9141 | 252.7 | 0.505 |
| 9 | 16QAM | 2.4063 | 317.6 | 0.635 |
| 10 | 64QAM | 2.7305 | 360.4 | 0.721 |
| 11 | 64QAM | 3.3223 | 438.5 | 0.877 |
| 12 | 64QAM | 3.9023 | 515.1 | 1.030 |
| 13 | 64QAM | 4.5234 | 597.1 | 1.194 |
| 14 | 64QAM | 5.1152 | 675.2 | 1.350 |
| 15 | 64QAM | 5.5547 | 733.2 | 1.466 |

### 9.4 Rate coefficients for the two optimization models

**MILP-A: idealized per-PRB additive model.** For UE `i` and PRB `k`, precompute:

\[
r_{ik}=N_{RE,PRB}\,\eta_{ik}
\]

where `η_ik` is the selected CQI/MCS spectral efficiency from the calibrated link-adaptation mapping. For RBG `g`, define:

\[
r_{ig}=\sum_{k\in g}r_{ik}.
\]

This lets every PRB in an RBG use its own idealized efficiency. It is a useful upper-bound/sensitivity model, but it is not an exact representation of one NR PDSCH transport block using one MCS.

**MILP-B: one MCS per UE per scheduled PDSCH.** Let `z_im` select one MCS `m` for UE `i`, and let `x_ig` assign RBG `g`. Define `p_g` as the number of PRBs in that RBG and:

\[
n_i=\sum_g p_gx_{ig}.
\]

Use the conservative threshold rule `x_ig ≤ Σ_m a_ig^m z_im`, where `a_ig^m=1` only if every PRB in that RBG meets the calibrated threshold for MCS `m`. This enforces a single selected MCS across the UE's assigned RBGs. It is conservative because it uses the weakest PRB rather than an EESM-derived effective SINR. EESM may be used only after its per-MCS calibration parameters are obtained; embedding the effective-SINR calculation directly would otherwise make the model nonlinear.

For the MILP capacity approximation, define `b_m` as the approximate bits per PRB at MCS `m` under the selected PDSCH RE configuration, and linearize `w_im=n_i z_im`. Then the approximate capacity is `Σ_m b_m w_im`. In the evaluation layer, replace this linear approximation with the exact TS 38.214 TBS procedure for the total allocated PRBs and selected MCS. Report the discrepancy.

### 9.5 Reliability and HARQ

A larger PRB allocation does not automatically satisfy a PER target. Reliability depends on MCS, channel realization, coding, receiver, HARQ combining/retransmission, RLC behaviour and packet deadline.

Use three distinct quantities:

- **First-transmission BLER:** probability that the initial transport block decode fails under the selected MCS and channel.
- **Residual radio-link packet error after the configured retransmission process:** estimate by a packet-level Monte Carlo model with explicitly stated HARQ combining and retransmission timing assumptions.
- **5QI PER / packet loss:** evaluate at the QoS-flow packet level and keep congestion drops and PDB expiry separately labelled. The 5QI PER target must not be equated with first-transmission BLER.

For the base scheduler comparison, either (a) use expected first-transmission goodput `TBS × (1−BLER)` and clearly call it an expected-goodput approximation, or (b) use packet-level ACK/NACK and HARQ simulation. Do not use an arbitrary fixed “three attempts, four-slot RTT” as if it were a standardized universal NR HARQ configuration. If a simplified HARQ process is used, mark maximum attempts, RTT, combining rule and retransmission scheduling as [A] and run sensitivity tests.

## 10. Traffic and QoS Model

### 10.1 Mapping traffic to QoS

Use the chain:

**Application traffic → QoS flow (QFI) → 5QI characteristics → separately provisioned flow-level parameters → scheduler state.**

eMBB, URLLC and mMTC are broad 5G usage scenarios, not three fixed 5QI profiles. A 5QI row supplies standardized characteristics such as resource type, priority level, PDB, PER and (where specified) averaging window. For a GBR QoS flow, the QoS profile separately includes GFBR and MFBR. Therefore, a 5QI does not by itself determine the flow's required throughput.

**Baseline mapping assumption:** one simulated QoS flow is attached to each UE, so index `i` denotes a UE/flow pair. A UE with multiple QFIs is outside the first model. To extend it, index queues and QoS parameters by flow, while enforcing the physical RBG assignment and MCS decisions at UE/PDSCH level and aggregating flow service at the UE.

### 10.2 Selected standardized 5QI profiles

Values below are from Release 18 TS 23.501 Table 5.7.4-1. The `5G-AN PDB` column applies the table's static CN-PDB notes. It is the radio-access-network budget used by this simplified downlink scheduler, before any additional delay components that the project explicitly models.

| Flow class | 5QI | Resource type | Default priority | PDB | Static CN-PDB | 5G-AN PDB | PER | Default averaging window | Example service |
|---|---:|---|---:|---:|---:|---:|---:|---:|---|
| Voice | 1 | GBR | 20 | 100 ms | 20 ms (Note 13) | **80 ms** | 10^-2 | 2000 ms | Conversational voice |
| Conversational video | 2 | GBR | 40 | 150 ms | 20 ms (Note 13) | **130 ms** | 10^-3 | 2000 ms | Conversational video/live streaming |
| Real-time gaming | 3 | GBR | 30 | 50 ms | 20 ms (Note 13) | **30 ms** | 10^-3 | 2000 ms | Real-time gaming; V2X examples also appear |
| Buffered video | 4 | GBR | 50 | 300 ms | 20 ms (Note 13) | **280 ms** | 10^-6 | 2000 ms | Non-conversational/buffered video |
| Best effort | 9 | Non-GBR | 90 | 300 ms | 20 ms (Note 13) | **280 ms** | 10^-6 | N/A | TCP-based/default traffic; the row shares the 300 ms / 10^-6 characteristics shown for this non-GBR class |
| Optional delay-critical flow | 82 | Delay-critical GBR | 19 | 10 ms | 1 ms (Note 4) | **9 ms** | 10^-4 | 2000 ms | Discrete automation; MDBV 255 bytes |

The 5QI 1–4 rows have a default averaging window of 2000 ms. 5QI 82 also has a 2000 ms averaging window and a default MDBV of 255 bytes. For 5QI 82, the delay-critical PDB/MDBV treatment is distinct from ordinary GBR flows; it is not included in the initial core traffic mix unless the reliability/deadline extension is explicitly activated.

### 10.3 GFBR and MFBR are flow-level inputs

For a GBR QoS flow, TS 23.501 requires GFBR and MFBR as separate QoS-profile parameters. GFBR is the bit rate to be provided over the applicable averaging window; MFBR limits the expected maximum flow rate. The standardized 5QI row does not assign a unique GFBR to voice, gaming or video. The default Priority Level is ordinal: a lower numeric value means higher priority. If it is converted to the optimization weight `φ_i`, define and document a monotone mapping (for example, a rank-based weight); that mapping is a project choice [A], not a standardized numeric objective coefficient.

Therefore:

- Declare `GFBR_i` and `MFBR_i` explicitly for each simulated GBR flow [A].
- Do not infer `GFBR_i` from the PDB, PER or priority level.
- Sweep GFBR values or calibrate them from a chosen application traffic model.
- For a flow whose offered traffic is below GFBR, do not count an empty-queue period as a scheduler failure. Evaluate only windows in which sufficient traffic was offered, and report offered load alongside achieved rate.

### 10.4 Averaging-window-aware service accounting

The default averaging window for the selected GBR 5QIs is 2000 ms. At 0.5 ms per slot, this is:

\[
W=2000/0.5=4000\text{ slots}.
\]

The standards-level GFBR test is therefore a windowed test, not a hard requirement to deliver `GFBR × 0.5 ms` in every individual slot.

For an online per-slot scheduler, maintain a service-deficit state [A]:

\[
D_i(t+1)=\max\{0,D_i(t)+G_i^{offered}(t)-T_i(t)\},
\]

where `G_i^offered(t)=min(GFBR_i T_s, Q_i(t)+A_i(t))` is the current slot's GFBR service quota capped by data available to send, `Q_i(t)` is queued data, `A_i(t)` is new arrivals, and `T_i(t)` is payload served. For the aligned-window experiment, initialize `D_i=0` at the start of each 2000 ms accounting window. This deficit state is a project scheduler mechanism, not a 3GPP-defined algorithm.

For the one-slot MILP, construct the soft target explicitly:

\[
g_i(t)=\min\{B_i(t),G_i^{offered}(t)+D_i(t)\},\qquad B_i(t)=Q_i(t)+A_i(t).
\]

The constraint `T_i(t)+s_i(t)≥g_i(t)` asks the scheduler to serve the current GFBR quota plus accumulated deficit, capped by available data. The shortfall variable and penalty allow the model to remain feasible when resources are insufficient. This is an online control approximation, not a guarantee of the standardized two-second average.

The actual GFBR evaluation remains the window condition:

\[
\sum_{t\in\mathcal W}T_i(t)\geq GFBR_i\,W_{sec}
\]

for each fully backlogged 2-second measurement window, with the exact window definition and active-flow eligibility recorded. Also report a sliding-window sensitivity result. If the optimization is run over a multi-slot horizon, this condition can be imposed directly as a linear constraint. For the one-slot model, use the deficit-aware target and evaluate the full window after simulation.

### 10.5 PDB and delay compliance

TS 23.501 defines PDB between the UE and the UPF N6 termination point. For standardized 5QI values, the 5G-AN PDB is obtained by subtracting the static CN-PDB listed in the QoS table (or using a signalled dynamic CN-PDB for the applicable delay-critical GBR case).

For this project, use the 5G-AN PDB values in §10.2 as the radio-access delay budget. Do not subtract another arbitrary `Δ_CN=2,5,10,20 ms` from these already reduced values. Do not subtract an extra 2 ms processing term unless the simulation explicitly models that processing stage and clearly states whether the resulting metric is scheduler queueing delay or end-to-end 5G-AN delay.

For GBR resource type flows not exceeding GFBR, TS 23.501 specifies that 98% of packets should not experience delay exceeding the applicable 5G-AN PDB in the RAN model. For Non-GBR flows, 98% should meet PDB in uncongested scenarios; the PDB is a soft upper bound and expiry is not automatically counted as PER. For Delay-critical GBR, the PDB/MDBV loss treatment is different and must be evaluated under its stated conditions.

TS 23.501 defines PER as an upper bound on the rate of PDUs processed by a link-layer sender (for example, RLC in the RAN) that are not successfully delivered by the corresponding receiver to the upper layer (for example, PDCP). It therefore bounds non-congestion-related packet losses and is intended to inform link-layer configuration such as RLC and HARQ. For ordinary GBR and Non-GBR flows, a packet delayed beyond PDB is not counted as lost and is not included in PER. For Delay-critical GBR, a packet delayed beyond PDB is counted as lost and included in PER unless the data burst exceeds the MDBV within the PDB period or the QoS Flow exceeds the GFBR.

Track at least:

- Queueing/scheduling delay within the modelled RAN.
- Radio transmission and retransmission delay if HARQ is included.
- 5G-AN PDB compliance.
- PDB-expired packet count.
- Radio-link PER separately from deadline expiry and congestion drops.

### 10.6 Traffic generators [A]

| Class | Traffic model | Initial experiment parameters | Status |
|---|---|---|---|
| Voice / 5QI 1 | Periodic CBR packet generation | 20 ms packet interval; codec plus headers; rate chosen in a declared range such as 12–24 kbps | [A], calibrate to selected voice codec |
| Gaming / 5QI 3 | Periodic/jittered small packets | 50–100 bytes; 20–60 packets/s | [A], sensitivity sweep |
| Buffered video / 5QI 4 | Frame-periodic VBR or fitted lognormal/gamma packet sizes | Mean offered rate 2–4 Mbps; GFBR set independently | [A], sensitivity sweep |
| Best effort / 5QI 9 | Poisson file-chunk arrivals or full-buffer traffic | 1500-byte packets; offered load swept | [A] |

The values above are experiment inputs, not standardized 5QI bit rates. Keep the traffic model, packet size, arrival process, GFBR/MFBR and QoS characteristics in separate configuration fields.

## 11. Consolidated Parameter Table (Part A: system; Part B: optimisation/experiments in §20)

| Parameter | Value / range | Unit | Source / status | Reason |
|---|---:|---|---|---|
| Carrier frequency | 3.5 | GHz | [A] | FR1 mid-band scenario |
| Channel bandwidth | 20 | MHz | [A] | Project constraint |
| SCS / numerology | 30 / 1 | kHz / — | TS 38.211 | μ=1 |
| N_RB | 51 | PRB | TS 38.104 Table 5.3.2-1 | FR1 20 MHz configuration |
| Occupied PRB bandwidth | 18.36 | MHz | [D] | 51 × 12 × 30 kHz |
| Slot / symbols | 0.5 / 14 | ms / — | TS 38.211 | Normal CP |
| PDSCH symbol count | 12 | symbols | [A] | Simplified 2-symbol control region |
| Illustrative `N'_RE` | 132 | RE/PRB/slot | [D] from explicit DM-RS/overhead assumptions | Not universal; calculate from configured DM-RS |
| RBG configuration | Type 0, configuration 1 | — | TS 38.214 Table 5.1.2.2.1-1 | BWP size 37–72 PRBs |
| RBG layout | 12 × 4 PRBs + 1 × 3 PRBs | PRB | [D] with BWP start aligned at PRB 0 | 13 scheduling units |
| Scenario | UMa | — | TR 38.901 | Macro propagation scenario |
| ISD / cell circumradius | 500 / 288.7 | m | [A] / [D] | Regular hexagon |
| BS / UE height | 25 / 1.5 | m | [A] | Scenario geometry |
| BS power when all PRBs active | 44 | dBm | [A] | Reference power assumption |
| Per-PRB power | 26.92 | dBm | [D] | Fixed PSD across 51 PRBs |
| UE noise figure | 9 | dB | [A] | Sensitivity parameter |
| Noise per PRB | −109.44 | dBm | [D] | 360 kHz, −174 dBm/Hz, NF 9 dB |
| Interference | Six full-load co-channel neighbours | — | [A] | Static first-tier interference |
| Channel fading | UMa large-scale + TDL-A/TDL-D simplified hybrid | — | [A] | Record delay spread and Doppler assumptions |
| UE speed | 3 | km/h | [A] | Pedestrian scenario |
| CQI table | Table 1 baseline; Table 3 sensitivity | — | TS 38.214 | CQI BLER targets 0.1 and 10^-5 respectively |
| PDSCH MCS table | Table 1 baseline | — | TS 38.214 | 64-QAM maximum baseline |
| SINR-to-CQI/MCS | Calibrated threshold/curve | dB | [C] | Receiver- and channel-dependent |
| HARQ | Explicitly configured; no universal fixed RTT assumed | — | [A]/[C] | Reliability extension |
| Number of UEs | 20 baseline; 10–60 sweep | — | [A] | Experiment scale |
| 5QI mix | 1, 3, 4, 9; optional 82 | — | TS 23.501 | QoS classes |
| GFBR/MFBR | Per-flow configured values | bit/s | [A] | Not determined by 5QI |
| GBR averaging window | 2000 | ms | TS 23.501 Table 5.7.4-1 for selected GBR profiles | 4000 slots at 0.5 ms |

## 12. Notation

| Symbol | Meaning | Unit |
|---|---|---|
| `I={1,…,N}` | UEs / QoS flows in the model | — |
| `K={1,…,L}` | PRBs in the PRB-level model | PRB |
| `G={1,…,13}` | RBGs in the configured RBG-level model | RBG |
| `p_g` | Number of PRBs in RBG `g` (4 or 3) | PRB |
| `M` | Candidate PDSCH MCS indices from the configured MCS table | — |
| `t`, `T_s` | Slot index and slot duration (`0.5 ms`) | — |
| `γ_ik(t)` | Linear SINR for UE `i`, PRB `k`, slot `t` | ratio |
| `γ^dB_ik(t)` | SINR in dB | dB |
| `r_ik`, `r_ig` | Precomputed capacity coefficient for UE `i` on PRB `k` or RBG `g` | bits/slot |
| `Q_i(t)` | Queued payload bits at the start of slot `t` | bits |
| `A_i(t)` | New payload arrivals during slot `t` | bits |
| `B_i(t)=Q_i(t)+A_i(t)` | Data available to serve in the slot | bits |
| `GFBR_i`, `MFBR_i` | Configured flow-level guaranteed and maximum bit rates | bit/s |
| `W_i` | Standardized averaging window for flow `i` | s |
| `D_i(t)` | Online GFBR service-deficit state | bits |
| `g_i(t)` | Soft per-slot service target derived from deficit state; not a standardized per-slot GFBR | bits/slot |
| `φ_i` | Utility / priority weight | — |
| `x_ik`, `x_ig` | Binary PRB or RBG assignment variable | 0/1 |
| `T_i(t)` | Payload bits actually served in slot `t` | bits |
| `s_i(t)` | Soft service-target shortfall | bits |
| `z_im` | Binary indicator that UE `i` uses MCS `m` for its PDSCH | 0/1 |
| `w_im` | Linearization of allocated PRB count times `z_im` | PRB |
| `π_k` | Dual price for PRB `k` availability | — |
| `α_i, β_i, μ_i, δ_i` | Dual multipliers defined in §14 | — |

## 13. Radio Resource Allocation Problem (per slot)

At each 0.5 ms scheduling slot, the central-cell scheduler observes the channel coefficients, queue backlogs, arrivals and current QoS service-deficit state. It chooses which PRBs/RBGs are assigned to each UE and, in MILP-B, a single PDSCH MCS per scheduled UE.

The scheduler must respect:

1. Each PRB/RBG is assigned to at most one UE.
2. A UE cannot be credited with more payload bits than are available in its queue plus arrivals.
3. The per-slot scheduler reacts to the outstanding GFBR service deficit, but the actual GFBR test is evaluated over the standardized averaging window.
4. A single MCS is selected per UE's scheduled PDSCH in MILP-B.
5. The channel-rate coefficients are precomputed and fixed during a slot. Joint power control and allocation-dependent inter-cell interference are excluded from the linear models.

The one-slot model is a myopic scheduling decision repeated every slot. It is not a multi-slot admission-control or long-horizon guarantee. The queue/deficit simulation and the two-second GFBR evaluation sit around the slot optimizer.

## 14. LP Formulation (fluid / idealised)

### 14.1 Primal fluid model

The LP is a continuous time-sharing relaxation over a scheduling window. `x_ik∈[0,1]` is the fraction of the window for which PRB `k` is assigned to UE `i`. `T_i` is the payload service credited to UE `i`. This is not an implementable NR grant; it provides a fluid upper bound and interpretable dual prices.

Let `d_i` be the average available offered payload per slot over the modelled window. Let `g_i` be the average per-slot residual GFBR target for that window (GFBR multiplied by the slot duration, adjusted for service already delivered within the window). Thus `g_i` is expressed in bits/slot. For a GBR flow, it is a window-average requirement represented in the fluid model, not a hard requirement that every individual slot deliver exactly that amount.

\[
\max_{x,T,s}\quad \sum_i\phi_iT_i-M_s\sum_{i\in GBR}s_i
\]

subject to

\[
\sum_i x_{ik}\leq1\qquad\forall k
\tag{LP-1}
\]

\[
T_i\leq\sum_k\bar r_{ik}x_{ik}\qquad\forall i
\tag{LP-2}
\]

\[
T_i\leq d_i\qquad\forall i
\tag{LP-3}
\]

\[
T_i+s_i\geq g_i\qquad\forall i\in GBR
\tag{LP-4}
\]

\[
\sum_kx_{ik}\leq K_i^{max}\qquad\forall i\quad\text{(optional)}
\tag{LP-5}
\]

\[
x_{ik}\geq0,\quad T_i\geq0,\quad s_i\geq0.
\]

`M_s` is a sufficiently large but numerically controlled shortfall penalty. It must be scaled relative to the throughput objective and checked through sensitivity analysis; do not choose an arbitrarily enormous big-M.

### 14.2 Complete dual derivation

For the primal above, assign non-negative dual multipliers:

- `π_k≥0` to the resource residual `1−Σ_i x_ik≥0`.
- `α_i≥0` to the capacity residual `Σ_k r̄_ik x_ik−T_i≥0`.
- `β_i≥0` to the offered-data residual `d_i−T_i≥0`.
- `μ_i≥0` to the GBR service-target residual `T_i+s_i−g_i≥0`.
- `δ_i≥0` to the optional per-UE resource residual `K_i^max−Σ_k x_ik≥0`.

For a maximization primal, adding non-negative multipliers times these non-negative residuals gives an upper bound on the objective for every feasible primal point. The Lagrangian is:

\[
\begin{aligned}
\mathcal L={}&\sum_i\phi_iT_i-M_s\sum_{i\in GBR}s_i\\
&+\sum_k\pi_k\left(1-\sum_ix_{ik}\right)\\
&+\sum_i\alpha_i\left(\sum_k\bar r_{ik}x_{ik}-T_i\right)\\
&+\sum_i\beta_i(d_i-T_i)\\
&+\sum_{i\in GBR}\mu_i(T_i+s_i-g_i)\\
&+\sum_i\delta_i\left(K_i^{max}-\sum_kx_{ik}\right).
\end{aligned}
\]

Collecting coefficients and requiring the supremum over `x,T,s≥0` to be finite gives:

\[
\alpha_i\bar r_{ik}\leq\pi_k+\delta_i\qquad\forall i,k
\tag{D-1}
\]

\[
\phi_i-\alpha_i-\beta_i+\mu_i\leq0
\quad\Longleftrightarrow\quad
\alpha_i+\beta_i-\mu_i\geq\phi_i
\qquad\forall i
\tag{D-2}
\]

and, for each GBR shortfall variable,

\[
-M_s+\mu_i\leq0
\quad\Longleftrightarrow\quad
0\leq\mu_i\leq M_s.
\tag{D-3}
\]

The resulting dual is:

\[
\begin{aligned}
\min_{\pi,\alpha,\beta,\mu,\delta}\quad
&\sum_k\pi_k+\sum_i\beta_id_i-\sum_{i\in GBR}\mu_ig_i+\sum_i\delta_iK_i^{max}\\
\text{s.t.}\quad
&\alpha_i\bar r_{ik}\leq\pi_k+\delta_i &&\forall i,k,\\
&\alpha_i+\beta_i-\mu_i\geq\phi_i &&\forall i,\\
&0\leq\mu_i\leq M_s &&\forall i\in GBR,\\
&\pi_k,\alpha_i,\beta_i,\delta_i\geq0.
\end{aligned}
\]

If the optional per-UE cap is absent, set `δ_i=0` and remove its objective term. If the service-target slack is used only for GBR flows, `μ_i` exists only for those flows. This dual is for the fluid LP exactly as written; a changed primal row requires a newly derived dual.

**Interpretation:** `π_k` is the marginal value of relaxing PRB `k` availability; `β_i` is the marginal value of relaxing UE `i`'s available-data cap; `δ_i` is the marginal value of relaxing its per-UE resource cap. `μ_i` is the shadow price of tightening the soft QoS target: under a stable optimal basis, increasing `g_i` by one bit reduces the primal optimal objective by approximately `μ_i`. The units depend on the chosen objective scaling. Use complementary slackness and sensitivity runs to interpret these prices; do not infer a physical monetary price without specifying the objective and units.

### 14.3 Structural results

- With only resource exclusivity and a linear additive objective, each resource is assigned independently to the UE with the highest weighted rate. This is the Max-CQI/maximum-weight special case.
- With unit-sized PRB variables, resource exclusivity and integral per-UE PRB-count caps, the pure bipartite b-matching/transportation constraint matrix is totally unimodular; an LP optimum exists at an integral extreme point.
- This TU result does **not** automatically transfer to the 13-RBG model if the per-UE cap is measured in PRBs: the final RBG has 3 PRBs while the others have 4, so a constraint `Σ_g p_g x_ig≤K_i^max` introduces coefficients 3 and 4 rather than a unit incidence row. Do not claim LP integrality for that weighted RBG-cap model without a separate proof. A cap on the *number of RBGs* is a different model and does retain the simple b-matching structure.
- Adding general rate-weighted QoS, queue and cross-resource coupling constraints can also remove the integrality guarantee. Do not claim that every added constraint destroys total unimodularity; demonstrate the matrix structure for the actual formulation.

## 15. MILP Formulations

### 15.1 MILP-A — additive per-PRB rates (idealized upper-bound model)

Use PRB variables `x_ik∈{0,1}` or RBG variables `x_ig∈{0,1}`. For the RBG model, each RBG has its actual PRB count `p_g`, and its additive rate coefficient is `r_ig=Σ_{k∈g}r_ik`.

\[
\max\quad \sum_i\phi_iT_i-M_s\sum_{i\in GBR}s_i
\]

subject to

\[
\sum_i x_{ig}\leq1\quad\forall g,
\]

\[
T_i\leq\sum_g r_{ig}x_{ig}\quad\forall i,
\]

\[
T_i\leq B_i(t)=Q_i(t)+A_i(t)\quad\forall i,
\]

\[
T_i+s_i\geq g_i(t)\quad\forall i\in GBR,
\]

\[
\sum_g p_gx_{ig}\leq K_i^{max}\quad\forall i\quad\text{(optional)},
\]

with `x_ig` binary and `T_i,s_i≥0`.

`g_i(t)` is the soft per-slot target generated by the deficit-aware QoS controller in §10.4. It is not `GFBR_i × T_slot` interpreted as a hard standardized per-slot guarantee. The actual GFBR requirement is measured over the 2000 ms averaging window. Because the RBG sizes are unequal, the optional PRB-weighted per-UE cap `Σ_g p_g x_ig≤K_i^max` is not the pure unit-coefficient b-matching cap; do not assume the LP relaxation is integral.

MILP-A is linear because the `r_ig` values are precomputed constants. It assumes each PRB can contribute its own independent rate coefficient. This relaxes the single-MCS-per-PDSCH constraint and should be reported as an idealized bound, not the NR-faithful main model.

### 15.2 MILP-B — one MCS per UE per scheduled PDSCH

Let `z_im∈{0,1}` indicate that UE `i` uses MCS `m`, and `x_ig∈{0,1}` assign RBG `g`. Define:

\[
n_i=\sum_gp_gx_{ig},\qquad \sum_mz_{im}\leq1.
\]

For each UE/RBG/MCS, precompute `a_ig^m=1` only when the conservative channel rule says that every PRB in RBG `g` supports MCS `m` at its calibrated threshold. Then:

\[
x_{ig}\leq\sum_ma_{ig}^mz_{im}.
\]

Ensure that MCS is selected if and only if the UE receives at least one RBG, for example:

\[
\sum_gx_{ig}\leq |G|\sum_mz_{im},\qquad
\sum_mz_{im}\leq\sum_gx_{ig}.
\]

Linearize `w_im=n_i z_im` using:

\[
w_{im}\leq N_{PRB}z_{im},\quad w_{im}\leq n_i,
\]

\[
w_{im}\geq n_i-N_{PRB}(1-z_{im}),\quad w_{im}\geq0.
\]

Approximate capacity by:

\[
T_i\leq\sum_m b_mw_{im},
\]

and retain the queue cap and service-target constraint from MILP-A. Here `b_m` is an approximate bits-per-PRB coefficient computed from the selected MCS table and the explicit RE configuration. Exact NR TBS is calculated after optimization for performance evaluation.

**Interpretation and limitation:** MILP-B enforces one MCS for the UE's scheduled PDSCH and uses a conservative minimum-PRB-SINR rule. It is more NR-faithful than MILP-A but still does not reproduce full CSI reporting, effective-SINR mapping, link adaptation, TBS quantization and HARQ. State this limitation every time MILP-B is described.

### 15.3 Complexity and solver reporting

For each formulation report variable count, constraint count, binary count, presolve statistics, solver status, incumbent objective, best bound, MIP gap, runtime and node count. Do not claim a universal Gurobi size limit. The applicable model-size limit depends on the actual licence and product version; verify the licence before scaling the experiment.

## 16. Multi-Objective Formulation

Objectives: f₁ = Σ T_i (throughput), f₂ = fairness, f₃ = QoS satisfaction (−Σ s_i/(g_i+ε) over active GBR flows, with a small declared `ε>0`), f₄ = PRB-weighted utilization (`Σ_iΣ_g p_gx_ig / Σ_g p_g` over available RBGs).

| Method | Suitability |
|---|---|
| **Weighted sum** | Simple; finds only convex-frontier points; use for baseline sweeps |
| **ε-constraint** | **Recommended** for Pareto frontier (e.g., maximise throughput s.t. min-user throughput ≥ ε or QoS shortfall ≤ ε); recovers non-convex points; each solve is a MILP |
| **Lexicographic/hierarchical** | **Recommended for QoS:** 1) minimise GBR shortfall, 2) maximise utility, 3) tie-break (Gurobi supports hierarchical objectives; its multi-objective feature requires linear objectives) |
| Pareto analysis | Report the frontier of (throughput, fairness) |

**Fairness options**

| Option | Formulation | Pros | Cons |
|---|---|---|---|
| **Max-min** | max t s.t. T_i ≥ t (epigraph; linear) | Linear, strict fairness | Throughput-hostile to cell-edge UEs; dominated by worst user |
| **Proportional fairness (PWL)** | max Σ u_i with `u_i` represented by a piecewise-linear **under-estimator** of `ln(T_i+ε)` using secant/chord segments and SOS2 adjacency (or a validated concave PWL general constraint) | Matches PF utility; linear/MILP-compatible after the chosen PWL representation | Approximation error; choose and report breakpoints/scale |
| **Weighted sum with weights ∝ 1/w̄_i** | per-slot weights from EWMA | Equivalent to slot-level PF in the linearised sense | Myopic |
| Linear proxies | e.g., bound T_i ≥ α·mean T | Linear | α is arbitrary |
| **Jain's index** J = (ΣT_i)²/(N ΣT_i²) | non-linear (ratio of quadratics); J ≥ J₀ ⇔ (ΣT_i)² ≥ J₀ N ΣT_i² (a **quadratic** constraint, MIQCP not MILP) | Standard metric | Not linear; **use for evaluation**, optionally as an MIQCP constraint in a *separate, labelled* study |

## 17. Queueing Model

### 17.1 Slot-based packet queues

Use a discrete-time queue as the primary delay model:

\[
Q_i(t+1)=\max\{Q_i(t)+A_i(t)-T_i(t),0\}.
\]

Track packet arrival timestamps so that packet delay is calculated as departure time minus arrival time. A packet is PDB-expired when its measured delay exceeds the applicable 5G-AN PDB. If the simulator uses packet-level TBS, account for packet segmentation, padding and the order in which queued packets are served.

### 17.2 GFBR service-deficit state

For each backlogged GBR flow, update the service deficit using the offered GFBR quota:

\[
D_i(t+1)=\max\{0,D_i(t)+\min(GFBR_iT_s,Q_i(t)+A_i(t))-T_i(t)\}.
\]

Initialize `D_i=0` at the start of each aligned 2000 ms accounting window in the baseline experiment. This is an online control state for prioritizing under-served flows, not a substitute for evaluating the standardized averaging window. At the end of every complete 2000 ms window, calculate offered bits, delivered bits and GFBR compliance directly.

### 17.3 Analytical queueing baselines

- M/M/1 may be used as a low-load analytical sanity check: `ρ=λ/μ`, `W=1/(μ−λ)`, stable only for `ρ<1`.
- M/D/1 or M/G/1 may be more suitable for deterministic or general packet-size assumptions. State all arrival/service assumptions before comparing formulas.
- The slot-based queue remains the primary delay result because radio service is time-varying, slot-synchronous and correlated. M/M/1 is not a replacement for the packet simulation.

### 17.4 Queue-aware scheduler baselines

Use `Q_i(t)r_ig` for a max-weight comparator and delay-aware weights such as M-LWDF only after defining the HOL delay and average-throughput state. The LP/MILP may use the queue/deficit state as a fixed coefficient for each slot, preserving linearity. Do not place a nonlinear queueing distribution inside the MILP unless a separate approximation is explicitly developed.

## 18. Genetic Algorithm

### 18.1 Literature-derived design elements

Lima et al. (2007), in an accessible full-text OFDMA downlink paper, use an integer chromosome of length equal to the number of subcarriers; each gene identifies the UE assigned to that subcarrier. Their objective maximizes the number of UEs meeting a minimum rate, and their fitness adds normalized total rate as a tie-breaker. In compact form, the paper's fitness is `F=Σ_j U(R_j−R_req)+R_total/R_max`, where `U` is the unit-step satisfaction indicator. Their reported settings are population 200, 800 generations, one-cut-point crossover, mutation rate 10%, and elitism. Their simulation uses 150 subcarriers, 2 GHz, 15 kHz subcarrier spacing, static uniformly distributed UEs, a 256 kbps user-rate requirement and 20 independent snapshots. These values are **not** 5G NR parameter values.

Aydin et al. (2013) confirm that GA and SA were applied to LTE downlink resource scheduling and report near-optimal performance with lower complexity than exact optimization. The accessible record does not expose enough numeric implementation detail to attribute a particular population, crossover probability or mutation probability to that paper.

### 18.2 Adaptation to this 5G NR RBG problem

Use an integer chromosome:

\[
g=(g_1,\ldots,g_{|G|}),\qquad g_j\in\{0,1,\ldots,N\},
\]

where `g_j=0` means RBG `j` is idle and `g_j=i` means it is assigned to UE `i`. This preserves RBG exclusivity by construction. The chromosome length is 13 in the baseline. The final three-PRB RBG is evaluated using its actual size. If MILP-B is being optimized, derive the UE's feasible single MCS from the set of assigned PRBs using the same conservative threshold rule; do not let GA and MILP use different link-adaptation assumptions.

Use the same objective and QoS service-target definition as the exact model. A separate QoS-first experiment may use a lexicographic fitness that first maximizes the number of GBR flows meeting the current service target and then maximizes weighted throughput, inspired by Lima et al. Do not compare that variant to a MILP with a different objective and call the result an algorithm-only comparison.

### 18.3 Operators and parameter provenance

| Element | Starting design | Provenance |
|---|---|---|
| Encoding | Integer owner per RBG; 0 denotes idle | Adaptation of Lima et al.'s per-subcarrier integer owner chromosome [A] |
| Initial population | Random feasible assignments; add an optional 20–30% seeded arm using RR/PF/Max-CQI/QoS-greedy solutions | [A]; seeding is an ablation, not attributed to Lima et al. |
| Selection | Fitness-proportionate selection after a non-negative fitness transformation; alternatively rank selection if scalar fitness can be negative | Lima et al. use probabilities proportional to fitness; rank transform is [A] |
| Crossover | One-point crossover | Lima et al. report one cut point |
| Mutation | Randomly reassign a gene to another UE or idle state | Lima et al. use random gene mutation; the exact per-gene/per-chromosome interpretation of their 10% setting is not fully specified in the accessible text |
| Replacement / elitism | Keep the best current individual and select the best `q−1` offspring for the next population | Lima et al. describe this replacement rule explicitly |
| Population size | 200 initial candidate | Lima et al. reported 200; retune for 13 RBGs |
| Generations | 800 initial candidate | Lima et al. reported 800; retune for 13 RBGs |
| Mutation rate | 10% as a candidate setting; define clearly in code whether it is per chromosome or per gene | Reported by Lima et al.; operational interpretation must be documented |
| Stopping | Generation limit, stagnation limit or equal wall-clock budget | [A] |

The literature values are a reproducible starting point, not an assertion that population 200 and 800 generations are optimal for a 13-RBG problem. Tune on a disjoint validation-seed set. Report sensitivity to population size, generation count, mutation rate and seeded initialization.

### 18.4 Feasibility and fairness of comparison

- Every chromosome must satisfy one-owner-per-RBG by construction.
- The decoder computes the same `T_i`, queue cap, service shortfall and objective used by MILP-A or MILP-B.
- Do not hide infeasibility with arbitrary penalties. Either use a documented repair operator or use the same explicit shortfall variable/penalty as the MILP objective.
- Run the GA on the same channel, traffic and queue snapshots as Gurobi.
- Compare both equal objective-evaluation budgets and equal wall-clock budgets.
- Report the best, median and distribution of GA outcomes across independent seeds, not only the best run.

## 19. Simulated Annealing

### 19.1 Literature basis

Aydin et al. (2011, 2013) apply SA to LTE downlink resource scheduling and report reduced computational complexity with near-optimal solutions. Kwan, Aydin and Leung (2012) provide an accessible full-text mobile-scheduling chapter whose proposed method is Evolutionary Simulated Annealing (ESA), a population-based wrapper around an SA operator. Its SA operator uses a geometric temperature sequence:

\[
T_k=T_0\theta^{k-1},\qquad 0<\theta<1,
\]

and a fixed number of candidate moves at each temperature (the chapter sets the inner iteration count to the number of users in its ESA design). The chapter notes that cooling and search parameters require experimental determination. Its worked application is HSDPA, not NR OFDMA. The project uses a **single-solution SA**, not the full ESA population wrapper, and adapts the temperature schedule and Metropolis acceptance principle while redesigning the candidate move for RBG assignment.

### 19.2 NR RBG solution and neighbourhood

Use the same owner vector as GA:

\[
g=(g_1,\ldots,g_{13}),\qquad g_j\in\{0,1,\ldots,N\}.
\]

A neighbour is generated by one of the following moves:

1. Reassign one RBG from its current owner to another UE or to idle.
2. Swap the owners of two RBGs.
3. Move one RBG from a UE with surplus service to a UE with a positive QoS deficit.

The third move is a QoS-aware adaptation [A]. It must not use future arrivals or future channel states. The objective/energy is the negative of the same scalar objective used by the corresponding MILP, including the same queue caps and service-target shortfall penalty.

### 19.3 Acceptance and cooling

For a minimization energy `E`, accept an improving move (`ΔE≤0`) and accept a worsening move with probability:

\[
P(accept)=\exp(-\Delta E/T),\qquad \Delta E>0.
\]

Use geometric cooling:

\[
T_{k+1}=\theta T_k.
\]

The Metropolis acceptance rule and geometric cooling are standard SA mechanics and are consistent with the accessible mobile-scheduling chapter. The following are project calibration choices, not values copied from Aydin et al.:

| Element | Initial experimental treatment | Status |
|---|---|---|
| Initial temperature `T_0` | Set from sampled worsening moves so the initial acceptance rate is in a declared target band, e.g. 0.7–0.8 | [C] |
| Cooling factor `θ` | Test a small grid such as 0.90, 0.95 and 0.98 | [C] |
| Moves per temperature | Start with `|G|` proposals per temperature | [A] |
| Final temperature | Stop when the worsening-move acceptance rate is very low or after a fixed temperature-level budget | [A] |
| Restart | Optional multi-start with the same wall-clock budget | [A] |

For reproducibility, log the initial solution, random seed, every temperature level, accepted/improving/worsening moves, best energy and runtime. Do not describe the numerical values in the table as the Aydin paper's settings.

### 19.4 Comparison protocol

GA, SA and Gurobi must optimize the same model objective and use the same per-slot channel/queue state. Report solution quality against the exact optimum on small instances, best bound and MIP gap where Gurobi terminates early, and quality/runtime curves under equal wall-clock budgets. A heuristic's best-of-many-run result must not be compared with a single solver run without also reporting the distribution and compute budget.

## 20. Assignment, Transportation, Hungarian, Game Theory

- **Transportation / b-matching (core, syllabus-aligned).** Use the **PRB-level** unit-resource formulation for the clean transportation/b-matching result: each PRB is assigned to at most one UE, and each UE has an integral PRB-count cap. With only these incidence constraints, the matrix is totally unimodular and the LP relaxation has an integral optimum. This is the exact bridge between the assignment/transportation syllabus topic and the simplified NR resource model.
- **Unequal-size RBG caution.** The implementable RBG model has 12 four-PRB groups and one three-PRB group. If a UE cap is written in PRBs as `Σ_g p_gx_ig≤K_i`, the coefficients are 4 and 3, so the simple transportation/TU argument no longer applies. A cap on the number of RBGs is a different restriction and should not be described as a PRB cap.
- **Hungarian method (optional micro-experiment).** Valid for a one-to-one matching subproblem in which each UE receives at most one RBG and each RBG is assigned to at most one UE (for example, 13 RBGs and at most 13 scheduled UEs, with dummy nodes if needed). Maximize `Σ_iΣ_g r_ig x_ig` subject to row/column matching constraints. Use the actual RBG-specific rate, including the 3-PRB final group. It is not a solver for general multi-RBG-per-UE scheduling.
- **Game theory: exclude from core.** Meaningful only for multi-cell interference coordination, spectrum sharing or distributed/competing BSs [M, literature to cite]; the single-cell central scheduler has no strategic competing player. Optional extension: two-cell power/RBG coordination game.
- **Network planning: exclude** (no network design variables).

# PART IV — ALGORITHMS AND BASELINES

## 21. Exact Optimisation (Gurobi)

Solve per slot (rolling) or per window (fluid LP). Report **Status, ObjVal, best feasible solution (incumbent), ObjBound, MIPGap, Runtime** (and node count) for every solve. Initial setting: `MIPGap=10^-4`, the default relative MIP gap in the current Gurobi Parameter Reference [V]. The relative gap is `|ObjBound−ObjVal|/|ObjVal|`; verify the default against the installed Gurobi version and record any override. Use an equal-wall-time arm (e.g., 5 s/slot) to compare with heuristics, and an optimal-to-zero-gap arm on small instances. The 5 s/slot example is an offline research compute budget, not a real-time NR scheduling claim. **Solver optimality proves only mathematical optimality of the *model***, not physical realism; note rate-model mismatch (linear b_m·n vs TBS quantisation).

## 22. Baseline Schedulers

| Scheduler | Original reference | Decision rule (per scheduling unit g, slot t) | Implementation | Favours |
|---|---|---|---|---|
| **Round Robin** | classic; see Capozzi et al. survey [V] | Rotate UE priority and assign available RBGs to keep cumulative assigned PRB counts as equal as possible | PRB-weighted equal share; rotate start index per slot | Resource fairness, ignores channel |
| **Max-CQI / Max-rate** | max-rate/opportunistic; Wong et al. 1999 [M], Rhee & Cioffi 2000 [M]; in LTE [V survey] | For each RBG `g`, choose `i*(g)=argmax_i r_ig(t)` (equivalently max per-PRB efficiency within that same RBG) | Per RBG | Throughput, can starve cell-edge UEs |
| **Proportional Fair** | Jalali, Padovani, Pankaj 2000 [M]; theory Kelly, Maulloo, Tan 1998 [M]; LTE PF: Kwan et al. 2009 [V] | For each RBG `g`, choose `i*(g)=argmax_i r_ig(t)/w̄_i(t)`; update `w̄_i` once at slot end using total slot service `T_i(t)` | Use pre-slot EWMA for all RBG decisions; update after allocation; tune the EWMA horizon (initial sweep 100–1000 slots [A/C]) | Log-utility/balance |
| *Additional:* **M-LWDF** | Andrews et al. 2001 [M] | `argmax_i a_i·W_i(t)·r_ig/w̄_i` | Delay-aware per-RBG | Delay-sensitive |
| *Additional:* **Max-weight** | Tassiulas–Ephremides 1992 [M] | `argmax_i Q_i(t) r_ig(t)` | Queue-aware per-RBG | Stability |
| *Additional:* **QoS-aware PF (GBR-priority)** | Capozzi et al. [V] categories | serve GBR deficits first, PF for the rest | | QoS satisfaction |

All baselines run on *identical* channel traces, arrivals, queue states, CQI info and unit availability (common random numbers). For Round Robin, assign indivisible RBGs greedily to the UE with the lowest cumulative PRB count, using cyclic tie-breaking. For PF, calculate all RBG scores from the same pre-slot EWMA state and update the EWMA once after the slot. Any other deviation from the classical rule is logged.

---

# PART V — EXPERIMENTAL METHODOLOGY

## 23. Experimental Design

### 23.1 System and workload experiments

| Parameter | Initial design | Status |
|---|---|---|
| Simulation duration | Pilot: 10,000 slots. Final performance run: begin with at least 100,000 measurement slots (50 s) after warm-up, then extend until key confidence intervals stabilize | [A]/[C] |
| Warm-up | At least 4,000 slots (2 s) for GBR-window state initialization; test sensitivity to longer warm-up | [A]/[C] |
| GBR evaluation window | 2,000 ms = 4,000 slots for selected standardized GBR profiles | TS 23.501 |
| Replications | 30 independent UE-drop/channel/traffic seeds as an initial statistical design | [A]; increase if confidence intervals remain wide |
| UEs | 10, 20 baseline, 30, 40, 60 | [A] |
| Class mix | 20% voice, 20% gaming, 30% buffered video, 30% best effort; also test skewed mixes | [A] |
| Load | 30–110% of estimated cell capacity; define offered load from generated payload, not only mean CQI | [A] |
| Channel scenarios | UMa baseline; UMi sensitivity; LOS-rich and cell-edge-heavy placement | [A] |
| PRB availability | 51, 40, 24 PRBs (13, 10, 6 RBGs respectively; fix the exact RBG masks in advance) | [A] |
| Granularity | PRB idealized bound vs RBG type-0 configuration 1 | [A] |
| Rate model | MILP-A additive vs MILP-B single-MCS approximation; exact TBS in evaluation | [A] |
| Interference | Six-neighbour full-load baseline; interference-off ablation | [A] |
| HARQ | First-transmission baseline; separate HARQ sensitivity experiment with explicit assumptions | [A]/[C] |
| Gurobi | Exact optimality on small instances; equal wall-clock time-limit arm on larger instances | [A] |
| GA/SA | Tune on disjoint validation seeds; freeze settings before test seeds | [A] |

### 23.2 Fair comparison rules

- All algorithms see identical channel traces, arrivals, queue states and available resources (common random numbers).
- No scheduler may use future channel or traffic information.
- Tune GA/SA and baseline parameters on a validation seed set; report results on held-out test seeds.
- Compare at equal wall-clock budgets and, separately, equal objective-evaluation budgets.
- Report paired mean differences and 95% confidence intervals across seeds. For heavy-tailed delay and packet loss, also report medians, quantiles and suitable bootstrap intervals.
- Use identical objective, queue cap, QoS deficit state and rate coefficients when comparing algorithms. Any objective variant must be identified as a separate experiment.

### 23.3 Reliability experiment: separate from throughput simulation

A system-level run with a few seconds of traffic cannot substantiate very small PER targets. If zero packet errors are observed in `n` independent trials, the approximate one-sided 95% upper confidence bound is `3/n` (rule of three). Thus, to support a target `p` with zero observed errors, approximately:

\[
n\geq\frac{-\ln(0.05)}{p}\approx\frac{3}{p}
\]

independent packet trials are needed.

| Target probability | Approximate independent packet trials with zero errors for 95% upper bound |
|---:|---:|
| 10^-2 | 300 |
| 10^-3 | 3,000 |
| 10^-4 | 30,000 |
| 10^-5 | 300,000 |
| 10^-6 | 3,000,000 |

These are approximate sample-size requirements, not guarantees. If errors occur, calculate an exact binomial confidence interval (for example, Clopper–Pearson). Fading and packet outcomes may be correlated, so independent packet count can overstate effective sample size; use independent channel blocks/seeds and block-based uncertainty estimates.

Run reliability in two stages:

1. **Link-level BLER curves:** for each MCS and selected channel/receiver, obtain BLER versus SINR. This supplies the SINR thresholds/effective-SINR mapping used by link adaptation.
2. **Packet-level residual PER:** simulate the declared HARQ/RLC abstraction, retransmissions, combining and deadlines. Count radio decode failures, retransmission exhaustion, congestion drops and PDB expiry separately. Report the 5QI PER comparison only when the measurement point and loss definition match the QoS-flow PER definition being claimed.

For 5QI 4, whose standardized PER is 10^-6, do not claim target compliance from a short system-level run or from using CQI Table 3. If the required sample count is infeasible, report the measured BLER/PER proxy and confidence bound and explicitly state that the 10^-6 target was not statistically demonstrated.

### 23.4 Sensitivity and ablation studies

Vary offered load, UE count, traffic mix, GFBR/MFBR, available PRBs, BWP alignment/RBG size, PDSCH overhead, CSI age, SINR-to-CQI calibration, channel model, shadowing, interference, HARQ assumptions, deficit weight, GA/SA parameters and the MILP time limit. Include a fidelity ablation for (i) noise-only versus six-cell interference, (ii) PRB versus RBG granularity, (iii) additive versus single-MCS rate, and (iv) raw rate approximation versus exact TBS evaluation.

## 24. Metrics

| # | Metric | Definition / reporting rule |
|---|---|---|
| 1 | Aggregate goodput | Total successfully delivered payload bits / measurement time; state whether this is first-transmission expected goodput or packet-level post-HARQ goodput |
| 2 | Per-flow throughput | Delivered payload per QoS flow; report distribution and 5th percentile |
| 3 | Spectral efficiency | Aggregate goodput / occupied bandwidth; report both 18.36 MHz occupied PRB bandwidth and 20 MHz channel bandwidth as separate denominators |
| 4 | Jain's fairness index | `J=(Σ_i R_i)^2/(N Σ_i R_i^2)`; evaluation metric, not a linear MILP objective |
| 5 | GFBR compliance | Fraction of eligible, sufficiently backlogged 2000 ms windows for which delivered bits ≥ GFBR × window duration |
| 6 | PDB compliance | Fraction of packets meeting the applicable 5G-AN PDB; report 95th/99th percentile delay and the 98% criterion where applicable |
| 7 | PER | Packet error/loss rate at a clearly stated measurement point; do not count PDB expiry as PER where TS 23.501 says it is excluded |
| 8 | First-transmission BLER | Failed first transport-block decodes / first transmissions |
| 9 | Residual error after HARQ | Failed PDUs after the declared retransmission process / PDUs transmitted |
| 10 | Deadline-expiry ratio | Packets whose measured delay exceeds the 5G-AN PDB / packets offered |
| 11 | Queue length | Time-average queue bits and packet count |
| 12 | Resource utilization | Assigned PRBs or RBGs / available PRBs or RBGs; use PRB-weighted utilization for unequal RBG sizes |
| 13 | Runtime | Wall-clock per scheduling decision and total simulation runtime |
| 14 | Optimality gap | Gurobi MIP gap for MILP; heuristic gap relative to proven optimum on small instances, or relative to best known bound when optimum is not proven |

Do not combine GFBR, PDB compliance and PER into one binary “QoS satisfied” metric without also reporting the individual components. A composite service-satisfaction score may be added as a secondary metric if its definition and weights are stated in advance.

**Expected limitations:** single-layer SISO, no MU-MIMO, static full-load neighbour interference, ideal or explicitly aged CSI, simplified HARQ/RLC, no mobility/handover, and linearized capacity in the optimizer. Results are relative comparisons under a controlled simulation model, not predictions of deployed-network performance and not a claim of full 3GPP conformance.

**Software reference:** [Gurobi Optimizer Parameter Reference: MIPGap](https://docs.gurobi.com/projects/optimizer/en/current/reference/parameters.html#parameter-MIPGap); [Gurobi multi-objective modelling](https://docs.gurobi.com/projects/optimizer/en/current/concepts/modeling/objectives.html).

**Reproducibility:** pin specification versions and file hashes; record channel/traffic seeds, Python/library versions, Gurobi version/licence type, all GA/SA parameters, and solver settings. Archive each model's row/column counts, status, incumbent, bound, gap and runtime.

# PART VI — RESEARCH ASSESSMENT

| Question | Answer |
|---|---|
| **Standardized** | NR numerology, PRB definition, bandwidth configuration, RBG allocation rules, CQI/MCS tables and TBS procedure; standardized 5QI characteristics, static CN-PDB notes and default averaging windows; UMa propagation/channel-model procedures |
| **From literature** | OFDMA/LTE optimization-based scheduling; same-MCS-per-user scheduling; a published integer-chromosome GA for OFDMA; GA/SA use for LTE downlink scheduling; geometric cooling and temperature-level search in a mobile-scheduling SA treatment |
| **Modelling assumptions** | Hexagonal layout and ISD, BS power and antenna gains, UE NF and placement, static neighbour loading, simplified UMa+TDL hybrid, control-region and DM-RS configuration, traffic generators, GFBR/MFBR values, online deficit controller, HARQ abstraction |
| **Calibration required** | SINR-to-CQI/MCS mapping, link-level BLER curves, effective-SINR/EESM parameters if used, traffic parameters, GA/SA tuning, confidence intervals for delay/PER |
| **Our contribution** | Release-18-parameterized comparative benchmark; mathematical characterization of easy assignment cases versus coupled MILP cases; model-fidelity ablation; complete LP dual-price interpretation; fair compute-matched exact/heuristic comparison |
| **Simplifications** | Single layer/SISO, no MU-MIMO, central-cell-only scheduling, static full-load interference, simplified CSI, linearized capacity inside MILP, slot-level scheduling |
| **Cannot be claimed** | Full 3GPP conformance; real-time feasibility; deployed-network absolute throughput; 5QI PER compliance from PRB allocation alone; GA/SA superiority before experiments |
| **Future work** | Full UMa spatial channel model, multi-layer/MU-MIMO, HARQ-aware joint scheduling, mini-slot URLLC, power control, multi-cell coordination/game theory, RL schedulers and contiguous type-1 allocation |

---

# 25. Immediate Action Items Before Coding

1. Download and archive the exact Release 18 versions listed in §5.1; record file hashes and verify the selected DM-RS configuration against TS 38.211/38.214.
2. Implement and unit-test the dBm-to-mW conversion and six-neighbour interference sum before generating any SINR or CQI data.
3. Implement the exact RBG grouping for the configured BWP start and 51-PRB size; verify 12 four-PRB groups plus one three-PRB group.
4. Implement the PDSCH RE count from the configured symbol allocation, DM-RS and `xOverhead`; unit-test exact TBS using TS 38.214 §5.1.3.2.
5. Select or generate link-level BLER curves and calibrate the SINR-to-CQI/MCS mapping. Until then, mark thresholds as provisional.
6. Configure GFBR/MFBR per flow, implement the 2000 ms service accounting and deficit state, and verify 5G-AN PDB calculations from TS 23.501 Table 5.7.4-1 notes.
7. Implement MILP-A and MILP-B with the same queue cap, service target, objective and channel inputs; derive/validate the LP dual from the exact primal row senses.
8. Implement GA using Lima et al.'s documented integer encoding/operators/starting parameters, and SA using the documented Metropolis/geometric-cooling structure. Tune only on validation seeds.
9. Create a separate packet reliability experiment. Do not claim 10^-6 PER validation without an adequate sample size and confidence interval.
10. Check the actual Gurobi licence, then set final user count and solver time limits.

# Bibliography

## A. Bibliographic records inspected [V; full-text status is stated per entry]

1. R. Kwan, C. Leung, J. Zhang, "Multiuser Scheduling on the Downlink of an LTE Cellular System," *Research Letters in Communications* (Hindawi), vol. 2008, art. 323048, 2008. DOI: [10.1155/2008/323048](https://doi.org/10.1155/2008/323048).
2. R. Kwan, C. Leung, J. Zhang, "Proportional Fair Multiuser Scheduling in LTE," *IEEE Signal Processing Letters*, vol. 16, no. 6, pp. 461–464, 2009. DOI: [10.1109/LSP.2009.2016449](https://doi.org/10.1109/LSP.2009.2016449).
3. M. E. Aydin, R. Kwan, J. Y. Wu, J. Zhang, "Multiuser scheduling on the LTE downlink with simulated annealing," *IEEE VTC2011-Spring*, Budapest, 2011, pp. 1–5. DOI: [10.1109/VETECS.2011.5956238](https://doi.org/10.1109/VETECS.2011.5956238).
4. M. E. Aydin, R. Kwan, J. Wu, "Multiuser scheduling on the LTE downlink with meta-heuristic approaches," *Physical Communication*, vol. 9, pp. 257–265, 2013 (online 2012). DOI: [10.1016/j.phycom.2012.01.004](https://doi.org/10.1016/j.phycom.2012.01.004).
5. Y. Yu, W. Zhou, "Resource Allocation for OFDMA System Based on Genetic Algorithm," *2007 International Workshop on Cross Layer Design*. DOI: [10.1109/IWCLD.2007.4379039](https://doi.org/10.1109/IWCLD.2007.4379039).
6. Y. B. Reddy, M. Naraghi-Pour, "Genetic algorithm approach for adaptive power and subcarrier allocation in multi-user OFDM systems," *Proc. SPIE 6560* (Intelligent Computing: Theory and Applications V), 65600K, 2007. DOI: [10.1117/12.717940](https://doi.org/10.1117/12.717940).
7. J. Fan, Q. Yin, G. Y. Li, B. Peng, X. Zhu, "Adaptive block-level resource allocation in OFDMA networks," *IEEE Trans. Wireless Commun.*, vol. 10, no. 11, pp. 3966–3972, Nov. 2011. (Article no. 6030132; DOI to be confirmed on IEEE Xplore. The conference precursor: ICCCN 2011, DOI 10.1109/ICCCN.2011.6005742.)
8. F. Capozzi, G. Piro, L. A. Grieco, G. Boggia, P. Camarda, "Downlink Packet Scheduling in LTE Cellular Networks: Key Design Issues and a Survey," *IEEE Commun. Surveys Tuts.*, vol. 15, no. 2, pp. 678–700, 2013. DOI: [10.1109/SURV.2012.060912.00100](https://doi.org/10.1109/SURV.2012.060912.00100).
9. G. Pocovi, K. I. Pedersen, P. Mogensen, "Joint Link Adaptation and Scheduling for 5G Ultra-Reliable Low-Latency Communications," *IEEE Access*, vol. 6, pp. 28912–28922, 2018. DOI: [10.1109/ACCESS.2018.2838585](https://doi.org/10.1109/ACCESS.2018.2838585).
10. A. Karimi, K. I. Pedersen, N. H. Mahmood, G. Berardinelli, P. Mogensen, "On the Multiplexing of Data and Metadata for Ultra-Reliable Low-Latency Communications in 5G," *IEEE Trans. Veh. Technol.*, vol. 69, no. 10, pp. 12136–12147, 2020. DOI: [10.1109/TVT.2020.3013391](https://doi.org/10.1109/TVT.2020.3013391).
11. A. Karimi, K. I. Pedersen, N. H. Mahmood, G. A. Pocovi, P. Mogensen, "Efficient Low Complexity Packet Scheduling Algorithm for Mixed URLLC and eMBB Traffic in 5G," *IEEE VTC2019-Spring*, 2019. DOI: [10.1109/VTCSpring.2019.8746407](https://doi.org/10.1109/VTCSpring.2019.8746407).
12. A. Anand, G. de Veciana, S. Shakkottai, "Joint Scheduling of URLLC and eMBB Traffic in 5G Wireless Networks," *IEEE/ACM Trans. Netw.*, vol. 28, no. 2, pp. 477–490, 2020. DOI: [10.1109/TNET.2020.2968373](https://doi.org/10.1109/TNET.2020.2968373).
13. Z. Shen, J. G. Andrews, B. L. Evans, "Adaptive resource allocation in multiuser OFDM systems with proportional rate constraints," *IEEE Trans. Wireless Commun.*, vol. 4, no. 6, pp. 2726–2737, Nov. 2005. DOI: [10.1109/TWC.2005.858010](https://doi.org/10.1109/TWC.2005.858010).
14. B. Özbek, D. Le Ruyet, "Sum-rate maximized adaptive subcarrier and bit allocation for multiuser OFDM systems with genetic algorithm" (IEEE conference; institutional repository record at [Izmir Institute of Technology](https://gcris.iyte.edu.tr/handle/11147/10066)) — venue/DOI still to be confirmed.
15. F. R. M. Lima, R. A. de Oliveira Neto, R. B. dos Santos, W. C. Freitas Jr., and F. R. P. Cavalcanti, "Radio Resource Allocator for OFDMA Wireless Systems Based on Genetic Algorithm," XXV Simpósio Brasileiro de Telecomunicações, 2007. DOI: [10.14209/sbrt.2007.31288](https://doi.org/10.14209/sbrt.2007.31288). Full text inspected for chromosome, fitness, operators and reported GA parameters.
16. R. Kwan, M. E. Aydin, and C. Leung, "Simulated Annealing and Multiuser Scheduling in Mobile Communication Networks," in *Simulated Annealing – Single and Multiple Objective Problems*, 2012, pp. 113–130. DOI: [10.5772/45869](https://doi.org/10.5772/45869). Full text inspected for geometric cooling and temperature-level search; worked system is HSDPA, so the move structure is adapted rather than copied.

## B. Candidate foundational references [M] — not cleared for final citation; verify bibliographic details before use

17. R. Jain, D. Chiu, W. Hawe, "A Quantitative Measure of Fairness and Discrimination for Resource Allocation in Shared Computer Systems," DEC Technical Report TR-301, 1984.
18. F. P. Kelly, A. K. Maulloo, D. K. H. Tan, "Rate control for communication networks: shadow prices, proportional fairness and stability," *J. Oper. Res. Soc.*, vol. 49, no. 3, pp. 237–252, 1998. DOI 10.1057/palgrave.jors.2600523.
19. A. Jalali, R. Padovani, R. Pankaj, "Data throughput of CDMA-HDR a high efficiency-high data rate personal communication wireless system," *IEEE VTC2000-Spring*, 2000. DOI 10.1109/VETECS.2000.851593.
20. C. Y. Wong, R. S. Cheng, K. B. Letaief, R. D. Murch, "Multiuser OFDM with adaptive subcarrier, bit, and power allocation," *IEEE J. Sel. Areas Commun.*, vol. 17, no. 10, pp. 1747–1758, 1999. DOI 10.1109/49.793310.
21. P. Viswanath, D. N. C. Tse, R. Laroia, "Opportunistic beamforming using dumb antennas," *IEEE Trans. Inf. Theory*, vol. 48, no. 6, pp. 1277–1294, 2002. DOI 10.1109/TIT.2002.1003822.
22. L. Tassiulas, A. Ephremides, "Stability properties of constrained queueing systems and scheduling policies for maximum throughput in multihop radio networks," *IEEE Trans. Autom. Control*, vol. 37, no. 12, pp. 1936–1948, 1992. DOI 10.1109/9.182479.
23. M. Andrews et al., "Providing quality of service over a shared wireless link," *IEEE Commun. Mag.*, vol. 39, no. 2, pp. 150–154, 2001. DOI 10.1109/35.900635.

## C. 3GPP and related standards (links)

- [ETSI TS 138 214 V18.11.0 (2026-09)](https://www.etsi.org/deliver/etsi_ts/138200_138299/138214/18.11.00_60/ts_138214v181100p.pdf)
- [ETSI TS 138 104 V18.15.0 (2026-09)](https://www.etsi.org/deliver/etsi_ts/138100_138199/138104/18.15.00_60/ts_138104v181500p.pdf)
- [ETSI TS 123 501 V18.12.0 (2026-01)](https://www.etsi.org/deliver/etsi_ts/123500_123599/123501/18.12.00_60/ts_123501v181200p.pdf)
- [ETSI TR 138 901 V18.1.0 (2026-02)](https://www.etsi.org/deliver/etsi_tr/138900_138999/138901/18.01.00_60/tr_138901v180100p.pdf)
- [3GPP TS 38.211 Release 18 DynaReport](https://www.3gpp.org/DynaReport/38211.htm)
- [3GPP TS 38.214 Release 18 DynaReport](https://www.3gpp.org/DynaReport/38214.htm)
- [3GPP TS 38.104 Release 18 DynaReport](https://www.3gpp.org/DynaReport/38104.htm)
- [3GPP TS 23.501 Release 18 DynaReport](https://www.3gpp.org/DynaReport/23501.htm)
- [3GPP TR 38.901 Release 18 DynaReport](https://www.3gpp.org/DynaReport/38901.htm)

The ETSI PDFs are the primary specification copies used for the cited Release 18 clauses and tables. Do not rely on third-party mirrors where the ETSI/3GPP copy is available.

## D. Matrix: Comparison of Literature (Task IV requirement)

| Paper | Scenario | Objective / constraints | Method and source-supported details | Limitations / relevance to this project |
|---|---|---|---|---|
| Kwan et al. 2008 | LTE downlink OFDMA | Sum-throughput scheduling | Optimization-based scheduler and lower-complexity alternative; bibliographic record and abstract verified | Pre-NR scheduling foundation; full mathematical details still to be extracted |
| Kwan et al. 2009 | LTE downlink | Proportional fairness | PF scheduling formulation and lower-complexity PF variant | Baseline PF reference; do not assume its exact update constants without full-text extraction |
| Aydin et al. 2011 | LTE downlink | Joint resource scheduling | SA applied to an earlier LTE optimization model; abstract/record verified | Source supports SA precedent, but exact temperature settings are not claimed here |
| Aydin et al. 2013 | LTE downlink | Near-optimal resource scheduling at reduced complexity | GA and SA compared against exact/greedy scheduling; accessible publisher record and article preview support the qualitative result | Source does not expose all numeric operator settings in the accessible text |
| Lima et al. 2007 | Single-cell OFDMA, 150 subcarriers, 2 GHz | Maximize number of UEs meeting rate requirement; aggregate rate tie-breaker | Full-text integer chromosome; proportional-fitness selection; one-point crossover; random mutation; elitism; population 200; 800 generations; 10% mutation rate | Full-text GA reference. Older OFDMA assumptions; parameters are starting points, not NR-optimal values |
| Kwan, Aydin & Leung 2012 | HSDPA multiuser scheduling | Throughput/resource allocation | Full-text SA treatment; geometric cooling `T_k=T_0 θ^(k−1)`, `0<θ<1`; multiple moves per temperature; parameters experimentally determined | Full-text SA reference for cooling/acceptance structure; HSDPA resource moves must be adapted to NR RBG assignment |
| Fan et al. 2011 | OFDMA/LTE | Block-level allocation and throughput | Same-MCS-per-user/block-level resource allocation | Supports single-MCS modelling issue; full mathematical adaptation still required |
| Shen et al. 2005 | Multiuser OFDM | Capacity with proportional-rate constraints | Binary subchannel assignment and proportional-rate constraints | Supports fairness-constrained allocation; pre-NR |
| Pocovi et al. 2018 | 5G URLLC/eMBB | Link adaptation and reliable low-latency scheduling | Joint link adaptation and scheduling | Supports reliability/link-adaptation motivation; not a direct validation of this MILP |
| Karimi et al. 2019/2020 | 5G URLLC/eMBB | Mixed-traffic scheduling and multiplexing | Low-complexity scheduling and data/metadata multiplexing | Relevant 5G context; use full text before making detailed algorithm claims |
| Anand et al. 2020 | 5G URLLC/eMBB | Joint scheduling and eMBB utility under URLLC constraints | Joint scheduling with puncturing-aware loss | Relevant for future mini-slot/URLLC extension |
| Capozzi et al. 2013 | LTE downlink | Survey of scheduling design | Scheduler taxonomy and QoS-aware scheduling review | Useful for baseline taxonomy, but LTE-era |
| Kelly et al. 1998 | Communication networks | Rate control and proportional fairness | Network utility and shadow-price interpretation | Mathematical foundation for PF/duality; not a radio-specific NR scheduler |
| Tassiulas & Ephremides 1992 | Constrained queueing networks | Stability and throughput | Max-weight scheduling theory | Queue-aware scheduling foundation |

**Evidence rule:** a paper's existence, title and abstract do not establish every equation or parameter in its full text. For papers not marked as full text inspected, retain only claims supported by the accessible bibliographic record or abstract. Extract the complete formulation before reproducing a paper's algorithm.
