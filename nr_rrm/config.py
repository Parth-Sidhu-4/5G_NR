"""System constants. Provenance tags follow the report (§0):
[V] verified against a source, [A] project assumption, [D] derived, [C] needs calibration, [M] from memory.
Every value here is copied from the report (section noted) or derived from reported values."""
from dataclasses import dataclass, field
import math

THERMAL_NOISE_DBM_HZ = -174.0   # [A] report §7
C_LIGHT = 3.0e8                 # [A] report §8.2 (c = 3.0e8 m/s)


@dataclass(frozen=True)
class NRConfig:
    # --- numerology (TS 38.211) ---
    scs_hz: float = 30e3
    n_sc_per_prb: int = 12
    symbols_per_slot: int = 14
    slot_s: float = 0.5e-3            # 1 ms / 2^mu [D]
    # --- carrier (report §6) ---
    channel_bw_hz: float = 20e6       # [A]
    n_prb: int = 51                   # TS 38.104 Table 5.3.2-1
    min_guard_band_hz: float = 805e3  # report §6 (TS 38.104 §5.3.3), taken from the report
    fc_ghz: float = 3.5               # [A]
    # --- topology (report §7) ---
    isd_m: float = 500.0              # [A]
    h_bs_m: float = 25.0              # [A]
    h_ut_m: float = 1.5               # [A]
    min_d2d_m: float = 10.0           # [A]
    n_interferers: int = 6            # [A]
    # --- power / noise (report §7) ---
    bs_total_dbm: float = 44.0        # [A]
    g_bs_dbi: float = 8.0             # [A]
    g_ue_dbi: float = 0.0             # [A]
    ue_nf_db: float = 9.0             # [A]
    # --- PDSCH RE accounting (report §6.1, [A]) ---
    n_symb_sh: int = 12               # mapping type A, S=2, L=12
    # DM-RS: type 1, single-symbol, dmrs-AdditionalPosition=pos1 (2 DM-RS symbols), one CDM group w/o data.
    # TS 38.211 type-1 grid: k = 4n + 2k' + delta -> 6 RE per CDM group per PRB per symbol. [D]
    n_dmrs_symbols: int = 2
    dmrs_re_per_cdm_group_symbol: int = 6
    n_cdm_groups_without_data: int = 1
    n_oh_prb: int = 0                 # xOverhead = 0
    layers: int = 1                   # SISO
    # --- RBG (report §6.2) ---
    bwp_start_prb: int = 0
    rbg_config: int = 1               # TS 38.214 Table 5.1.2.2.1-1, configuration 1

    @property
    def n_dmrs_prb(self) -> int:
        return self.n_dmrs_symbols * self.dmrs_re_per_cdm_group_symbol * self.n_cdm_groups_without_data

    @property
    def prb_bw_hz(self) -> float:
        return self.n_sc_per_prb * self.scs_hz

    @property
    def occupied_bw_hz(self) -> float:
        return self.n_prb * self.prb_bw_hz

    @property
    def guard_per_side_hz(self) -> float:
        return (self.channel_bw_hz - self.occupied_bw_hz) / 2.0

    @property
    def per_prb_tx_dbm(self) -> float:
        return self.bs_total_dbm - 10.0 * math.log10(self.n_prb)

    @property
    def noise_per_prb_dbm(self) -> float:
        return THERMAL_NOISE_DBM_HZ + 10.0 * math.log10(self.prb_bw_hz) + self.ue_nf_db

    @property
    def hex_radius_m(self) -> float:
        return self.isd_m / math.sqrt(3.0)

    @property
    def n_re_prb(self) -> int:
        """min(156, N'_RE) -- data REs per PRB used by PDSCH rate coefficients."""
        return min(156, 12 * self.n_symb_sh - self.n_dmrs_prb - self.n_oh_prb)


@dataclass(frozen=True)
class ChannelConfig:
    """Channel-model settings. Baseline = UMa path loss + shadowing + TDL-A/TDL-D hybrid (report §8.3)."""
    ue_speed_kmh: float = 3.0         # [A]
    n_sinusoids: int = 20             # sum-of-sinusoids paths per tap [A]
    grid_slots: int = 8               # time grid for the complex channel; linear interpolation between [A]
    chunk_slots: int = 1000           # slots per generated chunk (must be a multiple of grid_slots)
    interferer_fading: str = "tdl"    # "tdl" | "none"
    include_interference: bool = True  # False = noise-only ablation (report §23.4 i)
    ds_fc_floor_ghz: float = 6.0      # UMa LSP formulas use fc >= 6 GHz (verified in Sionna's implementation)
    los_cos_aoa: float = 0.7          # Doppler of the LOS component of TDL-D = cos(theta) fd [A]
    csi_delay_slots: int = 0          # 0 = ideal CSI [A]


@dataclass(frozen=True)
class SolverConfig:
    mip_gap: float = 1e-4             # Gurobi default, report §21
    time_limit_s: float = 5.0         # equal-wall-time arm example in report §21 (offline research budget)
    threads: int = 1
    seed: int = 0
    shortfall_kappa: float = 10.0     # M_s = kappa * max(objective weight)  [A][C] sensitivity required


@dataclass(frozen=True)
class GAConfig:
    """Starting values from Lima et al. 2007 (report §18.3). Must be re-tuned on validation seeds."""
    population: int = 200
    generations: int = 800
    mutation_rate: float = 0.10
    mutation_mode: str = "per_gene"   # "per_gene" | "per_chromosome" (report asks to state it explicitly)
    crossover: str = "one_point"
    seeded_fraction: float = 0.0      # 0.2-0.3 = seeded-arm ablation
    stagnation_limit: int = 0         # 0 = off
    seed: int = 0


@dataclass(frozen=True)
class SAConfig:
    """Calibration choices [C] (report §19.3); NOT values from Aydin et al."""
    cooling: float = 0.95
    target_initial_acceptance: float = 0.75   # band 0.7-0.8
    moves_per_temperature: int = 0            # 0 -> 4*|G|
    min_acceptance: float = 0.01              # a level is 'frozen' when its acceptance rate is below this
    patience: int = 5                         # stop after this many consecutive frozen levels
    max_levels: int = 200
    move_probs: tuple = (0.5, 0.3, 0.2)       # reassign / swap / QoS-aware move
    seed: int = 0


CFG = NRConfig()
CH = ChannelConfig()
