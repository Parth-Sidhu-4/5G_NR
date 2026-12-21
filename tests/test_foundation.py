"""Checks against the report's own [D] values (§6, §7, §8). A failure means either code or report is off."""
import math
import numpy as np
import pytest
from nr_rrm.config import CFG
from nr_rrm.units import dbm_to_mw, mw_to_dbm, sinr_db, sinr_linear
from nr_rrm import pathloss as pl
from nr_rrm.rbg import nominal_rbg_size, build_rbgs
from nr_rrm.nr_tables import CQI_TABLE_1, MCS_TABLE_1, TBS_TABLE_SMALL, efficiency
from nr_rrm.pdsch import n_re_prime, n_re_total, tbs_bits


# ---- §6 numerology ----
def test_bandwidth_numbers():
    assert CFG.occupied_bw_hz == pytest.approx(18.36e6)
    assert CFG.guard_per_side_hz == pytest.approx(0.82e6)
    assert CFG.guard_per_side_hz > CFG.min_guard_band_hz
    assert 12 * 14 * CFG.n_prb == 8568


# ---- §7 link budget ----
def test_power_noise():
    assert CFG.per_prb_tx_dbm == pytest.approx(26.92, abs=0.005)
    assert CFG.noise_per_prb_dbm == pytest.approx(-109.44, abs=0.005)


# ---- §8.4 unit handling ----
def test_two_equal_interferers_add_3db():
    one = mw_to_dbm(dbm_to_mw(-90.0) * 2)
    assert one - (-90.0) == pytest.approx(3.0103, abs=1e-3)


def test_sinr_linear_units():
    # signal -80 dBm, one interferer -100 dBm, noise -110 dBm
    s = sinr_linear(-80.0, np.array([-100.0]), -110.0)
    expected = 1e-8 / (1e-10 + 1e-11)
    assert s == pytest.approx(expected)
    # interference-free limit equals SNR
    assert sinr_db(-80.0, None, -110.0) == pytest.approx(30.0)


# ---- §8.2 path loss sanity values ----
@pytest.mark.parametrize("d,expected", [(35, 87.9), (100, 103.0), (250, 118.2), (289, 120.6), (500, 129.9)])
def test_uma_nlos_report_values(d, expected):
    v = float(pl.uma_nlos_pl_db(d, CFG.fc_ghz, CFG.h_bs_m, CFG.h_ut_m))
    assert v == pytest.approx(expected, abs=0.06)


def test_plos_250m():
    v = float(pl.uma_p_los(250.0))
    print("P_LOS(250 m) =", v)
    assert v == pytest.approx(0.09, abs=0.002)   # report says ~9.1%; see OPEN_ITEMS


def test_doppler_coherence():
    fd = (3 / 3.6) / (3e8 / 3.5e9)
    assert fd == pytest.approx(9.7, abs=0.05)
    assert 0.423 / fd / CFG.slot_s == pytest.approx(87, abs=1.5)


# ---- §6.2 RBG layout ----
def test_rbg_layout():
    p = nominal_rbg_size(51, 1)
    sizes = build_rbgs(0, 51, p)
    assert p == 4 and len(sizes) == 13 and sizes == [4] * 12 + [3] and sum(sizes) == 51


def test_rbg_unaligned_start():
    sizes = build_rbgs(2, 51, 4)       # first = 2, last = (2+51)%4 = 1
    assert sizes[0] == 2 and sizes[-1] == 1 and sum(sizes) == 51


# ---- tables: self-consistency (NOT a substitute for checking against the PDF) ----
def test_cqi_efficiency_matches_report_9_3():
    report = [0.1523, 0.2344, 0.3770, 0.6016, 0.8770, 1.1758, 1.4766, 1.9141, 2.4063,
              2.7305, 3.3223, 3.9023, 4.5234, 5.1152, 5.5547]
    for i, e in enumerate(report, start=1):
        assert efficiency(CQI_TABLE_1[i]) == pytest.approx(e, abs=6e-5)


def test_tbs_table_shape():
    assert len(TBS_TABLE_SMALL) == 93
    assert all(a < b for a, b in zip(TBS_TABLE_SMALL, TBS_TABLE_SMALL[1:]))
    assert all(t % 8 == 0 for t in TBS_TABLE_SMALL)


def test_mcs_table_monotone():
    eff = [efficiency(MCS_TABLE_1[m]) for m in range(29)]
    assert len(eff) == 29
    # Efficiency is monotone within a modulation order; it may dip slightly at a modulation switch
    # (MCS16 -> MCS17: 2.5703 -> 2.5664), which is a property of the standard table itself.
    for m in range(28):
        if MCS_TABLE_1[m][0] == MCS_TABLE_1[m + 1][0]:
            assert eff[m] < eff[m + 1]
        else:
            assert eff[m + 1] > eff[m] - 0.01


# ---- §6.1 RE count and TBS ----
def test_re_count_report_example():
    assert n_re_prime(12, 12, 0) == 132
    assert n_re_total(51, 12, 12, 0) == 6732
    # per-PRB cap of 156 binds when overhead is tiny
    assert n_re_total(1, 14, 0, 0) == 156


def test_tbs_properties():
    args = dict(n_symb_sh=12, n_dmrs_prb=12, n_oh_prb=0)
    prev = 0
    for n in (1, 3, 4, 13, 26, 51):
        t = tbs_bits(n, 28, **args)
        assert t >= prev and t % 8 == 0     # monotone in PRBs, byte-aligned
        prev = t
    for m in range(29):
        t = tbs_bits(51, m, **args)
        n_info = 6732 * MCS_TABLE_1[m][0] * MCS_TABLE_1[m][1] / 1024
        assert abs(t - n_info) / n_info < 0.05   # quantisation stays near N_info
    # report §6.1: ~74.8 Mbit/s raw bound at CQI15 efficiency; exact TBS should be slightly below/near
    print("TBS(51 PRB, MCS28) =", tbs_bits(51, 28, **args), "bits; raw N_info =", 6732 * 5.5547)
