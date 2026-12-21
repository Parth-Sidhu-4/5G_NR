"""Channel statistics: mean power, Doppler correlation, frequency selectivity, SINR unit consistency, geometry."""
import numpy as np
import pytest
from scipy.special import j0
from nr_rrm.config import CFG, CH, ChannelConfig
from nr_rrm.channel import ChannelTrace, sample_in_hexagon, TDL
from nr_rrm.units import dbm_to_mw


@pytest.fixture(scope="module")
def tr():
    return ChannelTrace(CFG, CH, n_ue=12, seed=3)


def test_tdl_tables_normalised():
    for k, (dl, pw, plos) in TDL.items():
        assert pw.sum() + plos == pytest.approx(1.0)
    assert len(TDL["NLOS"][0]) == 23
    # TDL-D K factor 13.3 dB
    dl, pw, plos = TDL["LOS"]
    assert 10 * np.log10(plos / pw[0]) == pytest.approx(13.3, abs=0.05)


def test_hexagon_sampling():
    rng = np.random.default_rng(0)
    p = sample_in_hexagon(4000, 500.0, rng, 10.0)
    assert np.hypot(p[:, 0], p[:, 1]).min() >= 10.0
    assert np.hypot(p[:, 0], p[:, 1]).max() <= 500 / np.sqrt(3) + 1e-9
    # area-uniform: mean radius of regular hexagon ~ 0.5*R-ish; check second moment of x ~ y by symmetry
    assert abs(np.var(p[:, 0]) / np.var(p[:, 1]) - 1) < 0.15


def test_mean_gain_is_one_over_realisations():
    vals = []
    for s in range(6):
        t = ChannelTrace(CFG, CH, n_ue=10, seed=100 + s)
        g = t.gain_chunk(0)
        vals.append(g[:, :, 0, :].mean())
    assert np.mean(vals) == pytest.approx(1.0, abs=0.15)


def test_doppler_correlation(tr):
    g = tr.gain_chunk(0)[:, :, 0, :]          # (S,U,K)
    h = np.sqrt(g.astype(float))
    # envelope-squared (power) autocorrelation coefficient across UEs/PRBs ~ J0^2 for Rayleigh (NLOS links)
    nl = ~tr.drop.los[:, 0]
    x = g[:, nl, :].reshape(g.shape[0], -1)
    x = x - x.mean(0, keepdims=True)
    lags = [0, 8, 20, 40, 80]
    ac = [np.mean(x[: x.shape[0] - L] * x[L:]) / np.mean(x * x) for L in lags]
    assert ac[0] == pytest.approx(1.0)
    assert all(a >= b - 0.1 for a, b in zip(ac, ac[1:]))      # decays
    j = [j0(2 * np.pi * tr.drop.fd * L * CFG.slot_s) ** 2 for L in lags]
    assert abs(ac[2] - j[2]) < 0.3 and abs(ac[1] - j[1]) < 0.25   # loose: finite sample, SOS approximation


def test_chunk_continuity(tr):
    a = tr.gain_chunk(0)[-1]
    b = tr.gain_chunk(1)[0]
    assert np.mean(np.abs(a - b)) < 0.2 * np.mean(a)


def test_determinism():
    a = ChannelTrace(CFG, CH, n_ue=6, seed=7).sinr_db_chunk(0)
    b = ChannelTrace(CFG, CH, n_ue=6, seed=7).sinr_db_chunk(0)
    assert np.array_equal(a, b)
    c = ChannelTrace(CFG, CH, n_ue=6, seed=8).sinr_db_chunk(0)
    assert not np.array_equal(a, c)


def test_sinr_matches_direct_db_free_computation(tr):
    d = tr.drop
    g = tr.gain_chunk(0)
    s = tr.sinr_db_chunk(0)
    u, k, t = 2, 17, 5
    des = 10 ** (d.p_rx_dbm[u, 0] / 10) * g[t, u, 0, k]
    inter = sum(10 ** (d.p_rx_dbm[u, c] / 10) * g[t, u, c, k] for c in range(1, 7))
    assert s[t, u, k] == pytest.approx(10 * np.log10(des / (inter + dbm_to_mw(CFG.noise_per_prb_dbm))), abs=1e-3)


def test_interference_ablation_raises_sinr():
    ch2 = ChannelConfig(include_interference=False)
    a = ChannelTrace(CFG, CH, n_ue=8, seed=5).sinr_db_chunk(0)
    b = ChannelTrace(CFG, ch2, n_ue=8, seed=5).sinr_db_chunk(0)
    assert np.all(b >= a - 1e-4) and b.mean() > a.mean()


def test_frequency_selectivity_present(tr):
    g = tr.gain_chunk(0)[0, :, 0, :]
    assert np.std(10 * np.log10(g + 1e-9), axis=1).max() > 0.3    # not flat for at least one UE


def test_sinr_range_plausible(tr):
    s = tr.sinr_db_chunk(0)
    assert -40 < np.median(s) < 45
