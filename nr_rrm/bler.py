"""PROVISIONAL first-principles BLER model (report §9.2 option "until link-level curves exist").

BLER(Qm, TBS, N_RE, SINR) = Q( (N_RE*C_Qm(SINR) - k) / sqrt(N_RE*V(SINR)) )     (normal approximation,
Polyanskiy-Poor-Verdu 2010), with
  C_Qm  constellation-constrained (square QAM) mutual information over complex AWGN, computed numerically
        here by 2-D Gauss-Hermite quadrature (no table lookup),
  V     Gaussian-input AWGN dispersion (1-(1+snr)^-2)(log2 e)^2 -- an upper bound on QAM dispersion,
  k     TBS + TB CRC (16 bit, 24 bit if TBS > 3824).
This is an IDEAL-CODING bound on an AWGN channel: real receivers need more SINR. `impl_loss_db` shifts the curve
and is a [C] parameter (default 0, i.e. no assumption). Thresholds derived from it are NOT calibrated thresholds
and must be replaced (data/sinr_thresholds.csv) by link-level or cited configuration-matched curves, and varied in
sensitivity analysis.
"""
import os
import numpy as np
from scipy.special import erfc, logsumexp

SNR_GRID_DB = np.arange(-25.0, 45.0001, 0.25)
_CACHE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "cm_capacity.npz")
LOG2E = np.log2(np.e)


def qam_constellation(m: int) -> np.ndarray:
    k = int(round(np.sqrt(m)))
    assert k * k == m
    lv = np.arange(-(k - 1), k, 2, dtype=float)
    pts = (lv[:, None] + 1j * lv[None, :]).ravel()
    return pts / np.sqrt(np.mean(np.abs(pts) ** 2))


def cm_capacity(m: int, snr_db: float, n_gh: int = 24) -> float:
    """Mutual information (bit per channel use) of unit-energy M-QAM at Es/N0 = snr_db over complex AWGN."""
    x = qam_constellation(m)
    g = 10.0 ** (snr_db / 10.0)
    nodes, w = np.polynomial.hermite_e.hermegauss(n_gh)
    w = w / np.sqrt(2.0 * np.pi)
    a, b = np.meshgrid(nodes, nodes, indexing="ij")
    wt = (w[:, None] * w[None, :]).ravel()
    a, b = a.ravel(), b.ravel()
    d = x[:, None] - x[None, :]                                  # (M,M)  D = x - x'
    expo = -g * np.abs(d)[..., None] ** 2 - np.sqrt(2 * g) * (d.real[..., None] * a + d.imag[..., None] * b)
    lse = logsumexp(expo, axis=1) * LOG2E                        # (M, nodes): log2 sum_x' exp(.)
    e = (lse * wt).sum(axis=1).mean()
    return float(np.log2(m) - e)


def _build_cache():
    caps = {qm: np.array([cm_capacity(2 ** qm, s) for s in SNR_GRID_DB]) for qm in (2, 4, 6)}
    os.makedirs(os.path.dirname(_CACHE), exist_ok=True)
    np.savez(_CACHE, snr_db=SNR_GRID_DB, **{f"qm{q}": v for q, v in caps.items()})
    return caps


def _load_caps():
    if os.path.exists(_CACHE):
        z = np.load(_CACHE)
        if np.allclose(z["snr_db"], SNR_GRID_DB):
            return {q: z[f"qm{q}"] for q in (2, 4, 6)}
    return _build_cache()


_CAPS = _load_caps()


def capacity(qm: int, sinr_db):
    s = np.asarray(sinr_db, dtype=float)
    return np.interp(s, SNR_GRID_DB, _CAPS[qm])


def _q(x):
    return 0.5 * erfc(np.asarray(x) / np.sqrt(2.0))


def tb_crc(tbs):
    return np.where(np.asarray(tbs) > 3824, 24, 16)


def bler(qm: int, tbs, n_re, sinr_db, impl_loss_db: float = 0.0):
    """First-transmission BLER (vectorised in tbs/n_re/sinr_db)."""
    s = np.asarray(sinr_db, dtype=float) - impl_loss_db
    c = capacity(qm, s)
    gl = 10.0 ** (s / 10.0)
    v = np.maximum((1.0 - 1.0 / (1.0 + gl) ** 2) * LOG2E ** 2, 1e-9)
    k = np.asarray(tbs, dtype=float) + tb_crc(tbs)
    n = np.asarray(n_re, dtype=float)
    out = _q((n * c - k) / np.sqrt(n * v))
    return np.where(np.asarray(tbs) <= 0, 1.0, out)


def solve_threshold_db(qm: int, tbs: int, n_re: int, target: float, impl_loss_db: float = 0.0) -> float:
    """SINR (dB) at which BLER crosses `target` (bisection; BLER is decreasing in SINR)."""
    lo, hi = -30.0, 45.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if float(bler(qm, tbs, n_re, mid, impl_loss_db)) > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)
