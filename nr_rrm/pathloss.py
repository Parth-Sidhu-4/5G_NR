"""TR 38.901 UMa path loss and LOS probability, as written in report §8.2.
Valid for 10 m <= d2D <= 5 km, h_UT <= 13 m (so h_E = 1 m, P_LOS simplified form).
Shadow fading is NOT included here: add a signed N(0, sigma^2) dB offset separately.
sigma_SF = 4 dB (LOS), 6 dB (NLOS) per report §8.2."""
import numpy as np
from .config import C_LIGHT

H_E = 1.0  # m, report §8.2 for h_UT <= 13 m
SIGMA_SF_DB = {"LOS": 4.0, "NLOS": 6.0}


def _check(d2d):
    d = np.asarray(d2d, dtype=float)
    if np.any(d < 10.0) or np.any(d > 5000.0):
        raise ValueError("UMa path-loss expressions are valid for 10 m <= d2D <= 5000 m")
    return d


def breakpoint_m(fc_ghz, h_bs, h_ut):
    return 4.0 * (h_bs - H_E) * (h_ut - H_E) * fc_ghz * 1e9 / C_LIGHT


def uma_los_pl_db(d2d, fc_ghz, h_bs, h_ut):
    d2d = _check(d2d)
    d3d = np.sqrt(d2d ** 2 + (h_bs - h_ut) ** 2)
    dbp = breakpoint_m(fc_ghz, h_bs, h_ut)
    pl1 = 28.0 + 22.0 * np.log10(d3d) + 20.0 * np.log10(fc_ghz)
    pl2 = (28.0 + 40.0 * np.log10(d3d) + 20.0 * np.log10(fc_ghz)
           - 9.0 * np.log10(dbp ** 2 + (h_bs - h_ut) ** 2))
    return np.where(d2d <= dbp, pl1, pl2)


def uma_nlos_pl_db(d2d, fc_ghz, h_bs, h_ut):
    d2d = _check(d2d)
    d3d = np.sqrt(d2d ** 2 + (h_bs - h_ut) ** 2)
    pl_prime = 13.54 + 39.08 * np.log10(d3d) + 20.0 * np.log10(fc_ghz) - 0.6 * (h_ut - 1.5)
    return np.maximum(uma_los_pl_db(d2d, fc_ghz, h_bs, h_ut), pl_prime)


def uma_p_los(d2d):
    d = np.asarray(d2d, dtype=float)
    return np.where(d <= 18.0, 1.0, 18.0 / d + np.exp(-d / 63.0) * (1.0 - 18.0 / d))
