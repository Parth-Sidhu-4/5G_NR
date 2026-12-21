"""Power-unit helpers. Rule from report §8.4: never divide dBm by mW; convert first, sum linearly."""
import numpy as np


def dbm_to_mw(p_dbm):
    return 10.0 ** (np.asarray(p_dbm, dtype=float) / 10.0)


def mw_to_dbm(p_mw):
    p = np.asarray(p_mw, dtype=float)
    if np.any(p <= 0):
        raise ValueError("mw_to_dbm requires strictly positive power")
    return 10.0 * np.log10(p)


def db_to_lin(x_db):
    return 10.0 ** (np.asarray(x_db, dtype=float) / 10.0)


def lin_to_db(x):
    x = np.asarray(x, dtype=float)
    if np.any(x <= 0):
        raise ValueError("lin_to_db requires strictly positive input")
    return 10.0 * np.log10(x)


def sinr_linear(p_rx_dbm, interferers_dbm, noise_dbm):
    """SINR (linear) = P_rx / (sum_c I_c + N), all converted to mW first.

    p_rx_dbm        : shape S
    interferers_dbm : shape S + (C,)  (last axis = interfering cells); may be None/empty
    noise_dbm       : scalar or shape S
    """
    p = dbm_to_mw(p_rx_dbm)
    n = dbm_to_mw(noise_dbm)
    if interferers_dbm is None:
        i = 0.0
    else:
        arr = np.asarray(interferers_dbm, dtype=float)
        i = dbm_to_mw(arr).sum(axis=-1) if arr.size else 0.0
    return p / (i + n)


def sinr_db(p_rx_dbm, interferers_dbm, noise_dbm):
    return lin_to_db(sinr_linear(p_rx_dbm, interferers_dbm, noise_dbm))
