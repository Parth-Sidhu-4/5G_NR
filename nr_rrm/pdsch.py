"""PDSCH RE count and transport block size, TS 38.214 §5.1.3.2 (report §6.1).
Procedure cross-checked against an independent open-source implementation (Sionna 2.2.0 nr.utils); see
VERIFICATION.md. Ties in the large-TBS rounding go UP (floor(x+0.5)), as the specification states."""
import math
from functools import lru_cache
from .nr_tables import TBS_TABLE_SMALL, MCS_TABLE_1


def n_re_prime(n_symb_sh: int, n_dmrs_prb: int, n_oh_prb: int) -> int:
    v = 12 * n_symb_sh - n_dmrs_prb - n_oh_prb
    if v <= 0:
        raise ValueError("no PDSCH REs left")
    return v


def n_re_total(n_prb: int, n_symb_sh: int, n_dmrs_prb: int, n_oh_prb: int) -> int:
    return min(156, n_re_prime(n_symb_sh, n_dmrs_prb, n_oh_prb)) * n_prb


def _tbs_from_ninfo(n_info: float, r: float) -> int:
    if n_info <= 3824:
        n = max(3, math.floor(math.log2(n_info)) - 6)
        n_info_p = max(24, (2 ** n) * math.floor(n_info / 2 ** n))
        return next(t for t in TBS_TABLE_SMALL if t >= n_info_p)
    n = math.floor(math.log2(n_info - 24)) - 5
    n_info_p = max(3840, (2 ** n) * math.floor((n_info - 24) / 2 ** n + 0.5))   # ties round up
    if r <= 0.25:
        c = math.ceil((n_info_p + 24) / 3816)
        return 8 * c * math.ceil((n_info_p + 24) / (8 * c)) - 24
    if n_info_p > 8424:
        c = math.ceil((n_info_p + 24) / 8424)
        return 8 * c * math.ceil((n_info_p + 24) / (8 * c)) - 24
    return 8 * math.ceil((n_info_p + 24) / 8) - 24


@lru_cache(maxsize=None)
def tbs_bits_qr(n_prb: int, qm: int, r1024: int, n_symb_sh: int, n_dmrs_prb: int, n_oh_prb: int,
                layers: int = 1) -> int:
    """TBS for an explicit (Qm, R*1024) pair (used for CQI-table thresholds as well as MCS)."""
    if n_prb <= 0:
        return 0
    r = r1024 / 1024.0
    n_info = n_re_total(n_prb, n_symb_sh, n_dmrs_prb, n_oh_prb) * r * qm * layers
    return _tbs_from_ninfo(n_info, r)


def tbs_bits(n_prb: int, mcs: int, n_symb_sh: int, n_dmrs_prb: int, n_oh_prb: int, layers: int = 1) -> int:
    qm, r1024 = MCS_TABLE_1[mcs]
    return tbs_bits_qr(n_prb, qm, r1024, n_symb_sh, n_dmrs_prb, n_oh_prb, layers)
