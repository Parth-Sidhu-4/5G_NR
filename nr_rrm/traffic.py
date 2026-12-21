"""Traffic generators (report §10.6). All parameters are experiment inputs [A], not standardised 5QI rates.
Output per UE: sorted (slot, bits) packet arrival events. Generation is seeded and scheduler-independent (CRN)."""
import numpy as np
from .qos import FlowClass


def _events(slots, bits, total_slots):
    slots = np.asarray(slots, dtype=np.int64)
    bits = np.asarray(bits, dtype=np.float64)
    m = (slots >= 0) & (slots < total_slots)
    o = np.argsort(slots[m], kind="stable")
    return slots[m][o], bits[m][o]


def gen_cbr(fc, total, Ts, rng):
    p = fc.params
    period = max(1, int(round(p["period_s"] / Ts)))
    pk = p["rate_bps"] * p["period_s"]
    off = rng.integers(0, period)
    s = np.arange(off, total, period)
    return _events(s, np.full(len(s), pk), total)


def gen_gaming(fc, total, Ts, rng):
    p = fc.params
    mean_iat = 1.0 / p["pps"] / Ts                                  # slots
    n = int(total / mean_iat * 1.3) + 10
    iat = mean_iat * (1.0 + p["jitter"] * rng.uniform(-1, 1, n))
    s = rng.uniform(0, mean_iat) + np.cumsum(np.maximum(iat, 1.0))
    bits = rng.integers(p["min_bytes"], p["max_bytes"] + 1, len(s)) * 8.0
    return _events(np.floor(s), bits, total)


def gen_video(fc, total, Ts, rng):
    p = fc.params
    T_frame = 1.0 / p["fps"] / Ts
    n = int(total / T_frame) + 2
    mean_bits = p["rate_bps"] / p["fps"]
    sig2 = np.log(1 + p["cov"] ** 2)
    sizes = rng.lognormal(np.log(mean_bits) - sig2 / 2, np.sqrt(sig2), n)
    t0 = rng.uniform(0, T_frame)
    slots, bits = [], []
    for k in range(n):
        s = int(np.floor(t0 + k * T_frame))
        rem = sizes[k]
        while rem > 1e-9:
            b = min(p["mtu_bits"], rem)
            slots.append(s); bits.append(b); rem -= b
    return _events(slots, bits, total)


def gen_poisson(fc, total, Ts, rng, rate_bps):
    pk = fc.params["pkt_bits"]
    lam = rate_bps / pk                                              # packets / s
    if lam <= 0:
        return _events([], [], total)
    n = int(lam * total * Ts * 1.3) + 20
    t = np.cumsum(rng.exponential(1.0 / lam, n))
    s = np.floor(t / Ts)
    return _events(s, np.full(len(s), pk), total)


def generate(classes, total_slots, Ts, rng, be_rate_bps):
    """classes: list of FlowClass per UE. Returns (events, offered_bps) with events[u] = (slots, bits)."""
    ev, off = [], []
    for fc in classes:
        if fc.model == "cbr":
            e = gen_cbr(fc, total_slots, Ts, rng)
        elif fc.model == "gaming":
            e = gen_gaming(fc, total_slots, Ts, rng)
        elif fc.model == "video":
            e = gen_video(fc, total_slots, Ts, rng)
        elif fc.model == "poisson":
            e = gen_poisson(fc, total_slots, Ts, rng, be_rate_bps)
        elif fc.model == "full_buffer":
            e = _events([], [], total_slots)
        else:
            raise ValueError(fc.model)
        ev.append(e)
        off.append(e[1].sum() / (total_slots * Ts))
    return ev, np.array(off)


def nominal_rate_bps(fc: FlowClass, be_rate_bps: float = 0.0) -> float:
    """Mean offered rate implied by the generator parameters (used to size the best-effort load)."""
    p = fc.params
    if fc.model == "cbr":
        return p["rate_bps"]
    if fc.model == "gaming":
        return p["pps"] * 0.5 * (p["min_bytes"] + p["max_bytes"]) * 8.0
    if fc.model == "video":
        return p["rate_bps"]
    if fc.model == "poisson":
        return be_rate_bps
    return 0.0
