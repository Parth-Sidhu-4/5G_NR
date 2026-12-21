"""Analytical queueing sanity checks (report §17.3): M/D/1 vs the slot-based FIFO queue at low load."""
import numpy as np
from .queues import FlowQueue


def md1_sojourn_slots(lam_per_slot, service_slots):
    rho = lam_per_slot * service_slots
    assert rho < 1
    return service_slots + rho * service_slots / (2 * (1 - rho))


def md1_slot_sim(lam_per_slot, pkt_bits, cap_bits_per_slot, n_slots=400_000, seed=0):
    """Poisson arrivals (Poisson count per slot), fixed packet size, constant service capacity per slot,
    FIFO with segmentation. Returns mean sojourn in slots (arrival slot -> completion slot, +1)."""
    rng = np.random.default_rng(seed)
    q = FlowQueue()
    cnt = rng.poisson(lam_per_slot, n_slots)
    tot, n = 0.0, 0
    for t in range(n_slots):
        for _ in range(cnt[t]):
            q.push(t, pkt_bits)
        for d, _sz in q.serve(cap_bits_per_slot, t):
            tot += d
            n += 1
    return tot / n
