"""Packet-level FIFO queue per QoS flow with timestamps (report §17.1): segmentation allowed, delay = departure slot
- arrival slot + 1 slot of transmission, drop-tail congestion drops counted separately from PDB expiry."""
from collections import deque


class FlowQueue:
    __slots__ = ("pk", "bits", "limit", "drop_bits", "drop_pkts", "full")

    def __init__(self, limit_bits=float("inf"), full_buffer=False):
        self.pk = deque()                 # [arrival_slot, remaining_bits, size_bits]
        self.bits = 0.0
        self.limit = limit_bits
        self.drop_bits = 0.0
        self.drop_pkts = 0
        self.full = full_buffer

    def push(self, slot, bits):
        if self.bits + bits > self.limit:                      # congestion drop (not PER, not PDB expiry)
            self.drop_bits += bits
            self.drop_pkts += 1
            return False
        self.pk.append([slot, bits, bits])
        self.bits += bits
        return True

    def hol_slot(self):
        return self.pk[0][0] if self.pk else None

    def serve(self, bits, slot):
        """Remove up to `bits` FIFO. Returns list of (delay_slots, size_bits) for packets completed."""
        done = []
        if self.full:
            return done
        while bits > 1e-9 and self.pk:
            p = self.pk[0]
            take = min(bits, p[1])
            p[1] -= take
            bits -= take
            self.bits -= take
            if p[1] <= 1e-9:
                self.pk.popleft()
                done.append((slot - p[0] + 1, p[2]))
        if not self.pk:
            self.bits = 0.0
        return done

    def drop_expired(self, slot, pdb_slots):
        """Delay-critical (5QI 82) packets whose delay exceeds the PDB are lost (report §10.5)."""
        n = 0
        while self.pk and (slot - self.pk[0][0] + 1) > pdb_slots:
            p = self.pk.popleft()
            self.bits -= p[1]
            n += 1
        if not self.pk:
            self.bits = 0.0
        return n
