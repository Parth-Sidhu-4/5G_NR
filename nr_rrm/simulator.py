"""Slot-level closed-loop downlink simulator (report §13, §17, §23, §24).

Per slot t (0.5 ms): arrivals A_i(t) enter FIFO queues -> B_i = Q_i + A_i -> GFBR deficit target g_i(t) ->
scheduler picks an owner per RBG -> evaluation layer forms one PDSCH per UE (one MCS from the weakest PRB of the
grant, exact TS 38.214 TBS, expected-goodput BLER) -> queues/deficit/EWMA update.  Identical channel, arrivals and
CSI for every scheduler (common random numbers); no scheduler sees the future."""
from dataclasses import dataclass, field
from typing import Dict, List, Optional
import time
import numpy as np

from .config import NRConfig, ChannelConfig, CFG, CH
from .channel import ChannelTrace
from .link_adaptation import LinkAdaptation
from .pdsch import tbs_bits, n_re_total
from .nr_tables import MCS_TABLE_1
from . import bler as blermod
from . import qos as Q
from . import traffic as TR
from .queues import FlowQueue


@dataclass
class Scenario:
    n_ue: int = 20
    mix: Dict[int, float] = field(default_factory=lambda: dict(Q.DEFAULT_MIX))
    classes: Dict[int, Q.FlowClass] = field(default_factory=lambda: dict(Q.DEFAULT_CLASSES))
    load: float = 0.8                   # offered load as a fraction of the estimated capacity (report §23.1)
    meas_slots: int = 10000
    warmup_slots: int = 4000            # >= one 2000 ms GBR window (report §23.1)
    window_slots: int = 4000            # 2000 ms / 0.5 ms
    tau_pf: float = 500.0               # EWMA horizon (slots), sweep 100-1000 [A/C]
    buffer_s: float = 1.0               # drop-tail buffer = buffer_s * offered rate (min 100 kbit) [A]
    impl_loss_db: float = 0.0           # BLER-model implementation loss [C]
    harq_mode: str = "expected"         # "expected" (goodput = sent*(1-BLER)) | "none" (ideal, no errors)
    full_buffer_be: bool = False
    rbg_avail: int = 0                  # 0 = all 13 RBGs; 10 / 6 = PRB-availability masks of 40 / 24 PRBs (report §23.1)
    keep_sliding: bool = False

    @property
    def total_slots(self):
        return self.warmup_slots + self.meas_slots


@dataclass
class Instance:
    scen: Scenario
    seed: int
    cfg: NRConfig
    la: LinkAdaptation
    trace: ChannelTrace
    rg: np.ndarray                      # (T,U,G) additive CQI rate coefficient (bits)
    smin: np.ndarray                    # (T,U,G) min-PRB SINR per RBG (dB)
    mmax: np.ndarray                    # (T,U,G) int8 highest feasible MCS
    qis: List[int]
    classes: List[Q.FlowClass]
    events: list
    offered_bps: np.ndarray
    cap_est_bps: float
    be_rate_bps: float
    phi: np.ndarray
    is_gbr: np.ndarray
    gfbr: np.ndarray
    pdb_s: np.ndarray
    pg: np.ndarray


def estimate_capacity(scen, seed, cfg, la, trace, rg, smin, mmax, cal_slots: int = 3000) -> float:
    """Estimated cell capacity C_est = proportional-fair FULL-BUFFER goodput (exact TBS, expected BLER) of this drop's
    channel over the first `cal_slots` slots. (The Max-CQI nominal bound is only the CQI-15 peak and is not
    deliverable; report §23.1 asks for offered load defined from payload, not mean CQI.)"""
    from .baselines import ProportionalFair
    n = scen.n_ue
    fb = Q.FlowClass("cal", 9, "full_buffer")
    inst = Instance(scen, seed, cfg, la, trace, rg, smin, mmax, [9] * n, [fb] * n, [(np.array([], int), np.array([]))] * n,
                    np.zeros(n), 0.0, 0.0, np.ones(n), np.zeros(n, bool), np.zeros(n), np.full(n, 0.28),
                    trace.rbg_sizes.astype(float)[:rg.shape[2]])
    r = simulate(inst, ProportionalFair(), n_slots=min(cal_slots, rg.shape[0]), name="cal")
    return float(r.delivered.sum() / (r.meas_slots * cfg.slot_s))


def build_instance(scen: Scenario, seed: int, la: LinkAdaptation, cfg: NRConfig = CFG, ch: ChannelConfig = CH,
                   trace: Optional[ChannelTrace] = None) -> Instance:
    ss = np.random.SeedSequence([seed, 12345])
    rng_cls, rng_tr = [np.random.default_rng(s) for s in ss.spawn(2)]
    trace = trace or ChannelTrace(cfg, ch, scen.n_ue, seed)
    T = scen.total_slots
    rg, smin = trace.build_rbg_arrays(T, la)
    if scen.rbg_avail:                                   # first n RBGs available; interference still full-load
        rg, smin = rg[:, :, :scen.rbg_avail], smin[:, :, :scen.rbg_avail]
    mmax = la.mmax(smin).astype(np.int8)
    qis = Q.assign_classes(scen.n_ue, scen.mix, rng_cls)
    classes = [scen.classes[q] for q in qis]
    cap_bps = estimate_capacity(scen, seed, cfg, la, trace, rg, smin, mmax)
    fixed = sum(TR.nominal_rate_bps(c) for c in classes if c.model != "poisson")
    n_be = sum(1 for c in classes if c.model == "poisson")
    be_rate = max(0.0, (scen.load * cap_bps - fixed) / n_be) if n_be else 0.0
    if scen.full_buffer_be:
        classes = [Q.FlowClass(c.name, c.qi, "full_buffer", c.gfbr_bps, c.mfbr_bps, c.params) if c.model == "poisson"
                   else c for c in classes]
    events, off = TR.generate(classes, T, cfg.slot_s, rng_tr, be_rate)
    is_gbr = np.array([Q.FIVEQI[q].is_gbr for q in qis])
    return Instance(scen, seed, cfg, la, trace, rg, smin, mmax, qis, classes, events, off, cap_bps, be_rate,
                    Q.priority_weights(qis), is_gbr, np.array([c.gfbr_bps for c in classes]),
                    np.array([Q.FIVEQI[q].an_pdb_s for q in qis]), trace.rbg_sizes.astype(float)[:rg.shape[2]])


class Ctx:
    """Per-slot scheduler context (single mutable object)."""
    pass


@dataclass
class SimResult:
    name: str
    inst: Instance
    meas_slots: int
    delivered: np.ndarray
    sent: np.ndarray
    arrivals: np.ndarray
    queue_avg_bits: np.ndarray
    delays: List[list]                      # per UE list of (delay_s, bits, completion_slot)
    drops_pkts: np.ndarray
    drops_bits: np.ndarray
    prb_assigned: float
    prb_available: float
    tb_count: float
    bler_sum: float
    infeasible_grants: int
    model_bits: float                       # nominal single-MCS capacity of the chosen grants (raw rate model)
    exact_sent_bits: float                  # exact-TBS payload actually sent
    gfbr: dict
    gfbr_sliding: tuple
    runtime_s: float
    decision_times: np.ndarray
    solver_log: list
    n_decisions: int
    slots_run: int = 0


def simulate(inst: Instance, scheduler, n_slots: Optional[int] = None, name: Optional[str] = None,
             progress: bool = False) -> SimResult:
    sc, cfg, la = inst.scen, inst.cfg, inst.la
    U, G = inst.rg.shape[1], inst.rg.shape[2]
    Ts = cfg.slot_s
    total = inst.rg.shape[0] if n_slots is None else min(n_slots, inst.rg.shape[0])
    warm = sc.warmup_slots if n_slots is None else min(sc.warmup_slots, total // 3)
    csi_d = inst.trace.ch.csi_delay_slots

    queues = []
    for u in range(U):
        lim = max(1e5, sc.buffer_s * max(inst.offered_bps[u], 1.0)) if inst.classes[u].model != "full_buffer" \
            else float("inf")
        queues.append(FlowQueue(limit_bits=lim * (1.0), full_buffer=inst.classes[u].model == "full_buffer"))
    full = np.array([c.model == "full_buffer" for c in inst.classes])
    ds = Q.DeficitState(inst.gfbr, inst.is_gbr, Ts)
    win = Q.WindowAccounting(U, inst.gfbr, inst.is_gbr, sc.window_slots, Ts)
    win.keep_slot_hist = sc.keep_sliding

    ev_slots = np.concatenate([e[0] for e in inst.events])
    ev_ue = np.concatenate([np.full(len(e[0]), u) for u, e in enumerate(inst.events)])
    ev_bits = np.concatenate([e[1] for e in inst.events])
    o = np.argsort(ev_slots, kind="stable")
    ev_slots, ev_ue, ev_bits = ev_slots[o], ev_ue[o], ev_bits[o]
    p_ev, n_ev = 0, len(ev_slots)

    ctx = Ctx()
    ctx.phi, ctx.is_gbr, ctx.pdb_s, ctx.pg, ctx.slot_s = inst.phi, inst.is_gbr, inst.pdb_s, inst.pg, Ts
    wbar = np.ones(U)
    wbar_alpha = 1.0 / sc.tau_pf
    qb = np.zeros(U)
    delivered = np.zeros(U); sent = np.zeros(U); arrivals_tot = np.zeros(U); qsum = np.zeros(U)
    delays = [[] for _ in range(U)]
    prb_assigned = 0.0; tb_count = 0.0; bler_sum = 0.0; infeas = 0; model_bits = 0.0; exact_sent = 0.0
    dec_t = []; solver_log = []
    t_start = time.perf_counter()
    needs_hol = getattr(scheduler, "needs_hol", False)
    n_re_cache = {}
    BIG = 1e12

    for t in range(total):
        arr = np.zeros(U)
        while p_ev < n_ev and ev_slots[p_ev] == t:
            u = ev_ue[p_ev]
            if queues[u].push(t, ev_bits[p_ev]):
                arr[u] += ev_bits[p_ev]
            p_ev += 1
        for u in range(U):
            qb[u] = queues[u].bits
        B = np.where(full, BIG, qb)
        g_tgt = ds.target(B)

        tc = max(t - csi_d, 0)
        ctx.t, ctx.rg, ctx.smin, ctx.mmax = t, inst.rg[tc], inst.smin[tc], inst.mmax[tc].astype(int)
        ctx.B, ctx.g, ctx.D, ctx.wbar = B, g_tgt, ds.D, wbar
        if needs_hol:
            ctx.hol_delay_s = np.array([((t - q.pk[0][0] + 1) * Ts) if q.pk else 0.0 for q in queues])
        ctx.hol_delay_s = getattr(ctx, "hol_delay_s", np.zeros(U))

        td = time.perf_counter()
        owner, info = scheduler.allocate(ctx)
        dt = time.perf_counter() - td

        served = np.zeros(U)
        smin_true = inst.smin[t]
        meas = t >= warm
        for u in np.unique(owner[owner > 0]) - 1 if (owner > 0).any() else []:
            mask = owner == u + 1
            n_prb = int(inst.pg[mask].sum())
            s_min = float(smin_true[u, mask].min())
            mm = int(la.mmax(s_min))
            m = int(la.select_mcs(mm))
            if m < 0:
                if meas:
                    infeas += 1
                    prb_assigned += n_prb
                continue
            tbs = tbs_bits(n_prb, m, cfg.n_symb_sh, cfg.n_dmrs_prb, cfg.n_oh_prb, cfg.layers)
            sent_u = min(float(tbs), B[u])
            if sc.harq_mode == "none":
                bl = 0.0
            else:
                key = n_prb
                if key not in n_re_cache:
                    n_re_cache[key] = n_re_total(n_prb, cfg.n_symb_sh, cfg.n_dmrs_prb, cfg.n_oh_prb)
                bl = float(blermod.bler(MCS_TABLE_1[m][0], tbs, n_re_cache[key], s_min, sc.impl_loss_db + float(la.bler_offset_db[m])))
            served[u] = sent_u * (1.0 - bl)
            if meas:
                prb_assigned += n_prb; tb_count += 1; bler_sum += bl
                sent[u] += sent_u
                model_bits += min(B[u], n_prb * la.b_m[m])
                exact_sent += sent_u
        if meas:
            dec_t.append(dt)
            if info:
                info = dict(info); info["t"] = t
                solver_log.append(info)

        # queue updates & packet delays
        for u in np.where(served > 0)[0]:
            done = queues[u].serve(served[u], t)
            if meas:
                for d_slots, size in done:
                    delays[u].append((d_slots * Ts, size, t))
        ds.update(served)
        wbar = (1.0 - wbar_alpha) * wbar + wbar_alpha * served
        scheduler.post_slot(ctx, owner, served)
        if meas:
            delivered += served
            arrivals_tot += arr
            qsum += qb
        qa = np.array([q.bits for q in queues])
        if win.add(arr, served, qa):
            ds.reset()
        if progress and t % 5000 == 0:
            print(f"  slot {t}/{total}", flush=True)

    first_meas_window = warm // sc.window_slots
    recs = [r for r in win.records if r[0] >= first_meas_window]
    el = [r for r in recs if r[4]]
    gf = {"ratio": float(np.mean([r[5] for r in el])) if el else float("nan"), "n_eligible": len(el),
          "n_windows": len(recs), "records": recs}
    return SimResult(
        name or getattr(scheduler, "name", "sched"), inst, total - warm, delivered, sent, arrivals_tot,
        qsum / max(total - warm, 1), delays, np.array([q.drop_pkts for q in queues]),
        np.array([q.drop_bits for q in queues]), prb_assigned, float(G and inst.pg.sum()) * (total - warm),
        tb_count, bler_sum, infeas, model_bits, exact_sent, gf, win.sliding() if sc.keep_sliding else (None, 0),
        time.perf_counter() - t_start, np.array(dec_t), solver_log, total - warm, total)
