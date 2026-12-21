"""Channel model (report §7, §8): hexagonal central cell + six full-load first-tier interferers, TR 38.901 UMa path
loss / LOS probability / shadow fading, and a time-correlated frequency-selective TDL-A (NLOS) / TDL-D (LOS) fading
process whose delays are scaled by a UMa-sampled RMS delay spread (§8.3). SINR uses linear (mW) units throughout
(§8.4).

Design choices ([A]):
* LOS state, shadowing, delay spread and fading parameters are drawn once per UE drop (quasi-static, pedestrian).
* Small-scale fading: sum of N sinusoids per tap (random arrival angles/phases), Doppler fd = v fc / c. The complex
  frequency response is computed on a coarse time grid (`grid_slots`) and linearly interpolated per slot
  (phase step per grid <= 2*pi*fd*grid*Ts ~ 0.24 rad at 3 km/h).
* E[|H|^2] = 1 (tap powers normalised to sum to one; TDL-D LOS tap K = 13.3 dB via the table's tap split).
* Interferers get independent TDL fading (or none, option) and are summed in mW.
The whole trace is a deterministic function of (seed, config), so every scheduler sees the same channel (CRN)."""
import json
import os
import numpy as np

from .config import NRConfig, ChannelConfig, CFG, CH, C_LIGHT
from .units import dbm_to_mw
from . import pathloss as pl
from .rbg import build_rbgs, nominal_rbg_size

DATA = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "tdl")
L_MAX = 23


def _load_tdl(name: str):
    d = json.load(open(os.path.join(DATA, f"{name}.json")))
    delays = np.array(d["delays"], float)
    powers = 10.0 ** (np.array(d["powers"], float) / 10.0)
    if d["los"]:
        p_los, powers, delays = powers[0], powers[1:], delays[1:]
        norm = powers.sum() + p_los
        return delays, powers / norm, p_los / norm
    return delays, powers / powers.sum(), 0.0


TDL = {"NLOS": _load_tdl("TDL-A"), "LOS": _load_tdl("TDL-D")}


def sample_in_hexagon(n, isd, rng, min_d2d):
    """Uniform over the central regular hexagon (neighbour centres at ISD, angles 0,60,..,300 deg)."""
    r = isd / np.sqrt(3.0)
    normals = np.deg2rad(np.arange(0, 360, 60))
    out = []
    while len(out) < n:
        p = rng.uniform(-r, r, size=(4 * n + 16, 2))
        ok = np.all(np.abs(p[:, :1] * np.cos(normals) + p[:, 1:] * np.sin(normals)) <= isd / 2.0, axis=1)
        ok &= np.hypot(p[:, 0], p[:, 1]) >= min_d2d
        out.extend(p[ok].tolist())
    return np.array(out[:n])


class UmaDrop:
    """One UE drop: large-scale quantities and fading parameters for the serving cell + 6 interferers."""

    def __init__(self, cfg: NRConfig, ch: ChannelConfig, n_ue: int, seed: int):
        self.cfg, self.ch, self.n_ue = cfg, ch, n_ue
        ss = np.random.SeedSequence(seed)
        rng_pos, rng_ls, rng_fad = [np.random.default_rng(s) for s in ss.spawn(3)]
        U = n_ue
        self.pos = sample_in_hexagon(U, cfg.isd_m, rng_pos, cfg.min_d2d_m)
        ang = np.deg2rad(np.arange(0, 360, 60))
        bs = np.vstack([[0.0, 0.0], cfg.isd_m * np.stack([np.cos(ang), np.sin(ang)], 1)])   # (7,2)
        self.d2d = np.hypot(self.pos[:, None, 0] - bs[None, :, 0], self.pos[:, None, 1] - bs[None, :, 1])  # (U,7)
        self.los = rng_ls.random(self.d2d.shape) < pl.uma_p_los(self.d2d)
        pl_los = pl.uma_los_pl_db(self.d2d, cfg.fc_ghz, cfg.h_bs_m, cfg.h_ut_m)
        pl_nlos = pl.uma_nlos_pl_db(self.d2d, cfg.fc_ghz, cfg.h_bs_m, cfg.h_ut_m)
        self.pl_db = np.where(self.los, pl_los, pl_nlos)
        sigma = np.where(self.los, pl.SIGMA_SF_DB["LOS"], pl.SIGMA_SF_DB["NLOS"])
        self.sf_db = rng_ls.normal(0.0, 1.0, self.d2d.shape) * sigma        # signed offset, ADDED to path loss
        self.p_rx_dbm = cfg.per_prb_tx_dbm + cfg.g_bs_dbi + cfg.g_ue_dbi - self.pl_db - self.sf_db   # (U,7)
        # RMS delay spread per link (UMa lgDS, fc floored at 6 GHz)
        fc = max(cfg.fc_ghz, ch.ds_fc_floor_ghz)
        mu = np.where(self.los, -6.955 - 0.0963 * np.log10(fc), -6.28 - 0.204 * np.log10(fc))
        sd = np.where(self.los, 0.66, 0.39)
        self.ds_s = 10.0 ** (mu + sd * rng_ls.normal(size=self.d2d.shape))
        # TDL arrays per link, padded to L_MAX
        L = L_MAX
        self.tau = np.zeros((U, 7, L))
        self.pw = np.zeros((U, 7, L))
        self.p_los = np.zeros((U, 7))
        for u in range(U):
            for c in range(7):
                dl, pw, plos = TDL["LOS" if self.los[u, c] else "NLOS"]
                n = len(dl)
                self.tau[u, c, :n] = dl * self.ds_s[u, c]
                self.pw[u, c, :n] = pw
                self.p_los[u, c] = plos
        n_s = ch.n_sinusoids
        self.alpha = rng_fad.uniform(0, 2 * np.pi, (U, 7, L, n_s)).astype(np.float32)
        self.phi = rng_fad.uniform(0, 2 * np.pi, (U, 7, L, n_s)).astype(np.float32)
        self.phi_los = rng_fad.uniform(0, 2 * np.pi, (U, 7)).astype(np.float32)
        self.cos_alpha = np.cos(self.alpha)
        # frequency axis: PRB centres relative to carrier centre
        k = np.arange(cfg.n_prb)
        self.f_k = (k - (cfg.n_prb - 1) / 2.0) * cfg.prb_bw_hz
        self.E = np.exp(-2j * np.pi * self.f_k[None, None, None, :] * self.tau[..., None]).astype(np.complex64)
        self.fd = (ch.ue_speed_kmh / 3.6) / (C_LIGHT / (cfg.fc_ghz * 1e9))
        self.amp = np.sqrt(self.pw / n_s).astype(np.float32)            # (U,7,L)
        self.amp_los = np.sqrt(self.p_los).astype(np.float32)
        # large-scale linear powers (mW)
        self.p_des_mw = dbm_to_mw(self.p_rx_dbm[:, 0])                   # (U,)
        self.p_int_mw = dbm_to_mw(self.p_rx_dbm[:, 1:])                  # (U,6)


class ChannelTrace:
    """Deterministic time-correlated SINR generator for a drop."""

    def __init__(self, cfg: NRConfig = CFG, ch: ChannelConfig = CH, n_ue: int = 20, seed: int = 0):
        assert ch.chunk_slots % ch.grid_slots == 0
        self.cfg, self.ch, self.n_ue, self.seed = cfg, ch, n_ue, seed
        self.drop = UmaDrop(cfg, ch, n_ue, seed)
        self.noise_mw = float(dbm_to_mw(cfg.noise_per_prb_dbm))
        sizes = build_rbgs(cfg.bwp_start_prb, cfg.n_prb, nominal_rbg_size(cfg.n_prb, cfg.rbg_config))
        self.rbg_sizes = np.array(sizes)
        self.rbg_starts = np.concatenate([[0], np.cumsum(sizes)[:-1]])

    # ---- fading ----
    def _tap_gains(self, t_s: np.ndarray) -> np.ndarray:
        """Complex tap gains (Tg,U,Cc,L) at times t_s (Tg,), diffuse part only. Cc = 7 or 1."""
        d = self.drop
        out = np.empty((len(t_s), d.n_ue, 7, L_MAX), np.complex64)
        step = 8
        for i0 in range(0, len(t_s), step):
            t = t_s[i0:i0 + step].astype(np.float32)
            arg = (2 * np.pi * d.fd) * t[:, None, None, None, None] * d.cos_alpha[None] + d.phi[None]
            out[i0:i0 + step] = np.exp(1j * arg).sum(-1) * d.amp[None]
        return out

    def _H_grid(self, t_s: np.ndarray) -> np.ndarray:
        d = self.drop
        taps = self._tap_gains(t_s)                                       # (Tg,U,7,L)
        H = np.einsum("tucl,uclk->tuck", taps, d.E, optimize=True)        # (Tg,U,7,K)
        if np.any(d.p_los > 0):
            ph = 2 * np.pi * d.fd * self.ch.los_cos_aoa * t_s[:, None, None] + d.phi_los[None]
            H = H + (d.amp_los[None] * np.exp(1j * ph).astype(np.complex64))[..., None]
        return H

    def gain_chunk(self, c: int) -> np.ndarray:
        """|H|^2 for chunk c: (S,U,7,K) float32; E=1."""
        S, g = self.ch.chunk_slots, self.ch.grid_slots
        cfg = self.cfg
        t0 = c * S
        t_grid = (t0 + np.arange(0, S + g, g)) * cfg.slot_s
        H = self._H_grid(t_grid)
        w = (np.arange(g) / g).astype(np.float32)[None, :, None, None, None]
        Hs = H[:-1, None] * (1 - w) + H[1:, None] * w                     # (Tg,g,U,7,K)
        Hs = Hs.reshape(S, self.n_ue, 7, cfg.n_prb)
        return (Hs.real ** 2 + Hs.imag ** 2).astype(np.float32)

    def sinr_db_chunk(self, c: int) -> np.ndarray:
        """Per-PRB SINR in dB (S,U,K), all arithmetic in linear mW (report §8.4)."""
        d = self.drop
        g = self.gain_chunk(c)
        des = d.p_des_mw[None, :, None] * g[:, :, 0, :]
        if not self.ch.include_interference:
            interf = 0.0
        elif self.ch.interferer_fading == "none":
            interf = d.p_int_mw.sum(axis=1)[None, :, None]
        else:
            interf = (d.p_int_mw[None, :, :, None] * g[:, :, 1:, :]).sum(axis=2)
        sinr = des / (interf + self.noise_mw)
        return (10.0 * np.log10(sinr)).astype(np.float32)

    def n_chunks(self, total_slots: int) -> int:
        return -(-total_slots // self.ch.chunk_slots)

    def reduce_rbg(self, sinr_db: np.ndarray, la):
        """(S,U,K) -> additive CQI rate per RBG r_ig (S,U,G) bits, min SINR per RBG (S,U,G) dB."""
        r_prb = la.rate_prb(sinr_db)
        rg = np.add.reduceat(r_prb, self.rbg_starts, axis=2).astype(np.float32)
        smin = np.minimum.reduceat(sinr_db, self.rbg_starts, axis=2).astype(np.float32)
        return rg, smin

    def build_rbg_arrays(self, total_slots: int, la):
        """Whole-run arrays rg (T,U,G), smin (T,U,G) -- memory ~ 8*T*U*G bytes."""
        rgs, sms = [], []
        for c in range(self.n_chunks(total_slots)):
            rg, sm = self.reduce_rbg(self.sinr_db_chunk(c), la)
            rgs.append(rg)
            sms.append(sm)
        return np.concatenate(rgs)[:total_slots], np.concatenate(sms)[:total_slots]
