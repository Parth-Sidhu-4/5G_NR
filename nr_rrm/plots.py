"""Figures (matplotlib, Agg backend). Optional: failure to import matplotlib skips plotting."""
import os
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    OK = True
except Exception:       # noqa: BLE001
    OK = False


def plot_bler(curves, out):
    if not OK:
        return
    fig, ax = plt.subplots(figsize=(7, 4.5))
    c = curves[curves.n_prb == 13]
    for m in (0, 5, 10, 15, 20, 25, 28):
        d = c[c.mcs == m]
        ax.semilogy(d.sinr_db, d.bler.clip(lower=1e-6), label=f"MCS {m}")
    ax.set_xlabel("SINR (dB)"); ax.set_ylabel("BLER (provisional AWGN model)"); ax.set_ylim(1e-5, 1.2)
    ax.grid(alpha=.3, which="both"); ax.legend(ncol=2, fontsize=8); ax.set_title("PROVISIONAL theoretical BLER, 13 PRB")
    fig.tight_layout(); fig.savefig(os.path.join(out, "fig_bler_curves.png"), dpi=130); plt.close(fig)


def bar_compare(df, metric, title, out, fname, ylabel=None):
    if not OK or df.empty:
        return
    g = df.groupby("scheduler")[metric].agg(["mean", "std", "count"])
    g["ci"] = 1.96 * g["std"].fillna(0) / g["count"].clip(lower=1) ** 0.5
    fig, ax = plt.subplots(figsize=(7.5, 4))
    ax.bar(g.index, g["mean"], yerr=g["ci"], capsize=3, color="#4c78a8")
    ax.set_title(title); ax.set_ylabel(ylabel or metric); ax.grid(axis="y", alpha=.3)
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right")
    fig.tight_layout(); fig.savefig(os.path.join(out, fname), dpi=130); plt.close(fig)


def scatter_pareto(df, x, y, group, title, out, fname):
    if not OK or df.empty:
        return
    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    for k, d in df.groupby(group):
        ax.plot(d[x], d[y], "o-", label=str(k))
    ax.set_xlabel(x); ax.set_ylabel(y); ax.set_title(title); ax.grid(alpha=.3); ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(out, fname), dpi=130); plt.close(fig)
