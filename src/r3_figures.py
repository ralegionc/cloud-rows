"""Round 3 figures from catalogue_r3_events.csv and data/r3/fetch_comble.csv."""
import os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.join(os.path.dirname(__file__), "..")
FIG = os.path.join(ROOT, "figures")
COL = {"COMBLE": "#2a6fb0", "EUREC4A": "#d9822b"}


def main():
    g = pd.read_csv(os.path.join(ROOT, "catalogue_r3_events.csv"))
    g = g[g.h > 0]

    fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
    for c, q in g.groupby("campaign"):
        ax[0].scatter(q.h / 1000, q.lam, s=28, c=COL[c], label=f"{c} (n={len(q)})", alpha=0.85, edgecolor="k", lw=0.3)
    cm = g[(g.campaign == "COMBLE") & (g.h_m > 0)]
    ax[0].scatter(cm.h_m / 1000, cm.lam, s=40, facecolor="none", edgecolor=COL["COMBLE"], marker="s",
                  label=f"COMBLE, Heffter h_m where found (n={len(cm)}, post hoc)")
    hh = np.array([0.1, 4])
    for ar, ls in [(2, ":"), (4, "--"), (8, "-.")]:
        ax[0].plot(hh, ar * hh, ls, c="0.5", lw=0.8)
        ax[0].text(hh[1], ar * hh[1], f" AR {ar}", fontsize=7, va="center", color="0.4")
    ax[0].set(xscale="log", yscale="log", xlabel="measured depth h (km); COMBLE dots use h_ml (K9)", ylabel="street wavelength (km)",
              title="Wavelength vs measured depth")
    ax[0].legend(fontsize=8, frameon=False)
    ar = g.lam / (g.h / 1000)
    data = [ar[g.campaign == c] for c in ["COMBLE", "EUREC4A"]]
    ax[1].boxplot(data, tick_labels=["COMBLE", "EUREC4A"], whis=(10, 90), showfliers=True)
    ax[1].axhspan(2, 6, color="0.9", zorder=0)
    ax[1].set(yscale="log", ylabel="aspect ratio lambda / h", title="Aspect ratio (box p25-p75, whiskers p10-p90)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "r3_scaling.png"), dpi=130)
    plt.close(fig)

    fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
    q = g[g.era5_inv > 0]
    for c, s in q.groupby("campaign"):
        ax[0].scatter(s.h / 1000, s.era5_inv / 1000, s=24, c=COL[c], label=c, edgecolor="k", lw=0.3)
        ax[0].scatter(s.h / 1000, s.era5_blh / 1000, s=14, marker="x", c=COL[c], alpha=0.6)
    ax[0].plot([0.2, 4], [0.2, 4], "k:", lw=0.8)
    ax[0].set(xscale="log", yscale="log", xlabel="measured h (km)", ylabel="ERA5 (km)",
              title="ERA5 inversion base (dots) and BLH (x)")
    ax[0].legend(fontsize=8, frameon=False)
    f = pd.read_csv(os.path.join(ROOT, "data", "r3", "fetch_comble.csv"))
    f = f[f.fetch.notna()]
    for d, s in f.groupby("img_date"):
        ax[1].plot(s.fetch, s.lam, "o-", ms=4, lw=0.6, alpha=0.8)
    ax[1].set(xlabel="fetch from OSI SAF ice edge (km)", ylabel="street wavelength (km)",
              title=f"COMBLE box: fetch vs wavelength ({f.img_date.nunique()} dates)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "r3_era5_fetch.png"), dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    main()
