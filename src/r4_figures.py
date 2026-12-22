"""Round 4 figures: headline (regime diagram + roll-to-cell transition), trades diagram, shape vs instability/shear."""
import os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.join(os.path.dirname(__file__), "..")
FIG, R4 = os.path.join(ROOT, "figures"), os.path.join(ROOT, "data", "r4")
ROLL, CELL = ["S", "S?"], ["OC", "CC"]


def regime(ax, d, other, oname, title):
    d = d[d.mzL.notna() & d.U_bl.notna()]
    r, o = d[d.label.isin(ROLL)], d[d.label.isin(other)]
    ax.add_patch(plt.Rectangle((0.1, 5.5), 24.9, 30, color="#d8ebd8", zorder=0))
    ax.text(0.15, 24, "rule: rolls\n-zi/L < 25, U > 5.5", fontsize=7, color="#3a6b3a", va="top")
    ax.scatter(o.mzL, o.U_bl, s=26, marker="o", facecolor="none", edgecolor="#c0392b", label=f"{oname} (n={len(o)})")
    ax.scatter(r.mzL, r.U_bl, s=26, marker="^", c="#2a6fb0", label=f"streets (n={len(r)})")
    ax.set(xscale="log", xlim=(0.1, 1000), ylim=(0, 25), xlabel="-zi/L (zi measured, L from ERA5 fluxes)",
           ylabel="mean wind in the boundary layer (m/s)", title=title)
    ax.legend(fontsize=8, frameon=False, loc="upper right")


def main():
    p = pd.read_csv(os.path.join(R4, "patch_table.csv"))
    b = pd.read_csv(os.path.join(R4, "box_fetch.csv"))
    com, eu = p[p.campaign == "COMBLE"], p[p.campaign == "EUREC4A"]

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
    regime(ax[0], com, CELL, "open or closed cells", "COMBLE: streets vs cells near Andoya soundings")
    days = []
    for d, g in b[b.fetch.notna()].groupby("day"):
        r, c = g[g.label.isin(ROLL)], g[g.label.isin(CELL)]
        if len(r) and len(c):
            days.append((d, r.fetch.median(), c.fetch.median()))
    days.sort(key=lambda x: x[1])
    for i, (d, fr, fc) in enumerate(days):
        col = "#2a6fb0" if fc > fr else "0.6"
        ax[1].plot([fr, fc], [i, i], "-", c=col, lw=1)
        ax[1].scatter([fr], [i], marker="^", c="#2a6fb0", s=30, zorder=3)
        ax[1].scatter([fc], [i], marker="o", facecolor="white", edgecolor="#c0392b", s=30, zorder=3)
    ax[1].set_yticks(range(len(days)), [d for d, _, _ in days], fontsize=7)
    ax[1].set(xlabel="fetch from the OSI SAF ice edge (km), median per date",
              title=f"Streets give way to cells downstream ({sum(fc > fr for _, fr, fc in days)} of {len(days)} dates)")
    ax[1].scatter([], [], marker="^", c="#2a6fb0", label="streets"); ax[1].scatter([], [], marker="o", facecolor="white", edgecolor="#c0392b", label="cells")
    ax[1].legend(fontsize=8, frameon=False, loc="lower right")
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "r4_headline.png"), dpi=130); plt.close(fig)

    fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
    regime(ax[0], eu, ["CU"], "unorganised cumulus", "EUREC4A: streets vs unorganised cumulus")
    g = pd.read_csv(os.path.join(ROOT, "catalogue_r4_events.csv"))
    g = g[(g.mzL > 0) & g.shear.notna()]
    for c, col in [("COMBLE", "#2a6fb0"), ("EUREC4A", "#d9822b")]:
        q = g[g.campaign == c]
        ax[1].scatter(q.mzL, q.AR, c=col, s=28, label=c, edgecolor="k", lw=0.3)
        ax[2].scatter(q.shear * 1000, q.AR, c=col, s=28, label=c, edgecolor="k", lw=0.3)
    ax[1].set(xscale="log", yscale="log", xlabel="-zi/L", ylabel="aspect ratio wavelength / h_m",
              title="Aspect ratio vs instability (theory: rises)")
    ax[2].set(yscale="log", xlabel="bulk shear 100 m to 0.9 zi (10^-3 s^-1)", ylabel="aspect ratio",
              title="Aspect ratio vs shear (theory: falls)")
    ax[1].legend(fontsize=8, frameon=False)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "r4_trades_shape.png"), dpi=130); plt.close(fig)


if __name__ == "__main__":
    main()
