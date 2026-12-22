"""Figures for the README. usage: python figures.py"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

R = os.path.join(os.path.dirname(__file__), "..")
F = os.path.join(R, "figures")
os.makedirs(F, exist_ok=True)
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
INK, SEA, LAND, ACC = "#222222", "#2b6cb0", "#b7791f", "#c53030"


def main():
    c = pd.read_csv(os.path.join(R, "catalogue.csv"))
    res = json.load(open(os.path.join(R, "results.json")))
    sea = c.sea_frac >= 0.9

    # 1 map
    fig, ax = plt.subplots(figsize=(9, 4.4))
    try:
        import cartopy  # noqa
    except ImportError:
        pass
    ax.scatter(c.lon[sea], c.lat[sea], s=10, c=SEA, label=f"sea ({sea.sum()})", alpha=.8)
    ax.scatter(c.lon[~sea], c.lat[~sea], s=10, c=LAND, label=f"land ({(~sea).sum()})", alpha=.8)
    ax.set_xlim(-180, 180); ax.set_ylim(-72, 82)
    ax.set_xlabel("longitude"); ax.set_ylabel("latitude")
    ax.axhline(0, color="#ddd", lw=.8, zorder=0)
    ax.legend(frameon=False, loc="lower left")
    ax.set_title("Detected cloud-street fields, MODIS Terra 2019-2023 (random sample)", loc="left")
    fig.tight_layout(); fig.savefig(os.path.join(F, "map.png"), dpi=150); plt.close(fig)

    # 2 scaling
    fig, ax = plt.subplots(figsize=(5.6, 4.6))
    ax.scatter(c.h[sea], c.lam[sea], s=9, c=SEA, alpha=.6, label="sea")
    ax.scatter(c.h[~sea], c.lam[~sea], s=9, c=LAND, alpha=.6, label="land")
    hh = np.geomspace(0.1, 5, 50)
    for a in [2, 6]:
        ax.plot(hh, a * hh, color="#999", lw=.8, ls="--")
        ax.text(hh[-1] * 0.4 if a == 6 else 4, a * (hh[-1] * 0.4 if a == 6 else 4), f"AR {a}", color="#777", fontsize=8)
    b = np.polyfit(np.log(c.h), np.log(c.lam), 1)
    ax.plot(hh, np.exp(b[1]) * hh ** b[0], color=ACC, lw=1.6, label=f"fit: slope {b[0]:.2f}")
    ax.axhspan(0, 3, color="#eee", zorder=0); ax.axhspan(16, 100, color="#eee", zorder=0)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.1, 5); ax.set_ylim(2, 25)
    ax.set_xlabel("ERA5 boundary-layer height (km)"); ax.set_ylabel("roll wavelength (km)")
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    ax.set_title("Wavelength vs BLH (grey = outside detector window)", loc="left", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(F, "scaling.png"), dpi=150); plt.close(fig)

    # 3 aspect ratio
    fig, ax = plt.subplots(figsize=(6, 4))
    bins = np.geomspace(0.5, 100, 40)
    ax.hist(c.AR, bins=bins, color="#888", alpha=.85, label=f"all ({len(c)})")
    ax.hist(c.AR[sea], bins=bins, histtype="step", color=SEA, lw=1.5, label="sea")
    ax.axvspan(2, 6, color="#f6e05e", alpha=.25, label="textbook 2-6")
    ax.axvline(2.94, color=ACC, lw=1.2, ls="--", label="SAR mean 2.94 (Stopa 2022)")
    ax.axvline(res["H2"]["median"], color=INK, lw=1.5, label=f"median {res['H2']['median']:.1f}")
    ax.set_xscale("log"); ax.set_xlabel("aspect ratio = wavelength / ERA5 BLH"); ax.set_ylabel("roll fields")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(F, "aspect_ratio.png"), dpi=150); plt.close(fig)

    # 4 orientation
    fig, ax = plt.subplots(figsize=(5, 3.6))
    ax.hist(c.dang, bins=np.arange(0, 91, 7.5), color="#4a5568")
    ax.axhline(len(c) / 12, color=ACC, ls="--", lw=1, label="chance")
    ax.set_xlabel("roll axis minus 100 m wind direction (deg)"); ax.set_ylabel("roll fields")
    ax.legend(frameon=False)
    ax.set_title(f"K3: median {c.dang.median():.0f} deg (chance 45)", loc="left", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(F, "orientation.png"), dpi=150); plt.close(fig)

    # 5 ice edge
    ip = os.path.join(R, "catalogue_ice.csv")
    if os.path.exists(ip):
        ci = pd.read_csv(ip)
        fig, axs = plt.subplots(1, 2, figsize=(9, 3.8))
        axs[0].scatter(ci.ice_km, ci.lam, s=10, c=SEA, alpha=.6)
        bb = pd.cut(ci.ice_km, np.arange(0, 701, 100))
        m = ci.groupby(bb, observed=True).lam.median()
        axs[0].plot([i.mid for i in m.index], m.values, "o-", color=ACC, label="median per 100 km")
        axs[0].set_xlabel("distance from sea-ice edge (km)"); axs[0].set_ylabel("roll wavelength (km)")
        axs[0].legend(frameon=False)
        axs[1].scatter(ci.ice_km, ci.h, s=10, c="#4a5568", alpha=.6)
        mh = ci.groupby(bb, observed=True).h.median()
        axs[1].plot([i.mid for i in mh.index], mh.values, "o-", color=ACC)
        axs[1].set_xlabel("distance from sea-ice edge (km)"); axs[1].set_ylabel("ERA5 BLH (km)")
        fig.suptitle("Ice-edge known-answer check (H5)", x=0.01, ha="left")
        fig.tight_layout(); fig.savefig(os.path.join(F, "ice_edge.png"), dpi=150); plt.close(fig)

    # 6 gallery
    ex = c.sort_values("n_agree", ascending=False)
    ex = pd.concat([ex[sea].head(4), ex[~sea].head(2), c[sea].sample(min(2, sea.sum()), random_state=3)])
    fig, axs = plt.subplots(2, 4, figsize=(10, 5.4))
    for a, (_, r) in zip(axs.ravel(), ex.iterrows()):
        a.imshow(Image.open(os.path.join(R, "data", "img_global", r.file)))
        a.set_title(f"{r.lat:.0f},{r.lon:.0f}  {r.date}\nλ {r.lam:.1f} km  h {r.h:.2f} km  AR {r.AR:.1f}", fontsize=7)
        a.axis("off")
    fig.tight_layout(); fig.savefig(os.path.join(F, "gallery.png"), dpi=130); plt.close(fig)


if __name__ == "__main__":
    main()
