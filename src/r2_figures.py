"""Round 2 figures. usage: python r2_figures.py"""
import json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
from PIL import Image

R = os.path.join(os.path.dirname(__file__), "..")
F = os.path.join(R, "figures")
D = os.path.join(R, "data")
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
INK, SEA, LAND, ACC, GREY = "#222222", "#2b6cb0", "#b7791f", "#c53030", "#999999"
REG = {"CAO": "#2b6cb0", "trade": "#38a169", "continental": "#b7791f", "other": "#999999"}


def main():
    res = json.load(open(os.path.join(R, "results_r2.json")))
    k5 = json.load(open(os.path.join(R, "results_r2_k5.json")))
    s = pd.read_csv(os.path.join(D, "r2", "scores.csv"))
    t = s[(s.split == "test") & s.label.notna()]

    # 1 held-out precision-recall
    fig, ax = plt.subplots(figsize=(5.6, 4.4))
    for k, pos, col in [("strict", ["S"], INK), ("lenient", ["S", "S?"], SEA)]:
        y = t.label.isin(pos).astype(int).values; p = t[f"p_{k}"].values
        o = np.argsort(-p); ys = y[o]
        tp = np.cumsum(ys); prec = tp / np.arange(1, len(ys) + 1); rec = tp / ys.sum()
        ax.plot(rec, prec, color=col, lw=1.6, label=f"{k} (positives {ys.sum()}/{len(ys)})")
        ax.axhline(y.mean(), color=col, lw=.8, ls=":")
        r = k5[k]
        ax.plot(r["recall"], r["precision"], "o", color=col, ms=7, mfc="white")
    ax.add_patch(plt.Rectangle((0.5, 0.8), 0.5, 0.2, color=ACC, alpha=.08))
    ax.text(0.52, 0.95, "K5 pass region", color=ACC, fontsize=9)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1.02)
    ax.set_xlabel("recall (held-out)"); ax.set_ylabel("precision (held-out)")
    ax.set_title("Classifier on the held-out labels\n(open circle = frozen threshold; dotted = base rate)", loc="left", fontsize=10)
    ax.legend(frameon=False, loc="upper right", bbox_to_anchor=(1, 0.75))
    fig.tight_layout(); fig.savefig(os.path.join(F, "r2_classifier.png"), dpi=150); plt.close(fig)

    # 2 soundings
    p = pd.read_csv(os.path.join(D, "r2", "sonde_pairs.csv"))
    b = res["B_soundings"]
    fig, axs = plt.subplots(1, 2, figsize=(9, 4.2), sharex=True, sharey=True)
    for ax, col, name in [(axs[0], "blh", "ERA5 BLH"), (axs[1], "inv", "ERA5 inversion base")]:
        ax.loglog(p.inv_sonde, p[col], "o", ms=4, color=SEA, alpha=.7)
        ax.plot([80, 5000], [80, 5000], color=GREY, lw=.8)
        ax.set_xlim(80, 5000); ax.set_ylim(80, 5000)
        ax.set_xlabel("radiosonde inversion base (m)")
        ax.set_title(f"{name}: MALE {b[col]['male']:.2f}, bias {b[col]['bias_median']:+.2f}", loc="left", fontsize=10)
    axs[0].set_ylabel("ERA5 estimate (m)")
    fig.suptitle(f"ERA5 vs IGRA soundings near candidate patches (n = {b['n_valid']})", x=0.01, ha="left")
    fig.tight_layout(); fig.savefig(os.path.join(F, "r2_soundings.png"), dpi=150); plt.close(fig)

    # 3 scaling on verified
    v = pd.read_csv(os.path.join(D, "r2", "verified_full.csv"))
    g = v[(v["sample"] == "global") & (v.h > 0)]
    e1 = res["E1_scaling"]
    fig, ax = plt.subplots(figsize=(5.6, 4.6))
    sea = g.sea_frac >= 0.9
    ax.loglog(g.h[sea], g.lam[sea], "o", ms=4, color=SEA, alpha=.75, label="sea")
    ax.loglog(g.h[~sea], g.lam[~sea], "o", ms=4, color=LAND, alpha=.75, label="land or coast")
    hx = np.geomspace(g.h.min(), g.h.max(), 50)
    c0 = np.exp(np.mean(np.log(g.lam)) - e1["ols"] * np.mean(np.log(g.h)))
    ax.plot(hx, c0 * hx ** e1["ols"], color=INK, lw=1.2, label=f"OLS slope {e1['ols']:.2f}")
    c1 = np.exp(np.mean(np.log(g.lam)) - e1["deming"] * np.mean(np.log(g.h)))
    ax.plot(hx, c1 * hx ** e1["deming"], color=ACC, lw=1.2, ls="--", label=f"Deming slope {e1['deming']:.2f}")
    for ar in (2, 4, 8):
        ax.plot(hx, ar * hx, color=GREY, lw=.6, ls=":")
        ax.text(hx[-1], ar * hx[-1], f" AR {ar}", color=GREY, fontsize=8, va="center")
    ax.set_xlabel("boundary-layer depth h (km)"); ax.set_ylabel("roll wavelength (km)")
    ax.set_title(f"Hand-verified global roll fields (n = {e1['n']})", loc="left", fontsize=10)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    fig.tight_layout(); fig.savefig(os.path.join(F, "r2_scaling.png"), dpi=150); plt.close(fig)

    # 4 aspect ratio by regime
    a = v[(v.AR > 0) & np.isfinite(v.AR)]
    order = [k for k in ["CAO", "trade", "continental", "other"] if k in set(a.regime)]
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    rgen = np.random.default_rng(0)
    for i, k in enumerate(order):
        d = a[a.regime == k].AR
        ax.scatter(i + rgen.uniform(-.18, .18, len(d)), d, s=12, color=REG[k], alpha=.7)
        q = np.percentile(d, [10, 25, 50, 75, 90])
        ax.plot([i - .3, i + .3], [q[2]] * 2, color=INK, lw=2)
        ax.plot([i, i], [q[0], q[4]], color=INK, lw=.8)
        ax.add_patch(plt.Rectangle((i - .25, q[1]), .5, q[3] - q[1], fill=False, ec=INK, lw=.8))
        ci = res["D_regimes"][k].get("median_ci")
        lab = f"{k}\nn={len(d)}\nmed {q[2]:.1f}" + (f"\n[{ci[0]:.1f}, {ci[1]:.1f}]" if ci else "")
        ax.text(i, -0.02, lab, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=8)
    ax.set_yscale("log"); ax.set_xticks([])
    ax.axhspan(2, 6, color=GREY, alpha=.12)
    ax.set_ylabel("aspect ratio wavelength / h")
    ax.set_title("Aspect ratio by regime, hand-verified fields (shaded: 2 to 6)", loc="left", fontsize=10)
    fig.subplots_adjust(bottom=0.25)
    fig.savefig(os.path.join(F, "r2_aspect_regime.png"), dpi=150); plt.close(fig)

    # 5 fetch
    f = v[v.fetch.notna()]
    fig, axs = plt.subplots(1, 2, figsize=(9.4, 4.2))
    for k, d in f.groupby("gid"):
        an = d["sample"].iloc[0] == "anchor"
        lab = str(d.date.iloc[0])[:10] if an else None
        axs[0].plot(d.fetch, d.lam, "o", ms=5 if an else 3.5, alpha=.85 if an else .5,
                    color=None if an else GREY, label=lab)
        if (d.h > 0).any():
            axs[1].plot(d.fetch, d.h, "o", ms=5 if an else 3.5, alpha=.85 if an else .5, color=None if an else GREY)
    e5 = res["E5_fetch"]
    axs[0].set_xlabel("upwind fetch from OSI SAF ice edge (km)"); axs[0].set_ylabel("roll wavelength (km)")
    axs[1].set_xlabel("upwind fetch from OSI SAF ice edge (km)"); axs[1].set_ylabel(f"h ({res['B_soundings']['best']}, km)")
    axs[0].set_title(f"FE slope {e5.get('fe_slope_per100km', np.nan):+.3f} ln-units per 100 km", loc="left", fontsize=10)
    axs[1].set_title(f"FE slope of ln h {e5.get('fe_slope_h_per100km', np.nan):+.3f} per 100 km", loc="left", fontsize=10)
    axs[0].legend(frameon=False, fontsize=8, title="anchor days (grey: other)", title_fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(F, "r2_fetch.png"), dpi=150); plt.close(fig)

    # 6 anchor gallery
    an = v[v["sample"] == "anchor"].sort_values("fetch")
    files = an.file.tolist()[:10]
    if files:
        fig, axs = plt.subplots(2, 5, figsize=(11, 4.8))
        for ax, (_, r) in zip(axs.ravel(), an.head(10).iterrows()):
            ax.imshow(Image.open(os.path.join(D, "img_anchor", r.file)))
            ft = "n/a" if not np.isfinite(r.fetch) else f"{r.fetch:.0f} km"
            ax.set_title(f"{str(r.date)[:10]}  fetch {ft}\nlambda {r.lam:.1f} km", fontsize=8)
            ax.axis("off")
        for ax in axs.ravel()[len(files):]:
            ax.axis("off")
        fig.tight_layout(); fig.savefig(os.path.join(F, "r2_anchor_gallery.png"), dpi=130); plt.close(fig)


if __name__ == "__main__":
    main()
