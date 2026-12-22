"""Pre-registered tests. usage: python analysis.py  (reads data/global_j.csv, data/ice_j.csv)"""
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

D = os.path.join(os.path.dirname(__file__), "..", "data")
NB = 2000
rng = np.random.default_rng(7)


def eligible(d):
    return d[(d.status == "ok") & (d.sd < 0.005) & (d.sic_max.fillna(0) < 0.15)
             & (d.cf >= 0.05) & (d.cf <= 0.9)].copy()


def rolls(d):
    r = eligible(d)
    r = r[r.n_agree >= 5].copy()
    r["lam"] = r.lam_win
    r["h"] = r.blh / 1000.0
    r["AR"] = r.lam / r.h
    r["dT"] = r.skt - r.t2m
    r["sea"] = r.sea_frac >= 0.9
    r["axis"] = (r.theta_win + 90) % 180
    r["wdir"] = np.degrees(np.arctan2(r.v100, r.u100)) % 180
    r["dang"] = np.abs(((r.axis - r.wdir) + 90) % 180 - 90)
    r["ws"] = np.hypot(r.u100, r.v100)
    return r


def cluster_boot(df, fn, key="draw", nb=NB):
    groups = {k: g for k, g in df.groupby(key)}
    keys = np.array(list(groups))
    out = []
    for _ in range(nb):
        s = pd.concat([groups[k] for k in rng.choice(keys, len(keys))])
        try:
            out.append(fn(s))
        except Exception:
            pass
    out = np.array(out, float)
    return np.nanpercentile(out, [2.5, 97.5]).tolist()


def slope(df, x, y):
    return np.polyfit(df[x], df[y], 1)[0]


def main():
    res = {}
    g = pd.read_csv(os.path.join(D, "global_j.csv"))
    el = eligible(g)
    r = rolls(g)
    r = r[r.h > 0.05]
    res["n_patches"] = int((g.status == "ok").sum())
    res["n_eligible"] = len(el)
    res["n_rolls"] = len(r)
    res["n_rolls_sea"] = int(r.sea.sum())
    res["roll_rate"] = len(r) / len(el)
    r.to_csv(os.path.join(D, "..", "catalogue.csv"), index=False,
             columns=["date", "hour", "lat", "lon", "lam", "axis", "n_agree", "cf", "blh", "h", "AR",
                      "u100", "v100", "ws", "dang", "t2m", "skt", "sst", "dT", "sea_frac", "tcc", "file"])

    # K3 orientation
    res["K3_median_axis_wind_deg"] = float(r.dang.median())
    res["K3_frac_within_30"] = float((r.dang <= 30).mean())
    res["K3_pass"] = res["K3_median_axis_wind_deg"] <= 30
    # K4
    res["K4_global_pass"] = len(r) >= 300

    # H1 scaling
    r["llam"] = np.log(r.lam)
    r["lh"] = np.log(r.h)
    s = slope(r, "lh", "llam")
    ci = cluster_boot(r, lambda d: slope(d, "lh", "llam"))
    rho = stats.spearmanr(r.lam, r.h).correlation
    rho_ci = cluster_boot(r, lambda d: stats.spearmanr(d.lam, d.h).correlation)
    res["H1"] = dict(slope=s, ci=ci, spearman=rho, spearman_ci=rho_ci,
                     verdict="supported" if ci[0] > 0.3 and rho >= 0.3 else ("weak" if ci[0] > 0 else "failed"))
    for name, sub in [("sea", r[r.sea]), ("land", r[~r.sea])]:
        if len(sub) > 20:
            res[f"H1_{name}"] = dict(n=len(sub), slope=slope(sub, "lh", "llam"),
                                    ci=cluster_boot(sub, lambda d: slope(d, "lh", "llam"), nb=1000),
                                    spearman=stats.spearmanr(sub.lam, sub.h).correlation)

    # H2 aspect ratio
    q = np.percentile(r.AR, [10, 25, 50, 75, 90])
    res["H2"] = dict(p10=q[0], p25=q[1], median=q[2], p75=q[3], p90=q[4],
                     median_ci=cluster_boot(r, lambda d: d.AR.median()),
                     geo_mean=float(np.exp(np.log(r.AR).mean())),
                     verdict="supported" if 2 <= q[2] <= 6 and q[0] >= 1 and q[4] <= 12 else "failed")
    # truncation: BLH range where a 2..6 AR band fits inside 3..16 km
    res["H2_truncation_note"] = "AR 2-6 fits fully inside the 3-16 km window only for 1.5 <= h <= 2.67 km"
    mid = r[(r.h >= 1.5) & (r.h <= 2.67)]
    if len(mid) > 10:
        res["H2_untruncated_band"] = dict(n=len(mid), median=float(mid.AR.median()),
                                          p10=float(np.percentile(mid.AR, 10)), p90=float(np.percentile(mid.AR, 90)))

    # H3 CAO vs non-CAO sea rolls
    sea = r[r.sea].copy()
    cao = sea[sea.dT >= 4]
    non = sea[sea.dT < 4]
    res["H3"] = dict(n_cao=len(cao), n_non=len(non))
    if len(cao) >= 10 and len(non) >= 10:
        ratio = cao.AR.median() / non.AR.median()
        ci = cluster_boot(sea, lambda d: d[d.dT >= 4].AR.median() / d[d.dT < 4].AR.median())
        res["H3"].update(ratio=ratio, ci=ci, med_cao=cao.AR.median(), med_non=non.AR.median(),
                         verdict="supported" if ci[0] > 1 else ("failed" if ci[1] < 1 or ratio <= 1 else "inconclusive"))
    # H4 AR vs dT in sea rolls
    rho = stats.spearmanr(sea.AR, sea.dT).correlation
    ci = cluster_boot(sea, lambda d: stats.spearmanr(d.AR, d.dT).correlation)
    res["H4"] = dict(n=len(sea), spearman=rho, ci=ci,
                     verdict="supported" if ci[0] > 0 else ("failed" if rho <= 0 or ci[0] <= 0 else ""))
    if ci[0] <= 0:
        res["H4"]["verdict"] = "failed" if ci[1] < 0 or rho <= 0 else "inconclusive"

    # H5 ice edge
    ip = os.path.join(D, "ice_pooled_j.csv")
    if os.path.exists(ip):
        ice = pd.read_csv(ip)
        ri = rolls(ice)
        ri = ri[ri.h > 0.05]
        ri.to_csv(os.path.join(D, "..", "catalogue_ice.csv"), index=False,
                  columns=["date", "hour", "lat", "lon", "lam", "axis", "n_agree", "cf", "blh", "h", "AR",
                           "ws", "dang", "dT", "ice_km", "file"])
        res["n_ice_eligible"] = len(eligible(ice))
        res["n_ice_rolls"] = len(ri)
        res["K4_ice_pass"] = len(ri) >= 60

        def fe_slope(d):
            d = d.copy()
            d["y"] = np.log(d.lam) - d.groupby("draw").lam.transform(lambda v: np.log(v).mean())
            d["x"] = d.ice_km / 100 - d.groupby("draw").ice_km.transform("mean") / 100
            d = d[d.groupby("draw").lam.transform("size") >= 2]
            return (d.x * d.y).sum() / (d.x ** 2).sum()

        s = fe_slope(ri)
        ci = cluster_boot(ri, fe_slope)
        res["H5"] = dict(n=len(ri), n_draws_multi=int((ri.groupby("draw").size() >= 2).sum()),
                         slope_per_100km=s, ci=ci,
                         pooled_spearman=stats.spearmanr(ri.lam, ri.ice_km).correlation,
                         pooled_slope_per_100km=float(np.polyfit(ri.ice_km / 100, np.log(ri.lam), 1)[0]),
                         blh_vs_dist_spearman=stats.spearmanr(ri.h, ri.ice_km).correlation,
                         verdict="supported" if ci[0] > 0 else "failed")
        res["ice_K3_median_dang"] = float(ri.dang.median())

    # exploratory
    res["explore_land_sea_AR"] = {k: dict(n=int(len(v)), median=float(v.AR.median()))
                                  for k, v in [("sea", r[r.sea]), ("land", r[~r.sea])]}
    bands = pd.cut(r.lat.abs(), [0, 20, 40, 60, 90])
    res["explore_AR_by_abslat"] = {str(k): dict(n=int(len(v)), median=float(v.AR.median()),
                                                lam=float(v.lam.median()), h=float(v.h.median()))
                                   for k, v in r.groupby(bands, observed=True)}
    with open(os.path.join(D, "..", "results.json"), "w") as f:
        json.dump(res, f, indent=1, default=float)
    print(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
