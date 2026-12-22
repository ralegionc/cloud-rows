"""Round 2 analysis: BLH validation (H7/K6), exploratory E1-E5 on hand-verified fields.

python r2_analysis.py -> results_r2.json, data/r2/verified_full.csv, catalogue_verified.csv
"""
import json, os
import numpy as np, pandas as pd
from scipy import stats

ROOT = os.path.join(os.path.dirname(__file__), "..")
D = os.path.join(ROOT, "data")
NB = 2000
rng = np.random.default_rng(21)


def boot(df, fn, key="gid", nb=NB):
    df = df.reset_index(drop=True)
    groups = [np.asarray(ix) for ix in df.groupby(key).indices.values()]
    vals = []
    for _ in range(nb):
        s = df.iloc[np.concatenate([groups[i] for i in rng.integers(0, len(groups), len(groups))])]
        try:
            x = fn(s)
        except Exception:
            continue
        if np.all(np.isfinite(x)):
            vals.append(x)
    v = np.array(vals)
    return np.percentile(v, [2.5, 97.5], axis=0).T.tolist() if v.ndim > 1 else [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]


def deming(x, y, delta):
    """delta = var(err_y) / var(err_x)."""
    sxx, syy = np.var(x, ddof=1), np.var(y, ddof=1)
    sxy = np.cov(x, y)[0, 1]
    return (syy - delta * sxx + np.sqrt((syy - delta * sxx) ** 2 + 4 * delta * sxy ** 2)) / (2 * sxy)


def ols(x, y):
    return np.polyfit(x, y, 1)[0]


# ---------------- Part B: soundings ----------------
def soundings(res):
    s = pd.read_csv(os.path.join(D, "igra", "sonde_inv.csv"), dtype={"sdate": str})
    s["key"] = s.station + "_" + s.sdate + "_" + s.shour.astype(str)
    e = pd.read_csv(os.path.join(D, "igra", "era5_sonde_prof.csv"))
    m = s.merge(e, on="key")
    # candidate context (dT) for a CAO-ish subset, via matches
    mt = pd.read_csv(os.path.join(D, "igra", "matches.csv"), dtype={"sdate": str})
    from r2_label import candidates
    c = candidates()[["key", "skt", "t2m", "sea_frac"]].rename(columns={"key": "ckey"})
    mt = mt.rename(columns={"key": "ckey"}).merge(c, on="ckey")
    mt["key"] = mt.station + "_" + mt.sdate + "_" + mt.shour.astype(str)
    dT = mt.groupby("key").apply(lambda g: (g.skt - g.t2m).mean(), include_groups=False).rename("dT")
    m = m.merge(dT, left_on="key", right_index=True, how="left")
    v = m.dropna(subset=["inv_sonde", "inv", "blh"]).copy()
    v = v[(v.inv_sonde > 0) & (v.inv > 0) & (v.blh > 0)]
    v["eb"] = np.log(v.blh / v.inv_sonde)
    v["ei"] = np.log(v.inv / v.inv_sonde)
    v["gid"] = v.station
    out = dict(n_soundings=len(m), n_sonde_valid=int(m.inv_sonde.notna().sum()), n_valid=len(v),
               K6_pass=len(v) >= 30)
    for k, col in [("blh", "eb"), ("inv", "ei")]:
        out[k] = dict(male=float(v[col].abs().median()), bias_median=float(v[col].median()),
                      var=float(v[col].var()), rho=float(stats.spearmanr(np.exp(v[col]) * v.inv_sonde, v.inv_sonde)[0]),
                      male_ci=boot(v, lambda d: d[col].abs().median()))
    diff = lambda d: d.ei.abs().median() - d.eb.abs().median()
    out["male_inv_minus_blh"] = float(diff(v))
    out["male_diff_ci"] = boot(v, diff)
    if out["male_diff_ci"][1] < 0:
        best = "inv"
    else:
        best = "blh"
    out["best"] = best
    out["sigma_h2"] = out[best]["var"]
    out["H7_numbers"] = "inv better" if out["male_diff_ci"][1] < 0 else ("blh better" if out["male_diff_ci"][0] > 0 else "no difference")
    cao = v[v.dT >= 2]
    out["subset_dT_ge_2"] = dict(n=len(cao), male_blh=float(cao.eb.abs().median()) if len(cao) else None,
                                 male_inv=float(cao.ei.abs().median()) if len(cao) else None)
    # robust variance (MAD-based) as sensitivity
    out["sigma_h2_mad"] = float((1.4826 * np.median(np.abs(v["e" + best[0]] - v["e" + best[0]].median()))) ** 2)
    res["B_soundings"] = out
    v[["key", "station", "inv_sonde", "blh", "inv", "dT", "dist_km" if "dist_km" in v else "key"]].to_csv(
        os.path.join(D, "r2", "sonde_pairs.csv"), index=False)
    return out


# ---------------- verified sample ----------------
def verified(best):
    v = pd.read_csv(os.path.join(D, "r2", "verified.csv"))
    f = pd.concat([pd.read_csv(os.path.join(D, "r2", "features.csv")),
                   pd.read_csv(os.path.join(D, "r2", "features_anchor.csv"))]).drop_duplicates("key")
    v = v.merge(f[["key", "lam_logvar", "dang"]], on="key", how="left")
    p = pd.read_csv(os.path.join(D, "r2", "verified_prof.csv"))[["key", "inv", "blh"]].rename(
        columns={"inv": "inv_pt", "blh": "blh_pt"})
    v = v.merge(p, on="key", how="left")
    v["lam"] = v.lam_win
    v["h"] = (v.inv_pt if best == "inv" else v.blh) / 1000.0
    v["h_blh"] = v.blh / 1000.0
    v["h_inv"] = v.inv_pt / 1000.0
    v["dT"] = v.skt - v.t2m
    v["sea"] = v.sea_frac >= 0.9
    v["lam_err2"] = v.lam_logvar / v.n_agree
    alat = v.lat.abs()
    v["regime"] = np.select(
        [v.sea & (v.dT >= 3) & (alat >= 35), v.sea & (alat < 30), v.sea_frac <= 0.1],
        ["CAO", "trade", "continental"], "other")
    v["AR"] = v.lam / v.h
    return v


def e1(v, s2, res):
    g = v[(v["sample"] == "global") & v.h.notna() & (v.h > 0) & v.lam.notna()].copy()
    x, y = np.log(g.h), np.log(g.lam)
    g["x"], g["y"] = x, y
    l2 = float(np.nanmean(g.lam_err2))
    rel = 1 - s2 / np.var(x, ddof=1)
    delta = l2 / s2
    out = dict(n=len(g), n_groups=g.gid.nunique(), ols=float(ols(x, y)), ols_ci=boot(g, lambda d: ols(d.x, d.y)),
               reliability=float(rel), lam_err2=l2, delta=float(delta),
               spearman=float(stats.spearmanr(g.h, g.lam)[0]),
               spearman_ci=boot(g, lambda d: stats.spearmanr(d.h, d.lam)[0]))
    out["atten_corrected"] = out["ols"] / rel if rel > 0 else np.nan
    out["atten_ci"] = [c / rel for c in out["ols_ci"]] if rel > 0 else [np.nan, np.nan]
    out["deming"] = float(deming(x, y, delta))
    out["deming_ci"] = boot(g, lambda d: deming(d.x, d.y, delta))
    lo = out["deming_ci"][0]
    out["verdict_if_registered"] = ("supported" if lo > 0.3 and out["spearman"] >= 0.3 else
                                   "failed" if lo <= 0 <= out["deming_ci"][1] or out["deming"] <= 0 else "weak")
    # sensitivity: alternative h
    for k in ["h_blh", "h_inv"]:
        gg = g[g[k] > 0]
        out[f"spearman_{k}"] = float(stats.spearmanr(gg[k], gg.lam)[0])
        out[f"ols_{k}"] = float(ols(np.log(gg[k]), np.log(gg.lam)))
    out["h_range_km"] = [float(g.h.min()), float(g.h.median()), float(g.h.max())]
    out["sea_only_spearman"] = float(stats.spearmanr(g[g.sea].h, g[g.sea].lam)[0])
    out["land_only_spearman"] = float(stats.spearmanr(g[g.sea_frac <= 0.1].h, g[g.sea_frac <= 0.1].lam)[0])
    res["E1_scaling"] = out


def pct(a):
    return [float(np.percentile(a, q)) for q in (10, 25, 50, 75, 90)]


def e2(v, s2, res):
    g = v[(v["sample"] == "global") & (v.AR > 0) & np.isfinite(v.AR)]
    out = dict(n=len(g), pct_10_25_50_75_90=pct(g.AR), median_ci=boot(g, lambda d: d.AR.median()),
               p10_ci=boot(g, lambda d: np.percentile(d.AR, 10)), p90_ci=boot(g, lambda d: np.percentile(d.AR, 90)))
    lv = np.var(np.log(g.AR), ddof=1)
    out["sd_lnAR_obs"] = float(np.sqrt(lv))
    out["sd_lnAR_deflated"] = float(np.sqrt(max(lv - s2 - np.nanmean(g.lam_err2), 0)))
    med = np.median(g.AR)
    out["p10_p90_deflated"] = [float(med * np.exp(-1.2816 * out["sd_lnAR_deflated"])),
                               float(med * np.exp(1.2816 * out["sd_lnAR_deflated"]))]
    out["verdict_if_registered"] = "supported" if (2 <= out["pct_10_25_50_75_90"][2] <= 6 and
                                                   out["pct_10_25_50_75_90"][0] >= 1 and out["pct_10_25_50_75_90"][4] <= 12) else "failed"
    res["E2_aspect"] = out
    # regimes, all verified samples
    a = v[(v.AR > 0) & np.isfinite(v.AR)]
    reg = {}
    for k, gg in a.groupby("regime"):
        r = dict(n=len(gg), n_groups=gg.gid.nunique(), pct_10_25_50_75_90=pct(gg.AR))
        if gg.gid.nunique() >= 3:
            r["median_ci"] = boot(gg, lambda d: d.AR.median())
        lvv = np.var(np.log(gg.AR), ddof=1) if len(gg) > 2 else np.nan
        r["sd_lnAR_obs"] = float(np.sqrt(lvv))
        r["sd_lnAR_deflated"] = float(np.sqrt(max(lvv - s2 - np.nanmean(gg.lam_err2), 0))) if np.isfinite(lvv) else None
        r["median_lam"] = float(gg.lam.median()); r["median_h"] = float(gg.h.median())
        reg[k] = r
    res["D_regimes"] = reg
    cao, tr = a[a.regime == "CAO"], a[a.regime == "trade"]
    out3 = dict(n_cao=len(cao), n_trade=len(tr))
    if len(cao) >= 20 and len(tr) >= 20:
        ct = a[a.regime.isin(["CAO", "trade"])]
        out3["ratio"] = float(cao.AR.median() / tr.AR.median())
        out3["ci"] = boot(ct, lambda d: d[d.regime == "CAO"].AR.median() / d[d.regime == "trade"].AR.median())
        out3["verdict_if_registered"] = "supported" if out3["ci"][0] > 1 else ("failed" if out3["ratio"] <= 1 or out3["ci"][1] < 1 else "inconclusive")
    else:
        out3["verdict_if_registered"] = "underpowered"
    res["E3_cao_vs_trade"] = out3
    s = a[a.sea]
    out4 = dict(n=len(s), rho=float(stats.spearmanr(s.dT, s.AR)[0]),
                ci=boot(s, lambda d: stats.spearmanr(d.dT, d.AR)[0]))
    out4["verdict_if_registered"] = "supported" if out4["ci"][0] > 0 else "failed"
    res["E4_stability"] = out4


def e5(v, res):
    from fetch import fetch_km
    cand = v[v.lat.abs() >= 40].copy()
    fc = os.path.join(D, "r2", "fetch.csv")
    if os.path.exists(fc):
        cand = cand.merge(pd.read_csv(fc), on="key", how="left")
    else:
        fk, st = [], []
        for r in cand.itertuples():
            a, b = fetch_km(r.lat, r.lon, r.u100, r.v100, str(r.date)[:10])
            fk.append(a); st.append(b)
        cand["fetch"] = fk; cand["fstat"] = st
        cand[["key", "fetch", "fstat"]].to_csv(fc, index=False)
    v = v.merge(cand[["key", "fetch", "fstat"]], on="key", how="left")
    f = v[v.fetch.notna() & v.lam.notna()].copy()
    out = dict(status=cand.fstat.value_counts().to_dict(), n_valid=len(f))
    multi = f.groupby("gid").filter(lambda d: len(d) >= 2).copy()
    out["n_groups_ge2"] = int(multi.gid.nunique())
    out["n_groups_ge3"] = int(f.groupby("gid").size().ge(3).sum())

    def fe(d, col="lam"):
        d = d.groupby("gid").filter(lambda q: len(q) >= 2)
        y = np.log(d[col]) - d.groupby("gid")[col].transform(lambda q: np.log(q).mean())
        x = d.fetch - d.groupby("gid").fetch.transform("mean")
        return float((x * y).sum() / (x * x).sum()) * 100  # per 100 km
    if len(multi) >= 4:
        out["fe_slope_per100km"] = fe(multi)
        out["fe_ci"] = boot(multi, fe)
        hm = multi[multi.h > 0]
        out["fe_slope_h_per100km"] = fe(hm, "h")
        out["fe_h_ci"] = boot(hm, lambda d: fe(d, "h"))
        out["fe_slope_blh_per100km"] = fe(multi[multi.h_blh > 0], "h_blh")
        out["verdict_if_registered"] = ("supported" if out["fe_ci"][0] > 0 else "failed")
    out["pooled_spearman"] = float(stats.spearmanr(f.fetch, f.lam)[0]) if len(f) > 3 else None
    per = {}
    for k, d in f[f["sample"] == "anchor"].groupby("date"):
        if len(d) >= 3:
            per[str(k)] = dict(n=len(d), rho=float(stats.spearmanr(d.fetch, d.lam)[0]),
                               rho_h=float(stats.spearmanr(d.fetch, d.h)[0]) if d.h.notna().sum() > 2 else None,
                               fetch_range=[float(d.fetch.min()), float(d.fetch.max())],
                               lam_range=[float(d.lam.min()), float(d.lam.max())])
    out["anchor_days"] = per
    out["K7_ok"] = bool(len(f) >= 40 and out["n_groups_ge3"] >= 3)
    res["E5_fetch"] = out
    return v


def classifier_posthoc(res):
    s = pd.read_csv(os.path.join(D, "r2", "scores.csv"))
    t = s[(s.split == "test") & s.label.notna()].copy()
    from sklearn.metrics import roc_auc_score, average_precision_score
    out = {}
    for k, pos in [("strict", ["S"]), ("lenient", ["S", "S?"])]:
        y = t.label.isin(pos).astype(int).values; p = t[f"p_{k}"].values
        o = np.argsort(-p); ys = y[o]
        tp = np.cumsum(ys); prec = tp / np.arange(1, len(ys) + 1); rec = tp / max(ys.sum(), 1)
        at = {}
        for r in (0.25, 0.5, 0.75):
            i = int(np.argmax(rec >= r)); at[str(r)] = dict(precision=float(prec[i]), n_acc=i + 1)
        out[k] = dict(auc=float(roc_auc_score(y, p)), ap=float(average_precision_score(y, p)),
                      base=float(y.mean()), precision_at_recall=at)
    res["classifier_posthoc_test"] = out


def main():
    res = {}
    b = soundings(res)
    s2 = b["sigma_h2"]
    v = verified(b["best"])
    res["verified_counts"] = v.groupby("sample").size().to_dict()
    res["verified_with_h"] = int((v.h > 0).sum())
    e1(v, s2, res)
    e2(v, s2, res)
    v = e5(v, res)
    classifier_posthoc(res)
    k5 = json.load(open(os.path.join(ROOT, "results_r2_k5.json")))
    res["K5"] = {k: {a: k5[k][a] for a in ("model", "threshold", "n_test", "n_test_pos", "n_test_acc",
                                           "precision", "precision_ci", "recall", "K5_pass", "n_accepted_global")} for k in k5}
    v.to_csv(os.path.join(D, "r2", "verified_full.csv"), index=False)
    v[["sample", "source", "label", "date", "hour", "lat", "lon", "lam", "h", "h_blh", "h_inv", "AR", "dT", "sea_frac",
       "regime", "u100", "v100", "dang", "fetch", "fstat", "file"]].round(4).to_csv(
        os.path.join(ROOT, "catalogue_verified.csv"), index=False)
    json.dump(res, open(os.path.join(ROOT, "results_r2.json"), "w"), indent=1, default=float)
    print(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
