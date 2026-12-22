"""Round 4 tests (docs/ROUND4_PREREG.md): H4a, H4a-T, H4b (+zL, h, g), H4c -> results_r4.json"""
import json, os
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score

ROOT = os.path.join(os.path.dirname(__file__), "..")
R3, R4 = os.path.join(ROOT, "data", "r3"), os.path.join(ROOT, "data", "r4")
rng = np.random.default_rng(41)
NB = 2000
ROLL, CELL = ["S", "S?"], ["OC", "CC"]


def boot(df, fn, key="day"):
    df = df.reset_index(drop=True)
    g = [np.asarray(ix) for ix in df.groupby(key).indices.values()]
    vals = []
    for _ in range(NB):
        s = df.iloc[np.concatenate([g[i] for i in rng.integers(0, len(g), len(g))])]
        try:
            x = fn(s)
        except Exception:
            continue
        if x is not None and np.isfinite(x):
            vals.append(x)
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))] if len(vals) > 100 else [np.nan, np.nan]


def table():
    p = pd.read_csv(os.path.join(R4, "patches.csv"))
    f = pd.read_csv(os.path.join(R4, "fluxes.csv")).drop_duplicates("key")
    p = p.drop(columns=["blh", "u100", "v100"]).merge(f, on="key", how="left")
    p["day"] = p.key.str.split("_").str[-3]
    p["roll"] = p.label.isin(ROLL)
    # matched patches -> nearest event in time
    mt = pd.read_csv(os.path.join(R3, "match.csv"))
    mt = mt.assign(adt=mt.dt_h.abs()).sort_values("adt").drop_duplicates("key")
    ev = pd.read_csv(os.path.join(R3, "events.csv"))[["event", "campaign"]]
    w = pd.read_csv(os.path.join(R4, "winds.csv"))
    p = p.merge(mt[["key", "event"]], on="key", how="left").merge(ev, on="event", how="left").merge(w, on="event", how="left")
    p.loc[p.key.str.startswith("box_"), "campaign"] = "COMBLE_box"
    p["unstable"] = p.wthv > 0
    p["mzL"] = np.where(p.unstable, -p.zi / p.L, np.nan)
    p["mzL_sens"] = np.where(p.unstable, -p.zi_sens / p.L, np.nan)
    p["mzL_era5"] = np.where(p.unstable, -p.blh / p.L, np.nan)
    p["U100"] = np.hypot(p.u100, p.v100)
    return p


def ba(d, z="mzL", u="U_bl"):
    pred = (d[z] < 25) & (d[u] > 5.5)
    r = d.roll.values
    return 0.5 * (pred[r].mean() + (~pred[~r]).mean())


def occurrence(d, neg, z="mzL", u="U_bl", tag=""):
    d = d[d.label.isin(ROLL + neg)].copy()
    d["roll"] = d.label.isin(ROLL)
    n_all = len(d[d[z.replace("mzL", "zi") if z != "mzL_era5" else "blh"].notna() & d[u].notna()]) if z != "mzL_era5" else len(d)
    stable_frac = float((~d.unstable[d.wthv.notna()]).mean()) if d.wthv.notna().any() else np.nan
    v = d[d[z].notna() & d[u].notna()]
    out = dict(n_roll=int(v.roll.sum()), n_other=int((~v.roll).sum()), days=int(v.day.nunique()),
               stable_or_neutral_frac=stable_frac, n_before_stability=int(n_all))
    if out["n_roll"] < 3 or out["n_other"] < 3:
        out["verdict"] = "underpowered"
        return out
    out["BA"] = float(ba(v, z, u)); out["BA_ci"] = boot(v, lambda s: ba(s, z, u))
    pred = (v[z] < 25) & (v[u] > 5.5)
    out["confusion"] = dict(roll_pred_roll=int((pred & v.roll).sum()), roll_pred_other=int((~pred & v.roll).sum()),
                            other_pred_roll=int((pred & ~v.roll).sum()), other_pred_other=int((~pred & ~v.roll).sum()))
    out["AUC_mzL_other_higher"] = float(roc_auc_score(~v.roll, v[z]))
    out["AUC_U_roll_higher"] = float(roc_auc_score(v.roll, v[u]))
    out["median_mzL"] = dict(roll=float(v[v.roll][z].median()), other=float(v[~v.roll][z].median()))
    out["median_U"] = dict(roll=float(v[v.roll][u].median()), other=float(v[~v.roll][u].median()))
    out["frac_mzL_below_25"] = dict(roll=float((v[v.roll][z] < 25).mean()), other=float((v[~v.roll][z] < 25).mean()))
    # post hoc best single threshold on -zi/L
    best = max(((0.5 * ((v[v.roll][z] < t).mean() + (v[~v.roll][z] >= t).mean()), t) for t in np.unique(v[z])), key=lambda x: x[0])
    out["posthoc_best_threshold_mzL"] = dict(threshold=float(best[1]), BA=float(best[0]))
    ok = out["n_roll"] >= 15 and out["n_other"] >= 15 and (out["days"] >= 5 or tag == "T")
    if not ok:
        out["verdict"] = "underpowered (K10)"
    elif stable_frac > 0.4:
        out["verdict"] = "void (K11)"
    else:
        lo = out["BA_ci"][0]
        out["verdict"] = "supported" if out["BA"] >= 0.65 and lo > 0.5 else ("failed" if lo <= 0.5 else "weak")
    return out


def transition(b):
    from fetch import fetch_km
    rows = []
    for r in b.itertuples():
        f, st = fetch_km(r.lat, r.lon, r.u100, r.v100, r.day, maxkm=2000.0)
        rows.append(dict(key=r.key, fetch=f, fstat=st))
    b = b.merge(pd.DataFrame(rows), on="key")
    out = dict(fetch_status=b.fstat.value_counts().to_dict())
    res = {}
    for col, name in [("fetch", "H4b"), ("mzL_era5", "H4b-zL"), ("blh", "H4b-h")]:
        diffs = []
        for d, g in b[b[col].notna() & b.label.isin(ROLL + CELL)].groupby("day"):
            r, c = g[g.label.isin(ROLL)], g[g.label.isin(CELL)]
            if len(r) and len(c):
                diffs.append(dict(day=d, diff=float(c[col].median() - r[col].median()), n_roll=len(r), n_cell=len(c),
                                  mid=float((c[col].median() + r[col].median()) / 2)))
        dd = pd.DataFrame(diffs)
        x = dict(n_dates=len(dd))
        if len(dd) >= 2:
            x.update(mean_diff=float(dd["diff"].mean()), ci=boot(dd, lambda s: s["diff"].mean()),
                     dates_positive=int((dd["diff"] > 0).sum()))
        if len(dd) < 6:
            x["verdict"] = "underpowered (K12)"
        else:
            x["verdict"] = "supported" if x["mean_diff"] > 0 and x["ci"][0] > 0 else "failed"
        res[name] = x
        if col == "fetch":
            tr = dd
    # H4b-g: transition fetch vs BLH growth with fetch
    g_rows = []
    for _, t in tr.iterrows() if len(tr) else []:
        g = b[(b.day == t.day) & b.fetch.notna() & b.blh.notna()]
        if len(g) >= 3 and g.fetch.std() > 0:
            g_rows.append(dict(day=t.day, mid=t.mid, growth=float(np.polyfit(g.fetch / 100, g.blh, 1)[0])))
    gg = pd.DataFrame(g_rows)
    if len(gg) >= 4:
        res["H4b-g"] = dict(n_dates=len(gg), rho=float(stats.spearmanr(gg.growth, gg.mid)[0]),
                            rho_ci=boot(gg, lambda s: stats.spearmanr(s.growth, s.mid)[0]), verdict="descriptive")
    else:
        res["H4b-g"] = dict(n_dates=len(gg), verdict="descriptive, too few dates")
    out.update(res)
    return out, b


def shape(p):
    g = pd.read_csv(os.path.join(ROOT, "catalogue_r3_events.csv"))
    g = g[g.h_m > 0].copy()
    sp = pd.read_csv(os.path.join(R3, "selected_pairs.csv"))
    lab = pd.read_csv(os.path.join(ROOT, "docs", "r3_labels.csv"))
    v = sp.merge(lab[["key", "label"]], on="key")
    v = v[v.label.isin(ROLL)].merge(p[["key", "L", "wthv"]], on="key")
    v = v.merge(g[["event", "h_m"]], on="event")
    v["mz"] = np.where(v.wthv > 0, -v.h_m / v.L, np.nan)
    e = v.groupby("event").mz.median().rename("mzL").reset_index()
    w = pd.read_csv(os.path.join(R4, "winds.csv"))[["event", "shear", "U_bl"]]
    g = g.merge(e, on="event", how="left").merge(w, on="event", how="left")
    g["AR"] = g.lam / (g.h_m / 1000)
    ok = g[(g.mzL > 0) & g.shear.notna()].copy()
    out = dict(n=len(ok), n_by_campaign=ok.campaign.value_counts().to_dict(), days=int(ok.day.nunique()),
               n_unstable_missing=int(((g.mzL <= 0) | g.mzL.isna()).sum()), n_shear_missing=int(g.shear.isna().sum()))

    def fit(d, fe=True):
        X = np.c_[np.log(d.mzL), d.shear * 1000]
        if fe and d.campaign.nunique() > 1:
            X = np.c_[X, (d.campaign == "COMBLE").astype(float)]
        X = np.c_[np.ones(len(d)), X]
        return np.linalg.lstsq(X, np.log(d.AR), rcond=None)[0]

    for name, d in [("pooled_fe", ok), ("EUREC4A", ok[ok.campaign == "EUREC4A"])]:
        if len(d) < 6:
            out[name] = dict(n=len(d), verdict="underpowered")
            continue
        b = fit(d)
        ci1, ci2 = boot(d, lambda s: fit(s)[1]), boot(d, lambda s: fit(s)[2])
        r = dict(n=len(d), coef_ln_mzL=float(b[1]), ci_ln_mzL=ci1, coef_shear_per_1e3=float(b[2]), ci_shear=ci2,
                 rho_AR_mzL=float(stats.spearmanr(d.AR, d.mzL)[0]), rho_AR_shear=float(stats.spearmanr(d.AR, d.shear)[0]),
                 median_mzL=float(d.mzL.median()), median_shear_per_s=float(d.shear.median()))
        enough = len(d) >= 20
        r["verdict_instability"] = ("underpowered (K12)" if not enough else
                                    "supported" if b[1] > 0 and ci1[0] > 0 else "failed")
        r["verdict_shear"] = ("underpowered (K12)" if not enough else
                              "supported" if b[2] < 0 and ci2[1] < 0 else "failed")
        out[name] = r
    return out, g


def main():
    p = table()
    res = dict(n_patches=len(p), labels=p.label.value_counts().to_dict())
    m = p[p.campaign.isin(["COMBLE", "EUREC4A"])]
    com, eu = m[m.campaign == "COMBLE"], m[m.campaign == "EUREC4A"]
    res["H4a"] = occurrence(com, CELL)
    res["H4a_sens_era5_inv_fill"] = occurrence(com, CELL, z="mzL_sens", u="U_bl_sens")
    res["H4a-T"] = occurrence(eu, ["CU"], tag="T")
    res["H4a_box_era5"] = occurrence(p[p.campaign == "COMBLE_box"], CELL, z="mzL_era5", u="U100")
    b = p[p.campaign == "COMBLE_box"].copy()
    res["H4b"], bt = transition(b)
    res["H4c"], ge = shape(p)
    p.to_csv(os.path.join(R4, "patch_table.csv"), index=False)
    bt.to_csv(os.path.join(R4, "box_fetch.csv"), index=False)
    ge.to_csv(os.path.join(ROOT, "catalogue_r4_events.csv"), index=False)
    json.dump(res, open(os.path.join(ROOT, "results_r4.json"), "w"), indent=1, default=float)
    print(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
