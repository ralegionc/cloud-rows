"""Round 3 tests: H1c, H2c, H3c, H8 on matched events; H5c fetch (COMBLE). -> results_r3.json"""
import json, os
import numpy as np, pandas as pd
from scipy import stats

ROOT = os.path.join(os.path.dirname(__file__), "..")
D = os.path.join(ROOT, "data")
R3 = os.path.join(D, "r3")
rng = np.random.default_rng(31)
NB = 2000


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
        if np.isfinite(x):
            vals.append(x)
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))] if vals else [np.nan, np.nan]


def pct(a):
    return [float(np.percentile(a, q)) for q in (10, 25, 50, 75, 90)]


def events_table():
    k = pd.read_csv(os.path.join(ROOT, "docs", "r3_labels.csv"))
    c = pd.read_csv(os.path.join(R3, "cands.csv"))
    sp = pd.read_csv(os.path.join(R3, "selected_pairs.csv"))
    m = sp.merge(k[["key", "label"]], on="key").merge(c[["key", "lam_win", "lambda_km", "n_agree", "sensor", "blh", "skt", "t2m", "u100", "v100", "lat", "lon", "date"]], on="key")
    m["lam"] = m.lam_win.fillna(m.lambda_km)
    m["ver"] = m.label.isin(["S", "S?"])
    m["strict"] = m.label.eq("S")
    v = m[m.ver]
    ev = pd.read_csv(os.path.join(R3, "events.csv"))
    dep = pd.read_csv(os.path.join(R3, "depths.csv"))
    e5 = pd.read_csv(os.path.join(R3, "era5_events.csv")).rename(columns={"key": "event", "inv": "era5_inv", "blh": "era5_blh"})
    g = v.groupby("event").agg(lam=("lam", "median"), n_fields=("lam", "size"), strict=("strict", "any"),
                               dT=("skt", "mean"), t2m=("t2m", "mean")).reset_index()
    g["dT"] = g.dT - g.t2m
    g = g.merge(ev[["event", "campaign", "time"]], on="event").merge(dep, on="event", how="left").merge(
        e5[["event", "era5_inv", "era5_blh"]], on="event", how="left")
    g["day"] = g.time.str[:10]
    return g, m


def fit(d, col):
    d = d[(d[col] > 0) & (d.lam > 0)].copy()
    d["x"] = np.log(d[col]) - d.groupby("campaign")[col].transform(lambda s: np.log(s).mean())
    d["y"] = np.log(d.lam) - d.groupby("campaign").lam.transform(lambda s: np.log(s).mean())
    return d


def slope(d):
    return float((d.x * d.y).sum() / (d.x ** 2).sum())


def h1(g, hcol):
    out = {}
    d = fit(g, hcol)
    out["pooled_fe"] = dict(n=len(d), days=d.day.nunique(), slope=slope(d), slope_ci=boot(d, slope),
                            rho=float(stats.spearmanr(d.x, d.y)[0]), rho_ci=boot(d, lambda s: stats.spearmanr(s.x, s.y)[0]),
                            var_ln_h_demeaned=float(np.var(d.x, ddof=1)))
    lo, s, r = out["pooled_fe"]["slope_ci"][0], out["pooled_fe"]["slope"], out["pooled_fe"]["rho"]
    hi = out["pooled_fe"]["slope_ci"][1]
    out["pooled_fe"]["verdict"] = ("underpowered" if len(d) < 25 else "supported" if lo > 0.3 and r >= 0.3 else
                                   "failed" if (lo <= 0 <= hi) or s <= 0 else "weak")
    dd = g[(g[hcol] > 0)]
    out["pooled_nofe"] = dict(slope=float(np.polyfit(np.log(dd[hcol]), np.log(dd.lam), 1)[0]),
                              rho=float(stats.spearmanr(dd[hcol], dd.lam)[0]))
    for camp, q in g.groupby("campaign"):
        q = q[q[hcol] > 0]
        r = dict(n=len(q), days=q.day.nunique())
        if len(q) >= 4:
            x, y = np.log(q[hcol]), np.log(q.lam)
            q = q.assign(x=x - x.mean(), y=y - y.mean())
            r.update(slope=slope(q), slope_ci=boot(q, slope), rho=float(stats.spearmanr(q[hcol], q.lam)[0]),
                     sd_ln_h=float(np.std(x, ddof=1)), median_h=float(q[hcol].median()), median_lam=float(q.lam.median()))
            ok = len(q) >= 12 and q.day.nunique() >= 5
            if ok:
                r["verdict"] = ("supported" if r["slope_ci"][0] > 0.3 and r["rho"] >= 0.3 else
                                "failed" if (r["slope_ci"][0] <= 0 <= r["slope_ci"][1]) or r["slope"] <= 0 else "weak")
            else:
                r["verdict"] = "underpowered (K8)"
        out[camp] = r
    return out


def h2(g, hcol):
    out = {}
    g = g[g[hcol] > 0].assign(AR=lambda d: d.lam / (d[hcol] / 1000))
    for name, q in list(g.groupby("campaign")) + [("pooled", g)]:
        r = dict(n=len(q), pct_10_25_50_75_90=pct(q.AR), median_ci=boot(q, lambda s: s.AR.median()))
        p = r["pct_10_25_50_75_90"]
        r["verdict"] = ("underpowered (K8)" if (name != "pooled" and (len(q) < 12 or q.day.nunique() < 5)) else
                        "supported" if 2 <= p[2] <= 6 and p[0] >= 1 and p[4] <= 12 else "failed")
        out[name] = r
    c, e = g[g.campaign == "COMBLE"], g[g.campaign == "EUREC4A"]
    ratio = c.AR.median() / e.AR.median()
    ci = boot(g, lambda s: s[s.campaign == "COMBLE"].AR.median() / s[s.campaign == "EUREC4A"].AR.median())
    h3 = dict(ratio=float(ratio), ci=ci, n_comble=len(c), n_eurec4a=len(e),
              verdict="supported" if ci[0] > 1 else ("failed" if ratio <= 1 or ci[1] < 1 else "inconclusive"))
    if len(c) < 12:
        h3["note"] = "COMBLE below K8 minimum (12 events)"
    return out, h3


def h8(g, hcol):
    out = {}
    for camp, q in g.groupby("campaign"):
        q = q[(q[hcol] > 0) & (q.era5_inv > 0)]
        e = np.log(q.era5_inv / q[hcol]); b = np.log(q.era5_blh.clip(lower=1) / q[hcol])
        out[camp] = dict(n=len(q), var_err_era5_inv=float(np.var(e, ddof=1)), male_era5_inv=float(np.median(np.abs(e))),
                         var_err_era5_blh=float(np.var(b, ddof=1)), male_era5_blh=float(np.median(np.abs(b))),
                         bias_inv=float(np.median(e)), bias_blh=float(np.median(b)))
    d = fit(g, hcol)
    v = float(np.var(d.x, ddof=1))
    out["pooled_demeaned_var_ln_h"] = v
    out["premise_holds"] = v > 0.13
    return out


def h5():
    """COMBLE fetch on the registered box sample: verified box tiles, date fixed effects, bootstrap over dates."""
    from fetch import fetch_km
    t = pd.read_csv(os.path.join(R3, "box_top.csv"))
    lab = pd.read_csv(os.path.join(ROOT, "docs", "r3_box_labels.csv"))
    v = t.merge(lab[["key", "label"]], on="key")
    v = v[v.label.isin(["S", "S?"])].copy()
    v["img_date"] = v.key.str.split("_").str[2].map(lambda s: f"{s[:4]}-{s[4:6]}-{s[6:]}" if len(s) == 8 else s)
    v["lam"] = v.lam_win.fillna(v.lambda_km)
    rows = []
    for r in v.itertuples():
        f, st = fetch_km(r.lat, r.lon, r.u100, r.v100, r.img_date, maxkm=2000.0)
        rows.append(dict(key=r.key, fetch=f, fstat=st))
    v = v.merge(pd.DataFrame(rows), on="key")
    ok = v[v.fetch.notna() & (v.lam > 0)].copy()
    out = dict(n_verified=len(v), status=v.fstat.value_counts().to_dict(), n_valid=len(ok), dates=int(ok.img_date.nunique()))
    if len(ok) >= 3:
        ok["x"] = ok.fetch / 100 - ok.groupby("img_date").fetch.transform("mean") / 100
        ok["y"] = np.log(ok.lam) - ok.groupby("img_date").lam.transform(lambda s: np.log(s).mean())
        ok["day"] = ok.img_date
        sl = lambda d: float((d.x * d.y).sum() / (d.x ** 2).sum())
        out.update(slope_per_100km=sl(ok), ci=boot(ok, sl), rho_pooled=float(stats.spearmanr(ok.fetch, ok.lam)[0]),
                   rho_within=float(stats.spearmanr(ok.x, ok.y)[0]), fetch_km_pct=pct(ok.fetch))
        if len(ok) < 30 or ok.img_date.nunique() < 5:
            out["verdict"] = "underpowered (min 30 fields over 5 dates)"
        else:
            out["verdict"] = "supported" if out["slope_per_100km"] > 0 and out["ci"][0] > 0 else "failed"
    else:
        out["verdict"] = "underpowered (min 30 fields over 5 dates)"
    return out, v


def main():
    g, m = events_table()
    res = dict(n_events_verified=g.groupby("campaign").size().to_dict(),
               days=g.groupby("campaign").day.nunique().to_dict())
    miss = g.groupby("campaign").h_m.apply(lambda s: float(s.isna().mean())).to_dict()
    res["K9_missing_h_m"] = miss
    hsel = {c: ("h_ml" if miss.get(c, 0) > 0.3 else "h_m") for c in miss}
    res["K9_depth_used"] = hsel
    g["h"] = [r[hsel[r.campaign]] for _, r in g.iterrows()]
    res["K8"] = {c: dict(n=int((q.h > 0).sum()), days=int(q[q.h > 0].day.nunique()),
                         ok=bool((q.h > 0).sum() >= 12 and q[q.h > 0].day.nunique() >= 5)) for c, q in g.groupby("campaign")}
    res["K8"]["pooled_ok"] = bool((g.h > 0).sum() >= 25)
    res["H1c"] = h1(g, "h")
    res["H1c_secondary_h_ml"] = h1(g, "h_ml")
    res["H1c_strict_only"] = h1(g[g.strict], "h") if g.strict.sum() >= 4 else "too few strict events"
    res["H2c"], res["H3c"] = h2(g, "h")
    res["H2c_secondary_h_ml"], _ = h2(g, "h_ml")
    res["H8"] = h8(g, "h")
    k = pd.read_csv(os.path.join(ROOT, "docs", "r3_pass2.csv"))
    from sklearn.metrics import cohen_kappa_score
    b1, b2 = k.label.isin(["S", "S?"]), k.label2.isin(["S", "S?"])
    res["agreement"] = dict(n=len(k), kappa_binary=float(cohen_kappa_score(b1, b2)),
                            kappa_full=float(cohen_kappa_score(k.label, k.label2)), raw_agree=float((b1 == b2).mean()),
                            fragile=bool(cohen_kappa_score(b1, b2) < 0.4))
    res["H5c"], fv = h5()
    lab = pd.read_csv(os.path.join(ROOT, "docs", "r3_labels.csv"))
    res["label_counts"] = lab.label.value_counts().to_dict()
    g.to_csv(os.path.join(ROOT, "catalogue_r3_events.csv"), index=False)
    fv.to_csv(os.path.join(R3, "fetch_comble.csv"), index=False)
    json.dump(res, open(os.path.join(ROOT, "results_r3.json"), "w"), indent=1, default=float)
    print(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
