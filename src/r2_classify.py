"""Round 2 classifier: fit on train labels, freeze, score held-out once (K5), score all candidates.

python r2_classify.py   -> data/r2/scores.csv, results_r2_k5.json
"""
import json, os
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import GroupKFold
from sklearn.metrics import average_precision_score
from r2_label import candidates

ROOT = os.path.join(os.path.dirname(__file__), "..")
D = os.path.join(ROOT, "data")
FEATS = ["C", "A", "R", "contrast", "mean", "cf", "n_valid", "n_agree", "lam_ratio", "p_over_med",
         "peak_width", "harm2", "ax_spread", "lam_cv", "dang", "dshear", "ws", "shear", "d_track",
         "notch_surv", "sea_frac", "ice_km", "sic_max"]
rng = np.random.default_rng(11)


def table():
    c = candidates()
    f = pd.read_csv(os.path.join(D, "r2", "features.csv"))
    c = c.merge(f, on="key", how="left")
    c["ice_km"] = c.ice_km.fillna(3000.0)
    c["sic_max"] = c.sic_max.fillna(0.0)
    c["gid"] = c["sample"] + "-" + c.draw.astype(int).astype(str)
    lab = pd.read_csv(os.path.join(ROOT, "docs", "r2_labels.csv"))
    lab["key"] = lab["sample"] + "/" + lab.file
    c = c.merge(lab[["key", "split", "label"]], on="key", how="left")
    old = pd.read_csv(os.path.join(ROOT, "docs", "blind_labels.csv"))
    old["key"] = "global/" + old.file
    c = c.merge(old[["key", "label"]].rename(columns={"label": "old_yes"}), on="key", how="left")
    return c


def models():
    return {
        "logreg": make_pipeline(StandardScaler(), LogisticRegression(C=0.5, class_weight="balanced", max_iter=2000)),
        "hgb": HistGradientBoostingClassifier(max_depth=3, learning_rate=0.05, max_iter=200,
                                              l2_regularization=1.0, class_weight="balanced", random_state=0),
    }


def oof(model, X, y, g):
    p = np.zeros(len(y))
    for tr, te in GroupKFold(5).split(X, y, g):
        m = model.fit(X[tr], y[tr])
        p[te] = m.predict_proba(X[te])[:, 1]
    return p


def threshold(p, y, target=0.85):
    best = None
    for t in np.unique(p)[::-1]:
        sel = p >= t
        if sel.sum() >= 3 and y[sel].mean() >= target:
            best = t
    return best


def boot_prec(df, nb=2000):
    groups = [g for _, g in df.groupby("gid")]
    vals = []
    for _ in range(nb):
        s = pd.concat([groups[i] for i in rng.integers(0, len(groups), len(groups))])
        a = s[s.acc]
        if len(a):
            vals.append(a.y.mean())
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))]


def track(c, name, pos):
    tr = c[(c.split == "train") & c.label.notna()].copy()
    tr["y"] = tr.label.isin(pos).astype(int)
    if name == "lenient":  # add round 1 blind labels (not in round 2 set, not test draws)
        extra = c[c.old_yes.notna() & c.label.isna()].copy()
        extra["y"] = extra.old_yes.astype(int)
        tr = pd.concat([tr, extra])
    te = c[(c.split == "test") & c.label.notna()].copy()
    te["y"] = te.label.isin(pos).astype(int)
    X, y, g = tr[FEATS].values, tr.y.values, tr.gid.values
    cv = {}
    for k, m in models().items():
        p = oof(m, X, y, g)
        cv[k] = dict(ap=float(average_precision_score(y, p)), p=p)
    best = max(cv, key=lambda k: cv[k]["ap"])
    t = threshold(cv[best]["p"], y)
    m = models()[best].fit(X, y)
    te["p"] = m.predict_proba(te[FEATS].values)[:, 1]
    te["acc"] = te.p >= t if t is not None else False
    n_acc = int(te.acc.sum())
    prec = float(te[te.acc].y.mean()) if n_acc else np.nan
    rec = float(te[te.y == 1].acc.mean()) if (te.y == 1).any() else np.nan
    ci = boot_prec(te) if n_acc else [np.nan, np.nan]
    passed = bool(n_acc and prec >= 0.80 and ci[0] >= 0.70 and rec >= 0.5)
    res = dict(track=name, n_train=len(tr), n_train_pos=int(y.sum()), cv_ap={k: v["ap"] for k, v in cv.items()},
               model=best, threshold=None if t is None else float(t), n_test=len(te), n_test_pos=int(te.y.sum()),
               n_test_acc=n_acc, precision=prec, precision_ci=ci, recall=rec, K5_pass=passed,
               test_base_rate=float(te.y.mean()),
               test_acc_labels=te[te.acc].label.value_counts().to_dict())
    if name == "lenient":
        res["strict_precision_of_lenient"] = float(te[te.acc].label.eq("S").mean()) if n_acc else np.nan
    c[f"p_{name}"] = m.predict_proba(c[FEATS].values)[:, 1]
    c[f"acc_{name}"] = c[f"p_{name}"] >= t if t is not None else False
    if best == "logreg":
        coef = m[-1].coef_[0]
        res["coef"] = dict(sorted(zip(FEATS, map(float, coef)), key=lambda kv: -abs(kv[1])))
    else:
        from sklearn.inspection import permutation_importance
        pi = permutation_importance(m, X, y, scoring="average_precision", n_repeats=10, random_state=0)
        res["perm_importance"] = dict(sorted(zip(FEATS, map(float, pi.importances_mean)), key=lambda kv: -kv[1]))
    return res


def main():
    c = table()
    out = {}
    out["strict"] = track(c, "strict", ["S"])
    out["lenient"] = track(c, "lenient", ["S", "S?"])
    c[["key", "sample", "draw", "file", "split", "label", "p_strict", "acc_strict", "p_lenient", "acc_lenient"]
      + FEATS].to_csv(os.path.join(D, "r2", "scores.csv"), index=False)
    for k in out:
        out[k]["n_accepted_global"] = int(c[(c["sample"] == "global") & c[f"acc_{k}"]].shape[0])
        out[k]["n_accepted_ice"] = int(c[(c["sample"] == "ice") & c[f"acc_{k}"]].shape[0])
    json.dump(out, open(os.path.join(ROOT, "results_r2_k5.json"), "w"), indent=1, default=float)
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
