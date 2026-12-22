"""Round 3: score matched patches with the frozen lenient classifier, pick top 3 per event, make blind sheets.

python r3_select.py matched   -> data/r3/cands.csv, data/r3/label_key.csv, data/r3/sheet_XX.png
"""
import os, sys
import numpy as np, pandas as pd
from analysis import eligible
from montage import sheet
from r2_classify import FEATS

ROOT = os.path.join(os.path.dirname(__file__), "..")
D = os.path.join(ROOT, "data")
R3 = os.path.join(D, "r3")
CAP, TOP, SEED = 300, 3, 2026122


def scored(path_j, feat_out):
    import r2_features as F
    from r3_model import lenient_model
    p = pd.read_csv(path_j)
    e = eligible(p)
    e = e[e.sea_frac >= 0.5].copy()
    e["imgdir"] = "img_r3"
    if not os.path.exists(feat_out):
        F.run(e, feat_out, threads=4)
    f = pd.read_csv(feat_out)
    e = e.merge(f, on="key", how="left")
    e["ice_km"] = e.ice_km.fillna(3000.0); e["sic_max"] = e.sic_max.fillna(0.0)
    # Deviation R3-1: NaN features (patches with < 2 valid windows) imputed with round 2 training medians
    from r2_classify import table
    med = table()[FEATS].median()
    X = e[FEATS].fillna(med)
    m, _ = lenient_model()
    e["p_lenient"] = m.predict_proba(X.values)[:, 1]
    e["n_imputed"] = e[FEATS].isna().sum(axis=1)
    return e


def matched():
    e = scored(os.path.join(R3, "patches_j.csv"), os.path.join(R3, "features.csv"))
    ev = pd.read_csv(os.path.join(R3, "events.csv"))
    m = pd.read_csv(os.path.join(R3, "match.csv")).merge(ev[["event", "campaign"]], on="event")
    m = m.merge(e[["key", "p_lenient"]], on="key")
    top = m.sort_values("p_lenient", ascending=False).groupby("event").head(TOP)
    rng = np.random.default_rng(SEED)
    keep = []
    for camp, g in top.groupby("campaign"):
        evs = list(g.event.unique())
        rng.shuffle(evs)
        chosen, keys = [], set()
        for x in evs:
            new = set(g[g.event == x].key) - keys
            if len(keys | new) > CAP:
                continue
            chosen.append(x); keys |= new
        keep.append(g[g.event.isin(chosen)])
    top = pd.concat(keep)
    top.to_csv(os.path.join(R3, "selected_pairs.csv"), index=False)
    e.to_csv(os.path.join(R3, "cands.csv"), index=False)
    keys = top.drop_duplicates("key")[["key", "campaign"]]
    print("events", top.event.nunique(), "images", len(keys), keys.campaign.value_counts().to_dict())
    return e[e.key.isin(keys.key)]


def make_sheets(sel, prefix, start_id=0):
    sel = sel.sample(frac=1, random_state=SEED).reset_index(drop=True)
    sel["lid"] = np.arange(start_id, start_id + len(sel))
    for p in range(0, len(sel), 20):
        s = sel.iloc[p:p + 20]
        sheet([os.path.join(D, "img_r3", f) for f in s.file], list(s.lid),
              os.path.join(R3, f"{prefix}_{p // 20:02d}.png"), ncol=5, s=230)
    return sel[["lid", "key", "file"]]


if __name__ == "__main__":
    if sys.argv[1] == "matched":
        sel = matched()
        k = make_sheets(sel, "sheet")
        k.to_csv(os.path.join(R3, "label_key.csv"), index=False)
        print(len(k), "images on", (len(k) + 19) // 20, "sheets")
        os._exit(0)
