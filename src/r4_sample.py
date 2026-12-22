"""Round 4 random sets (ROUND4_PREREG.md): COMBLE all unlabelled matched patches, EUREC4A 1 per event,
box 5 random per date and sensor. One shuffled blind sheet series -> data/r4/sheet_XX.png, data/r4/label_key.csv."""
import os
import numpy as np, pandas as pd
from analysis import eligible
from montage import sheet

ROOT = os.path.join(os.path.dirname(__file__), "..")
D = os.path.join(ROOT, "data")
R3, R4 = os.path.join(D, "r3"), os.path.join(D, "r4")
SEED = 2026124


def main():
    rng = np.random.default_rng(SEED)
    lab = set(pd.read_csv(os.path.join(ROOT, "docs", "r3_labels.csv")).key) | set(
        pd.read_csv(os.path.join(ROOT, "docs", "r3_box_labels.csv")).key)
    c = pd.read_csv(os.path.join(R3, "cands.csv"))
    ev = pd.read_csv(os.path.join(R3, "events.csv"))
    mt = pd.read_csv(os.path.join(R3, "match.csv")).merge(ev[["event", "campaign"]], on="event")
    mt = mt[mt.key.isin(c.key) & ~mt.key.isin(lab)]
    com = mt[mt.campaign == "COMBLE"].drop_duplicates("key")[["key"]].assign(set="comble_random")
    eu = mt[mt.campaign == "EUREC4A"]
    rows = []
    for e, g in eu.groupby("event"):
        rows.append(g.key.iloc[rng.integers(len(g))])
    eu = pd.DataFrame(dict(key=sorted(set(rows)))).assign(set="eurec4a_random")
    eu = eu[~eu.key.isin(com.key)]
    box = []
    for f in [os.path.join(R3, "box_j.csv"), os.path.join(R4, "box_new_j.csv")]:
        b = eligible(pd.read_csv(f))
        box.append(b[(b.sea_frac >= 0.5) & ~b.key.isin(lab)])
    b = pd.concat(box)
    b["ds"] = b.key.str.split("_").str[1] + "_" + b.key.str.split("_").str[2]
    pick = []
    for _, g in b.groupby("ds"):
        idx = rng.choice(len(g), size=min(5, len(g)), replace=False)
        pick.append(g.iloc[idx][["key"]])
    bx = pd.concat(pick).assign(set="box_random")
    sel = pd.concat([com, eu, bx]).drop_duplicates("key")
    files = pd.concat([c[["key", "file"]], b[["key", "file"]]]).drop_duplicates("key")
    sel = sel.merge(files, on="key")
    sel = sel.sample(frac=1, random_state=SEED).reset_index(drop=True)
    sel["lid"] = np.arange(4000, 4000 + len(sel))
    for p in range(0, len(sel), 20):
        s = sel.iloc[p:p + 20]
        sheet([os.path.join(D, "img_r3", f) for f in s.file], list(s.lid),
              os.path.join(R4, f"sheet_{p // 20:02d}.png"), ncol=5, s=230)
    sel[["lid", "key", "file", "set"]].to_csv(os.path.join(R4, "label_key.csv"), index=False)
    print(sel.set.value_counts().to_dict(), "dates", b.ds.str[-10:].nunique(), "sheets", (len(sel) + 19) // 20)


if __name__ == "__main__":
    main()
