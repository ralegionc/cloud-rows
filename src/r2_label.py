"""Round 2 labelled set: stratified draw, hashed train/test split, blind contact sheets.

python r2_label.py make      -> data/r2/label_key.csv, data/r2/sheet_XX.png
python r2_label.py merge L   -> docs/r2_labels.csv (L = text file "id label" per line)
"""
import hashlib, os, sys
import numpy as np, pandas as pd
from analysis import eligible
from montage import sheet

ROOT = os.path.join(os.path.dirname(__file__), "..")
D = os.path.join(ROOT, "data")
OUT = os.path.join(D, "r2")
N = 420


def candidates():
    g = eligible(pd.read_csv(os.path.join(D, "global_j.csv"))); g["sample"] = "global"
    i = eligible(pd.read_csv(os.path.join(D, "ice_pooled_j.csv"))); i["sample"] = "ice"
    c = pd.concat([g, i], ignore_index=True)
    c = c[c.n_agree >= 4].copy()
    c["imgdir"] = np.where(c["sample"] == "global", "img_global", "img_ice")
    c["key"] = c["sample"] + "/" + c.file
    return c


def split(sample, draw):
    h = int(hashlib.sha1(f"{sample}-{int(draw)}".encode()).hexdigest(), 16) % 100
    return "test" if h < 40 else "train"


def make(seed=20261221):
    rng = np.random.default_rng(seed)
    c = candidates()
    old = set(pd.read_csv(os.path.join(D, "blind", "key.csv")).file)
    c = c[~((c["sample"] == "global") & c.file.isin(old))]
    c["na"] = np.where(c.n_agree >= 6, "6+", c.n_agree.astype(int).astype(str))
    c["surf"] = np.where(c.sea_frac >= 0.9, "sea", np.where(c.sea_frac <= 0.1, "land", "coast"))
    cells = {k: v for k, v in c.groupby(["sample", "na", "surf"])}
    # equal shares, capped by cell size, leftover redistributed
    take = {k: 0 for k in cells}
    left = N
    while left > 0:
        open_ = [k for k in cells if take[k] < len(cells[k])]
        if not open_:
            break
        share = max(left // len(open_), 1)
        for k in open_:
            add = min(share, len(cells[k]) - take[k], left)
            take[k] += add; left -= add
            if left == 0:
                break
    pick = pd.concat([cells[k].sample(n=take[k], random_state=int(rng.integers(1e9))) for k in cells if take[k]])
    pick["split"] = [split(s, d) for s, d in zip(pick["sample"], pick.draw)]
    pick = pick.sample(frac=1, random_state=seed).reset_index(drop=True)
    pick["lid"] = np.arange(len(pick))
    os.makedirs(OUT, exist_ok=True)
    pick.to_csv(os.path.join(OUT, "label_key.csv"), index=False)
    for p in range(0, len(pick), 20):
        sub = pick.iloc[p:p + 20]
        sheet([os.path.join(D, r.imgdir, r.file) for r in sub.itertuples()], list(sub.lid),
              os.path.join(OUT, f"sheet_{p // 20:02d}.png"), ncol=5, s=230)
    print(pick.groupby(["sample", "na", "surf"]).size().to_string())
    print(pick.split.value_counts().to_dict())


def merge(path):
    lab = {}
    for line in open(path):
        p = line.split()
        if len(p) >= 2:
            lab[int(p[0])] = p[1]
    k = pd.read_csv(os.path.join(OUT, "label_key.csv"))
    k["label"] = k.lid.map(lab)
    assert k.label.notna().all(), k[k.label.isna()].lid.tolist()
    k[["lid", "sample", "file", "draw", "split", "label"]].to_csv(os.path.join(ROOT, "docs", "r2_labels.csv"), index=False)
    print(k.label.value_counts().to_dict())


if __name__ == "__main__":
    make() if sys.argv[1] == "make" else merge(sys.argv[2])
