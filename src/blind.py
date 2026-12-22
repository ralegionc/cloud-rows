"""K2 blind precision check.

python blind.py make   -> data/blind/sheet_*.png + data/blind/key.csv (scores hidden in sheets)
python blind.py score LABELS  -> LABELS is a comma list of blind ids judged to show rolls
"""
import os
import sys

import numpy as np
import pandas as pd

from analysis import eligible
from montage import sheet

D = os.path.join(os.path.dirname(__file__), "..", "data")
B = os.path.join(D, "blind")


def make():
    g = pd.read_csv(os.path.join(D, "global_j.csv"))
    el = eligible(g)
    el = el[el.file.notna()]
    det = el[el.n_agree >= 5].sample(min(100, (el.n_agree >= 5).sum()), random_state=11)
    rej = el[el.n_agree < 5].sample(50, random_state=12)
    k = pd.concat([det.assign(detected=1), rej.assign(detected=0)]).sample(frac=1, random_state=13)
    k["blind_id"] = np.arange(len(k))
    os.makedirs(B, exist_ok=True)
    k[["blind_id", "detected", "file", "n_agree", "lam_win"]].to_csv(os.path.join(B, "key.csv"), index=False)
    for p in range(0, len(k), 24):
        sub = k.iloc[p:p + 24]
        sheet([os.path.join(D, "img_global", f) for f in sub.file], list(sub.blind_id),
              os.path.join(B, f"sheet_{p // 24}.png"), ncol=6, s=256)


def score(labels):
    k = pd.read_csv(os.path.join(B, "key.csv"))
    yes = set(int(x) for x in labels.split(",") if x.strip())
    k["label"] = k.blind_id.isin(yes).astype(int)
    det = k[k.detected == 1]
    rej = k[k.detected == 0]
    prec = det.label.mean()
    lo, hi = np.percentile([det.label.sample(frac=1, replace=True, random_state=i).mean() for i in range(2000)], [2.5, 97.5])
    out = dict(n_detected=len(det), precision=prec, precision_ci=[lo, hi],
               rejected_with_rolls=float(rej.label.mean()), n_rejected=len(rej), K2_pass=bool(prec >= 0.7))
    print(out)
    k.to_csv(os.path.join(B, "labels.csv"), index=False)
    return out


if __name__ == "__main__":
    make() if sys.argv[1] == "make" else score(sys.argv[2])
