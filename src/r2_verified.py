"""Hand-verified roll fields (exploratory track E): round 2 S/S?, round 1 blind yes, anchor-day S/S?.

python r2_verified.py  -> data/r2/verified.csv, data/r2/verified_points.csv
"""
import os
import numpy as np, pandas as pd
from analysis import eligible
from r2_label import candidates

ROOT = os.path.join(os.path.dirname(__file__), "..")
D = os.path.join(ROOT, "data")


def build():
    c = candidates()
    lab = pd.read_csv(os.path.join(ROOT, "docs", "r2_labels.csv"))
    lab["key"] = lab["sample"] + "/" + lab.file
    a = c.merge(lab[["key", "label"]], on="key")
    a = a[a.label.isin(["S", "S?"])]; a["source"] = "r2"
    g = eligible(pd.read_csv(os.path.join(D, "global_j.csv"))); g["sample"] = "global"
    old = pd.read_csv(os.path.join(ROOT, "docs", "blind_labels.csv"))
    b = g.merge(old[old.label == 1][["file"]], on="file"); b["label"] = "yes"; b["source"] = "r1"
    b["key"] = "global/" + b.file; b["imgdir"] = "img_global"
    an = pd.read_csv(os.path.join(D, "r2", "anchor_key.csv"))
    al = dict(l.split() for l in open(os.path.join(D, "r2", "anchor_labels.txt")) if l.strip())
    an["label"] = an.lid.astype(str).map(al)
    an = an[an.label.isin(["S", "S?"])].copy()
    an["sample"] = "anchor"; an["source"] = "anchor"; an["key"] = "anchor/" + an.file; an["imgdir"] = "img_anchor"
    v = pd.concat([a, b, an], ignore_index=True)
    v["gid"] = v["sample"] + "-" + v.draw.astype(int).astype(str)
    v.to_csv(os.path.join(D, "r2", "verified.csv"), index=False)
    p = v[["key", "lat", "lon"]].copy()
    p["time"] = pd.to_datetime(v.date).dt.strftime("%Y-%m-%d") + "T" + v.hour.astype(int).map("{:02d}".format)
    p.to_csv(os.path.join(D, "r2", "verified_points.csv"), index=False)
    print(v.groupby(["source", "sample"]).size().to_dict(), len(v))


if __name__ == "__main__":
    build()
