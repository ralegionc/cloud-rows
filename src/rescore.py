"""Recompute detector features from saved patch images: python rescore.py IN.csv IMGDIR OUT.csv"""
import sys, os, numpy as np, pandas as pd
from PIL import Image
import gibs
from detect import features, window_features
d = pd.read_csv(sys.argv[1])
for i, r in d[d.status == "ok"].iterrows():
    rgb = np.asarray(Image.open(os.path.join(sys.argv[2], r.file)).convert("RGB"))
    c = gibs.cloudiness(rgb)
    d.loc[i, "cf"] = float((c > 0.5).mean())
    f = features(c); f.update(window_features(c))
    for k, v in f.items():
        d.loc[i, k] = v
d.to_csv(sys.argv[3], index=False)
