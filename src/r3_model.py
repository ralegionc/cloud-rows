"""Refit the frozen round 2 lenient classifier (deterministic logistic regression) and verify it."""
import os
import numpy as np, pandas as pd
from r2_classify import table, models, FEATS

D = os.path.join(os.path.dirname(__file__), "..", "data")


def lenient_model():
    c = table()
    tr = c[(c.split == "train") & c.label.notna()].copy()
    tr["y"] = tr.label.isin(["S", "S?"]).astype(int)
    extra = c[c.old_yes.notna() & c.label.isna()].copy()
    extra["y"] = extra.old_yes.astype(int)
    tr = pd.concat([tr, extra])
    m = models()["logreg"].fit(tr[FEATS].values, tr.y.values)
    s = pd.read_csv(os.path.join(D, "r2", "scores.csv"))
    p = m.predict_proba(s[FEATS].values)[:, 1]
    err = float(np.max(np.abs(p - s.p_lenient.values)))
    assert err < 1e-9, err
    return m, err


if __name__ == "__main__":
    print("max abs diff vs stored round 2 scores:", lenient_model()[1])
