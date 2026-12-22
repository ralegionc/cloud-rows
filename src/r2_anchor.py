"""Anchor CAO case days: tile each region's box with 128 km patches, score with the frozen detector.

python r2_anchor.py   -> data/anchor.csv (then join.py data/anchor.csv data/anchor_j.csv --only-candidates)
"""
import datetime as dt, os
import numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
from sample import score

ROOT = os.path.join(os.path.dirname(__file__), "..")
D = os.path.join(ROOT, "data")
DAYS = [("bering", "2006-01-20"), ("bering", "2013-04-07"), ("labrador", "2015-04-09"),
        ("labrador", "2020-03-02"), ("fram", "2020-03-13"), ("fram", "2020-03-28")]
BOX = {"bering": (54, 64, -179.5, -160), "labrador": (52, 66, -64, -46), "fram": (66, 80, -10, 20)}


def patches():
    jobs, meta = [], []
    os.makedirs(os.path.join(D, "img_anchor"), exist_ok=True)
    for i, (reg, day) in enumerate(DAYS):
        la0, la1, lo0, lo1 = BOX[reg]
        d = dt.date.fromisoformat(day)
        for lat in np.arange(la0 + 0.5, la1, 1.0):
            step = 128 / (111.2 * np.cos(np.radians(lat)))
            for lon in np.arange(lo0 + step / 2, lo1, step):
                lon = float(round(lon, 2))
                h = int(round(10.5 - lon / 15)) % 24
                jobs.append((2000 + i, d, h, float(lat), lon, os.path.join(D, "img_anchor")))
                meta.append(dict(region=reg, day=day))
    return jobs, meta


def main():
    jobs, meta = patches()
    print(len(jobs), "patches", flush=True)
    with ProcessPoolExecutor(5) as ex:
        rows = list(ex.map(score, jobs, chunksize=2))
    df = pd.DataFrame(rows)
    df = pd.concat([df, pd.DataFrame(meta)], axis=1)
    df.to_csv(os.path.join(D, "anchor.csv"), index=False)
    print(df.status.value_counts().to_dict(), flush=True)
    os._exit(0)


if __name__ == "__main__":
    main()
