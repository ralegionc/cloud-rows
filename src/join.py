"""Join ERA5 patch means to scored patches.

usage: python join.py IN.csv OUT.csv [--screen-only] [--threads 4]
--screen-only reads only surface screening fields (sic, sd, lsm), no outcomes.
"""
import argparse
import os
import threading
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

import era5

HALF = 0.575  # deg lat, half of 128 km
SCREEN = ("sic", "sd", "lsm")
FULL = ("blh", "u100", "v100", "u10", "v10", "t2m", "skt", "sst", "sic", "sd", "lsm", "tcc")
_lock = threading.Lock()


def box(field, lat, lon, fn):
    half_lon = HALF / max(np.cos(np.radians(lat)), 0.05)
    li = np.where(np.abs(era5.LAT - lat) <= HALF)[0]
    dl = (era5.LON - (lon % 360) + 180) % 360 - 180
    lj = np.where(np.abs(dl) <= half_lon)[0]
    sub = field[np.ix_(li, lj)]
    with np.errstate(all="ignore"):
        return float(fn(sub)) if np.isfinite(sub).any() else np.nan


def do_hour(args):
    (date, hour), g, names = args
    when = f"{date}T{int(hour):02d}"
    f = era5.hour_fields(when, names)
    out = []
    for idx, r in g.iterrows():
        d = {"idx": idx}
        for k in names:
            d[k] = box(f[k], r.lat, r.lon, np.nanmean)
        if "sic" in names:
            d["sic_max"] = box(f["sic"], r.lat, r.lon, np.nanmax)
            d["ice_km"] = era5.ice_distance_km(f["sic"], r.lat, r.lon, maxkm=1500)
        if "sst" in names:
            d["sea_frac"] = box(np.isfinite(f["sst"]).astype(float), r.lat, r.lon, np.mean)
        out.append(d)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inp")
    ap.add_argument("out")
    ap.add_argument("--screen-only", action="store_true")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--only-candidates", action="store_true",
                    help="join only status==ok rows")
    a = ap.parse_args()
    df = pd.read_csv(a.inp)
    sel = df[df.status == "ok"] if a.only_candidates else df
    names = SCREEN if a.screen_only else FULL
    groups = list(sel.groupby(["date", "hour"]))
    rows = []
    with ThreadPoolExecutor(a.threads) as ex:
        for i, res in enumerate(ex.map(do_hour, [(k, g, names) for k, g in groups])):
            rows += res
            if i % 25 == 0:
                print(f"hour {i}/{len(groups)}", flush=True)
    j = pd.DataFrame(rows).set_index("idx")
    df = df.drop(columns=[c for c in j.columns if c in df.columns]).join(j)
    df.to_csv(a.out, index=False)
    print("done", len(j), flush=True)
    os._exit(0)


if __name__ == "__main__":
    main()
