"""Draw (date, UTC hour) samples and patch centres; score patches with the FFT detector.

usage: python sample.py global N_DRAWS OUT.csv [--save-dir DIR] [--seed S]
       python sample.py ice N_DRAWS OUT.csv [--seed S]
"""
import argparse
import datetime as dt
import os
import sys
import threading
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor

import numpy as np
import pandas as pd

import gibs
from detect import features, window_features

PER_DRAW = 40


def solar_zenith(lat, lon, when):
    doy = when.timetuple().tm_yday
    decl = np.radians(23.44) * np.sin(2 * np.pi * (284 + doy) / 365)
    lst = when.hour + when.minute / 60 + lon / 15
    ha = np.radians(15 * (lst - 12))
    la = np.radians(lat)
    c = np.sin(la) * np.sin(decl) + np.cos(la) * np.cos(decl) * np.cos(ha)
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


def band_lon(hour, rng):
    """Longitude where local solar time is 10:00-11:00 at this UTC hour."""
    lt = rng.uniform(10.0, 11.0)
    return ((lt - hour) * 15 + 180) % 360 - 180


def global_draws(n, rng):
    out = []
    d0 = dt.date(2019, 1, 1)
    for _ in range(n):
        day = d0 + dt.timedelta(days=int(rng.integers(0, 365 * 5)))
        h = int(rng.integers(0, 24))
        pts = []
        while len(pts) < PER_DRAW:
            lat = np.degrees(np.arcsin(rng.uniform(np.sin(np.radians(-70)), np.sin(np.radians(80)))))
            lon = band_lon(h, rng)
            pts.append((lat, lon))
        out.append((day, h, pts))
    return out


def ice_draws(n, rng):
    """Dates in the light season near the ice edge; points chosen from ERA5 SIC."""
    import era5
    out = []
    while len(out) < n:
        nh = rng.uniform() < 0.6
        year = int(rng.integers(2019, 2024))
        if nh:
            day = dt.date(year, 2, 1) + dt.timedelta(days=int(rng.integers(0, 89)))
        else:
            day = dt.date(year, 8, 1) + dt.timedelta(days=int(rng.integers(0, 92)))
        h = int(rng.integers(0, 24))
        lon_c = band_lon(h, np.random.default_rng(0))  # centre of band (10:30)
        when = f"{day}T{h:02d}"
        f = era5.hour_fields(when, ("sic", "sst"))
        lat_ok = (era5.LAT >= 50) & (era5.LAT <= 80) if nh else (era5.LAT <= -50) & (era5.LAT >= -70)
        dl = (era5.LON - (lon_c % 360) + 180) % 360 - 180
        lon_ok = np.abs(dl) <= 7.5 / max(np.cos(np.radians(70)), 0.3)  # wider band at high lat
        water = np.isfinite(f["sst"]) & (np.nan_to_num(f["sic"]) < 0.15)
        cand = np.argwhere(water & lat_ok[:, None] & lon_ok[None, :])
        if len(cand) == 0:
            continue
        rng.shuffle(cand)
        pts = []
        for i, j in cand:
            if len(pts) >= PER_DRAW:
                break
            lat, lon = era5.LAT[i], ((era5.LON[j] + 180) % 360) - 180
            dkm = era5.ice_distance_km(f["sic"], lat, lon, maxkm=700)
            if np.isfinite(dkm) and dkm <= 600:
                pts.append((float(lat), float(lon)))
        if len(pts) >= 5:
            out.append((day, h, pts))
            print(f"ice draw {len(out)}/{n} {when} {len(pts)} pts", flush=True)
    return out


def score(args):
    k, day, h, lat, lon, save_dir = args
    when = dt.datetime(day.year, day.month, day.day, h, 30)
    sza = solar_zenith(lat, lon, when)
    row = dict(draw=k, date=str(day), hour=h, lat=lat, lon=lon, sza=sza)
    if sza > 75:
        row["status"] = "sza"
        return row
    rgb, raw = gibs.fetch(lat, lon, str(day))
    if rgb is None:
        row["status"] = "fetch_fail"
        return row
    nd = gibs.nodata_frac(rgb)
    row["nodata"] = nd
    if nd > 0.002:
        row["status"] = "nodata"
        return row
    c = gibs.cloudiness(rgb)
    row["cf"] = float((c > 0.5).mean())
    row.update(features(c))
    row.update(window_features(c))
    row["status"] = "ok"
    keep = row.get("n_agree", 0) >= 4 or np.random.default_rng(abs(hash((k, lat, lon))) % 2**32).uniform() < 0.03
    if save_dir and keep:
        fn = f"{k:04d}_{lat:+07.2f}_{lon:+08.2f}.png"
        with open(os.path.join(save_dir, fn), "wb") as fh:
            fh.write(raw)
        row["file"] = fn
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("kind")
    ap.add_argument("n", type=int)
    ap.add_argument("out")
    ap.add_argument("--save-dir")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    draws = global_draws(a.n, rng) if a.kind == "global" else ice_draws(a.n, rng)
    if a.save_dir:
        os.makedirs(a.save_dir, exist_ok=True)
    jobs = [(k, day, h, lat, lon, a.save_dir) for k, (day, h, pts) in enumerate(draws) for lat, lon in pts]
    rows = []
    with ProcessPoolExecutor(a.threads) as ex:
        for i, r in enumerate(ex.map(score, jobs, chunksize=4)):
            rows.append(r)
            if i % 200 == 0:
                print(f"{i}/{len(jobs)}", flush=True)
                pd.DataFrame(rows).to_csv(a.out, index=False)
    df = pd.DataFrame(rows)
    df.to_csv(a.out, index=False)
    print(df.status.value_counts().to_string(), flush=True)
    os._exit(0)


if __name__ == "__main__":
    main()
