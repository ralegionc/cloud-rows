"""Round 3: campaign events (Andoya soundings, JOANNE circles) and matched MODIS patches.

python r3_sample.py events    -> data/r3/events.csv
python r3_sample.py patches   -> data/r3/patches.csv, data/r3/match.csv, images in data/img_r3
"""
import datetime as dt, io, os, sys, zipfile
import numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor

ROOT = os.path.join(os.path.dirname(__file__), "..")
D = os.path.join(ROOT, "data")
R3 = os.path.join(D, "r3")
IMG = os.path.join(D, "img_r3")
LAYERS = {"terra": ("MODIS_Terra_CorrectedReflectance_TrueColor", 10.5),
          "aqua": ("MODIS_Aqua_CorrectedReflectance_TrueColor", 13.5)}
RADIUS, STEP, DT_H = 150.0, 64.0, 3.0


def events():
    rows = []
    z = zipfile.ZipFile(os.path.join(R3, "NOM00001010.zip"))
    for line in z.read(z.namelist()[0]).decode("ascii", "replace").splitlines():
        if not line.startswith("#"):
            continue
        y, m, d, h, rel = int(line[13:17]), int(line[18:20]), int(line[21:23]), int(line[24:26]), line[27:31]
        if not (dt.date(2019, 12, 1) <= dt.date(y, m, d) <= dt.date(2020, 5, 31)):
            continue
        t = dt.datetime(y, m, d, 0 if h == 99 else h)
        if rel.strip() and rel != "9999" and int(rel[:2]) < 24:
            rt = dt.datetime(y, m, d, int(rel[:2]), int(rel[2:]) % 60)
            if rt - t > dt.timedelta(hours=12):
                rt -= dt.timedelta(days=1)
            t = rt
        rows.append(dict(event=f"comble_{y}{m:02d}{d:02d}_{h:02d}", campaign="COMBLE", time=t,
                         lat=69.3073, lon=16.1312, nominal_hour=h, ymd=f"{y}{m:02d}{d:02d}"))
    import xarray as xr
    j = xr.open_dataset(os.path.join(R3, "joanne_l4.nc"))
    for i in range(j.sizes["circle"]):
        t = pd.Timestamp(j.circle_time.values[i]).to_pydatetime()
        rows.append(dict(event=f"eurec4a_{i:03d}", campaign="EUREC4A", time=t,
                         lat=float(j.circle_lat.values[i]), lon=float(j.circle_lon.values[i]),
                         circle=i, platform=str(j.platform_id.values[i])))
    e = pd.DataFrame(rows).drop_duplicates("event")
    e.to_csv(os.path.join(R3, "events.csv"), index=False)
    print(e.campaign.value_counts().to_dict())


def grid(lat, lon):
    out = []
    n = int(RADIUS // STEP)
    for iy in range(-n, n + 1):
        for ix in range(-n, n + 1):
            dy, dx = iy * STEP, ix * STEP
            if np.hypot(dx, dy) <= RADIUS:
                la = lat + dy / 111.2
                lo = lon + dx / (111.2 * np.cos(np.radians(la)))
                out.append((round(la, 2), round(lo, 2)))
    return out


def plan():
    e = pd.read_csv(os.path.join(R3, "events.csv"), parse_dates=["time"])
    pts, match = {}, []
    for r in e.itertuples():
        for sensor, (layer, loc) in LAYERS.items():
            for la, lo in grid(r.lat, r.lon):
                for dd in (-1, 0, 1):
                    day = (r.time + pd.Timedelta(days=dd)).date()
                    nominal = pd.Timestamp(day) + pd.Timedelta(hours=loc - lo / 15)
                    if abs((nominal - r.time).total_seconds()) <= DT_H * 3600:
                        k = f"{sensor}_{day}_{la:+.2f}_{lo:+.2f}"
                        pts[k] = dict(key=k, sensor=sensor, date=str(day), lat=la, lon=lo, nominal=nominal)
                        match.append(dict(event=r.event, key=k, dt_h=(nominal - r.time).total_seconds() / 3600))
    p = pd.DataFrame(pts.values())
    p["hour"] = p.nominal.dt.round("h").dt.hour
    # the ERA5 date must follow the rounded hour
    p["era5_date"] = p.nominal.dt.round("h").dt.date.astype(str)
    return p, pd.DataFrame(match)


def score(r):
    import gibs
    from detect import features, window_features
    from sample import solar_zenith
    row = dict(r)
    sza = solar_zenith(r["lat"], r["lon"], r["nominal"].to_pydatetime())
    row["sza"] = sza
    if sza > 75:
        row["status"] = "sza"; return row
    rgb, raw = gibs.fetch(r["lat"], r["lon"], r["date"], layer=LAYERS[r["sensor"]][0])
    if rgb is None:
        row["status"] = "fetch_fail"; return row
    nd = gibs.nodata_frac(rgb); row["nodata"] = nd
    if nd > 0.002:
        row["status"] = "nodata"; return row
    c = gibs.cloudiness(rgb)
    row["cf"] = float((c > 0.5).mean())
    row.update(features(c)); row.update(window_features(c))
    fn = r["key"] + ".png"
    open(os.path.join(IMG, fn), "wb").write(raw)
    row["file"] = fn; row["status"] = "ok"
    return row


def patches(p, out, threads=5):
    os.makedirs(IMG, exist_ok=True)
    with ProcessPoolExecutor(threads) as ex:
        rows = list(ex.map(score, p.to_dict("records"), chunksize=4))
    df = pd.DataFrame(rows)
    df.to_csv(out, index=False)
    print(len(df), df.status.value_counts().to_dict(), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "events":
        events()
    else:
        p, m = plan()
        m.to_csv(os.path.join(R3, "match.csv"), index=False)
        print(len(p), "patches,", m.event.nunique(), "events with any patch", flush=True)
        patches(p, os.path.join(R3, "patches.csv"))
        os._exit(0)
