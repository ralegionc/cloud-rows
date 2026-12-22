"""IGRA v2 soundings near candidate patches.

python sonde.py match      -> data/igra/matches.csv, data/igra/era5_points.csv
python sonde.py fetch      -> downloads station zips, writes data/igra/sonde_inv.csv
"""
import io, os, sys, zipfile, time, urllib.request
import numpy as np, pandas as pd
from r2_label import candidates
from profiles import inversion_base, theta

ROOT = os.path.join(os.path.dirname(__file__), "..")
G = os.path.join(ROOT, "data", "igra")
URL = "https://www.ncei.noaa.gov/data/integrated-global-radiosonde-archive/access/data-por/{}-data.txt.zip"
UA = {"User-Agent": "cloud-street-atlas research script"}


def stations():
    return pd.read_fwf(os.path.join(G, "igra2-station-list.txt"),
                       colspecs=[(0, 11), (12, 20), (21, 30), (31, 37), (72, 76), (77, 81)],
                       names=["id", "lat", "lon", "elev", "y0", "y1"])


def match(maxkm=200, maxh=3):
    st = stations(); st = st[(st.y1 >= 2023) & (st.y0 <= 2019)].reset_index(drop=True)
    c = candidates().reset_index(drop=True)
    R = 6371
    p1 = np.radians(c.lat.values)[:, None]; l1 = np.radians(c.lon.values)[:, None]
    p2 = np.radians(st.lat.values)[None]; l2 = np.radians(st.lon.values)[None]
    d = R * np.arccos(np.clip(np.sin(p1) * np.sin(p2) + np.cos(p1) * np.cos(p2) * np.cos(l1 - l2), -1, 1))
    rows = []
    for i, r in c.iterrows():
        hr = int(r.hour)
        syn = 0 if hr <= 3 or hr >= 21 else 12
        dt = min(abs(hr - syn), 24 - abs(hr - syn))
        if dt > maxh or (syn == 12 and abs(hr - 12) > maxh):
            continue
        date = pd.Timestamp(r.date)
        if syn == 0 and hr >= 21:
            date = date + pd.Timedelta(days=1)
        for j in np.where(d[i] <= maxkm)[0]:
            rows.append(dict(key=r["key"], sample=r["sample"], station=st.id[j], dist_km=d[i, j],
                             slat=st.lat[j], slon=st.lon[j], elev=st.elev[j],
                             sdate=date.strftime("%Y%m%d"), shour=syn))
    m = pd.DataFrame(rows)
    m.to_csv(os.path.join(G, "matches.csv"), index=False)
    pts = m.drop_duplicates(["station", "sdate", "shour"]).copy()
    pts["key"] = pts.station + "_" + pts.sdate + "_" + pts.shour.astype(str)
    pts["time"] = pd.to_datetime(pts.sdate).dt.strftime("%Y-%m-%d") + "T" + pts.shour.map("{:02d}".format)
    pts[["key", "time", "slat", "slon"]].rename(columns={"slat": "lat", "slon": "lon"}).to_csv(
        os.path.join(G, "era5_points.csv"), index=False)
    print(len(m), "matches,", m.key.nunique(), "candidates,", m.station.nunique(), "stations,", len(pts), "soundings")


def parse(text, wanted, elev):
    """Yield (sdate, shour, z_agl array, theta array) for wanted (sdate, shour)."""
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        h = lines[i]
        n = int(h[32:36])
        y, mo, dd, hh = h[13:17], h[18:20], h[21:23], int(h[24:26])
        key = (f"{y}{mo}{dd}", 0 if hh in (22, 23, 0, 1, 2) else (12 if 10 <= hh <= 14 else -1))
        if hh in (22, 23):  # launch before midnight counts as next day's 00 UTC
            key = ((pd.Timestamp(key[0]) + pd.Timedelta(days=1)).strftime("%Y%m%d"), 0)
        if key in wanted:
            p, z, t = [], [], []
            for L in lines[i + 1:i + 1 + n]:
                pr = int(L[9:15]); gh = int(L[16:21]); te = int(L[22:27])
                if pr <= 0 or te <= -8888:
                    continue
                p.append(pr / 100.0); z.append(gh if gh > -8888 else np.nan); t.append(te / 10.0 + 273.15)
            p, z, t = map(np.array, (p, z, t))
            if len(p) >= 5 and np.isfinite(z).sum() >= 3:
                o = np.argsort(-p); p, z, t = p[o], z[o], t[o]
                zk = np.isfinite(z)
                zi = np.interp(-np.log(p), -np.log(p[zk]), z[zk])  # fill missing GPH in ln p
                yield key, zi - elev, theta(t, p)
        i += 1 + n


def fetch():
    m = pd.read_csv(os.path.join(G, "matches.csv"), dtype={"sdate": str})
    out = os.path.join(G, "sonde_inv.csv")
    done = set(pd.read_csv(out).station) if os.path.exists(out) else set()
    for sid, grp in m.groupby("station"):
        if sid in done:
            continue
        wanted = set(zip(grp.sdate, grp.shour))
        for a in range(3):
            try:
                raw = urllib.request.urlopen(urllib.request.Request(URL.format(sid), headers=UA), timeout=300).read()
                break
            except Exception as e:
                print("retry", sid, e, flush=True); time.sleep(20)
        else:
            continue
        zf = zipfile.ZipFile(io.BytesIO(raw))
        text = zf.read(zf.namelist()[0]).decode("ascii", "replace")
        # keep only 2019-2024 to save parsing time
        k = text.find("\n#" + sid + " 2019")
        text = text[k + 1:] if k >= 0 else text
        rows = []
        got = set()
        for (sd, sh), z, th in parse(text, wanted, float(grp.elev.iloc[0])):
            if (sd, sh) in got:
                continue
            got.add((sd, sh))
            rows.append(dict(station=sid, sdate=sd, shour=sh, inv_sonde=inversion_base(z, th), nlev=len(z)))
        for sd, sh in wanted - got:
            rows.append(dict(station=sid, sdate=sd, shour=sh, inv_sonde=np.nan, nlev=0))
        pd.DataFrame(rows).to_csv(out, mode="a", header=not os.path.exists(out), index=False)
        print(sid, len(raw) // 1_000_000, "MB", len(got), "/", len(wanted), flush=True)


if __name__ == "__main__":
    {"match": match, "fetch": fetch}[sys.argv[1]]()
