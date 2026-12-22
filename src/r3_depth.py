"""Round 3 measured depths: Andoya soundings (IGRA) and JOANNE circle-mean profiles.

h_m  : Heffter-type inversion base (same rule as round 2, profiles.inversion_base)
h_ml : mixed-layer top, lowest z > 100 m where theta_v exceeds its mean below by 0.2 K
python r3_depth.py  -> data/r3/depths.csv, data/r3/era5_points.csv
"""
import os, zipfile
import numpy as np, pandas as pd
import xarray as xr
from profiles import inversion_base, theta

ROOT = os.path.join(os.path.dirname(__file__), "..")
R3 = os.path.join(ROOT, "data", "r3")


def mixed_layer_top(z, thv, zmin=100.0, zmax=4000.0, dth=0.2):
    z = np.asarray(z, float); thv = np.asarray(thv, float)
    ok = np.isfinite(z) & np.isfinite(thv)
    z, thv = z[ok], thv[ok]
    if len(z) < 5:
        return np.nan
    o = np.argsort(z); z, thv = z[o], thv[o]
    zg = np.arange(max(z[0], 10.0), min(z[-1], zmax), 10.0)
    if len(zg) < 20:
        return np.nan
    tg = np.interp(zg, z, thv)
    cm = np.cumsum(tg) / np.arange(1, len(tg) + 1)
    for i in range(1, len(zg)):
        if zg[i] > zmin and tg[i] > cm[i - 1] + dth:
            return float(zg[i])
    return np.nan


def andoya():
    ev = pd.read_csv(os.path.join(R3, "events.csv"))
    ev = ev[ev.campaign == "COMBLE"]
    want = set(ev.event)
    z = zipfile.ZipFile(os.path.join(R3, "NOM00001010.zip"))
    lines = z.read(z.namelist()[0]).decode("ascii", "replace").splitlines()
    rows, i, elev = [], 0, 10.0
    while i < len(lines):
        h = lines[i]; n = int(h[32:36])
        y, m, d, hh = h[13:17], h[18:20], h[21:23], int(h[24:26])
        name = f"comble_{y}{m}{d}_{hh:02d}"
        if name in want:
            p, gz, t, dp = [], [], [], []
            for L in lines[i + 1:i + 1 + n]:
                pr = int(L[9:15]); gh = int(L[16:21]); te = int(L[22:27]); dd = int(L[34:39])
                if pr <= 0 or te <= -8888:
                    continue
                p.append(pr / 100); gz.append(gh if gh > -8888 else np.nan); t.append(te / 10 + 273.15)
                dp.append(dd / 10 if dd > -8888 else np.nan)
            p, gz, t, dp = map(np.array, (p, gz, t, dp))
            row = dict(event=name, nlev=len(p))
            if len(p) >= 5 and np.isfinite(gz).sum() >= 3:
                o = np.argsort(-p); p, gz, t, dp = p[o], gz[o], t[o], dp[o]
                k = np.isfinite(gz)
                zz = np.interp(-np.log(p), -np.log(p[k]), gz[k]) - elev
                th = theta(t, p)
                td = t - np.nan_to_num(dp, nan=np.nan)
                e = 6.112 * np.exp(17.67 * (td - 273.15) / (td - 29.65))
                q = 0.622 * e / (p - 0.378 * e)
                thv = th * (1 + 0.61 * np.where(np.isfinite(q), q, 0))
                row.update(h_m=inversion_base(zz, th), h_ml=mixed_layer_top(zz, thv))
            rows.append(row)
        i += 1 + n
    return pd.DataFrame(rows)


def joanne():
    j = xr.open_dataset(os.path.join(R3, "joanne_l4.nc"))
    z = j.alt.values.astype(float)
    rows = []
    for c in range(j.sizes["circle"]):
        ta = j.ta.values[c]; p = j.p.values[c] / 100.0; q = j.q.values[c]
        th = theta(ta, p)
        thv = th * (1 + 0.61 * q)
        rows.append(dict(event=f"eurec4a_{c:03d}", nlev=int(np.isfinite(ta).sum()),
                         h_m=inversion_base(z, th), h_ml=mixed_layer_top(z, thv)))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    d = pd.concat([andoya(), joanne()])
    d.to_csv(os.path.join(R3, "depths.csv"), index=False)
    ev = pd.read_csv(os.path.join(R3, "events.csv"), parse_dates=["time"])
    pts = ev[["event", "lat", "lon"]].rename(columns={"event": "key"})
    pts["time"] = ev.time.dt.round("h").dt.strftime("%Y-%m-%dT%H")
    pts.to_csv(os.path.join(R3, "era5_points.csv"), index=False)
    print(len(d), "profiles; missing h_m by campaign:",
          d.assign(c=d.event.str[:6]).groupby("c").h_m.apply(lambda s: round(s.isna().mean(), 2)).to_dict())
