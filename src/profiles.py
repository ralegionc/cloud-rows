"""Inversion base (Heffter-type) from temperature profiles, and ERA5 column profiles.

Rule (pre-registered): bottom of the lowest layer above 100 m AGL (base below 4 km)
where d theta/dz >= 0.005 K/m between consecutive levels and theta rises >= 1 K
from that base to the top of the run of such levels.
"""
import os, sys, time
import numpy as np
import pandas as pd

LEVELS = [500, 550, 600, 650, 700, 750, 775, 800, 825, 850, 875, 900, 925, 950, 975, 1000]


def theta(t_k, p_hpa):
    return t_k * (1000.0 / p_hpa) ** 0.2857


def inversion_base(z, th, zmin=100.0, zmax=4000.0, grad=0.005, dth=1.0):
    """z (m AGL, increasing), theta (K). Returns base height or nan."""
    z = np.asarray(z, float); th = np.asarray(th, float)
    ok = np.isfinite(z) & np.isfinite(th)
    z, th = z[ok], th[ok]
    if len(z) < 3:
        return np.nan
    o = np.argsort(z); z, th = z[o], th[o]
    keep = np.r_[True, np.diff(z) > 1.0]
    z, th = z[keep], th[keep]
    g = np.diff(th) / np.diff(z)
    i = 0
    while i < len(g):
        if g[i] >= grad and z[i] >= zmin and z[i] <= zmax:
            j = i
            while j + 1 < len(g) and g[j + 1] >= grad:
                j += 1
            if th[j + 1] - th[i] >= dth:
                return float(z[i])
            i = j + 1
        else:
            i += 1
    return np.nan


def hypsometric(t_k, p_hpa, sp_hpa, t_surf):
    """Heights AGL of pressure levels above the surface (dry air). Levels below ground -> nan."""
    Rd, g = 287.05, 9.80665
    p = np.asarray(p_hpa, float); t = np.asarray(t_k, float)
    o = np.argsort(-p); p, t = p[o], t[o]
    z = np.full(len(p), np.nan)
    zc, pc, tc = 0.0, sp_hpa, t_surf
    for k in range(len(p)):
        if p[k] > sp_hpa:
            continue
        tm = 0.5 * (tc + t[k])
        zc = zc + Rd * tm / g * np.log(pc / p[k])
        z[k] = zc; pc, tc = p[k], t[k]
    out = np.full(len(p), np.nan); out[o] = z
    return out


def era5_inversion(tcol, sp_pa, t2m):
    """tcol: temperature at LEVELS (K). Returns (base_m, z, theta)."""
    p = np.array(LEVELS, float)
    sp = sp_pa / 100.0
    z = hypsometric(tcol, p, sp, t2m)
    th = theta(np.asarray(tcol), p)
    zs = np.r_[0.0, z]; ths = np.r_[theta(t2m, sp), th]
    return inversion_base(zs, ths), z, th


def fetch_profiles(points, out_csv, threads=3):
    """points: DataFrame with columns key,time (YYYY-mm-ddTHH),lat,lon.
    Writes key, t_<lev>..., sp, t2m, blh, inv (ERA5, nearest grid point)."""
    from concurrent.futures import ThreadPoolExecutor
    import era5
    d = era5.ds()
    done = set()
    if os.path.exists(out_csv):
        done = set(pd.read_csv(out_csv).key)
    pts = points[~points.key.isin(done)]
    hours = sorted(pts.time.unique())
    print(len(hours), "hours to fetch", flush=True)

    def one(h):
        for a in range(3):
            try:
                T = d["temperature"].sel(time=h, level=LEVELS).values
                sp = d["surface_pressure"].sel(time=h).values
                t2 = d["2m_temperature"].sel(time=h).values
                bl = d["boundary_layer_height"].sel(time=h).values
                break
            except Exception as e:
                print("retry", h, e, flush=True); time.sleep(10)
        else:
            return []
        rows = []
        for r in pts[pts.time == h].itertuples():
            i = int(round((90 - r.lat) / 0.25)); j = int(round((r.lon % 360) / 0.25)) % 1440
            col = T[:, i, j]
            inv, _, _ = era5_inversion(col, sp[i, j], t2[i, j])
            row = dict(key=r.key, sp=sp[i, j], t2m=t2[i, j], blh=bl[i, j], inv=inv)
            row.update({f"t{l}": v for l, v in zip(LEVELS, col)})
            rows.append(row)
        return rows

    with ThreadPoolExecutor(threads) as ex:
        for n, rows in enumerate(ex.map(one, hours)):
            if rows:
                pd.DataFrame(rows).to_csv(out_csv, mode="a", header=not os.path.exists(out_csv), index=False)
            if n % 10 == 0:
                print(n, "/", len(hours), time.strftime("%H:%M:%S"), flush=True)


if __name__ == "__main__":
    pts = pd.read_csv(sys.argv[1])
    fetch_profiles(pts, sys.argv[2], threads=int(sys.argv[3]) if len(sys.argv) > 3 else 3)
    os._exit(0)
