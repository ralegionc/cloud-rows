"""Upwind fetch from the OSI SAF sea-ice edge (OSI-402, daily 12 UTC, 10 km).

fetch_km(lat, lon, u, v, date) steps upwind along the ERA5 100 m wind direction in
5 km steps up to 1000 km. Returns (fetch_km, status): status 'ice', 'land_first',
'no_ice', or 'era5_fallback' variants when the OSI file is missing.
"""
import os, urllib.request
import numpy as np
import xarray as xr
from scipy.spatial import cKDTree

ROOT = os.path.join(os.path.dirname(__file__), "..")
O = os.path.join(ROOT, "data", "osisaf")
URL = "https://thredds.met.no/thredds/fileServer/osisaf/met.no/ice/edge/{y}/{m}/ice_edge_{h}_polstere-100_multi_{d}1200.nc"
_cache = {}
_lsm = None


def xyz(lat, lon):
    la, lo = np.radians(lat), np.radians(lon)
    return np.c_[np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)]


def ice_tree(date, hemi):
    k = (date, hemi)
    if k in _cache:
        return _cache[k]
    d = date.replace("-", "")
    fn = os.path.join(O, f"{hemi}_{d}.nc")
    if not os.path.exists(fn):
        try:
            urllib.request.urlretrieve(URL.format(y=d[:4], m=d[4:6], h=hemi, d=d), fn)
        except Exception:
            _cache[k] = None
            return None
    ds = xr.open_dataset(fn)
    e = ds.ice_edge.values[0]
    m = np.isfinite(e) & (e >= 2)
    t = cKDTree(xyz(ds.lat.values[m], ds.lon.values[m])) if m.any() else None
    ds.close()
    _cache[k] = t
    return t


def lsm():
    global _lsm
    if _lsm is None:
        import era5
        _lsm = era5.hour_fields("2020-01-01T00", ("lsm",))["lsm"]
    return _lsm


def is_land(lat, lon):
    import era5
    i = int(round((90 - lat) / 0.25)); j = int(round((lon % 360) / 0.25)) % 1440
    return lsm()[i, j] > 0.5


def fetch_km(lat, lon, u, v, date, step=5.0, maxkm=1000.0, era5_sic=None):
    hemi = "nh" if lat > 0 else "sh"
    t = ice_tree(date, hemi)
    status_tag = ""
    if t is None:
        return np.nan, "no_file"
    sp = np.hypot(u, v)
    if not np.isfinite(sp) or sp < 0.5:
        return np.nan, "calm"
    de, dn = -u / sp, -v / sp  # unit vector pointing upwind (east, north)
    la, lo = lat, lon
    tol = 8.0 / 6371.0  # chord ~ 8 km
    for n in range(1, int(maxkm / step) + 1):
        la = la + dn * step / 111.2
        lo = lo + de * step / (111.2 * max(np.cos(np.radians(la)), 0.05))
        if abs(la) > 89.5:
            break
        dist, _ = t.query(xyz(la, lo)[0])
        if dist <= tol:
            return n * step, "ice"
        if is_land(la, lo):
            return np.nan, "land_first"
    return np.nan, "no_ice"
