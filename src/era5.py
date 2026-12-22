"""ARCO-ERA5 hourly single-level fields (public Google bucket via plain HTTPS)."""
import numpy as np
import xarray as xr

STORE = "https://storage.googleapis.com/gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"
VARS = {
    "blh": "boundary_layer_height",
    "u100": "100m_u_component_of_wind",
    "v100": "100m_v_component_of_wind",
    "u10": "10m_u_component_of_wind",
    "v10": "10m_v_component_of_wind",
    "t2m": "2m_temperature",
    "skt": "skin_temperature",
    "sst": "sea_surface_temperature",
    "sic": "sea_ice_cover",
    "tcc": "total_cloud_cover",
    "sd": "snow_depth",
    "lsm": "land_sea_mask",
}
_ds = None


def ds():
    global _ds
    if _ds is None:
        _ds = xr.open_zarr(STORE, chunks=None, consolidated=True)
    return _ds


LAT = np.linspace(90, -90, 721)
LON = np.arange(1440) * 0.25  # 0..359.75


def hour_fields(timestr, names=tuple(VARS)):
    d = ds()
    return {k: d[VARS[k]].sel(time=timestr).values.astype(np.float32) for k in names}


def box_mean(field, lat, lon, half_deg_lat):
    """Mean of field over a box centred at (lat, lon) with lat half-width; lon scaled."""
    half_lon = min(half_deg_lat / max(np.cos(np.radians(lat)), 0.05), 60)
    li = np.where(np.abs(LAT - lat) <= half_deg_lat)[0]
    dl = (LON - (lon % 360) + 180) % 360 - 180
    lj = np.where(np.abs(dl) <= half_lon)[0]
    sub = field[np.ix_(li, lj)]
    with np.errstate(all="ignore"):
        return float(np.nanmean(sub)) if np.isfinite(sub).any() else np.nan, float(np.isfinite(sub).mean())


def ice_distance_km(sic, lat, lon, maxkm=1500):
    """Great-circle distance from (lat,lon) to nearest grid point with sic >= 0.15."""
    m = np.nan_to_num(sic) >= 0.15
    li = np.where(np.abs(LAT - lat) <= maxkm / 111.0)[0]
    sub = m[li]
    if not sub.any():
        return np.nan
    ii, jj = np.nonzero(sub)
    la = np.radians(LAT[li][ii]); lo = np.radians(LON[jj])
    p1, l1 = np.radians(lat), np.radians(lon % 360)
    c = np.sin(p1) * np.sin(la) + np.cos(p1) * np.cos(la) * np.cos(lo - l1)
    return float(6371 * np.arccos(np.clip(c, -1, 1)).min())
