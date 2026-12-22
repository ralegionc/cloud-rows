"""Fetch MODIS Terra corrected reflectance patches from NASA GIBS WMS."""
import io
import time
import numpy as np
import requests
from PIL import Image

URL = "https://gibs.earthdata.nasa.gov/wms/epsg4326/best/wms.cgi"
LAYER = "MODIS_Terra_CorrectedReflectance_TrueColor"
N = 256
PIX_KM = 0.5
KM_PER_DEG = 111.32

_sess = requests.Session()
_sess.headers["User-Agent"] = "cloud-street-atlas research script"


def bbox(lat, lon, n=N, pix_km=PIX_KM):
    half = n * pix_km / 2
    dlat = half / KM_PER_DEG
    dlon = half / (KM_PER_DEG * np.cos(np.radians(lat)))
    return lat - dlat, lon - dlon, lat + dlat, lon + dlon


def fetch(lat, lon, date, n=N, retries=3, layer=LAYER):
    """Return (rgb uint8 array, raw jpeg bytes) or (None, None)."""
    s, w, nlat, e = bbox(lat, lon, n)
    if w < -180 or e > 180:
        return None, None
    p = dict(SERVICE="WMS", REQUEST="GetMap", VERSION="1.3.0", LAYERS=layer, CRS="EPSG:4326",
             BBOX=f"{s},{w},{nlat},{e}", WIDTH=n, HEIGHT=n, FORMAT="image/png", TIME=date)
    for k in range(retries):
        try:
            r = _sess.get(URL, params=p, timeout=60)
            if r.status_code == 200 and r.headers.get("content-type", "").startswith("image"):
                return np.asarray(Image.open(io.BytesIO(r.content)).convert("RGB")), r.content
        except requests.RequestException:
            pass
        time.sleep(2 * (k + 1))
    return None, None


def grey(rgb):
    return rgb.astype(float).mean(axis=2) / 255.0


def cloudiness(rgb):
    """Whiteness image: min(R,G,B) mapped to 0..1 between 0.25 and 0.75.

    Clouds are bright in all three channels; ocean, vegetation and sand have
    at least one dark channel (sand: blue), so they map to ~0. Snow and sea ice
    are also white and must be screened out separately (ERA5).
    """
    x = rgb.astype(float) / 255.0
    m = x.min(axis=2)
    chroma = (x.max(axis=2) - m) / np.maximum(x.max(axis=2), 1e-3)
    return np.clip((m - 0.25) / 0.5, 0, 1) * np.clip((0.3 - chroma) / 0.15, 0, 1)


def nodata_frac(rgb):
    return float((rgb.max(axis=2) < 25).mean())
