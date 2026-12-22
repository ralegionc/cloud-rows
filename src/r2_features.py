"""Round 2 classifier features for candidate patches (image + ERA5 context).

python r2_features.py            -> data/r2/features.csv for all n_agree>=4 candidates
"""
import os, sys
import numpy as np, pandas as pd
from PIL import Image
from scipy.ndimage import gaussian_filter
import detect
from detect import _spectrum, features
import gibs

ROOT = os.path.join(os.path.dirname(__file__), "..")
D = os.path.join(ROOT, "data")
COS_I = 0.1426  # |cos(98.2 deg)|, Terra inclination


def track_angle(lat):
    """Math angle (deg from east, mod 180) of Terra's descending ground track."""
    s = min(COS_I / max(np.cos(np.radians(lat)), 1e-3), 1.0)
    az = 180 + np.degrees(np.arcsin(s))  # heading clockwise from north (SSW)
    return (90 - az) % 180


def angdiff(a, b):
    return np.abs(((a - b) + 90) % 180 - 90)


def spectral_extras(img, theta_k, lam, lat):
    P, KX, KY = _spectrum(img)
    KYn = -KY
    K = np.hypot(KX, KYn)
    th = np.degrees(np.arctan2(KYn, KX)) % 180
    dk = abs(KX[0, 1] - KX[0, 0])
    band = (K >= 1 / 16.0) & (K <= 1 / 3.0)
    rb = np.round(K / dk).astype(int)
    rmean = np.bincount(rb.ravel(), P.ravel()) / np.maximum(np.bincount(rb.ravel()), 1)
    Ps = gaussian_filter(P / np.maximum(rmean[rb], 1e-30), 1.0)
    kpk = 1 / lam
    # peak / median over annulus
    ann = band & (np.abs(K - kpk) <= 0.25 * kpk + dk)
    sec = angdiff(th, theta_k) <= 12
    near = ann & sec
    pk = Ps[near].max() if near.any() else np.nan
    p_over_med = pk / np.median(Ps[ann]) if ann.any() else np.nan
    # radial profile in the peak sector: half width (log k) of the hump
    edges = np.geomspace(1 / 30, 1 / 2, 41)
    kc = np.sqrt(edges[:-1] * edges[1:])
    idx = np.digitize(K[sec], edges) - 1
    ok = (idx >= 0) & (idx < len(kc))
    S = np.bincount(idx[ok], Ps[sec][ok], minlength=len(kc)) / np.maximum(np.bincount(idx[ok], minlength=len(kc)), 1)
    j = int(np.argmin(np.abs(np.log(kc / kpk))))
    top = S[max(j - 1, 0):j + 2].max()
    half = 1 + (top - 1) / 2
    lo = j
    while lo > 0 and S[lo] > half:
        lo -= 1
    hi = j
    while hi < len(S) - 1 and S[hi] > half:
        hi += 1
    width = np.log(kc[hi] / kc[lo])
    # harmonic at 2 kpk in the same sector, relative to azimuthal mean (whitened)
    h2 = sec & (np.abs(K - 2 * kpk) <= 0.15 * 2 * kpk + dk)
    harm = Ps[h2].max() if h2.any() else np.nan
    # striping: wavevector vs along-track direction, and notch survival
    ta = track_angle(lat)
    d_track = angdiff(theta_k, ta)
    notch = band & (angdiff(th, ta) > 10)
    surv = Ps[notch].max() / Ps[band].max() if notch.any() else np.nan
    return dict(p_over_med=p_over_med, peak_width=width, harm2=harm, d_track=d_track, notch_surv=surv)


def subtile(img, win=128, stride=64):
    th, la = [], []
    n = img.shape[0]
    old = detect.LMAX
    detect.LMAX = 16.0
    try:
        for y in range(0, n - win + 1, stride):
            for x in range(0, n - win + 1, stride):
                sub = img[y:y + win, x:x + win]
                if (sub > 0.5).mean() < 0.03:
                    continue
                f = features(sub)
                if f["R"] >= 3 and f["C"] >= 0.6:
                    th.append(f["theta_k"]); la.append(f["lambda_km"])
    finally:
        detect.LMAX = old
    if len(th) < 2:
        return dict(ax_spread=np.nan, lam_cv=np.nan, lam_logvar=np.nan)
    z = np.exp(2j * np.radians(th))
    return dict(ax_spread=float(1 - np.abs(z.mean())), lam_cv=float(np.std(la) / np.mean(la)),
                lam_logvar=float(np.var(np.log(la), ddof=1)))


def row_features(path, r):
    rgb = np.array(Image.open(path).convert("RGB"))
    img = gibs.cloudiness(rgb)
    lam = r.lam_win if np.isfinite(r.lam_win) else r.lambda_km
    thk = r.theta_win if np.isfinite(r.theta_win) else r.theta_k
    out = dict(key=r.key)
    out.update(spectral_extras(img, thk, lam, r.lat))
    out.update(subtile(img))
    axis = (thk + 90) % 180
    wdir = np.degrees(np.arctan2(r.v100, r.u100)) % 180
    sdir = np.degrees(np.arctan2(r.v100 - r.v10, r.u100 - r.u10)) % 180
    out.update(dang=angdiff(axis, wdir), dshear=angdiff(axis, sdir), ws=np.hypot(r.u100, r.v100),
               shear=np.hypot(r.u100 - r.u10, r.v100 - r.v10), lam_ratio=r.lambda_km / lam)
    return out


def _work(args):
    path, r = args
    try:
        return row_features(path, r)
    except Exception as e:
        return dict(key=r.key, err=str(e))


def run(cands, out, threads=4):
    from concurrent.futures import ProcessPoolExecutor
    from types import SimpleNamespace
    jobs = [(os.path.join(D, r["imgdir"], r["file"]), SimpleNamespace(**r)) for r in cands.to_dict("records")]
    with ProcessPoolExecutor(threads) as ex:
        rows = list(ex.map(_work, jobs, chunksize=8))
    f = pd.DataFrame(rows)
    f.to_csv(out, index=False)
    print(len(f), "rows", f.isna().mean().round(3).to_dict())


if __name__ == "__main__":
    from r2_label import candidates
    os.makedirs(os.path.join(D, "r2"), exist_ok=True)
    run(candidates(), os.path.join(D, "r2", "features.csv"))
    os._exit(0)
