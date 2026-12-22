"""2D FFT roll detector: spectral features of a grey cloud image."""
import numpy as np

PIX_KM = 0.5
LMIN, LMAX = 3.0, 25.0


def _spectrum(img):
    g = img.astype(float)
    n, m = g.shape
    # remove plane trend
    yy, xx = np.mgrid[0:n, 0:m]
    X = np.c_[np.ones(g.size), xx.ravel(), yy.ravel()]
    coef, *_ = np.linalg.lstsq(X, g.ravel(), rcond=None)
    g = g - (X @ coef).reshape(n, m)
    w = np.outer(np.hanning(n), np.hanning(m))
    F = np.fft.fftshift(np.fft.fft2(g * w))
    P = np.abs(F) ** 2
    ky = np.fft.fftshift(np.fft.fftfreq(n, d=PIX_KM))
    kx = np.fft.fftshift(np.fft.fftfreq(m, d=PIX_KM))
    KX, KY = np.meshgrid(kx, ky)
    return P, KX, KY


def features(img, pix_km=PIX_KM):
    """Return dict of spectral features for a 2D grey image (0..1).

    lambda_km: peak wavelength; theta_k: wavevector angle (deg, 0=east, 90=north,
    image rows assumed north-up so row index increases southward);
    axis_deg: roll axis orientation (deg, 0..180, 0=E-W, 90=N-S);
    C: orientation coherence; A: anisotropy at peak |k|; contrast: grey std.
    """
    global PIX_KM
    PIX_KM = pix_km
    P, KX, KY = _spectrum(img)
    # rows increase southward: flip KY sign so +KY is north
    KYn = -KY
    K = np.hypot(KX, KYn)
    band = (K >= 1 / LMAX) & (K <= 1 / LMIN)
    th = np.arctan2(KYn, KX)
    dk = abs(KX[0, 1] - KX[0, 0])
    # whiten: divide by azimuthal mean power at each |k| (cloud spectra are red)
    rb = np.round(K / dk).astype(int)
    rmean = np.bincount(rb.ravel(), P.ravel()) / np.maximum(np.bincount(rb.ravel()), 1)
    Pw = P / np.maximum(rmean[rb], 1e-30)
    from scipy.ndimage import uniform_filter
    from scipy.ndimage import gaussian_filter
    Ps = gaussian_filter(Pw, 1.0)
    Psb = np.where(band, Ps, -1)
    i = np.unravel_index(np.argmax(Psb), Ps.shape)
    # refine |k|: raw-power-weighted centroid in 5x5 around peak
    sl = (slice(max(i[0] - 2, 0), i[0] + 3), slice(max(i[1] - 2, 0), i[1] + 3))
    w = P[sl]
    kpk = (w * K[sl]).sum() / w.sum() if w.sum() > 0 else np.nan
    thpk = th[i]
    A = float(Ps[i])  # whitened peak = peak / annulus mean
    # coherence of whitened power in an annulus +-25% around the peak scale
    ann = band & (np.abs(K - K[i]) <= 0.25 * K[i] + dk)
    Pa = np.where(ann, np.clip(Ps - 1, 0, None), 0.0)
    C = np.abs((Pa * np.exp(2j * th)).sum()) / max(Pa.sum(), 1e-12)
    theta_k = np.degrees(thpk) % 180
    axis = (theta_k + 90) % 180
    R = radial_peak(P, K, th, thpk, kpk)
    return dict(lambda_km=1 / kpk, theta_k=theta_k, axis_deg=axis, C=float(C),
                A=float(A), R=float(R), contrast=float(img.std()), mean=float(img.mean()))


def radial_peak(P, K, th, thpk, kpk, half_width_deg=12, win=1.4):
    """Peakedness of the spectrum along the peak direction.

    Sector (+-half_width_deg around the peak wavevector, both half-planes)
    radial spectrum in log-spaced k bins; a power law is fitted in log-log over
    1/50..1/1.5 cyc/km excluding [kpk/win, kpk*win]; R = sector power at kpk /
    fitted background. Rolls give a hump (R >> 1); streaks, edges, seams and
    coastlines give a featureless red spectrum (R ~ 1).
    """
    if not np.isfinite(kpk):
        return np.nan
    dth = np.abs(((th - thpk) + np.pi / 2) % np.pi - np.pi / 2)
    sec = dth <= np.radians(half_width_deg)
    edges = np.geomspace(1 / 50, 1 / 1.5, 31)
    kc = np.sqrt(edges[:-1] * edges[1:])
    idx = np.digitize(K[sec], edges) - 1
    ok = (idx >= 0) & (idx < len(kc))
    S = np.bincount(idx[ok], P[sec][ok], minlength=len(kc)) / np.maximum(np.bincount(idx[ok], minlength=len(kc)), 1)
    good = S > 0
    bg = good & ((kc < kpk / win) | (kc > kpk * win))
    if bg.sum() < 6:
        return np.nan
    b, a = np.polyfit(np.log(kc[bg]), np.log(S[bg]), 1)
    j = np.argmin(np.abs(np.log(kc / kpk)))
    near = slice(max(j - 1, 0), j + 2)
    return float(S[near].max() / np.exp(a + b * np.log(kc[j])))


def synthetic(lam_km, angle_deg, n=256, noise=0.1, cells=0.0, seed=0, pix_km=0.5):
    """Rolls with wavevector at angle_deg, plus white noise and random blobs."""
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[0:n, 0:n] * pix_km
    yy = -yy  # north up
    a = np.radians(angle_deg)
    phase = rng.uniform(0, 2 * np.pi)
    f = 0.5 + 0.2 * np.sin(2 * np.pi * (xx * np.cos(a) + yy * np.sin(a)) / lam_km + phase)
    f = f + noise * rng.standard_normal((n, n))
    if cells:
        f = f + cells * powerlaw(n, rng)
    return np.clip(f, 0, 1)


def powerlaw(n, rng, beta=3.0):
    """Isotropic random field with power spectrum ~ k^-beta, unit std."""
    k = np.hypot(*np.meshgrid(np.fft.fftfreq(n), np.fft.fftfreq(n)))
    k[0, 0] = 1
    amp = k ** (-beta / 2)
    amp[0, 0] = 0
    f = np.real(np.fft.ifft2(amp * np.exp(2j * np.pi * rng.uniform(size=(n, n)))))
    return f / f.std()


def window_features(img, win=128, stride=64, lmax=16.0, r_min=3.0, c_min=0.6,
                    lam_tol=0.3, ang_tol=20.0):
    """Sub-window consistency: 3x3 overlapping 64 km windows.

    A window is valid when its spectrum is peaked (R >= r_min) and coherent
    (C >= c_min). n_agree is the largest set of valid windows that agree with
    one window in wavelength (+-lam_tol) and orientation (+-ang_tol deg).
    Returns n_agree, median wavelength and circular-median axis of that set.
    """
    global LMAX
    old = LMAX
    LMAX = lmax
    ws = []
    try:
        n = img.shape[0]
        for y in range(0, n - win + 1, stride):
            for x in range(0, n - win + 1, stride):
                sub = img[y:y + win, x:x + win]
                if (sub > 0.5).mean() < 0.03:
                    continue
                f = features(sub)
                if f["R"] >= r_min and f["C"] >= c_min:
                    ws.append(f)
    finally:
        LMAX = old
    best = []
    for a in ws:
        grp = [b for b in ws if abs(np.log(b["lambda_km"] / a["lambda_km"])) <= np.log(1 + lam_tol)
               and abs(((b["theta_k"] - a["theta_k"]) + 90) % 180 - 90) <= ang_tol]
        if len(grp) > len(best):
            best = grp
    if not best:
        return dict(n_valid=len(ws), n_agree=0, lam_win=np.nan, theta_win=np.nan)
    th = np.radians(2 * np.array([b["theta_k"] for b in best]))
    tm = np.degrees(np.angle(np.exp(1j * th).mean())) / 2 % 180
    return dict(n_valid=len(ws), n_agree=len(best),
                lam_win=float(np.median([b["lambda_km"] for b in best])), theta_win=float(tm))
