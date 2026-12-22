"""K1: synthetic recovery of wavelength and orientation."""
import numpy as np
from detect import features, synthetic


def run():
    rows = []
    rng = np.random.default_rng(1)
    for lam in [3, 4, 6, 8, 10, 14, 20]:
        for j in range(12):
            ang = rng.uniform(0, 180)
            img = synthetic(lam, ang, noise=0.15, cells=0.15, seed=j * 100 + lam)
            f = features(img)
            err = abs(f["lambda_km"] - lam) / lam
            dax = abs(((f["theta_k"] - ang % 180) + 90) % 180 - 90)
            rows.append((lam, err, dax, f["C"], f["A"]))
    r = np.array(rows)
    for lam in np.unique(r[:, 0]):
        s = r[r[:, 0] == lam]
        print(f"lam {lam:4.0f} km  median rel err {np.median(s[:,1]):.3f}  median ang err {np.median(s[:,2]):.1f}  C {np.median(s[:,3]):.2f}  A {np.median(s[:,4]):.1f}")
    # isotropic control
    from scipy.ndimage import gaussian_filter
    cs = []
    for j in range(20):
        from detect import powerlaw
        g = powerlaw(256, np.random.default_rng(j))
        cs.append(features(np.clip(0.5 + g * 0.15 + 0.05*np.random.default_rng(j+99).standard_normal((256,256)), 0, 1)))
    print("isotropic control: C median %.2f  A median %.1f" % (np.median([c["C"] for c in cs]), np.median([c["A"] for c in cs])))
    med = np.median(r[:, 1])
    print("K1 overall median rel err %.3f -> %s" % (med, "PASS" if med < 0.10 and all(np.median(r[r[:, 0] == l, 1]) < 0.10 for l in np.unique(r[:, 0])) else "FAIL"))


def test_k1():
    img = synthetic(8, 30, noise=0.15, seed=3)
    f = features(img)
    assert abs(f["lambda_km"] - 8) / 8 < 0.1
    assert abs(((f["theta_k"] - 30) + 90) % 180 - 90) < 5


if __name__ == "__main__":
    run()
