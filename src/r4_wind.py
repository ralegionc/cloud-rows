"""Round 4: sounding winds per event -> data/r4/winds.csv (U_BL 100 m..zi, bulk shear 100 m..0.9 zi), zi = h_m.

Also writes the ERA5 inversion base sensitivity depth where h_m is missing (column zi_src)."""
import os, zipfile
import numpy as np, pandas as pd, xarray as xr

ROOT = os.path.join(os.path.dirname(__file__), "..")
R3, R4 = os.path.join(ROOT, "data", "r3"), os.path.join(ROOT, "data", "r4")


def wind_stats(z, u, v, zi):
    k = np.isfinite(z) & np.isfinite(u) & np.isfinite(v)
    if not np.isfinite(zi) or zi < 250 or k.sum() < 3:
        return np.nan, np.nan
    z, u, v = z[k], u[k], v[k]
    o = np.argsort(z); z, u, v = z[o], u[o], v[o]
    if z[0] > 150 or z[-1] < 0.9 * zi:
        return np.nan, np.nan
    g = np.arange(100.0, zi + 1, 10.0)
    ug, vg = np.interp(g, z, u), np.interp(g, z, v)
    U = float(np.mean(np.hypot(ug, vg)))
    zt = 0.9 * zi
    du = np.interp(zt, z, u) - np.interp(100.0, z, u)
    dv = np.interp(zt, z, v) - np.interp(100.0, z, v)
    return U, float(np.hypot(du, dv) / (zt - 100.0))


def andoya(zi):
    want = set(zi.index[zi.index.str.startswith("comble")])
    z = zipfile.ZipFile(os.path.join(R3, "NOM00001010.zip"))
    lines = z.read(z.namelist()[0]).decode("ascii", "replace").splitlines()
    rows, i, elev = [], 0, 10.0
    while i < len(lines):
        h = lines[i]; n = int(h[32:36])
        name = f"comble_{h[13:17]}{h[18:20]}{h[21:23]}_{int(h[24:26]):02d}"
        if name in want:
            p, gz, wd, ws = [], [], [], []
            for L in lines[i + 1:i + 1 + n]:
                pr = int(L[9:15]); gh = int(L[16:21]); d = int(L[40:45]); s = int(L[46:51])
                if pr <= 0:
                    continue
                p.append(pr / 100); gz.append(gh if gh > -8888 else np.nan)
                ok = d > -8888 and s > -8888
                wd.append(d if ok else np.nan); ws.append(s / 10 if ok else np.nan)
            p, gz, wd, ws = map(np.array, (p, gz, wd, ws))
            k = np.isfinite(gz)
            U = S = np.nan
            if k.sum() >= 3:
                zz = np.interp(-np.log(p), -np.log(p[k]), gz[k]) - elev
                u = -ws * np.sin(np.radians(wd)); v = -ws * np.cos(np.radians(wd))
                U, S = wind_stats(zz, u, v, zi[name])
            rows.append(dict(event=name, U_bl=U, shear=S))
        i += 1 + n
    return pd.DataFrame(rows)


def joanne(zi):
    j = xr.open_dataset(os.path.join(R3, "joanne_l4.nc"))
    z = j.alt.values.astype(float)
    rows = []
    for c in range(j.sizes["circle"]):
        name = f"eurec4a_{c:03d}"
        if name not in zi.index:
            continue
        U, S = wind_stats(z, j.u.values[c].astype(float), j.v.values[c].astype(float), zi[name])
        rows.append(dict(event=name, U_bl=U, shear=S))
    return pd.DataFrame(rows)


def main():
    dep = pd.read_csv(os.path.join(R3, "depths.csv"))
    e5 = pd.read_csv(os.path.join(R3, "era5_events.csv")).rename(columns={"key": "event"})
    dep = dep.merge(e5[["event", "inv"]], on="event", how="left")
    dep["zi"] = dep.h_m
    dep["zi_src"] = np.where(dep.h_m.notna(), "h_m", "none")
    dep["zi_sens"] = dep.h_m.fillna(dep.inv)
    out = []
    for col in ["zi", "zi_sens"]:
        zi = dep.set_index("event")[col]
        w = pd.concat([andoya(zi), joanne(zi)]).set_index("event").add_suffix("" if col == "zi" else "_sens")
        out.append(w)
    w = dep[["event", "zi", "zi_src", "zi_sens"]].set_index("event").join(out[0]).join(out[1]).reset_index()
    w.to_csv(os.path.join(R4, "winds.csv"), index=False)
    print(len(w), "events; U_bl valid:", w.groupby(w.event.str[:6]).U_bl.apply(lambda s: int(s.notna().sum())).to_dict())


if __name__ == "__main__":
    main()
