"""Round 4: ERA5 surface fluxes at labelled patches -> Obukhov length inputs.

python r4_era5.py points.csv out.csv   (points: key, lat, lon, time 'YYYY-mm-ddTHH')
Fields are 0.5 deg box means around the patch centre (a 128 km patch is about 1.15 deg of latitude)."""
import os, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
import era5

F = {"ustar": "friction_velocity", "shf": "mean_surface_sensible_heat_flux", "lhf": "mean_surface_latent_heat_flux",
     "t2m": "2m_temperature", "sp": "surface_pressure", "blh": "boundary_layer_height",
     "u100": "100m_u_component_of_wind", "v100": "100m_v_component_of_wind"}


def one(t, g):
    d = era5.ds()
    fl = {k: d[v].sel(time=t).values.astype(np.float32) for k, v in F.items()}
    rows = []
    for r in g.itertuples():
        row = dict(key=r.key)
        for k, a in fl.items():
            row[k] = era5.box_mean(a, r.lat, r.lon, 0.5)[0]
        rows.append(row)
    return rows


def obukhov(df):
    rho = df.sp / (287.05 * df.t2m)
    H = -df.shf / (rho * 1005.0)            # kinematic sensible heat flux, upward positive
    E = -df.lhf / 2.5e6 / rho                # kinematic moisture flux, upward positive
    wthv = H + 0.61 * df.t2m * E
    L = -df.ustar ** 3 * df.t2m / (0.4 * 9.81 * wthv)
    return wthv, L


def main(pts, out):
    p = pd.read_csv(pts)
    done = set(pd.read_csv(out).key) if os.path.exists(out) else set()
    p = p[~p.key.isin(done)]
    groups = list(p.groupby("time"))
    print(len(p), "points,", len(groups), "hours", flush=True)
    with ThreadPoolExecutor(3) as ex:
        for i, rows in enumerate(ex.map(lambda tg: one(*tg), groups)):
            pd.DataFrame(rows).to_csv(out, mode="a", header=not os.path.exists(out), index=False)
            if i % 20 == 0:
                print(i, "/", len(groups), flush=True)
    d = pd.read_csv(out)
    d["wthv"], d["L"] = obukhov(d)
    d.to_csv(out, index=False)
    print("done", len(d), flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
