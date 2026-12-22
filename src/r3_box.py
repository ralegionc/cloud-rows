"""H5c box tiles: COMBLE dates with >= 1 verified matched field; box 67-75 N, 5 W-20 E, 128 km, Terra+Aqua."""
import os, sys
import numpy as np, pandas as pd
import r3_sample as S

R3 = S.R3


def plan(dates=None):
    k = pd.read_csv(os.path.join(S.ROOT, "docs", "r3_labels.csv"))
    sp = pd.read_csv(os.path.join(R3, "selected_pairs.csv")).merge(k[["key", "label"]], on="key")
    v = sp[sp.label.isin(["S", "S?"]) & sp.event.str.startswith("comble")]
    if dates is None:
        dates = sorted(set(v.key.str.split("_").str[1]))
    rows = []
    for d in dates:
        for sensor, (layer, loc) in S.LAYERS.items():
            for lat in np.arange(67.5, 75.0, 128 / 111.2):
                step = 128 / (111.2 * np.cos(np.radians(lat)))
                for lon in np.arange(-5 + step / 2, 20, step):
                    la, lo = round(float(lat), 2), round(float(lon), 2)
                    nominal = pd.Timestamp(d) + pd.Timedelta(hours=loc - lo / 15)
                    rows.append(dict(key=f"box_{sensor}_{d}_{la:+.2f}_{lo:+.2f}", sensor=sensor, date=d, lat=la, lon=lo, nominal=nominal))
    p = pd.DataFrame(rows)
    p["hour"] = p.nominal.dt.round("h").dt.hour
    p["era5_date"] = p.nominal.dt.round("h").dt.date.astype(str)
    print(len(dates), "dates", len(p), "tiles", flush=True)
    return p


if __name__ == "__main__":
    if len(sys.argv) > 2:  # round 4: explicit dates file and output
        p = plan(open(sys.argv[1]).read().split())
        S.patches(p, sys.argv[2])
    else:
        p = plan()
        S.patches(p, os.path.join(R3, "box.csv"))
    os._exit(0)
