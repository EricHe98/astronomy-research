"""The six numerical predictions, evaluated without parsing the late positions."""

import numpy as np
import pandas as pd
from calibrate import O, ROOT, stat, model, errors, load, select, plate, ls


def nuisance(d, name, a):
    w = 1 / errors(d)
    return ls(w[:, None] * plate(d), w * (d.al.values - a * model(d, name)))


def freeze(early):
    assert early.mjd.max() < 58120
    pred = []
    for name in list(O)[2:]:
        d = select(early, name)
        row = dict(star=name, n=len(d))
        if len(d) < 8:
            pred.append(row)
            continue
        s = stat(d, name)
        row.update({k: s[k] for k in ("axis", "error", "par", "par0", "score", "gain")})
        for m, label in [(1, "prediction"), (0, "zero"), (-1, "reverse")]:
            row.update(
                {
                    label + "_" + key: x
                    for key, x in zip(
                        ("E", "N", "pmE", "pmN", "plx"),
                        nuisance(d, name, m * s["axis"]),
                    )
                }
            )
        pred.append(row)
    return pd.DataFrame(pred)


def late_test(d, name, row):
    """No fitting the signed amplitude on late data in the forecast contest."""
    w = 1 / errors(d)
    X = plate(d)
    z = model(d, name)
    r = {}
    for m, label in [(1, "prediction"), (0, "zero"), (-1, "reverse")]:
        y = d.al.values - m * row.axis * z
        b = np.array(
            [row[label + "_" + key] for key in ("E", "N", "pmE", "pmN", "plx")]
        )
        q = nuisance(d, name, m * row.axis)
        r[label] = np.linalg.norm(w * (y - X @ q)) ** 2
        r[label + "_fixed"] = np.linalg.norm(w * (y - X @ b)) ** 2
    return r


if __name__ == "__main__":
    z = freeze(load("early"))
    print(z.iloc[:, :8].round(5).to_string(index=False))
    z.to_csv(
        ROOT / "forecast.csv", index=False, float_format="%.14g", lineterminator="\n"
    )
