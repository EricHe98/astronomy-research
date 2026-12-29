"""Can switching brightness, color and readout mode mimic our disk signal?
Build variable nulls out of two nearby stars in the same field scans.
"""

import numpy as np
import pandas as pd
from tests import runs, gate, test


def switches(sc, fields):
    rng = np.random.default_rng(88461)
    rows = []
    for field, (ids, angle) in enumerate(zip(fields, [114.0, 107.0])):
        stars = [sc[sc.sid == sid].sort_values("mjd").copy() for sid in ids]
        stars.sort(key=lambda x: x.mag.median())
        for i, b in enumerate(stars):
            for f in stars[i + 1 :]:
                dm = f.mag.median() - b.mag.median()
                dc = f.color.median() - b.color.median()
                if not (0.55 <= dm <= 3 and -0.2 <= dc <= 1.2):
                    continue
                diff = abs(b.mjd.values[:, None] - f.mjd.values)
                j = diff.argmin(axis=1)
                ok = (diff.min(axis=1) < 0.008) & (b.fov.values == f.fov.values[j])
                # Alternate brightness only where both states exist at the same scan angle.
                if ok.sum() < 25:
                    continue
                xb = b[ok].copy()
                xf = f.iloc[j[ok]].copy()
                g = runs(xb)
                if g[-1] + 1 < 15:
                    continue
                for k in range(3):
                    fade = (rng.random(g[-1] + 1) < 0.4)[g]
                    x = pd.concat([xb[~fade], xf[fade]]).sort_values("mjd")
                    try:
                        out = test(x, angle, 4096)
                        z = out[-1]["z"]
                        p = out[-1]["p"]
                        v = gate(out, angle)
                    except ValueError:
                        z, p, v = np.nan, np.nan, False
                    rows.append(
                        [
                            field,
                            b.sid.iloc[0],
                            f.sid.iloc[0],
                            k,
                            len(x),
                            dm,
                            dc,
                            z,
                            p,
                            v,
                        ]
                    )
    return pd.DataFrame(
        rows, columns="field first second trial n dm dc z p pass".split()
    )
