"""Serialize optical-only forecasts, one row for each 2018 branch."""

import csv, io
import numpy as np
from jet import LINES, GAMMA, survey
from pathlib import Path


def dates(a):
    return sorted({int(k.split("_")[0]) for k in a if k.endswith("_VIS")})


def predictions(a):
    out = io.StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerow(
        "mjd branch precession_z Ha_z Ha_height Ha_sigma_kms Ha_coverage Ha_rival Ha_pass Hb_z Hb_pass Pa_target predicted_nm fixed_nm vis_sha256 uvb_sha256".split()
    )
    for t in dates(a):
        p, r = survey(a, t, lines=("Ha", "Hb"))
        for j, label in enumerate(["low", "high"]):
            z, score, h, s, f, rival, ok = r["Ha"][j]
            hb = r["Hb"][j]
            fixed = z - np.mean([v[0] for v in r["Ha"]]) + GAMMA - 1
            lab = ["Pb", "Pa"][j]
            v = [p[j], z, h, s, f, rival]
            w.writerow(
                [
                    t,
                    label,
                    *[round(x, 7) for x in v],
                    int(ok),
                    round(hb[0], 7),
                    int(hb[-1]),
                    lab,
                    round(LINES[lab] * (1 + z), 3),
                    round(LINES[lab] * (1 + fixed), 3),
                    *[a[f"{t}_{arm}_meta"][1] for arm in ["VIS", "UVB"]],
                ]
            )
    return out.getvalue()


if __name__ == "__main__":
    # Do not overwrite the pre-infrared predictions.
    with np.load(Path(__file__).with_name("spectra.npz")) as a:
        subset = {k: a[k] for k in a if int(k[:5]) >= 58000 and "NIR" not in k}
        assert (
            predictions(subset) == Path(__file__).with_name("optical.csv").read_text()
        )
        print("All 34 archived optical predictions reproduced.")
