"""Sensitivity of the eclipse result to ESA DR4's extra flux uncertainties.

Run after replay.py. Keep the original forecast fixed for all predictions.
"""

from hashlib import sha256
from zipfile import ZipFile

import numpy as np
import pandas as pd
import requests
from geometry import clock as forecast, fit
from timing import CACHE, VISITS, clock, edges, gaia, phase

M = forecast()

URL = (
    "https://anonftp.cosmos.esa.int/pub/GAIA_PUBLIC_DATA/Gaia_DR4/"
    "gaia-dr4-coefficients-for-photometric-error-renormalization.zip"
)
DIGEST = "5f77c4e58643d855f63cd8d1894b8c5bfc169fa9c2eafd85fc6308885cb1fd3f"


def extra(band, mags):
    path = CACHE / "dr4-errors.zip"
    if not path.is_file():
        r = requests.get(URL, timeout=(25, 120))
        r.raise_for_status()
        assert sha256(r.content).hexdigest() == DIGEST
        path.write_bytes(r.content)
    assert sha256(path.read_bytes()).hexdigest() == DIGEST
    with ZipFile(path) as z:
        (name,) = [k for k in z.namelist() if k.endswith(f"/AdditionalErrors{band}.csv")]
        with z.open(name) as stream:
            table = pd.read_csv(stream)
    # Nonpositive background-subtracted flux has no magnitude. Use
    # the faint-end coefficient, and retain the measured flux itself.
    return np.interp(
        np.where(np.isfinite(mags), mags, np.inf),
        table[band.lower() + "_mag"],
        table.AdditionalFluxError,
    )


def test():
    ids, t, y, e, good = gaia()
    df = pd.read_csv(CACHE / "ccd.csv.gz", dtype=str).set_index("transit_id").loc[ids]

    def array(key):
        return np.stack([np.fromstring(s[1:-1].replace("null", "nan"), sep=",") for s in df[key]])

    scale = np.nanmedian(np.where(good, array("af_flux"), np.nan), axis=0)
    err = np.hypot(e, extra("Gccd", array("af_mag")) / scale)
    after = clock(edges((ids, t, y, err, good)), M["period"])
    print("Period change in seconds", after["period"] - M["period"])
    sel = ids.get_indexer(VISITS)
    m = good[sel]
    times = phase(t[sel], M)
    data = times[m], y[sel][m], err[sel][m], np.broadcast_to(np.arange(5)[:, None], m.shape)[m]
    results = []
    for omit in range(-1, 5):
        trials = [(0.7, 0.06, True)]
        if omit == -1:
            trials.append((0.35, 0.03, False))
        for limb, floor, free in trials:
            costs = []
            for k in (1.0, 1.5, 3.0, 6.0, 18.0):
                r = fit(data, ratio=k, limb=limb, floor=floor, freeclock=free, omit=omit)
                assert r["success"]
                costs.append(r["cost"])
            delta = costs[0] - min(costs)
            results.append(delta)
            print("Omission, free clock, equal-radius penalty", omit, free, round(delta, 3))
    raw = pd.read_csv(CACHE / "epoch.csv.gz", dtype=str).set_index("transit_id").loc[VISITS]
    previous = pd.read_csv(CACHE / "auxiliary.csv").query("k == 6 and use")
    for band in ("bp", "rp"):
        std = raw[band + "_flux_error"].astype(float).to_numpy()
        mag = raw[band + "_mag"].astype(float).to_numpy()
        corrected = np.hypot(std, extra(band.capitalize(), mag))
        for row in previous[previous.band == band].itertuples():
            s = np.hypot(max(corrected[row.visit] / row.baseline, row.scatter), 0.03)
            print(band, row.visit, "updated error, pull", s, (row.y - row.pred) / s)
    assert abs(after["period"] - M["period"]) < 1e-5
    assert min(results) > 12


if __name__ == "__main__":
    test()
