"""Centroid of each orbital signal with the same local circular Gaussian fit."""

import numpy as np
from scipy.optimize import least_squares
from clock import ROOT
import pandas as pd


def centers(key):
    ledger = pd.read_csv(ROOT / (key + ".csv"))
    with np.load(ROOT / (key + "-maps.npz")) as h:
        assert list(h["s"]) == list(ledger.sector)
        images = h["images"]
    rows = []
    for r, maps in zip(ledger.itertuples(), images):
        y, x = np.indices((13, 13))
        x = x - r.x
        y = y - r.y
        sel = np.hypot(x, y) < 2.6
        for j, z in enumerate(maps):

            def residual(p):
                a, b, w, h, f = p
                return (
                    h * np.exp(-0.5 * ((x[sel] - a) ** 2 + (y[sel] - b) ** 2) / w**2)
                    + f
                    - z[sel]
                )

            fit = least_squares(
                residual,
                [0.0, 0.0, 0.75, max(0.0, z[sel].max()), 0],
                bounds=([-2, -2, 0.35, 0, -np.inf], [2, 2, 2, np.inf, np.inf]),
            )
            assert fit.success
            en = np.linalg.solve([[r.dxe, r.dxn], [r.dye, r.dyn]], fit.x[:2])
            rows.append([r.sector, j, *en, *fit.x[2:4], np.std(fit.fun)])
    return pd.DataFrame(rows, columns="sector map E N sigma peak rms".split())
