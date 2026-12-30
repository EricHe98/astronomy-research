"""Recovery stress using the field data as correlated astrometric noise."""

import numpy as np
from calibrate import read, phi, plate, reference, noise, CUT
from orbit import Fit, HST, en, gravity


def synthetic(d, seed):
    rng = np.random.default_rng(seed)
    t = d.mjd.values
    s = -np.sum(phi(d) * reference(t), axis=1)
    # Inject into the original scans, including any real field companion,
    # with the field object's position, parallax and motion projected out.
    x = plate(d)
    w = noise(d)
    y = d.al.values
    residual = y - x @ np.linalg.lstsq(x / w[:, None], y / w, rcond=None)[0]
    a = d.assign(al=residual + 23.87 * d.par + gravity(d) + 0.205 * s)
    h = HST.copy()
    v = reference(h[:, 0]) + rng.normal(size=(len(h), 2)) * h[:, 3:]
    h[:, 1] = np.linalg.norm(v, axis=1)
    h[:, 2] = np.degrees(np.arctan2(*v.T))
    return a, h


def recover(d, seed):
    a, h = synthetic(d, seed)
    f = Fit(a, h)
    c, p, b, q = f.fit()
    return np.r_[len(d), c, q[[0, 1, 3, 4, 5, 6, 7, 8]]]


def trial(df=None):
    if df is None:
        df = read("field")
    z = []
    for j, (sid, d) in enumerate(df.groupby("source_id")):
        if sum(d.mjd < CUT) < 12 or sum(d.mjd >= CUT) < 6:
            continue
        z.append(recover(d, 2856 + j))
    z = np.array(z)
    print(len(z), np.percentile(z[:, [1, 2, -1]], [16, 50, 84], axis=0).round(4))
    print("below 0.5", sum(z[:, -1] < 0.5))
    return z
