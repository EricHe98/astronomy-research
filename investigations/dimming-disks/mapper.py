"""Separate Sky Mapper detector. No AF pixel value is used in this image measurement."""

import numpy as np
import pandas as pd
from obtain import data, vector, BENCH, TARGET, controls, C
from shape import learn, broadening, P


def image(ids, scans):
    d = data(ids, "EPOCH_IMAGE")
    z = []
    for h in d.itertuples():
        if h.transit_id not in scans or h.g_class not in (0, 1):
            continue
        n, m = int(vector(h.n_samp_al)[0]), int(vector(h.n_samp_ac)[0])
        if (n, m) != (40, 6) or vector(h.ccd_acq_flags)[0] != 64:
            continue
        a = vector(h.sm_samples)
        if (
            len(a) != 240
            or not np.isfinite(a).all()
            or not 117 < vector(h.sample_size_al)[0] < 119
        ):
            continue
        v = a.reshape(40, 6).sum(1)[11:29]
        if not 7 <= v.argmax() <= 10:
            continue
        v = v - np.median(v[[0, 1, 16, 17]])
        if v.sum() <= 0:
            continue
        z.append([h.transit_id, *list(v / v.sum())])
    return pd.DataFrame(z, columns=["tid", *P])


def build(sc, target=False):
    groups = [
        a[i : i + 8] for a in [controls(0), controls(1)] for i in range(0, len(a), 8)
    ]
    groups.append(BENCH)
    if target:
        groups.append(TARGET)
    keys = set(sc.loc[sc.n >= 3, "tid"])
    p = pd.concat([image(ids, keys) for ids in groups])
    return sc.merge(p, on="tid", validate="one_to_one")


def features(x):
    field = x.fov.to_numpy()
    chip = field * 10 + x["row"].to_numpy()
    day = x.mjd.to_numpy()
    c = x.color.fillna(x.groupby("sid").color.transform("median")).to_numpy()
    m = x.mag.to_numpy()
    fft = np.fft.rfft(x[P].to_numpy())
    sub = np.angle(fft[:, 1]) * 18
    nu = (1.76 - 1.61 / np.pi * np.arctan(0.531 * c) - 1.4) * 5
    terms = []

    def add(code, pen, f=1.0):
        terms.append((np.unique(code, return_inverse=True)[1].ravel(), pen, f))

    one = np.ones(len(x))
    add(one, 0.01)
    add(one, 0.3, nu)
    add(one, 1.0, nu * nu)
    add(chip, 2)
    for z in (np.cos(sub), np.sin(sub), np.cos(2 * sub), np.sin(2 * sub)):
        add(one, 1, z)
        add(chip, 5, z)
    add(field * 1000 + np.floor((day - 56800) / 40), 5)
    add(chip * 100 + np.floor((day - 56800) / 250), 6)
    add(chip, 7, nu)
    add(x.cls.to_numpy(), 8)
    add(np.rint(m * 2), 8)
    add(field * 1000000 + np.floor(day * 4), 4)
    return terms, fft


def adjust(x, ids, harm=None, loo=False):
    A, fft = features(x)
    use = x.sid.isin(ids).values
    y = wings(x) if harm is None else -np.log(abs(fft[:, harm] / fft[:, 0]))
    model = learn(A, y, use)
    if loo:
        for k in ids:
            sel = (x.sid == k).values
            if sel.any():
                model[sel] = learn(A, y, use & ~sel)[sel]
    return x.assign(res=y - model, raw=y)


def wings(x):
    a = x[P].to_numpy()
    t = np.arange(18)[None, :]
    center = (-np.angle(np.fft.rfft(a)[:, 1]) * 18 / (2 * np.pi)) % 18
    r = abs(t - center[:, None]) * 117.868
    # Smooth boundaries. Weights transition across one sample, exclude bright core.
    return (a * np.clip((r - 185) / 118, 0, 1) * np.clip((600 - r) / 118, 0, 1)).sum(1)


def predict(x, q, low=10.5):
    from scaling import exponent, variables
    from shape import runs

    C, F, y, _ = variables(x)
    beta = exponent(x)[0]
    X = C * F[:, None] ** (beta - 1)
    coef = np.linalg.lstsq(X, y, rcond=None)[0]
    model = pd.DataFrame(dict(tid=x.tid, pred=X @ coef, static=C @ coef))
    h = q[q.mag >= low].merge(model, on="tid", validate="one_to_one").sort_values("mjd")
    v = h.res.values
    g = runs(h)
    R = np.ones((len(v), 1))
    out = []
    for U in (R, np.c_[R, h.mag], np.c_[R, h.static]):
        A = np.c_[U, h.pred]
        b = np.linalg.lstsq(A, v, rcond=None)[0][-1]
        jack = np.array(
            [
                np.linalg.lstsq(A[g != k], v[g != k], rcond=None)[0][-1]
                for k in np.unique(g)
            ]
        )
        err = jack.std() * np.sqrt(g[-1])
        u = h.pred.to_numpy() - U @ np.linalg.lstsq(U, h.pred.to_numpy(), rcond=None)[0]
        r = v - U @ np.linalg.lstsq(U, v, rcond=None)[0]
        terms = np.bincount(g, u * r)
        signs = (
            2
            * np.random.default_rng(15233).integers(
                2, size=(32768, len(terms)), dtype=np.int8
            )
            - 1
        )
        hits = int(((signs @ terms) >= terms.sum() - 1e-14).sum())
        out.append([b, err, b / err, hits])
    return len(v), int(g[-1] + 1), broadening(h), np.array(out)
