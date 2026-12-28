"""Derive sky contrasts at two disk radii and retain every telescope roll."""

import json
from pathlib import Path

import numpy as np

from stis import (
    PA,
    RINGS,
    fit,
    median,
    pool,
    profile,
    residual,
    sectors,
    smooth,
    two_minima,
    wrap,
)


def load():
    rows = json.loads(Path("visits.json").read_text(encoding="utf8"))
    with np.load("stamps.npz") as f:
        images = {name: f[name].astype(float) for name in f}
    assert {x["id"] for x in rows} == set(images)
    return rows, images


def reduce(rows, images, epoch):
    results = []
    for bar in [False, True]:
        group = ("bar" if bar else "") + epoch
        selected = [x for x in rows if x["group"] == group]
        stars = [images[x["id"]] for x in selected if x["role"] == "star"]
        ref = median(np.array(stars), axis=0)
        for item in selected:
            if (
                item["role"] != "disk"
                or item["id"] == "oec204020"
                or item["seconds"] < 100
            ):
                continue
            a = images[item["id"]]
            p = fit(a, ref)
            results.append(dict(item, bar=bar, raw=a, ref=ref, stars=stars, fit=p))
    return results


def profiles(rows, rho, **kwargs):
    allrows = []
    for m in rows:
        d = residual(m["raw"], m["ref"], m["fit"], bar=m["bar"], **kwargs)
        allrows.append(profile(d, m["fit"], m["pa"], rho))
    return np.array(allrows)


def combine(p):
    v = pool(p)
    return v / np.nanmean(v)


def metric(v):
    # Fixed before the late HST comparisons. Count valid five-degree bins as well.
    counts = np.array(
        [np.sum((abs(wrap(PA - c)) <= 25) & np.isfinite(v)) for c in (0, 110, 236)]
    )
    y = sectors(v)
    z = smooth(v)
    return np.r_[
        y, y[1:].mean() - y[0], PA[np.nanargmin(z)], PA[np.nanargmax(z)], counts
    ]


def by_roll(p):
    h = len(p) // 2
    return np.array([combine(p[[i, i + h]]) for i in range(h)])


def perturb(rows, rho):
    opts = (
        [{"dk": k} for k in [-0.07, 0.07]]
        + [{"shift": (x, y)} for x, y in [(-0.15, 0), (0.15, 0), (0, -0.15), (0, 0.15)]]
        + [{"margin": 1.5}]
    )
    return np.array([metric(combine(profiles(rows, rho, **params))) for params in opts])


def vacuum(rows, rho):
    # Disjoint HD 85512 frames, reduced as if one held the disk. Multiply
    # by measured target/star ratios and express in units of the disk annulus.
    out = []
    for m in rows:
        raw = m["stars"][0]
        ref = median(np.array(m["stars"][1:]), axis=0)
        p = fit(raw, ref)
        d = residual(raw, ref, p, bar=m["bar"])
        real = profile(
            residual(m["raw"], m["ref"], m["fit"], bar=m["bar"]), m["fit"], m["pa"], rho
        )
        out.append(profile(d, p, m["pa"], rho) * m["fit"][4] / median(real))
    return np.array(out)


def calibration(rows, rho):
    p = profiles(rows, rho)
    v = combine(p)
    rolls = by_roll(p)
    delta = np.diff(rolls, axis=0)[0]
    star = vacuum(rows, rho)
    print("blank", np.round(np.nanpercentile(star, [5, 50, 95]), 4))
    # Rotate real subtraction residuals as whole angular patterns. Their
    # correlations along the disk are preserved. Include the observed roll
    # disagreement as an additional nuisance, even where it contains sky signal.
    residual = median(star, axis=0)
    diff = np.nan_to_num(delta) / np.sqrt(2)
    phase = np.arange(72)
    noises = np.stack(
        [np.roll(np.nan_to_num(residual), i) + np.roll(diff, i) for i in phase]
    )
    noises[:, ~np.isfinite(v)] = np.nan

    def test(signal):
        curve = 1 + signal + noises
        return np.array([metric(a / np.nanmean(a)) for a in curve])

    null = test(0)
    out = []
    for depth in [0.1, 0.2, 0.35]:
        # Flat-bottomed and asymmetric, unlike the smoothed peak estimator.
        a = -depth * np.exp(
            -0.5 * (wrap(PA - 10) / np.where(wrap(PA - 10) < 0, 43, 34)) ** 4
        )
        b = -depth * (
            np.exp(-0.5 * (wrap(PA - 110) / 37) ** 2)
            + np.exp(-0.5 * (wrap(PA - 236) / 41) ** 2)
        )
        n = test(a)
        two = test(b)
        out.append(
            [
                depth,
                np.sum((n[:, 3] > 0.10) & (abs(wrap(n[:, 4] - 10)) <= 30)),
                np.sum(two[:, 3] < -0.1),
            ]
        )
    return null, np.array(out)


def report(epoch):
    rows = reduce(*load(), epoch)
    for m in rows:
        print(m["id"], m["pa"], m["fit"].round(4))
    for rho in RINGS:
        p = profiles(rows, rho)
        v = combine(p)
        rolls = by_roll(p)
        print(
            epoch,
            rho,
            "pooled",
            metric(v).round(3),
            "two",
            two_minima(v),
            "coverage",
            sum(np.isfinite(v)),
        )
        print("rolls", np.round([metric(y) for y in rolls], 3))
        print("masks", np.round([metric(combine(q)) for q in np.split(p, 2)], 3))
        alt = perturb(rows, rho)
        print("PSF,center,mask", np.round(alt[:, 3:6], 3))
        if epoch == "jun":
            null, inj = calibration(rows, rho)
            print(
                "null",
                np.nanpercentile(null[:, 3], [0, 5, 95, 100]),
                sum(abs(null[:, 3]) > 0.1),
                "recovery",
                inj,
            )
