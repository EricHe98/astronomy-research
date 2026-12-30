"""Orbit controls and sensitivity. All scores are conditional on the CHARA geometry."""

from orbit import (
    O,
    ROOT,
    TARGET,
    load,
    select,
    fit,
    plate,
    model,
    groups,
    errors,
    period,
    sky,
    plane,
    clean,
    ls,
)
import numpy as np
import pandas as pd


def resolved():
    d = pd.read_csv(ROOT / "chara.csv")
    for name, rows in d.groupby("star"):
        a = np.radians(rows.pa.values)
        xy = rows.rho.values[:, None] * np.c_[np.sin(a), np.cos(a)]
        pred = O[name][4] * plane(rows.hjd.values - 0.5, *O[name][1:])
        delta = np.linalg.norm(pred - xy, axis=1)
        print(
            name,
            len(delta),
            "CHARA median, max, reversed median",
            np.round(
                [
                    np.median(delta),
                    max(delta),
                    np.median(np.linalg.norm(pred + xy, axis=1)),
                ],
                4,
            ),
        )
        assert np.all(delta < np.linalg.norm(pred + xy, axis=1))
    return len(d)


def stat(d, name=TARGET, design=None, z=None, err=None, y=None):
    # Use whole visibility-group and one-year deletions, not the number of CCDs.
    if err is None:
        err = errors(d)
    if y is None:
        y = d.al.values
    if z is None:
        z = model(d, name)
    if design is None:
        design = plate(d)
    nominal = fit(d, name, design, z, err, y)
    v = [
        nominal["formal"]
        * max(1, np.sqrt(nominal["chi"] / max(1, len(d) - design.shape[1] - 1)))
    ]
    for label, ids in [
        ("group", groups(d)),
        ("year", np.floor((d.mjd.values - 56800) / 365.25)),
    ]:
        samples = []
        for i in np.unique(ids):
            k = ids != i
            if (
                k.sum() < design.shape[1] + 2
                or np.linalg.matrix_rank(np.c_[design[k], z[k]]) < design.shape[1] + 1
            ):
                continue
            samples.append(fit(d, name, design[k], z[k], err[k], y[k]))
        nominal[label + "s"] = len(samples)
        if len(samples) < 2:
            continue
        for item in ["axis", "bias", "par"]:
            a = np.array([q[item] for q in samples])
            nominal[item + "_" + label] = np.sqrt(len(a) - 1) * np.std(a)
            nominal[item + "_" + label + "lo"] = a.min()
            nominal[item + "_" + label + "hi"] = a.max()
        v.append(nominal["axis_" + label])
    nominal.update(
        error=max(v),
        score=nominal["axis"] / max(v),
        gain=nominal["chi0"] - nominal["chi"],
    )
    return nominal


def train():
    """Unselected field observations. Keep genuine unknown binaries as contaminants."""
    d = load("controls")
    out = []
    for star, q in d.groupby("source_id"):
        a = select(q)
        if len(a) < 12 or len(np.unique(groups(a))) < 7:
            print("coverage", star, len(a))
            continue
        out.append(dict(id=star, **stat(a)))
    z = pd.DataFrame(out)
    return z


def inject(n=32, seed=290071):
    # Add displaced and slightly perturbed orbits to observed field light centroids,
    # preserving each star's true astrophysical residuals, covariance and gaps.
    gen = np.random.default_rng(seed)
    d = load("controls")
    out = []
    for star, g in d.groupby("source_id"):
        a = select(g)
        if len(a) < 12 or len(np.unique(groups(a))) < 7:
            continue
        w = 1 / errors(a)
        X = plate(a) * w[:, None]
        v = w * model(a)
        h = clean(X, v)
        den = h @ h
        y = w * a.al.values
        alpha0 = h @ y / den
        b = gen.normal(size=(n, 4))
        # ±5 d scatter in epoch is deliberately larger than Table 5.
        org = O[TARGET][1:]
        z = np.column_stack(
            [
                model(
                    a,
                    els=(
                        org[0] + 0.05 * p,
                        org[1] + 5 * t,
                        0.0,
                        org[3],
                        org[4] + 0.5 * i,
                        org[5] + 0.5 * o,
                        90.0,
                    ),
                )
                for p, t, i, o in b
            ]
        )
        beta = gen.uniform(0, 0.03, n)
        signal = (0.12 / 1.12 - beta) * org[3]
        recovery = h @ (z * w[:, None]) / den
        parshift = h @ (y + 0.5 * X[:, 4]) / den
        assert abs(alpha0 - parshift) < 1.0e-6
        out.append(
            np.c_[
                signal,
                alpha0 + signal * recovery,
                0.25 * np.ones(n),
                alpha0 + 0.25 * recovery,
                np.full(n, alpha0),
            ]
        )
    return np.vstack(out)


def report():
    print("Resolved positions", resolved())
    cf = train()
    z = inject()
    print(
        len(cf),
        cf[["axis", "score", "gain", "error"]]
        .quantile([0, 0.05, 0.5, 0.95, 1])
        .round(5),
    )
    print(
        "empirical RMS, median absolute scale",
        np.mean(cf.axis**2) ** 0.5,
        1.4826 * np.median(abs(cf.axis - np.median(cf.axis))),
    )
    for i in [0, 2]:
        cuts = np.quantile(cf.axis, 0.95)
        print(
            "injections",
            i,
            len(z),
            "passed",
            (z[:, i + 1] > cuts).sum(),
            "nulls",
            (z[:, 4] > cuts).sum(),
            "residual quantiles",
            np.quantile(z[:, i + 1] - z[:, i], [0.16, 0.5, 0.84]),
        )
    print(
        "strong/reverse",
        cf.sort_values("axis").iloc[[0, -1]][["id", "axis", "score", "gain"]],
    )


if __name__ == "__main__":
    report()
