"""Compare paired night forecasts with shared parameter error and external spectra."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from forecast import early, errors, predict
from orbit import BAY, PE, PR, T0, ephem, fit, mean_sec, rv

# Triaud et al. 2020, supplementary Table 2. HJD−2400000, km/s and
# larger side of reported asymmetric 1-sigma uncertainty per component.
KECK = np.array(
    [
        [57967.73544, -1.9, -25.6, 0.7, 0.6],
        [58120.18151, -18.5, -8.4, 0.8, 0.6],
        [58208.01057, -29.0, 3.7, 0.8, 0.7],
        [58261.89557, -5.1, -19.7, 0.6, 0.7],
        [58266.90143, -18.9, -5.6, 0.7, 0.7],
        [58271.85556, -29.5, 5.0, 0.6, 0.7],
        [58272.89590, -28.2, 3.7, 0.8, 0.8],
    ]
)


def identities():
    # Gaia DR3, propagated from J2016.0 to telescope pointing at exposure start.
    stars = [
        (227.698805746, -28.305079131, -118.79379, -47.81074),
        (227.697760827, -28.306719213, -116.89086, -45.06300),
    ]
    a = pd.read_csv("velocities.csv")
    assert a.id.nunique() == len(a) == 34
    assert len(set("+".join(a.raw).split("+"))) == 36
    for name, group in a.groupby("target"):
        dt = (group.start - 57388.5) / 365.25
        sep = np.stack(
            [
                np.hypot(
                    (group.ra - ra) * 3600 * np.cos(np.deg2rad(dec)) - pmra * dt / 1000,
                    (group.dec - dec) * 3600 - pmdec * dt / 1000,
                )
                for ra, dec, pmra, pmdec in stars
            ]
        )
        print(name, "min/max pointing distance to AB,C", sep.min(axis=1), sep.max(axis=1))
        assert np.all(np.argmin(sep, axis=0) == int(name == "S1510B"))
        if name == "S1510B":
            assert (group.split < 15).all()
    print("wide fields", a.query("target=='S1510B'").split.to_numpy())


def data():
    a = pd.read_csv("velocities.csv")
    d = a[a.target == "S1510A"].copy()
    d["night"] = np.floor(d.start - 0.5).astype(int)
    return d


def score(d, fore, field="split", floor=1.0, perm=0):
    proj = (np.unique(d.night.to_numpy())[:, None] == d.night.to_numpy()).astype(float)
    proj /= proj.sum(axis=1)[:, None]
    y = proj @ d[field].to_numpy()
    s = np.max((proj > 0) * np.maximum(errors(d), floor), axis=1)
    model = fore["model"]
    ix = [fore["id"].index(k) for k in d.id]

    def dist(key, v=y, err=s):
        m = model[key]
        mu = proj @ np.array(m["forecast"])[ix]
        cov = proj @ np.array(m["cov"])[np.ix_(ix, ix)] @ proj.T
        h = cov + np.diag(err**2)
        r = v - mu
        z = np.linalg.solve(h, r)
        return r @ z, r, np.mean(r**2) ** 0.5

    a, b = dist("short"), dist("long")
    out = dict(
        chi=[a[0], b[0]],
        delta=b[0] - a[0],
        rms=[a[2], b[2]],
    )
    if perm:
        rng = np.random.default_rng(2818174)
        ind = rng.permuted(np.tile(np.arange(len(s)), (perm, 1)), axis=1)
        z = []
        for key in ["short", "long"]:
            m = model[key]
            mu = proj @ np.array(m["forecast"])[ix]
            cov = proj @ np.array(m["cov"])[np.ix_(ix, ix)] @ proj.T
            h = cov + np.eye(len(s)) * s[ind][:, :, None] ** 2
            r = y[ind] - mu
            z.append(np.einsum("ij,ij->i", r, np.linalg.solve(h, r[..., None])[..., 0]))
        out["scramble"] = [perm, int(sum(z[0] <= a[0])), int(sum(z[1] - z[0] >= b[0] - a[0]))]
    return out


# Baycroft Tables 2/3. Printed time minus 2400000 and |RV1-RV2| as km/s.
PRIOR = np.array(
    [
        [57981.558, 22.493682],
        [57983.531, 14.849708],
        [57984.532, 31.256107],
        [57986.559, 34.427033],
        [57987.537, 29.570237],
        [57989.558, 17.638419],
        [57991.534, 6.477034],
        [58152.334, 35.53927],
        [58163.834, 18.030125],
        [58172.846, 32.788847],
        [58195.825, 33.736797],
        [58198.845, 16.509957],
        [58588.224, 17.92019],
        [58588.243, 17.689162],
        [58588.265, 17.320914],
        [58588.284, 17.131771],
        [58608.228, 27.086718],
        [58612.145, 34.684798],
        [58614.158, 32.736695],
        [58626.097, 27.105061],
        [58631.143, 3.115007],
        [58633.165, 35.307027],
        [60063.308, 3.444754],
        [60076.259, 36.357312],
        [60076.28, 36.440707],
        [60076.295, 36.435098],
        [60105.15, 3.570549],
        [60108.154, 17.758413],
        [60132.984, 30.307882],
        [60139.089, 36.584659],
        [60146.995, 3.647884],
        [60147.01, 3.662667],
        [60170.042, 14.211435],
        [60171.022, 18.571931],
        [60181.984, 33.774236],
    ]
)


def history(d, u):
    from orbit import BAY

    # The four time tags in block B match raw starts on the third object.
    april = (PRIOR[:, 0] > 58588) & (PRIOR[:, 0] < 58589)
    old = PRIOR[~april]
    t = d.bjd.to_numpy()[1:]
    v = d.split.to_numpy()[1:]
    assert np.all(abs(t - old[:, 0]) < 0.53) and len(v) == 31

    def rms(z):
        return np.sqrt(np.mean(z**2))

    print(
        "shared",
        len(t),
        "large offsets",
        sum(abs(t - old[:, 0]) > 0.4),
        "april",
        sum(april),
        "median/max change",
        np.median(abs(v - old[:, 1])),
        max(abs(v - old[:, 1])),
    )
    print(
        "rms old vs orbit on corrected dates, new vs orbit",
        rms(old[:, 1] - abs(rv(t, u))),
        rms(v - abs(rv(t, u))),
    )
    print("printed central on all 35", rms(PRIOR[:, 1] - abs(rv(PRIOR[:, 0], BAY))))
    assert sum(abs(t - old[:, 0]) > 0.4) == 20
    i = np.argmin(abs(old[:, 0] - 58631.143))
    assert np.isclose(old[i, 1], 3.115007, atol=0.001)
    assert np.isclose(v[i], 24.86, atol=0.01)
    assert np.isclose(np.max(abs(v - old[:, 1])), 21.746, atol=0.005)
    assert np.count_nonzero(abs(d.start.to_numpy()[1:] - old[:, 0]) < 0.001) == 20
    print(
        "Na benchmark",
        np.median(
            abs(
                np.delete(d.split.to_numpy()[:13], 8)
                - [28.7, 16.2, 21.7, 31.6, 32.3, 28.4, 16.5, 9.1, 22.8, 32.4, 31.6, 17.9]
            )
        ),
    )
    print("dist", 1000 / 27.3897035 * 3.26156)


def external(u):
    t, x, y, s1, s2 = KECK.T
    for key, params in [("new", u), ("published", BAY)]:
        r = x - y - rv(t, params)
        expected = 1.13 if key == "new" else 55.49
        assert abs(np.sum(r**2 / (s1**2 + s2**2)) - expected) < 0.01
        print(
            key,
            "Keck",
            r.round(2),
            "RMS,chi",
            np.mean(r * r) ** 0.5,
            np.sum(r * r / (s1 * s1 + s2 * s2)),
        )
    assert np.max(abs(x - y - rv(t, u))) < 0.61
    print("shift time 2 min", np.max(abs(rv(t - 2 / 1440, u) - rv(t + 2 / 1440, u))))


def spectral(d):
    from lines import estimate, measure
    from physics import nights, physical

    a = pd.read_csv("velocities.csv")
    m = np.load("correlations.npz")
    assert list(a.id) == list(m["ids"])
    xy, tt = m["xy"], m["tt"]
    rebuilt = pd.DataFrame([measure(q, tt) for q in xy])
    for col in rebuilt:
        np.testing.assert_allclose(rebuilt[col], a[col], atol=0.015)
    # A negative coefficient signals template mismatch. Do not clip it.
    for k in range(4):
        q = tt[k].sum(0)
        z = np.arange(-110, 111)
        beta = {}
        panel = d.id.str.endswith("54.581")
        assert panel.sum() == 1
        for i in d.index[(d.split >= 25) | panel]:
            tx = xy[i, k].sum(0)
            mid, sep, _ = estimate(tx, q)
            lags = mid + np.array([-sep / 2, 0, sep / 2])
            weights = np.linalg.solve(
                np.interp(lags[:, None] - lags[None, :], z, q), np.interp(lags, z, tx)
            )
            beta[i] = weights[1] / (weights[0] + weights[2])
        ratio = beta.pop(d.index[panel][0])
        print("Panel A central fraction", k, ratio)
        assert abs(ratio) < 0.25
        grouped = pd.Series(beta).groupby(d.night).mean()
        print("central absorption", k, len(grouped), grouped.mean(), grouped.std())
    for fraction in [0.1, 0.2]:
        recovered = []
        for i, r in a.iterrows():
            x = xy[i, 0].sum(0)
            z = tt[0].sum(0)
            axis = np.arange(-110, 111)
            f = r.red_blue
            amp = (
                np.interp(r.center - r.split / 2, axis, x)
                + f * np.interp(r.center + r.split / 2, axis, x)
            ) / ((1 + f * f) * z[110] + 2 * f * np.interp(r.split, axis, z))
            extra = fraction * (1 + f) * amp * np.interp(axis - r.center, axis, z)
            recovered.append(estimate(x + extra, z)[1])
        toy = d.assign(split=np.array(recovered)[d.index])
        v = fit(*nights(toy))[0]
        print(
            "third",
            fraction,
            physical(v)[[0, 5]],
            score(toy[toy.start > 60000], json.loads(Path("forecast.json").read_text()))["delta"],
        )


def stress(d, f):
    from physics import nights

    a = d[d.start > 60000]
    # Control with the same error for every night, no flux-selected weights
    print("uniform", score(a, f, floor=5, perm=32768))
    for key in ["short", "long", "published", "free", "eclipse"]:
        z = (a.split - np.array(f["model"][key]["forecast"])).groupby(a.night).mean()
        print(key, z.round(2).to_list(), (z @ z / len(z)) ** 0.5)
    t, y, s = nights(d)
    u, g, j = fit(t, y, s)
    external(u)
    history(d, u)
    spectral(d)


def paired_null(a, f):
    # Retrospective exact sign enumeration in the whitened long-clock residual space.
    # Conditional symmetry diagnostic. No exchange of observing times or uncertainties.
    n = np.unique(a.night)
    A = (n[:, None] == a.night.to_numpy()).astype(float)
    A /= A.sum(1)[:, None]
    y = A @ a.split.to_numpy()
    var = np.diag(np.max((A > 0) * errors(a), axis=1) ** 2)

    def terms(key):
        m = f["model"][key]
        return A @ np.array(m["forecast"]), var + A @ np.array(m["cov"]) @ A.T

    ml, cl = terms("long")
    ms, cs = terms("short")
    assert np.all(abs(y - ms) < abs(y - ml))
    L = np.linalg.cholesky(cl)
    signs = 1.0 - 2 * ((np.arange(2 ** len(n))[:, None] >> np.arange(len(n))) & 1)
    sim = ml + (signs * np.linalg.solve(L, y - ml)) @ L.T
    penalty = np.sum((np.linalg.solve(np.linalg.cholesky(cs), (sim - ms).T)) ** 2, axis=0)
    print(
        "long-null signs at least this favorable to short",
        sum(penalty <= penalty[0] + 1e-7),
        len(penalty),
    )


def verify():
    from physics import nights, physical, stats, uncertainty
    from sky import check as sky_check
    from polar import check as polar_check
    from eclipses import check as eclipse_check

    d = data()
    a = d[d.start > 60000]
    f = json.loads(Path("forecast.json").read_text())
    identities()
    assert list(a.id) == f["id"] and np.max(np.abs(a.bjd - f["time"])) < 1e-7
    assert (len(d), d.night.nunique(), len(a), a.night.nunique()) == (32, 29, 13, 10)
    for k, v in predict(early(), np.array(f["time"])).items():
        for key in v:
            np.testing.assert_allclose(v[key], f["model"][k][key], atol=2e-4, rtol=1e-5)
    assert np.allclose(rv(np.array([0.0, 5.0, 10.0]), [20, 0, 0, 0, 3, 0]), [3, 0, -3])
    e = ephem(PE, 0.315, 269, 34, -343)
    for epoch in [0, 100]:
        t = T0 + PE * epoch
        omega = e[3] + e[5] * (t - e[1]) / 365.25 / 3600
        assert (
            abs(t - e[1] - e[0] * (epoch + mean_sec(e[2], np.deg2rad(omega)) / (2 * np.pi))) < 1e-8
        )
    inj = pd.read_csv("injections.csv")
    assert len(inj) == 456 and inj.groupby("truth").fit.apply(lambda s: sum(s >= 15)).tolist() == [
        0,
        0,
        0,
        55,
        57,
        57,
        57,
        57,
    ]
    print("injection recovery", inj.groupby("truth").fit.agg(["min", "median", "max"]).round(3))
    out = score(a, f, perm=32768)
    print("forecast", out)
    assert np.isclose(out["delta"], 134.416, atol=0.005)
    assert out["scramble"] == [32768, 0, 32632]
    np.testing.assert_allclose(out["rms"], [0.40623, 5.43567], atol=0.0001)
    drops = [score(a[a.night != n], f)["delta"] for n in a.night.unique()]
    print("deletions", np.round(drops, 1))
    assert min(drops) > 89
    print("resolved", score(a[a.split >= 15], f))
    print(
        "stress",
        [
            (k, round(score(a, f, k)["delta"], 2))
            for k in ("red", "blue", "narrow", "broad", "prox")
        ],
        score(a, f, floor=2),
    )
    paired_null(a, f)
    stress(d, f)
    u, g, *_ = uncertainty(d)
    assert np.isclose(physical(u)[5], 77.269, atol=0.002) and abs(u[0] - 20.897845) < 2.0e-6
    t, y, s = nights(d)
    chi = []
    for k in (None, 0, -343):
        v, h, j = fit(t, y, s, p=PE, anchor=True, rate=k)
        chi.append(h @ h)
    assert np.allclose(np.subtract(chi, chi[0]), [0, 0.003, 0.036], atol=0.001)
    # Retrospective scale conditional on the anchored residuals, 29 nights, four parameters.
    scale = np.sqrt(chi[0] / (len(t) - 4))
    v, h, j = fit(t, y, s * scale, p=PE, anchor=True, rate=None)
    precision = np.sqrt(np.linalg.inv(j.T @ j)[-1,-1])
    print("empirical", scale, v[5], precision, (chi[2]-chi[0])/scale**2)
    np.testing.assert_allclose([v[5], precision], [137.54, 925.65], atol=1.0)
    assert abs((chi[2]-chi[0])/scale**2 - 0.271) < 0.002
    for p in (PE, PR):
        _, h, _ = fit(t, y, s, p=p)
        print("joint fixed", p, h @ h)
    stats(d)
    sky_check()
    eclipse_check(polar_check(t, y, s))
    print(
        "PASS — 34 spectra, 456 injections, 10 forecast nights, 7 Keck epochs, precession, polar companions, Gaia, MUSE and TESS checks"
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--figure", type=Path)
    args = parser.parse_args()
    verify()
    if args.figure:
        from figure import figure

        figure(args.figure)
