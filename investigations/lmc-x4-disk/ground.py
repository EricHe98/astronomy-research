"""ASAS-SN Sky Patrol ground comparison. Flux in mJy, time in BJD_TDB."""

import pandas as pd
from itertools import product
from wavefit import np, ROOT, trig, proj, subtract, TWOPI, orbit, slow


def nights(d, band="g"):
    d = d[
        (d.quality == 0)
        & (d.band == band)
        & np.isfinite(d.bjd + d.flux + d.flux_err)
        & (d.flux_err > 0)
    ].copy()
    d["t"] = d.bjd - 2400000.5
    # Mean BJD of adjacent measurements on the same camera and Julian day.
    day = np.floor(d.bjd).astype(int)
    w = 1 / d.flux_err**2
    a = (
        d.assign(w=w, wt=w * d.t, wf=w * d.flux)
        .groupby([d.camera, day])[["w", "wt", "wf"]]
        .sum()
        .reset_index()
    )
    a["t"] = a.wt / a.w
    a["f"] = a.wf / a.w
    cal = pd.to_datetime(a.t, unit="D", origin="1858-11-17")
    a["season"] = cal.dt.year - (cal.dt.month < 7).astype(int)
    return a.sort_values("t").reset_index(drop=True)


def ground_fit(a, extra=False, robust=False, unweighted=False):
    t = a.t.to_numpy()
    w = np.sqrt(a.w.to_numpy())
    if unweighted:
        w[:] = 1.0
    y = a.f.to_numpy()
    o = orbit(t)
    s = slow(t)
    phi = o[:, None] * [1, 2, 1, 2] + s[:, None] * [1, 1, -1, -1]
    # project out instrument intercepts before deleting seasons
    X = np.c_[
        trig(o[:, None] * np.arange(1, 7)),
        trig(s[:, None] * np.arange(1, 4)),
        trig(phi[:, :3]),
    ]
    if extra:
        X = np.c_[
            X,
            trig(
                np.array(
                    [
                        k * o + j * s
                        for k in (1, 2, 3, 4)
                        for j in (-2, -1, 1, 2)
                        if k > 2 or abs(j) > 1
                    ]
                ).T
            ),
        ]
    H = np.c_[X, -np.cos(TWOPI * phi[:, -1])]
    D = pd.get_dummies(a.camera + a.season.astype(str), dtype=float).to_numpy()
    seasons = a.season.to_numpy()
    if robust:
        Z = np.c_[D, H]
        e = y - Z @ np.linalg.lstsq(Z * w[:, None], y * w, rcond=None)[0]
        w = w * np.minimum(
            1.0, 4 * 1.4826 * np.median(abs(e * w)) / np.maximum(abs(e * w), 1.0e-8)
        )
    A = proj(D * w[:, None])
    z = subtract(A, w[:, None] * H)
    f = subtract(A, w * y)
    r = proj(z[:, :-1])
    h = np.linalg.lstsq(z, f, rcond=None)[0]
    c = subtract(r, f) * subtract(r, z[:, -1])
    years = np.unique(seasons)
    C = np.array([c[seasons == k].sum() for k in years])
    test = np.array(list(product([-1, 1], repeat=len(years)))) @ C
    tail = np.sum(test >= np.sum(C) - 1e-9)
    B = np.array(
        [
            np.linalg.lstsq(z[seasons != k], f[seasons != k], rcond=None)[0]
            for k in years
        ]
    )

    def jk(x):
        return np.std(x) * np.sqrt(len(B) - 1)

    main = np.hypot(h[2], h[3])
    return dict(
        turn=h[18] - h[22],
        dt=jk(B[:, 18] - B[:, 22]),
        eff=2 * (h[18] - h[22]) / main,
        de=jk(2 * (B[:, 18] - B[:, 22]) / np.hypot(B[:, 2], B[:, 3])),
        du1=jk(B[:, 18]),
        n=len(t),
        seasons=len(B),
        main=main,
        up1=h[18],
        up2=-h[20],
        up2err=jk(B[:, 20]),
        a=h[-1],
        err=jk(B[:, -1]),
        frac=h[-1] / main,
        df=jk(B[:, -1] / np.hypot(B[:, 2], B[:, 3])),
        tail=tail,
        null=len(test),
        lo=B[:, -1].min(),
        hi=B[:, -1].max(),
    )


def read():
    return pd.read_csv(ROOT / "ground.csv.gz")


def annual(n):
    return np.abs(
        np.exp(1j * TWOPI * np.outer([12 / 365.25, 1 / 30.34, 2 / 30.34], n.t))
        @ n.w.values
        / n.w.sum()
    )
