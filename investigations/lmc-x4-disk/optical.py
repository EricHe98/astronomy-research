"""Independent test using Gaia DR4. Projection on a fixed, signed waveform."""

from wavefit import ROOT, np, TWOPI, slow, orbit, column, trig, proj, subtract
import pandas as pd


def fit(t, f, norb=6, nslow=3, extended=False, log=False, binwidth=30, flips=32768):
    y = f / np.mean(f)
    y = (np.log(y) if log else y - 1) * 1000
    o = orbit(t)
    s = slow(t)
    phi = o[:, None] * [1, 2, 1, 2] + s[:, None] * [1, 1, -1, -1]
    X = np.c_[
        np.ones(len(s)),
        trig(o[:, None] * np.arange(1, norb + 1)),
        trig(s[:, None] * np.arange(1, nslow + 1)),
        trig(phi[:, :3]),
    ]
    if extended:
        extra = [
            k * o + j * s
            for k in (1, 2, 3, 4)
            for j in (-2, -1, 1, 2)
            if k > 2 or abs(j) > 1
        ]
        X = np.c_[X, trig(np.array(extra).T)]
    v = -np.cos(TWOPI * phi[:, -1])
    z = np.c_[X, v]
    assert np.linalg.matrix_rank(z) == z.shape[1]
    h = np.linalg.lstsq(z, y, rcond=None)[0]
    r = y - z @ h
    u = proj(X)
    R = subtract(u, y)
    V = subtract(u, v)
    i = 1 + 2 * (norb + nslow)
    num, ids = np.unique(np.floor((t - 56800) / binwidth), return_inverse=True)
    m = len(num)
    C = np.bincount(ids, weights=R * V)
    # Shuffle signed score contributions under the restricted model.
    # Each nuisance coefficient is partialled out of both data and prediction.
    rng = np.random.default_rng(8544)
    hits = np.sum(rng.choice([-1.0, 1.0], (flips, m)) @ C >= np.sum(C) - 1.0e-10)

    def sig(h):
        return np.std(h, axis=0) * np.sqrt(len(h) - 1)

    jack = np.array(
        [np.linalg.lstsq(z[ids != k], y[ids != k], rcond=None)[0] for k in range(m)]
    )
    norm = np.hypot(h[3], h[4])
    # The difference of the cosines is the coefficient of
    # the sine × sine term that makes the two quadratures trade places.
    q = h[i] - h[i + 4]
    return dict(
        turn=q,
        dt=sig(jack[:, i] - jack[:, i + 4]),
        eff=2 * q / norm,
        de=sig(2 * (jack[:, i] - jack[:, i + 4]) / np.hypot(jack[:, 3], jack[:, 4])),
        du1=sig(jack[:, i]),
        du2=sig(jack[:, i + 2]),
        n=len(y),
        blocks=m,
        main=norm,
        upper1=h[i],
        upper2=-h[i + 2],
        a=h[-1],
        err=sig(jack[:, -1]),
        frac=h[-1] / norm,
        df=sig(jack[:, -1] / np.hypot(jack[:, 3], jack[:, 4])),
        tail=hits,
        lo=jack[:, -1].min(),
        hi=jack[:, -1].max(),
        rms=np.std(r),
    )


def get():
    return pd.read_csv(ROOT / "gaia.csv.gz", dtype={"id": str})


def sample(d, band="g", end=58324):
    mask = d["t_" + band].lt(end) & (d[band] > 0)
    return d.loc[mask, "t_" + band].values, d.loc[mask, band].values
