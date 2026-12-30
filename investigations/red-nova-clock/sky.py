"""From clock amplitude to along-scan positions. East, north, away from Earth."""

from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

ROOT = Path(__file__).resolve().parent
P = 4925.0
C = np.array([-0.76257, -0.015618, -0.0000021632, 10.659, -2.6196])
LIGHT = 499.004783836 / 60  # light minutes per au
YEAR = 365.25
M12 = 1.714


def load(name):
    return pd.read_csv(
        ROOT / (name + ".csv.gz"), dtype={"source_id": str, "transit_id": str}
    )


def visits(d):
    return d[d.n >= 3].sort_values("mjd").reset_index(drop=True)


def rss(r):
    return (r * r).sum(axis=0)


def vectors(d):
    a = np.deg2rad(d.angle.to_numpy())
    return np.column_stack([np.sin(a), np.cos(a)])


def plate(d):
    u = vectors(d)
    return np.c_[u, u * ((d.mjd.to_numpy() - 57900) / YEAR)[:, None], d.par]


def basis(d, p=P, co=C):
    """z = A sin(u), sky = A [cos(u), cos(i) sin(u)] / sin(i) in node frame."""
    u = vectors(d)
    a = 2 * np.pi * (d.mjd.to_numpy() - 54999.5) / p + np.arctan2(co[4], co[3])
    return np.cos(a[:, None]) * u, np.sin(a[:, None]) * u


def remove(x, y):
    return y - x @ np.linalg.lstsq(x, y, rcond=1e-11)[0]


def gain(d, p=P):
    x = plate(d)
    y = d.al.to_numpy()
    return rss(remove(x, y)) - rss(remove(np.column_stack([x, *basis(d, p)]), y))


def blind():
    d = visits(load("benchmark"))
    grid = 1 / np.linspace(1 / 3000, 1 / 100, 1200)
    i = np.argmax([gain(d, p) for p in grid])
    assert 0 < i < len(grid) - 1
    fit = minimize_scalar(
        lambda p: -gain(d, p), bounds=(grid[i + 1], grid[i - 1]), method="bounded"
    )
    return len(d), fit.x, -fit.fun


def inject(d, angles):
    """Edge-on nominal timing signal in real field data at the target distance."""
    x = plate(d)
    a, b = basis(d)
    q = np.c_[x, a, b]
    y = d.al.to_numpy()
    ang = np.deg2rad(angles)
    signal = (
        1000
        / 585
        * np.linalg.norm(C[3:])
        / LIGHT
        * a
        @ np.array([np.sin(ang), np.cos(ang)])
    )
    t = np.c_[y, y[:, None] + signal]
    g = (rss(remove(x, t)) - rss(remove(q, t))) / len(y)
    return g[0], g[1:]


def calibrate():
    data = load("controls")
    gs = []
    for _, group in data.groupby("source_id"):
        d = visits(group)
        assert len(d) >= 20
        g, h = inject(d, np.arange(0, 360, 5))
        gs.append(np.r_[g, h])
    ds = np.array(gs)
    null = ds[:, 0]
    threshold = np.quantile(null, 0.95)
    return (
        null,
        threshold,
        (ds[:, 1:] > threshold).mean(),
        (ds[:, 1:] > threshold).mean(axis=1),
    )


def massfn(p=P, co=C):
    return (np.linalg.norm(co[3:]) / LIGHT) ** 3 / (p / YEAR) ** 2


def m3(sini=1.0, p=P, co=C):
    f = massfn(p, co)
    m = f / np.asarray(sini) ** 3 + 2 * M12
    for j in range(24):
        m -= (m - ((M12 + m) ** 2 * f) ** (1 / 3) / sini) / (
            1 - 2 / 3 * (f / (M12 + m)) ** (1 / 3) / sini
        )
    return m


def factor(cosi, light=0, p=P, co=C):
    s = np.sqrt(1 - cosi**2)
    m = m3(s, p, co)
    return (np.linalg.norm(co[3:]) / LIGHT) * (1 - light * (1 + M12 / m)) / s


def grid(light, p, co, n=101, na=180):
    ci = np.linspace(-0.999, 0.999, n)
    a = np.arange(na) * 2 * np.pi / na
    c = np.repeat(ci, na)
    r = np.tile(a, len(ci))
    # sky motion at unit parallax, east then north, with positive depth away
    k = np.repeat(factor(ci, light, p, co), na)
    return (
        np.stack(
            [
                np.ones_like(c),
                k * np.sin(r),
                k * np.cos(r),
                k * c * np.cos(r),
                -k * c * np.sin(r),
            ]
        ),
        c,
        r,
    )


def score(d, p=P, co=C, light=0.05, n=101, na=180, extra=None, weights=None, el=None):
    plate5 = plate(d)
    x = plate5[:, :4]
    if extra is not None:
        x = np.column_stack((x, extra))
    y = d.al.to_numpy()
    if el is not None:
        p, co = bconfig(el)
    A = np.column_stack((d.par, *(basis(d, p, co) if el is None else eccentric(d, el))))
    w = np.ones(len(d)) if weights is None else np.sqrt(np.asarray(weights))
    x = x * w[:, None]
    A0 = remove(x, A * w[:, None])
    y0 = remove(x, y * w)
    f, ci, r = grid(light, p, co, n, na)
    gram = A0.T @ A0
    sy = A0.T @ y0
    den = ((gram @ f) * f).sum(axis=0)
    num = np.maximum(sy @ f, 0)
    px = num / den
    improves = num * px
    i = np.argmax(improves)
    par = sy[0] / gram[0, 0]
    yfree = y0 - par * A0[:, 0]
    pred = A0 @ (f[:, i] * px[i])
    r1 = y0 - pred
    return dict(
        null=rss(yfree),
        orbit=rss(r1),
        gap=rss(r1) - rss(yfree),
        p0=par,
        px=px[i],
        ci=ci[i],
        node=np.rad2deg(r[i]),
        amp=np.linalg.norm(f[1:3, i]) * px[i],
        free=yfree,
        constrained=r1,
        expected=remove(A0[:, 0:1], pred),
        pos=y0,
        design=A0,
        f=f[:, i],
    )


def short(v):
    return {k: round(float(x), 5) for k, x in v.items() if np.ndim(x) == 0}


def quiet_test(d, light=0.05):
    """Minimum possible post-plate RMS over all nodes and inclinations.

    Inject the required, deliberately light-diluted orbit into a comparison
    star and refit all five unknowns. Don't rescale the field star's
    existing residuals. A real second wobble can cancel part of the first.
    """
    x = plate(d)
    a, b = basis(d)
    f, ci, o = grid(light, P, C)
    w = remove(x, np.column_stack([d.al, a, b]))
    f[1:] *= 1000 / 585
    g = w.T @ w / len(d)
    v = np.sqrt(((g @ f) * f).sum(axis=0))
    return np.sqrt(g[0, 0]), v.min(), np.median(v), v.max()


def quiet_field():
    return np.stack(
        [quiet_test(visits(d)) for _, d in load("controls").groupby("source_id")]
    )


B25 = (12057.0, 1164.0, 0.32, 204.0, 55401.0)


def eccentric(d, el=B25):
    p, R, e, w, peri = el
    m = (d.mjd.to_numpy() - peri) * 2 * np.pi / p
    E = m.copy()
    for _ in range(12):
        E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    x = np.cos(E) - e
    y = np.sqrt(1 - e * e) * np.sin(E)
    w = np.deg2rad(w)
    a = x * np.cos(w) - y * np.sin(w)
    b = x * np.sin(w) + y * np.cos(w)
    return a[:, None] * vectors(d), b[:, None] * vectors(d)


def bconfig(el=B25):
    return el[0], np.array([0, 0, 0, el[1] * 0.00465046726096 * LIGHT, 0])
