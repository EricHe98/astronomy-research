"""ASAS-SN camera network, direct fit in flux. BJD 2455000 + t."""

from timing import EPOCH, PERIOD, TMIN
from sky import ROOT, YEAR, np, pd, remove, rss
from orbit import ltte
from scipy.linalg import lstsq


def loadground():
    d = pd.read_csv(ROOT / "asas.csv.gz")
    d = d[
        (d.quality == 0) & np.isfinite(d.flux + d.flux_err + d.bjd) & (d.flux_err > 0)
    ].copy()
    d["t"] = d.bjd - 2455000
    d["year"] = 2009 + np.floor((d.t + 165) / YEAR).astype(int)
    return d


def poly(t, m):
    return np.polynomial.legendre.legvander((t - 4000) / 2400, m)


def fit_ground(d, m=4, amplitude=None, byseason=True):
    t = d.t.to_numpy()
    f = d.flux.to_numpy()
    weight = 1 / d.flux_err.to_numpy()
    orbit = ltte(t)
    band = (d.band == "V").to_numpy(float)
    yr = d.year.astype(str)
    cats = pd.get_dummies(
        yr + d.camera if byseason else d.camera, dtype=float
    ).to_numpy()
    spots = pd.get_dummies(yr + d.band if byseason else d.band, dtype=float).to_numpy()
    # Seed only the slow trend at roughly the observed scale. No orbit in seed.
    Z = np.c_[poly(t, m), band]
    initial = -120 - 0.05 * (t - 4000)
    if amplitude is None:
        Z = np.c_[Z, orbit]
    const = 0 if amplitude is None else amplitude * orbit
    b = np.linalg.lstsq(Z, initial, rcond=None)[0]

    def model(b):
        ph = 2 * np.pi * ((t - EPOCH) / PERIOD - (Z @ b + const) / TMIN)
        harmonics = np.arange(1, 9)
        arg = ph[:, None] * harmonics
        cos = np.cos(arg)
        sin = np.sin(arg)
        # Free mean per camera / season and free first harmonic and double-wave amplitude.
        # Only one second-harmonic phase per band. Higher harmonics free per band.
        band2 = np.c_[band, 1 - band]
        basis = [cats]
        deriv = [np.zeros_like(cats)]
        for j, n in enumerate(harmonics):
            block = spots if n <= 2 else band2
            basis.append(block * cos[:, j, None])
            deriv.append(block * n * sin[:, j, None])
            if n != 2:
                basis.append(block * sin[:, j, None])
                deriv.append(-block * n * cos[:, j, None])
        x = np.column_stack(basis) * weight[:, None]
        dx = np.column_stack(deriv) * weight[:, None] * 2 * np.pi / TMIN
        y = f * weight
        coef = lstsq(x, y, lapack_driver="gelsy")[0]
        r = y - x @ coef
        slope = dx @ coef
        return x, r, slope

    for it in range(25):
        x, r, slope = model(b)
        dx = Z * slope[:, None]
        delta = lstsq(np.c_[dx, x], r, lapack_driver="gelsy")[0][: len(b)]
        b += delta
        if abs(delta).max() < 1e-5:
            break
    else:
        raise ValueError("clock did not settle")
    x, r, slope = model(b)
    return dict(b=b, cost=r @ r, r=r, t=t, trend=Z @ b + const, slope=slope, x=x, z=Z)


def ground_checks():
    d = loadground()
    results = [fit_ground(d, 4, x) for x in (0, 1, -1, None)]
    z = results[-1]
    parts = []
    for yr in sorted(d.year.unique()):
        parts.append(fit_ground(d[d.year != yr], 4)["b"][-1])
    val = np.asarray(parts)
    # Linearized phase comparison under the no-short-motion fit.
    a = results[0]
    u = np.column_stack([a["x"], a["z"] * a["slope"][:, None]])
    shifts = (
        ltte(a["t"][:, None] + np.arange(128) * 615.81653 / 128) * a["slope"][:, None]
    )
    h = remove(u, shifts)
    scores = 2 * a["r"] @ h - rss(h)
    return (
        [r["cost"] for r in results],
        z["b"],
        val,
        np.std(val) * np.sqrt(len(val) - 1),
        [scores[0], np.count_nonzero(scores[1:] >= scores[0])],
        [fit_ground(d, m)["b"][-1] for m in (3, 5)],
        [fit_ground(d, 4, byseason=False)["b"][-1]],
    )


def within_pairs(tess):
    d = loadground()
    t = tess.t.to_numpy()
    z = np.diff(ltte(t).reshape(-1, 2), axis=1).ravel()
    out = []
    for m in (3, 4, 5):
        trend = poly(t, m) @ fit_ground(d, m, 0)["b"][:-1]
        y = np.diff((tess.s2.to_numpy() - trend).reshape(-1, 2), axis=1).ravel()
        out.append([rss(y - scale * z) for scale in (0, 1, -1)])
    return np.array(out)
