"""Two shifted late-M spectra. No orbit or timestamps in the extraction."""

from functools import lru_cache

from archive import download, fits, np, roster
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d as blur
from scipy.optimize import minimize
from scipy.signal import correlate

WOLF = "ADP.2021-09-14T10:52:55.728"
PROX = "ADP.2020-06-26T07:42:51.717"
V = 299792.458
LAM = np.exp(np.arange(0, np.log(9000 / 6900) * V) / V) * 6900
BANDS = [(7000, 7140), (7390, 7500), (7740, 8070), (8340, 8580), (8610, 8890)]
MASK = np.array([(LAM > a) & (LAM < b) for a, b in BANDS])


def read(key):
    with fits.open(download(key)) as h:
        d = h[1].data[0]
        w, f, e = [np.asarray(d[k], float) for k in ("WAVE", "FLUX_REDUCED", "ERR_REDUCED")]
        assert h[0].header["SPECSYS"] == "TOPOCENT"
        b = h[0].header.get("ESO QC VRAD BARYCOR", 0.0)
    valid = np.isfinite(f + e + w) & (e > 0)
    f, e = [np.interp(LAM, w[valid], y[valid]) for y in (f, e)]
    # Remove low-frequency structure and suppress cosmic rays / sky residuals.
    base = blur(f, 90)
    for _ in range(2):
        sig = blur(e, 60)
        accepted = (np.abs(f - base) < 5 * sig + 0.8 * np.abs(base)) & (e < 3 * sig)
        base = blur(accepted * f, 90) / np.maximum(blur(accepted * 1.0, 90), 1e-4)
    sn = base / np.maximum(sig, 1e-9)
    x = (f - base) * accepted / np.maximum(base, 2 * sig)
    return np.clip(x - blur(x, 32), -1.5, 1.5), sn, b


def spin(x, k):
    q = np.maximum(0, 1 - (np.arange(-25, 26) / k) ** 2)
    rot = 0.8 * np.sqrt(q) + 0.3 * np.pi * q
    return np.convolve(x, rot / rot.sum(), mode="same")


def cc(x, y, n=110):
    a = correlate(x, y, mode="full", method="fft")
    return a[len(y) - 1 - n : len(y) + n]


@lru_cache(None)
def template(key=WOLF, rot=7):
    x, s, b = read(key)
    return np.roll(spin(x, rot), -60 if key == WOLF else 0)


def products(x, t):
    # fixed interior windows, zero-pad reference masks away from the edges
    xy = []
    tt = []
    for mask in MASK:
        j = np.flatnonzero(mask)
        lo, hi = j[0] - 120, j[-1] + 121
        m = mask[lo:hi]
        y = t[lo:hi]
        xy.append(cc(m * x[lo:hi], y))
        tt.append(cc(m * y, y))
    return np.array(xy), np.array(tt)


def estimate(xy, tt, center=None):
    # profile linear amplitude for two copies with relative strengths 0.6--1.67
    if center is None:
        center = 0.0
    c = CubicSpline(np.arange(-110, 111), xy)
    a = CubicSpline(np.arange(-110, 111), tt)

    def strength(u, v, r):
        return (c(u) + r * c(v)) / np.sqrt((1 + r * r) * a(0) + 2 * r * a(v - u))

    low = max(-80, center - 34)
    high = min(80, center + 34)
    if center == 0.0:
        low, high = -80, 80
    l, h = np.triu_indices(int(high - low) + 1)
    ok = h - l <= 46
    i, j = l[ok] + low, h[ok] + low
    s = strength(i, j, 1)
    k = s.argmax()

    def loss(p):
        u, d, r = p
        return -strength(u - d / 2, u + d / 2, r)

    r = minimize(
        loss,
        [(i[k] + j[k]) / 2, j[k] - i[k], 1.0],
        bounds=[(low, high), (0, 46), (0.6, 1 / 0.6)],
        method="L-BFGS-B",
    )
    if not r.success:
        r = minimize(loss, r.x, bounds=[(low, high), (0, 46), (0.6, 1 / 0.6)], method="Nelder-Mead")
    assert r.success
    return r.x


def extract(i, d):
    x, s, b = read(d.id)
    xy, tt = products(x, template())
    m, sep, ratio = estimate(xy.sum(0), tt.sum(0))
    bands = [estimate(xy[ix].sum(0), tt[ix].sum(0), m)[1] for ix in [slice(0, 3), slice(3, None)]]

    def other(t, offset=0):
        xy, tt = products(x, t)
        return estimate(xy.sum(0), tt.sum(0), m + offset)[1]

    return dict(
        split=sep,
        red_blue=ratio,
        center=m,
        blue=bands[0],
        red=bands[1],
        prox=other(np.roll(template(PROX), 30)),
        narrow=other(template(WOLF, 5)),
        broad=other(template(WOLF, 9)),
        snr=np.median(s[MASK.any(axis=0)]),
    )


def run(test=False):
    from archive import get, pd, provenance

    r = get(test)
    rows = []
    for i, d in r.iterrows():
        rows.append({**provenance(d), **extract(i, d)})
    a = pd.DataFrame(rows)
    a.to_csv("velocities.csv", index=False, float_format="%.9f")
    return a


def inject():
    # Different star for synthesis. Superpose on the full structured target background
    # displaced by hundreds of km/s. Match the empirical cross-correlation strength.
    rng = np.random.default_rng(15102026)
    p = read(PROX)[0]
    t = template()
    out = []
    for i, row in roster().iloc[:21].iterrows():
        if row.target_name != "S1510A":
            continue
        x, _, _ = read(row.id)
        xy, tt = products(x, t)
        m, d, r = estimate(xy.sum(0), tt.sum(0))
        auto = tt.sum(0)
        norm = xy.sum(0)
        a = (
            (1 + r)
            * (
                np.interp(m - d / 2, np.arange(-110, 111), norm)
                + r * np.interp(m + d / 2, np.arange(-110, 111), norm)
            )
            / ((1 + r * r) * auto[110] + 2 * r * np.interp(d, np.arange(-110, 111), auto))
        )
        for sep in (0, 6, 12, 16, 20, 26, 32, 36):
            for repeat in range(3):
                v = rng.integers(-34, 35)
                v1, v2 = rng.uniform(5, 10, 2)
                ratio = rng.uniform(0.65, 1.0)
                base = spin(p, v1)
                if sep == 0:
                    star = base
                else:
                    star = (np.roll(base, -sep // 2) + ratio * np.roll(spin(p, v2), sep // 2)) / (
                        1 + ratio
                    )
                cross = products(base, t)[0].sum(0)
                peak = cross.argmax() - 110
                mix = a * auto[110] / cross.max() * np.roll(star, v - peak)
                noise = np.roll(x, rng.choice([-1, 1]) * rng.integers(220, 910))
                xy, _ = products(noise + mix, t)
                center, rec, _ = estimate(xy.sum(0), auto)
                out.append((i, sep, rec, center - v))
    return np.array(out)


if __name__ == "__main__":
    import sys

    run("--test" in sys.argv)
    if "--check" in sys.argv:
        np.savetxt(
            "injections.csv",
            inject(),
            fmt="%d,%d,%.5f,%.5f",
            header="index,truth,fit,center_error",
            comments="",
        )
