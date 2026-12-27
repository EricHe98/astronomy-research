"""Differential velocities from the ESO UVES extracted spectra."""

import numpy as np
from lines import CVEL
from scipy.ndimage import gaussian_filter1d
from scipy.signal import correlate, correlation_lags

SEG = [
    (600, 608),
    (608, 616),
    (616, 625),
    (633, 641),
    (641, 650),
    (660, 670),
    (670, 680),
    (510, 518),
    (518, 526),
    (526, 535),
    (540, 548),
    (548, 556),
    (556, 565),
    (627.7, 630.9),
]


def cc(x, y, limit=75):
    c = correlate(x, y, method="fft")
    j = correlation_lags(len(x), len(y))
    c = c[abs(j) <= limit]
    j = j[abs(j) <= limit]
    i = c.argmax()
    a, b, _ = (
        np.polyfit(np.arange(-1, 2), c[i - 1 : i + 2], 2) if 0 < i < len(c) - 1 else (-1, 0, 0)
    )
    return j[i] - b / (2 * a), c[i] / np.linalg.norm(x) / np.linalg.norm(y)


def stack(r, air=False):
    # Median co-moving template, keeping the high-S/N seed's velocity zero.
    grid = np.arange(len(r[0]))
    t = np.median(r, axis=0) if air else r[0]
    out = []
    for _ in range(3):
        m = np.array([cc(x, t, 5 if air else 75) for x in r])
        out.append(m)
        z = [np.interp(grid + v, grid, x) for x, (v, c) in zip(r, m) if air or c > 0.3]
        t = np.median(z, axis=0)
        if not air:
            t = np.interp(grid + cc(t, r[0])[0], grid, t)
    return np.column_stack([out[-1], out[0][:, 0]])


def products():
    import hashlib

    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.io import fits
    from astropy.time import Time
    from astropy.utils import iers
    from obtain import eso, uves

    iers.conf.auto_download = False
    site = EarthLocation.from_geodetic(-70.4046, -24.6272, 2635)
    star = SkyCoord(267.55484, -6.70794, unit="deg")
    rows = list(uves().sort_values("snr", ascending=False).itertuples())
    times = Time(
        [r.t_min + r.t_exptime / 172800 for r in rows], format="mjd", scale="utc", location=site
    )
    vel = star.radial_velocity_correction(obstime=times).to_value("km/s")
    jd = (times.tdb + times.light_travel_time(star)).jd - 2400000
    y = [{} for _ in SEG]
    ledger = []
    for i, row in enumerate(rows):
        key = row.dp_id
        p = eso(key)
        with fits.open(p) as h:
            a = h[0].header
            assert a["SPECSYS"] == "TOPOCENT" and abs(a["MJD-OBS"] - row.t_min) < 1.0e-4
            assert abs(a["RA"] - 267.55484) < 0.004 and abs(a["DEC"] + 6.70794) < 0.004
            x = h[1].data[0]
            w = x["WAVE"] / 10
            fl = x["FLUX_REDUCED"]
            ok = (fl > 0) & np.isfinite(fl) & (x["ERR_REDUCED"] > 0)
            if "QUAL_REDUCED" in h[1].columns.names:
                ok &= x["QUAL_REDUCED"] == 0
            for j, (l, b) in enumerate(SEG):
                g = l * np.exp(np.arange(int(CVEL * np.log(b / l))) / CVEL)
                u = g if j == len(SEG) - 1 else g / (1 + vel[i] / CVEL)
                good = np.interp(u, w, ok, left=0, right=0) > 0.99
                if np.mean(good) < 0.8:
                    continue
                z = np.interp(u, w[ok], fl[ok])
                med = np.median(z)
                z = np.clip(z, med * 0.35, med * 1.15)
                d = np.clip(z / gaussian_filter1d(z, 70) - 1, -0.45, 0.07)
                if j == len(SEG) - 1:
                    d -= gaussian_filter1d(d, 6)
                d[~good] = 0
                y[j][i] = d - d.mean()
            ledger.append(
                [
                    key,
                    hashlib.sha256(p.read_bytes()).hexdigest(),
                    jd[i],
                    vel[i],
                    int(row.em_max > 7.0e-7),
                    row.snr,
                ]
            )
    v = np.full((len(rows), len(SEG), 3), np.nan)
    for j, data in enumerate(y):
        v[list(data), j] = stack(list(data.values()), j == len(SEG) - 1)
    return ledger, v, *line_shapes(y, v)


def nightly(ledger, v, seg=slice(7), seed=False, setup=None, corr=False):
    # Zero points for distinct windows from shared spectra. Use one median per UT-noon night.
    t, _, g = np.array([r[2:5] for r in ledger]).T
    vel = v[:, seg, 2 if seed else 0].copy()
    qual = v[:, seg, 1]
    vel[qual < 0.3] = np.nan
    for j in range(1, vel.shape[1]):
        vel[:, j] -= np.nanmedian(vel[:, j] - vel[:, 0])
    if corr:
        vel -= v[:, [-1], 0]
    m = np.any(np.isfinite(vel), axis=1)
    if setup is not None:
        m &= g == setup
    z = np.c_[t[m], np.nanmedian(vel[m], axis=1)]
    nights = np.floor(z[:, 0])
    return np.array([np.median(z[nights == i], axis=0) for i in np.unique(nights)])


# H-alpha in air. Subtract a linear local continuum before the wing comparison.
HA = 6562.80
OFFSET = np.linspace(-24, 24, 481)


def profiles(ledger):
    from astropy.io import fits
    from obtain import eso

    rows = []
    for key, _, _, v, *rest in ledger:
        with fits.open(eso(key)) as h:
            z = h[1].data[0]
            w = z["WAVE"] * (1 + v / CVEL) - HA * (1 - 39 / CVEL)
            f = z["FLUX_REDUCED"]
            m = (abs(w) < 26) & np.isfinite(f) & (f > 0) & (z["ERR_REDUCED"] > 0)
            if "QUAL_REDUCED" in h[1].columns.names:
                m &= z["QUAL_REDUCED"] == 0
            assert w[m].min() < -24 and w[m].max() > 24 and np.diff(w[m]).max() < 0.5
            b = np.array([np.median(f[m & (w * sign > 17) & (w * sign < 23)]) for sign in [-1, 1]])
            r = np.interp(OFFSET, w[m], f[m]) / np.polyval(np.polyfit([-20, 20], b, 1), OFFSET) - 1
            rows.append(r)
    return np.array(rows)


def wings(prof, sigma=3.0, sep=7.0):
    from scipy.optimize import brentq

    def diff(a):
        d = OFFSET - a
        return prof @ (
            np.exp(-0.5 * ((d - sep) / sigma) ** 2) - np.exp(-0.5 * ((d + sep) / sigma) ** 2)
        )

    return brentq(diff, -3, 3) * CVEL / HA - 39.0


def bynight(ledger, vel):
    t = np.array([r[2] for r in ledger])
    return np.array(
        [[np.median(t[t // 1 == j]), np.median(vel[t // 1 == j])] for j in np.unique(t // 1)]
    )


def compare(ledger, h, sep=7.0, sigma=3.0):
    return bynight(ledger, np.array([wings(z, sigma, sep) for z in h]))


def line_shapes(data, v):
    # Explore distinct deep and shallow photospheric lines without centering the
    # measured profiles on the fitted orbit. The matched template defines the mask.
    from scipy.signal import find_peaks

    d = np.arange(-80, 81)
    stacks = []
    counts = []
    for j, segment in enumerate(data[:7]):
        x = np.array(list(segment.values()))
        idx = np.arange(x.shape[1])
        ref = np.median([np.interp(idx + u, idx, y) for u, y in zip(v[:, j, 0], x)], axis=0)
        p, _ = find_peaks(-ref, distance=55, prominence=0.09, width=6.0)
        p = p[(p > 85) & (p < len(idx) - 86)]
        stacks.append((x[:, p[:, None] + d[None, :]], -ref[p]))
    a = np.concatenate([s[0] for s in stacks], axis=1)
    z = np.concatenate([s[1] for s in stacks])
    strong = z >= np.median(z)
    for m in [strong, ~strong]:
        counts.append(int(m.sum()))
    return np.stack([np.mean(a[:, m], axis=1) for m in [strong, ~strong]], axis=1), counts


def depth(ledger, shape):
    from scipy.ndimage import gaussian_filter1d

    out = []
    for x in shape:
        s = -gaussian_filter1d(x, 3.0)
        i = 10 + np.argmax(s[10:-10])
        p = np.arange(-3, 4)
        a, b, _ = np.polyfit(p, s[i + p], 2)
        u = i - 80 - b / (2 * a)
        l = np.arange(1, 20)
        peak = s[i]
        widths = []
        for cut in (0.35, 0.75):

            def crossing(side):
                r = s[i + side * l]
                if np.min(r) > cut * peak:
                    return np.nan
                j = np.argmax(r < cut * peak)
                return side * np.interp(cut * peak, [r[j], s[i + j * side]], [j + 1, j])

            widths.append(0.5 * (crossing(1) + crossing(-1)))
        out.append([u, peak, widths[0] - widths[1]])
    return np.column_stack([bynight(ledger, a)[:, 1] for a in np.array(out).T])


def older_band(ledger):
    # Approximate DK94's two possible 45 A settings on modern spectra. Keep
    # a fixed mask around Fe II, apodize edges, target nominal 12 km/s FWHM.
    from astropy.io import fits
    from obtain import eso

    y = [[], []]
    ids = []
    for row in ledger:
        key, _, _, v, setup, _ = row
        if setup:
            continue
        ids.append(row)
        with fits.open(eso(key)) as h:
            x = h[1].data[0]
            w = x["WAVE"]
            f = x["FLUX_REDUCED"]
            good = (f > 0) & np.isfinite(f) & (x["ERR_REDUCED"] > 0)
            if "QUAL_REDUCED" in h[1].columns.names:
                good &= x["QUAL_REDUCED"] == 0
            for j, c in enumerate([5190, 5200]):
                g = c * np.exp(np.arange(-1295, 1296) / CVEL)
                z = np.interp(g / (1 + v / CVEL), w[good], f[good])
                z = np.clip(z / np.median(z), 0.35, 1.15)
                sigma = np.sqrt(12**2 - (CVEL / h[0].header["SPEC_RES"]) ** 2) / 2.355
                d = gaussian_filter1d(z, sigma) / gaussian_filter1d(z, 70) - 1
                y[j].append(
                    d
                    * np.clip((abs(g - 5197.6) - 2) / 0.8, 0, 1)
                    * np.clip((22.5 - abs(g - c)) / 1.5, 0, 1)
                )
    return np.array([stack(r) for r in y])
