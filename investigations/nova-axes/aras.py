"""Independent spectra, with an observer intercept in the paired test."""

import numpy as np
from lines import CVEL
from scipy.ndimage import gaussian_filter1d
from tracers import REFS, REFSHIFT, REST, VV, reference_fit, source, trough


def inventory():
    import re

    from obtain import C, download

    page = download(
        C / "aras0.txt", "https://aras-database.github.io/database/rsoph.html", {}, b"ARAS"
    )
    d = []
    for r in page.read_text(encoding="utf8").split("</tr>"):
        m = re.search(r'href="(spectra/[^"]+\.fit)"', r)
        if m:
            a = re.findall(r"<td>(.*?)</td>", r, re.S)
            d.append([float(a[2]), a[3], a[4], int(a[5]), int(a[7]), int(a[8]), m[1]])
    return d


def sample():
    d = [
        r
        for r in inventory()
        if r[3] >= 8000 and r[4] < 5167 and r[5] > 6441 and not 59433 <= r[0] <= 59800
    ]
    assert len(d) == 42
    return sorted(d)


def path(r):
    from obtain import C, download

    return download(
        C / r[-1].split("/")[-1], "https://aras-database.github.io/database/" + r[-1], {}, b"SIMPLE"
    )


def pull():
    from concurrent.futures import ThreadPoolExecutor

    with ThreadPoolExecutor(4) as ex:
        list(ex.map(path, sample()))


RED = [(6125, 125), (6415, 85), (6695, 95)]


def terrestrial(ledger, records):
    from astropy.io import fits
    from obtain import eso
    from uves import cc

    g = 6276 * np.exp(np.arange(1650) / CVEL)

    def clean(w, f):
        a = np.interp(g, w, f)
        d = np.clip(a / np.median(a), 0.55, 1.3)
        return gaussian_filter1d(d, 3) - gaussian_filter1d(d, 32)

    stack = []
    for r in ledger:
        with fits.open(eso(r[0])) as h:
            x = h[1].data[0]
            stack.append(clean(x["WAVE"], x["FLUX_REDUCED"]))
    ref = np.median(stack, axis=0)
    return np.array([cc(clean(w, f), gaussian_filter1d(ref, s / 2.355), 50) for w, f, s in records])


def reduce_amas(ledger):
    from hashlib import sha256

    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.io import fits
    from astropy.time import Time
    from astropy.utils import iers

    iers.conf.auto_download = False
    star = SkyCoord(267.55484, -6.70794, unit="deg")
    rows = sample()
    t = Time(
        [r[0] + 2400000 for r in rows],
        format="jd",
        scale="utc",
        location=EarthLocation.from_geocentric(0, 0, 0, unit="m"),
    )
    earth = star.radial_velocity_correction(kind="heliocentric", obstime=t).to_value("km/s")
    records = []
    log = []
    for r in rows:
        p = path(r)
        f, h = fits.getdata(p, header=True)
        w = h["CRVAL1"] + h["CDELT1"] * (np.arange(len(f)) + 1 - h.get("CRPIX1", 1))
        assert (
            "rsoph" in h["OBJNAME"].replace(" ", "").lower()
            and abs(float(h["JD-MID"]) - 2400000 - r[0]) < 0.01
        )
        ok = np.isfinite(f)
        assert ok.sum() > 0.95 * len(w)
        records.append((w[ok], f[ok].astype(float), CVEL / r[3]))
        log.append(
            [
                r[-1],
                sha256(p.read_bytes()).hexdigest(),
                r[0],
                r[1],
                r[2],
                r[3],
                h.get("BSS_VHEL", 0),
            ]
        )
    air = terrestrial(ledger, records)
    return log, records, np.c_[earth, air]


def smooth(spec, g, res):
    w, f, s = spec
    x = np.interp(g, w, f)
    x = np.clip(x / np.median(x), 0.35, 1.15)
    if res > s:
        x = gaussian_filter1d(x, np.sqrt(res**2 - s**2) / 2.355)
    return np.clip(x / gaussian_filter1d(x, 70) - 1, -0.45, 0.07)


def velocity(records, corrections):
    templates = [source(k, d) for k, d in zip(REFS, REFSHIFT)]
    out = []
    profiles = []
    cache = {}
    for (w, f, s), dv in zip(records, corrections):
        w = w * (1 + dv / CVEL)
        results = []
        for c, width in RED:
            n = int(CVEL * width / c) + 410
            g = c * np.exp(np.arange(-n, n + 1) / CVEL)
            z = smooth((w, f, s), g, s)
            for ref in templates:
                key = (c, s, id(ref))
                if key not in cache:
                    cache[key] = smooth(ref, g, s)
                results.extend(reference_fit(z[None, :], cache[key], abs(g - c) < width)[0])
        prof = []
        for c in [REST[2], REST[4]]:
            a = np.interp(c * (1 + VV / CVEL), w, f)
            prof.append(a / np.median(a[(VV < -100) | (VV > 20)]))
        profiles.append(prof)
        out.append(results)
    return np.array(out), np.array(profiles)


def summarize(log, est, prof):
    t = np.array([r[2] for r in log])
    o = np.array([r[3] for r in log])
    red = np.median(est[:, ::2], axis=1)
    mg, ca = trough(prof).T
    return t, o, np.c_[red, mg, ca, red - mg, ca - mg]


def paired(t, o, d, n=8192):
    # An arbitrary offset for each observer. Whole dates for resampling.
    night = np.floor(t)
    labels = np.unique(night)

    def within(x, k):
        y = x.copy()
        for j in np.unique(k):
            y[k == j] -= x[k == j].mean(0)
        return y

    s = np.sin(2 * np.pi * (t - 45043.54) / 453.6)

    def slopes(m):
        z = within(s[m], o[m])
        return z @ d[m] / (z @ z)

    beta = slopes(np.ones(len(t), bool))
    leave = np.array([slopes(night != i) for i in labels])
    err = leave.std(0) * np.sqrt(len(leave) - 1)
    omit = np.array([slopes(o != i) for i in np.unique(o) if (o != i).any()])
    # Shuffle mean night phases across nights, preserving measurements together.
    q, inds = np.unique(night, return_inverse=True)
    rng = np.random.default_rng(1994)
    v = np.array([s[night == j].mean() for j in q])
    draws = rng.permuted(np.tile(v, (n, 1)), axis=1)[:, inds]
    z = within(draws.T, o)
    score = (z.T @ d) / np.sqrt((z * z).sum(0))[:, None]
    y = within(s, o)
    count = (score >= beta * np.linalg.norm(y)).sum(0)
    return beta, err, omit, count


def resolution(ledger, records, log):
    # Same raw spectra at lower resolution. Separately shift a giant whose lines
    # all move together through the target's dates and resolution distribution.
    from scipy.ndimage import gaussian_filter1d
    from tracers import source

    rows = [r for r in ledger if not r[4]]
    runs = []

    def blur(w, f, r, s):
        step = np.median(np.diff(w)) / 6000 * CVEL
        # Constant-velocity sampling for broadening across both arms.
        i = np.arange(np.log(5100), np.log(6850), min(step, 2.0) / CVEL)
        x = np.exp(i)
        z = np.interp(x, w, f)
        return x, gaussian_filter1d(z, np.sqrt(s * s - r * r) / (2.355 * min(step, 2.0))), s

    real = [blur(*source(r[0], r[3]), CVEL / 10000) for r in rows]
    runs.append(velocity(real, np.zeros(len(real))))
    for j in range(2):
        raw = source(REFS[j], REFSHIFT[j])
        specs = []
        rng = np.random.default_rng(623 + j)
        for row, q in zip(log, records):
            w, flux, s = q
            v = -39 + 20 * np.sin(2 * np.pi * (row[2] - 45043.54) / 453.6)
            xx, ff, _ = blur(*raw, s)
            f = np.interp(w / (1 + v / CVEL), xx, ff)
            # Empirical pixel-scale noise near the two features, clipping only
            # the injection estimate to a finite range, never the data.
            m = ((w > 5160) & (w < 5220)) | ((w > 6400) & (w < 6470))
            y = flux[m]
            noise = np.clip(
                1.4826 * np.median(abs(np.diff(y))) / np.sqrt(2) / np.median(y), 0.005, 0.1
            )
            specs.append((w, f + rng.normal(0, 1, len(f)) * noise * np.median(f[m]), s))
        runs.append(velocity(specs, np.zeros(len(log))))
    return runs


def local(records, corrections):
    # Nearby lines as a control against an error in the blue-to-red dispersion.
    refs = [source(k, d) for k, d in zip(REFS, REFSHIFT)]
    g = 5195 * np.exp(np.arange(-3400, 3401) / CVEL)
    m = (g > 5150) & (g < 5240)
    for c in [*REST[:3], 5197.6]:
        m &= abs(g - c) > 2.5
    y = []
    for (w, f, s), dv in zip(records, corrections):
        obs = smooth((w * (1 + dv / CVEL), f, s), g, s)
        y.append([reference_fit(obs[None, :], smooth(ref, g, s), m)[0] for ref in refs])
    return np.array(y)
