"""Simultaneous Optical Monitor and X-ray pulses of J1912-4410 in two XMM visits.

Default replay uses only the compact tables. --extract reads public HEASARC
products into ignored storage and regenerates them with requests + Astropy.
"""

import itertools
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from timing import DAY, ORB, clocks, orbit, phase

OBS = ("0913991201", "0944050101")
MODES = [(1, 0), (1, -1), (1, 1), (1, -2), (2, -2), (2, 0)]
CLOCK = clocks()["printed"]


def extract(folder, ID):
    early = ID == OBS[0]
    import gzip
    import shutil
    import requests
    from astropy.io import fits
    from astropy.wcs import WCS
    from astropy.time import Time
    from astropy.coordinates import SkyCoord, get_body_barycentric

    assert ID in OBS
    folder.mkdir(exist_ok=True, parents=True)
    target = SkyCoord(288.057053, -44.179244, unit="deg")

    def local(s, raw=False):
        name = f"4538_{ID}_{s}00FAE.FIT.gz" if raw else f"P{ID}{s}.FTZ"
        p = folder / name
        if not p.exists():
            url = f"https://heasarc.gsfc.nasa.gov/FTP/xmm/data/rev0/{ID}/"
            u = requests.get(url + ("ODF/" if raw else "PPS/") + name, timeout=180)
            u.raise_for_status()
            if not u.content.startswith(b"\x1f\x8b"):
                raise ValueError(name)
            p.write_bytes(u.content)
        return p

    def lc(s):
        d, h = fits.getdata(local(s), 1, header=True)
        assert h["MJDREF"] == 50814 and h["TIMESYS"] == "TT" and h["TIMEREF"] == "LOCAL"
        assert abs(d["TIME"][0] - h["TSTART"] - h["TIMEDEL"] / 2) < 0.001
        assert h["BACKAPP"] and h["DEADAPP"]
        assert np.max(abs(np.diff(d["TIME"]) - h["TIMEDEL"])) < 1e-5
        return d, h

    # Identify the star in the astrometrically corrected OM image.
    cat = fits.getdata(local("OMX000OBSMLI0000"), 1)
    dist = target.separation(SkyCoord(cat["RA_CORR"], cat["DEC_CORR"], unit="deg")).arcsec
    assert np.sort(dist)[0] < 0.4 and np.sort(dist)[1] > 14
    meta, optical, raw_counts = [], [], []
    indices = range(6, 15) if early else [6, 7, 8, 9, 10, 11, 12, 16, 17, 18]
    for i in indices:
        s = f"OMS{i:03d}"
        d, h = lc(s + ("TIMESR1001" if early else "TIMESR0001"))
        assert h["FILTER"] == ("UVM2" if early else "B") and h["TIMEDEL"] == 10
        assert h["CFLAG"] == 0 and h["QFLAG"] == (128 if early else 129)
        assert np.all(np.isfinite(d["RATE"]))
        meta.append([i, d["TIME"][0], h["PSF_FRAC"], h["QFLAG"], len(d)])
        optical.append(d["RATE"].copy())
        if early:
            continue
        assert len(d) == 440
        # No pipeline photometry, moving aperture or PSF correction. Count
        # raw events around the detector mode in each exposure and outside.
        u = fits.getdata(local(s, raw=True), 1)
        assert u["FRAME"].min() >= 1 and u["FRAME"].max() == 8800
        r2 = sum((u[k].astype(int) - np.bincount(u[k]).argmax()) ** 2 for k in ("RAWX", "RAWY"))
        raw_counts.append(
            [np.bincount((u["FRAME"][m] - 1) // 20, minlength=440) for m in (r2 <= 36, r2 > 64)]
        )
    meta = np.array(meta)
    _, base = grid(meta)
    pn_id = "PNS001" if early else "PNU002"
    d, h = lc(pn_id + ("SRCTSR8002" if early else "SRCTSR8004"))
    assert h["SRCNUM"] == (2 if early else 4) and abs(h["TIMEDEL"] - 1.46) < 1e-6
    assert target.separation(SkyCoord(h["SRC_CRA"], h["SRC_CDEC"], unit="deg")).arcsec < 1
    pn = np.stack([d[k] for k in ("RATE", "BACKV", "FRACEXP")], axis=1)
    # Use the spacecraft table over the entire visit, even the unmatched OM ends.
    o = fits.getdata(local("OBX000ORBTSR0000"), 1)
    tt = np.arange(min(base[0], d["TIME"][0]), max(base[-1], d["TIME"][-1]) + 60.0, 60.0)
    assert o["TIME"].min() <= tt.min() and o["TIME"].max() >= tt.max()
    uv = target.cartesian.xyz.value
    sat = uv @ np.vstack([o["GEI_" + k] for k in "XYZ"]) / 299792.458
    b = Time(50814 + tt / DAY, format="mjd", scale="tt")
    earth = uv @ get_body_barycentric("earth", b).xyz.to_value("au") * 499.0047838
    corr = earth + (b.tdb.mjd - b.tt.mjd) * DAY + np.interp(tt, o["TIME"], sat)
    data = dict(om=np.concatenate(optical), meta=meta, pn=pn, pn0=d["TIME"][0], bc=np.c_[tt, corr])
    fbg, bh = fits.getdata(local(pn_id + "FBKTSR0000"), 1, header=True)
    assert bh["TIMEDEL"] == 10 and np.allclose(np.diff(fbg["TIME"]), 10)
    assert np.isclose(bh["FLCUTTHR"], 7.36951828 if early else 12.1455688)
    # Only simultaneous bins with both overlapping field-background bins quiet.
    ii = np.searchsorted(fbg["TIME"], base - 10)[:, None] + np.arange(2)
    both = (ii[:, 0] > 0) & (ii[:, 1] < len(fbg))
    assert np.all(fbg["TIME"][ii[both, 0]] < base[both])
    assert np.all(fbg["TIME"][ii[both, 1]] > base[both])
    data["quiet"] = (
        (base - 5 >= fbg["TIME"][0] - 5)
        & (base + 5 <= fbg["TIME"][-1] + 5)
        & (fbg["RATE"][ii.clip(0, len(fbg) - 1)] <= bh["FLCUTTHR"]).all(1)
    )
    if early:
        return data
    data["raw"] = np.array(raw_counts, np.int16)
    # Count events again, with a 25" source aperture and 40-70" annulus.
    # Independent MOS CCDs have 340 s PPS bins, too long for these pulses.
    for name, ccd in [("PN", 4), ("M1", 1), ("M2", 1)]:
        f = local(name + "U002" + ("P" if name == "PN" else "M") + "IEVLI0000")
        p = f.with_suffix(".fits")
        if not p.exists():
            with gzip.open(f) as a, p.open("wb") as out:
                shutil.copyfileobj(a, out)
        with fits.open(p) as hd:
            ev, hdr = hd[1].data, hd[1].header
            assert hdr["TIMESYS"] == "TT" and hdr["TIMEREF"] == "LOCAL"
            w = WCS(naxis=2)
            w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
            for k, v in [("crval", "CRVL"), ("crpix", "CRPX"), ("cdelt", "CDLT")]:
                setattr(w.wcs, k, [hdr["REF" + j + v] for j in "XY"])
            xo, yo = w.wcs_world2pix(target.ra.deg, target.dec.deg, 1)
            rad = 0.05 * np.hypot(ev["X"] - xo, ev["Y"] - yo)
            sel = (ev["FLAG"] == 0) & (ev["PATTERN"] <= (4 if name == "PN" else 12))
            assert np.all(ev["CCDNR"][sel & (rad < 12)] == ccd)
            g = hd[f"STDGTI{ccd:02d}"].data
            count = []
            for on in (rad < 25, (rad > 40) & (rad < 70)):
                for high in (10000, 2300):
                    t = np.sort(ev["TIME"][sel & on & (ev["PI"] >= 200) & (ev["PI"] <= high)])
                    count.append(np.searchsorted(t, base + 5) - np.searchsorted(t, base - 5))
            live = np.sum(
                np.maximum(
                    0,
                    np.minimum(base[:, None] + 5, g["STOP"])
                    - np.maximum(base[:, None] - 5, g["START"]),
                ),
                axis=1,
            )
            data[name] = np.c_[np.array(count).T, live > 9.95].astype(np.int16)
    return data


def grid(meta):
    j = np.repeat(np.arange(len(meta)), meta[:, 4].astype(int))
    return j, np.concatenate([row[1] + np.arange(int(row[4])) * 10 for row in meta])


def series(d):
    """Rows are BMJD(TDB), count/s, duration in seconds, live fraction, OM index."""
    j, t = grid(d["meta"])

    def obs(t, y, dt=10.0, live=1.0, idx=j):
        assert t.min() >= d["bc"][0, 0] and t.max() <= d["bc"][-1, 0]
        tm = 50814 + (t + np.interp(t, *d["bc"].T)) / DAY
        return np.c_[tm, y, dt * np.ones(len(t)), live * np.ones(len(t)), idx]

    om = obs(t, d["om"].ravel())
    with np.errstate(invalid="ignore"):  # FITS nulls in bins with no live time
        src, sky, frac = d["pn"].astype(float).T
    pn = d["pn0"] + 1.46 * np.arange(len(src))
    # Only simultaneous data. Use the real windows, retaining all valid
    # signed rates, even the many bins containing no photons.
    k = np.searchsorted(t + 5, pn)
    use = np.isfinite(src + sky) & (frac > 0) & (k < len(t))
    use &= pn >= t[k.clip(max=len(t) - 1)] - 5
    k = k[use]
    obsidx = np.unique(k)
    tt = obs(pn[use], src[use], 1.46, frac[use], j[k])
    bg = tt.copy()
    bg[:, 1] = sky[use]
    out = dict(B=om[obsidx], X=tt, background=bg, full=om)
    if "raw" not in d:
        out["quiet_B"] = om[obsidx[d["quiet"][obsidx]]]
        out["quiet_PN"] = tt[d["quiet"][k]]
        return out
    for i, key in enumerate(["raw", "outer"]):
        out[key] = obs(t, d["raw"][:, i].ravel() / 10)[obsidx]
    for arm in ("PN", "M1", "M2"):
        w = d[arm]
        for i, tag in enumerate(["", "_soft"]):
            net = (w[:, i] - w[:, i + 2] * (25**2 / (70**2 - 40**2))) / 10
            out[arm + tag] = obs(t, net)[w[:, -1] > 0]
    valid = d["PN"][:, -1] > 0
    keep = d["quiet"] & valid
    assert (valid.sum(), keep.sum()) == (3347, 2327)
    out["quiet_B"] = om[keep]
    out["quiet_raw"] = obs(t, d["raw"][:, 0].ravel() / 10)[keep]
    out["quiet_PN"] = out["PN"][keep[valid]]
    return out


def system(z, modes=MODES, offset=0):
    """Frequency offset in cycle/day, for profiling a free carrier."""
    t, y, dt, f, block = z.T
    p = phase(t, CLOCK) + offset * (t - 60571.0)
    a = orbit(t)
    cols = []
    for i, k in modes:
        u = 2 * np.pi * (i * p + k * a)
        eta = np.sinc(dt * (i * (1 / CLOCK[1] + offset) + k / ORB) / DAY)
        cols.extend([eta * np.cos(u), eta * np.sin(u)])
    w = np.sqrt(dt * f)
    A = np.stack([y, *cols], axis=1) * w[:, None]
    for val in np.unique(block):
        m = block == val
        S = np.c_[np.ones(m.sum()), t[m] - t[m].mean()] * w[m, None]
        A[m] -= S @ np.linalg.lstsq(S, A[m], rcond=None)[0]
    return A[:, 1:], A[:, 0]


def coef(w):
    return w[::2] + 1j * w[1::2]


def fit(z, **kw):
    a, y = system(z, **kw)
    return coef(np.linalg.lstsq(a, y, rcond=None)[0])


def contrast(b, x):
    # A shared beat/spin ratio, with a free carrier phase and scale, has
    # zero determinant. Avoid dividing by a noisy X-ray spin amplitude.
    return b[1] * x[0] - b[0] * x[1]


def deletion(B, X, span):
    def joint(b, x):
        o, p = fit(b), fit(x)
        return np.array(
            [*o[:2], o[1] / o[0], *p[:2], p[1] / p[0], contrast(o, p), o[1] / o[0] - p[1] / p[0]]
        )

    a = joint(B, X)
    rows = np.array(
        [
            joint(B[(B[:, -1] - B[0, -1]) // span != v], X[(X[:, -1] - X[0, -1]) // span != v])
            for v in np.unique((B[:, -1] - B[0, -1]) // span)
        ]
    )
    return (
        a,
        np.std(abs(rows), axis=0) * np.sqrt(len(rows) - 1),
        np.std(rows, axis=0) * np.sqrt(len(rows) - 1),
    )


def transfer(B, X, n=4096):
    """Inject a shared complex ratio through the actual integrated designs.
    Joint 330 s block signs preserve within-pulse residuals and simultaneous
    correlations. This is a sampling/transfer stress test, not a p-value.
    """
    pairs = []
    for z in (B, X):
        a, y = system(z)
        inv = np.linalg.pinv(a)
        b = inv @ y
        e = y - a @ b
        # Keep all other modes and their covariances when imposing the null.
        pairs.append((a, b, e, inv, z[:, 0]))

    def loss(q, store=False):
        real, imag = q
        tmp = []
        for a, b, e, _, _ in pairs:
            C = a[:, :2] + a[:, 2:4] @ np.array([[real, -imag], [imag, real]])
            u = np.linalg.lstsq(np.c_[C, a[:, 4:]], a @ b, rcond=None)[0]
            v = u[0] + 1j * u[1]
            w = (real + 1j * imag) * v
            y = np.r_[u[:2], w.real, w.imag, u[2:]]
            tmp.append(y if store else np.sum((a @ (b - y)) ** 2) / np.mean(e**2))
        return tmp if store else sum(tmp)

    r = coef(pairs[0][1])
    start = r[1] / r[0]
    opts = [
        minimize(loss, seed, method="Nelder-Mead", options={"xatol": 1e-8, "fatol": 1e-9})
        for seed in ([start.real, start.imag], [0.0, 0.0])
    ]
    assert all(o.success for o in opts)
    opt = min(opts, key=lambda r: r.fun)
    assert np.ptp([o.fun for o in opts]) < 1e-5
    null = loss(opt.x, True)
    start = min(p[-1].min() for p in pairs)
    groups = [np.floor((p[-1] - start) * DAY / 330).astype(int) for p in pairs]
    signs = np.random.default_rng(4818).choice(
        [-1.0, 1.0], size=(max(k.max() for k in groups) + 1, n)
    )
    recovered, offsets = [], []
    for (_, b, e, inv, _), y0, k in zip(pairs, null, groups):
        # Accumulate the influence of each residual block before simulation.
        h = np.stack([np.bincount(k, weights=t * e, minlength=len(signs)) for t in inv])
        noise = h @ signs
        recovered.append(coef(y0[:, None] + noise))
        offsets.append(coef(b[:, None] + noise))
    obs = contrast(*[coef(p[1]) for p in pairs])
    sims = contrast(*recovered)
    err = np.std(contrast(*offsets))
    # Report covariance of the real and imaginary parts as well as radial scale.
    u, w = offsets
    diff = u[1] / u[0] - w[1] / w[0]
    print(
        "Simulated ratio-difference scatter, ellipse covariance",
        diff.std(),
        np.cov([diff.real, diff.imag]),
    )
    return opt.x, abs(obs), err, np.sum(abs(sims) >= abs(obs)), np.percentile(abs(sims), 99)


def audits(s):
    # Identify the dominant clock without assuming which one is stronger.
    # Project only exposure baselines before scanning, retaining aliases.
    from scipy.optimize import minimize_scalar

    b, x = s["B"], s["X"]
    peaks = []
    for z in (b, x):
        full = system(z)[0]
        Q = [np.linalg.qr(full[:, v : v + 2], mode="reduced")[0] for v in (0, 2)]
        alias = np.linalg.norm(Q[0].T @ Q[1], 2)

        def score(offset):
            a, y = system(z, [(1, 0)], offset)
            h = a.T @ y
            return h @ np.linalg.solve(a.T @ a, h)

        grid = np.linspace(-2 / ORB, 1 / ORB, 91)
        k = np.argmax([score(f) for f in grid])
        assert k not in (0, len(grid) - 1)
        peak = minimize_scalar(
            lambda f: -score(f), bounds=(grid[k - 1], grid[k + 1]), method="bounded"
        )
        f = 1 / np.sqrt(CLOCK[1] ** 2 + 4 * CLOCK[2] * (z[:, 0].mean() - CLOCK[0]))
        peaks.append(DAY / (f + peak.x))
        assert np.linalg.cond(full / np.linalg.norm(full, axis=0)) < 1.3 and alias < 0.15
        print(
            "one-wave P, condition, spin/beat leakage",
            round(DAY / (f + peak.x), 4),
            round(np.linalg.cond(full), 3),
            round(alias, 4),
        )
    if b[0, 0] < 60000:
        np.testing.assert_allclose(peaks, [319.4844, 319.6394], atol=0.001, rtol=0)
        return
    np.testing.assert_allclose(peaks, [326.645, 319.732], atol=0.001, rtol=0)
    for tag, mb, mx in [
        ("first", b[:, -1] < 6, x[:, -1] < 6),
        ("last", b[:, -1] >= 6, x[:, -1] >= 6),
    ]:
        u, v = fit(b[mb]), fit(x[mx])
        assert abs(u[1] / u[0]) > 1.6 and abs(v[1] / v[0]) < 0.40
        print(tag, "ratios", abs(u[1] / u[0]), abs(v[1] / v[0]), "cross", abs(contrast(u, v)))
    extended = [(1, i) for i in range(-4, 5)] + [(2, i) for i in range(-4, 5)]
    for z in (b, x):
        u = fit(z, modes=extended)
        print("extended, ratio", abs(u[3] / u[4]))


def response(b, x):
    """Retrospective bound for stationary positive delay kernels. L is full delay span."""

    def products(z, w):
        bs, bb = abs(fit(z)[:2])
        xs, xb = abs(fit(w)[:2])
        return np.array([bb * xs, bs * xb])

    p = DAY * np.sqrt(CLOCK[1] ** 2 + 4 * CLOCK[2] * (60571.8 - CLOCK[0]))
    q = 1 / (1 / p - 1 / (DAY * ORB))
    tests = np.array([[np.cos(np.pi * L / p) * np.cos(np.pi * L / q), -1.0] for L in (0.0, 60.0)])
    values = tests @ products(b, x)
    errors = []
    for span in (1, 2, 3):
        jb, jx = [(d[:, -1] - 2) // span for d in (b, x)]
        leave = np.array([tests @ products(b[jb != i], x[jx != i]) for i in np.unique(jb)])
        errors.append(leave.std(0) * np.sqrt(len(leave) - 1))
    err = np.max(errors, axis=0)
    print("Stationary positive-kernel contrasts at 0,60 s, paired scatter", values, err)
    np.testing.assert_allclose(values, [0.012162, 0.008068], rtol=0, atol=1.0e-6)
    np.testing.assert_allclose(err, [0.002083, 0.001500], rtol=0, atol=1.0e-6)


def gain_margin(z, winner):
    """Bound |winner|−|rival| under arbitrary constant block gains in [0.642,1]."""
    a, y = system(z)
    inv = np.linalg.pinv(a)
    j = z[:, -1]
    # Project winning vector onto original direction. Projection minus rival
    # norm is concave in the gains, so its minimum occurs at a box vertex.
    terms = np.array([coef(inv[:, j == i] @ y[j == i])[:2] for i in np.unique(j)])
    weights = np.array(list(itertools.product([0.642, 1.0], repeat=len(terms))))
    a, b = (weights @ terms[:, [winner, 1 - winner]]).T
    return np.min((a * np.exp(-1j * np.angle(a[-1]))).real - np.abs(b))


def read_samples(path="xmm.npz"):
    with np.load(path, allow_pickle=False) as data:
        return [
            {k[1:]: data[k] for k in data.files if k.startswith(prefix)} for prefix in ("a", "b")
        ]


def check(path="xmm.npz"):
    for ID, d in zip(OBS, read_samples(path)):
        early = ID == OBS[0]
        s = series(d)
        b, x = s["B"], s["X"]
        print(ID, "UVM2" if early else "B", "and pn. B denotes OM in either filter.")
        print(
            "Bins",
            len(b),
            len(x),
            "span (orbits)",
            np.ptp(b[:, 0]) / ORB,
            "live seconds",
            [z[:, 2] @ z[:, 3] for z in (b, x)],
        )
        for name, z in s.items():
            v = fit(z)
            print(
                name,
                len(z),
                "six amplitudes, two phases, ratio",
                *np.round([*abs(v), *(np.angle(v[:2]) / (2 * np.pi) % 1), abs(v[1] / v[0])], 5),
            )
        assert np.ptp(b[:, 0]) / ORB > 2.5
        v = deletion(b, x, 1)[0]
        err = np.max([deletion(b, x, k)[2] for k in [1, 2, 3]], axis=0)
        print("spin, beat, ratio in OM and pn, determinant, difference", v, "complex scales", err)
        best, det, scatter, n, q99 = transfer(b, x)
        print(
            "joint null ratio, determinant, simulation scatter, exceedances, null p99",
            best,
            det,
            scatter,
            n,
            q99,
        )
        audits(s)
        if early:
            assert (len(b), len(x)) == (3665, 25095)
            np.testing.assert_allclose(
                abs(v[:6]), [0.03588, 0.01170, 0.326, 0.019, 0.00223, 0.1176], atol=0.0001, rtol=0
            )
            assert max(abs(v[6]) / scatter, abs(v[7]) / err[7]) < 2
            continue
        assert (len(b), len(x)) == (3362, 23005)
        np.testing.assert_allclose(
            abs(v),
            [0.43757, 0.73294, 1.67503, 0.01839, 0.00301, 0.16356, 0.01253, 1.55703],
            atol=1e-5,
            rtol=0,
        )
        np.testing.assert_allclose(
            err,
            [0.06143, 0.04850, 0.24772, 0.00447, 0.00463, 0.22806, 0.00281, 0.28059],
            atol=1e-5,
            rtol=0,
        )
        assert 0.0029 < scatter < 0.0032 and n == 0 and 0.0059 < q99 < 0.0061
        for name, expected in [
            ("raw", 1.6752),
            ("PN", 0.1224),
            ("M1", 0.5718),
            ("M2", 0.3182),
            ("quiet_B", 1.64582),
            ("quiet_raw", 1.64577),
            ("quiet_PN", 0.17815),
        ]:
            vals = fit(s[name])
            assert abs(abs(vals[1] / vals[0]) - expected) < 0.0001
        response(b, x)
        mb, mx = gain_margin(b, 1), gain_margin(x, 0)
        print("Minimum winner margins for window gains", mb, mx)
        assert 0.189 < mb < 0.190 and 0.0098 < mx < 0.010
        quiet = s["quiet_B"], s["quiet_PN"]
        for mask in (quiet[0][:, -1] < 6, quiet[0][:, -1] >= 6):
            u, w = [r[mask] for r in quiet]
            vals, _, scale = deletion(u, w, 1)
            print(
                "Quiet half bins, two ratios, contrast / window scatter",
                len(u),
                abs(vals[2]),
                abs(vals[5]),
                abs(vals[6]) / scale[6],
            )
            assert abs(vals[2]) > 1.4 and abs(vals[5]) < 0.38
        return s


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--extract", type=Path, metavar="CACHE")
    cache = ap.parse_args().extract
    if cache:
        samples = {tag + k: v for tag, ID in zip("ab", OBS) for k, v in extract(cache, ID).items()}
        for tag, d in zip("ab", read_samples()):
            for name, array in d.items():
                np.testing.assert_allclose(
                    samples[tag + name], array, rtol=0, atol=2e-6 if name == "bc" else 0
                )
        print("Both extractions match the archived arrays.")
    check()
