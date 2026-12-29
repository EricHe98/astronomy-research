from astropy.wcs import WCS
from fetch import C, HERE, targets
from pulses import anchor, rises, reduce, sap, state, window, wave
from fetch import ground
from astropy.io import fits
import numpy as np, pandas as pd
from scipy.ndimage import median_filter
import hashlib


def fast_sap():
    # Retrospective comparison. Do not fold the fast series into rise selection.
    with fits.open(C / "kl-fast-83.fits") as h:
        hdr, z = h[1].header, h[1].data
        assert h[0].header["TICID"] == 1884076062 and h[0].header["SECTOR"] == 83
        assert hdr["BJDREFI"] == 2457000 and hdr["TIMESYS"] == "TDB"
        assert abs(hdr["TIMEDEL"]*86400 - 20) < .01
        keep = (z["QUALITY"] == 0) & np.isfinite(z["TIME"]) & np.isfinite(z["SAP_FLUX"])
        return pd.DataFrame(dict(t=z["TIME"][keep].astype(float),
                                 y=z["SAP_FLUX"][keep].astype(float), core=np.nan, side=np.nan))


def save(dest):
    rises_log = []
    series = []
    fields = []
    inventory = []
    for name in ["kl", "in", "zt"]:
        for file in sorted(C.glob(name + "_*.fits")):
            n = int(file.stem.split("_")[1])
            d = reduce(file)
            with fits.open(file) as h:
                z = h[1].data
                digest = hashlib.sha256()
                for col, dtype in [
                    ("TIME", ">f8"),
                    ("QUALITY", ">i8"),
                    ("FLUX", ">f4"),
                ]:
                    digest.update(np.ascontiguousarray(z[col], dtype=dtype).tobytes())
                zero = np.nanmedian(abs(z["FLUX"][:, 2:5, 2:5])) < 1
            inventory.append(
                [name, n, len(d), d.t.min(), d.t.max(), bool(zero), digest.hexdigest()]
            )
            for contrast, t in rises(d):
                score, img = state(file, t)
                mid, gap = anchor(d, t)
                assess = (name == "kl" and contrast >= 25) or (name, n) in [
                    ("in", 82),
                    ("zt", 83),
                ]
                status = "screen"
                eid = f"{name}{n}_{round(t * 10)}"
                if assess and np.isfinite(mid):
                    if gap > 0.15 or score < 0.55 or zero:
                        status = "review"
                    elif name != "kl":
                        status = "transfer"
                    elif n < 80:
                        status = "train"
                    else:
                        status = "holdout"
                    lo, hi = mid - 2.65, mid + 3.35
                    windows = [("ffi", d), ("sap", sap(name, n, n + 1))]
                    if name == "kl" and n == 85:
                        windows.append(("corner", reduce(file, omit_corner=True)))
                    if name == "kl" and n == 83:
                        windows.append(("fast", fast_sap()))
                    for kind, q in windows:
                        if q is None:
                            continue
                        k = q[(q.t > lo) & (q.t < hi)]
                        if len(k):
                            series.append(
                                k[["t", "y", "core", "side"]].assign(
                                    event=eid, kind=kind
                                )
                            )
                    fields.append([eid, *img.ravel()])
                elif assess:
                    status = "gap"
                rises_log.append([eid, name, n, t, mid, gap, contrast, score, status])
    pd.DataFrame(
        inventory,
        columns=["name", "sector", "samples", "first", "last", "masked", "digest"],
    ).to_csv(dest / "coverage.csv", index=False)
    pd.DataFrame(
        rises_log,
        columns=[
            "event",
            "name",
            "sector",
            "grid",
            "time",
            "gap",
            "contrast",
            "shape",
            "status",
        ],
    ).to_csv(dest / "rises.csv", index=False)
    pd.DataFrame(fields, columns=["event"] + list(range(49))).to_csv(
        dest / "images.csv", index=False
    )
    pd.concat(series).to_csv(dest / "events.csv.gz", index=False, float_format="%.10g")
    # Ground photometry can time high states independent of the FFI wave.
    pd.concat([ground(k) for k in targets if k != "cr"]).to_csv(
        dest / "ground.csv.gz", index=False
    )


def freq(k):
    return {"kl": 56.5, "zt": 1440 / 30.94, "in": 1440 / 29.73}[k]


def point(d, t, k, shift=0, band=0, col="y"):
    f = freq(k) + band
    return window(d, t + shift, 0.75, (f - 1.5, f + 1.501), col)


def sim(d, t, k, late, n=256, fraction=None, start=-.75):
    mask = (d.t >= t + start) & (d.t < t + start + .75)
    a = d[mask].copy()
    if len(a) < 20 or late is None:
        return np.nan
    base = a.y.to_numpy().copy()
    amplitude = late[-2]
    if fraction is not None:
        # Inject a fixed fraction of smoothed light above quiescence, integrated
        # over one cadence. No negative luminosity in the pre-rise trough.
        dt = np.median(np.diff(d.t))
        excess = envelope(d, t)
        amplitude = fraction * np.maximum(0, excess[mask])
        amplitude *= np.sinc(dt * late[-3])
        if not np.isfinite(amplitude).all():
            return np.nan
    rng = np.random.default_rng(78)
    count = 0
    for phase in rng.uniform(0, 2 * np.pi, n):
        a["y"] = base + amplitude * np.sin(2 * np.pi * late[-3] * (a.t - t) + phase)
        w = point(a, t + start + .375, k)
        if w is None:
            return np.nan
        count += int(w[-1] >= 20)
    return count


def amp(d, t, f):
    a = d[(d.t >= t - 0.375) & (d.t < t + 0.375)]
    if len(a) < 20:
        return np.nan, np.nan
    x = a.t.values
    y = a.y.values
    ok = abs(y - median_filter(y, size=7)) < 8 * max(0.1, np.median(abs(np.diff(y))))
    x = x[ok]
    y = y[ok]
    if len(x) < 20 or np.ptp(x) < 0.52:
        return np.nan, np.nan
    groups = np.floor((x - t + 0.375) / 0.09375)

    def fit(j):
        return wave(x[j], y[j], [f])[0][0]

    jk = np.array([fit(groups != g) for g in np.unique(groups)])
    return fit(np.ones(len(x), bool)), np.std(jk) * np.sqrt(len(jk) - 1)


def measure(e, d):
    k = e["name"]
    t = e.time
    w = [point(d, t + dt, k) for dt in [-1.125, -0.375, 0.375, 1.125, 1.875, 2.625]]

    def score(u):
        return np.nan if u is None else u[-1]

    pre, first, late = w[1:4]
    out = {"event": e.event, "status": e.status, "sector": e.sector}
    for i, key in enumerate(["early", "pre", "first", "late", "next", "last"]):
        out[key] = score(w[i])
    if not pre or not late or not w[4]:
        out["status"] = "coverage"
    if late:
        out.update(
            period=1440 / late[-3],
            amplitude=late[-2],
            core=score(point(d, t + 1.125, k, col="core")),
            side=score(point(d, t + 1.125, k, col="side")),
        )
        for b in [-10, -5, 5, 10]:
            out["off" + str(b)] = score(point(d, t + 1.125, k, band=b))
        for b in [-0.15, 0.15]:
            out["shift" + str(b)] = score(point(d, t + 1.125, k, shift=b))
        out["recovered"] = sim(d, t, k, late)
        for v, dt in [("p", -0.375), ("a", 0.375), ("b", 1.125)]:
            out[v], out[v + "se"] = amp(d, t + dt, freq(k))
        if first:
            level = d[(d.t > t - 2.3) & (d.t < t - 1.5)].y.median()
            out["rise"] = first[2] - level
            out["plateau"] = late[2] - level
    return out


def envelope(d, t):
    dt = np.median(np.diff(d.t))
    base = d.loc[(d.t >= t-2.3) & (d.t < t-1.5), "y"].median()
    return median_filter(d.y.to_numpy(), size=2*int(.04/dt)+1) - base


def plateau(d, t):
    # Post-hoc sensitivity only. The first occupied bin above 85% is an
    # observational anchor, not an interpolated time inside a gap.
    dt = d.t - t
    bins = d.groupby(np.floor(dt * 20) / 20 + .025).y.median()
    base, high = bins.loc[-2.3:-1.5].median(), bins.loc[.75:1.5].median()
    q = bins.loc[-1:1.5]
    sel = q[q >= base + .85*(high-base)]
    if not len(sel) or high <= base:
        return np.nan, np.nan
    start = float(sel.index[0])
    hit = point(d, t+start+.375, "kl")
    return start*24, hit[-1] if hit else np.nan


def shape_check(d, e):
    # Retrospective fractional amplitude. Fit a varying envelope so the rise itself
    # cannot by construction turn on a constant fractional wave.
    t0 = e.time
    f = freq(e["name"])
    t = d.t.values - t0
    y = d.y.to_numpy()
    base = (
        np.median(y[(t >= -2.3) & (t < -1.5)])
        if np.any((t >= -2.3) & (t < -1.5))
        else np.nan
    )
    if not np.isfinite(base):
        return {}
    dt = np.median(np.diff(t))
    sm = envelope(d, t0)
    ans = {}
    for label, a in [("rise", 0), ("peak", 0.75)]:
        j = (t >= a) & (t < a + 0.75)
        if j.sum() * dt < 0.49:
            continue
        tt = t[j]
        v = y[j]
        env = sm[j]
        m = abs(v - median_filter(v, size=7)) < 8 * max(0.1, np.median(abs(np.diff(v))))
        tt = tt[m]
        v = v[m]
        env = env[m]
        if np.median(env) <= 0:
            continue
        b = np.floor((tt - a) * 8 / 0.75)

        def fit(keep, w):
            z = tt[keep]
            g = env[keep] * np.sinc(dt * w)
            a = np.c_[
                np.vander(z, 4),
                g * np.cos(z * 2 * np.pi * w),
                g * np.sin(z * 2 * np.pi * w),
            ]
            c = np.linalg.lstsq(a, v[keep], rcond=None)[0]
            return np.linalg.norm(c[-2:]) * 100

        jk = [fit(b != k, f) for k in np.unique(b)]
        ans[label + "pct"] = fit(b >= 0, f)
        ans[label + "err"] = np.std(jk) * np.sqrt(len(jk) - 1)
        ans[label + "max"] = max(
            fit(b >= 0, w) for w in np.arange(f - 1.5, f + 1.51, 0.1)
        )
    return ans


def fast_check(d, e):
    """Compare contiguous pieces of the rise without smoothing across the downlink."""
    x, y = d.t.to_numpy() - e.time, d.y.to_numpy()
    base = np.median(y[(x >= -2.3) & (x < -1.5)])
    dt = np.median(np.diff(x))
    f = freq(e["name"])
    first = x[(x >= 0) & (x < .75)]
    gap = first[np.argmax(np.diff(first)) : np.argmax(np.diff(first)) + 2]
    split = gap.mean()
    rows = []
    for low, high in [(0, split), (split, .75), (.75, 1.5)]:
        j = (x >= low) & (x < high)
        t, flux = x[j], y[j]
        env = median_filter(flux, size=2*int(.04/dt)+1) - base
        a = 2*np.pi*f*t
        scale = env*np.sinc(dt*f)
        design = np.c_[np.vander(t-t.mean(), 4), scale*np.cos(a), scale*np.sin(a)]
        b = np.floor((t-t.min())*24)

        def fit(q):
            return 100*np.linalg.norm(np.linalg.lstsq(design[q], flux[q], rcond=None)[0][-2:])

        jk = [fit(b != k) for k in np.unique(b)]
        rows.append([len(t), fit(b >= 0), np.std(jk)*np.sqrt(len(jk)-1)])
    return shape_check(d, e), gap*24, np.array(rows)


def results(dest=HERE):
    raw = pd.read_csv(dest / "events.csv.gz")
    cat = pd.read_csv(dest / "rises.csv")
    rows = []
    for e in cat.itertuples():
        if e.status in ["gap", "screen"]:
            continue
        d = raw[raw.event == e.event]
        r = measure(pd.Series(e._asdict()), d[d.kind == "ffi"])
        for key, dt in [("sap_pre", -0.375), ("sap_first", .375), ("sap_late", 1.125)]:
            l = point(d[d.kind == "sap"], e.time + dt, e.name)
            r[key] = l[-1] if l else np.nan
        if e.name == "kl":
            ff = d[d.kind == "ffi"]
            r.update(
                dict(
                    zip(
                        ["p36", "p36err", "superhump", "orbit", "n36"],
                        rivals(ff, e.time),
                    )
                )
            )
            r["t85_h"], r["plateau_first"] = plateau(ff, e.time)
            if e.sector == 85:
                r["corner_late"] = point(d[d.kind=="corner"], e.time+1.125,"kl")[-1]
            if e.sector in (83,85):
                kind="sap" if e.sector==83 else "corner"
                alt=shape_check(d[d.kind==kind],pd.Series(e._asdict()))
                r.update({kind+"_"+key:alt[key] for key in ("risepct","peakpct") if key in alt})
            if e.status == "holdout":
                r["first_shift"] = point(ff,e.time+.375,"kl",shift=.15)[-1]
                # Representative late semi-amplitude (~5.4% in both reserved events).
                r["first053"]=sim(ff,e.time,"kl",point(ff,e.time+1.125,"kl"),fraction=.053,start=0.)
                r["fraction053"] = sim(ff,e.time,"kl",point(ff,e.time+1.125,"kl"),fraction=.053)
                for ratio in [0.5, 0.75]:
                    z = point(ff, e.time + 1.125, "kl")
                    z[-2] *= ratio
                    r["injected" + str(ratio)] = sim(ff, e.time, "kl", z)
        r.update(shape_check(d[d.kind == "ffi"], pd.Series(e._asdict())))
        rows.append(r)
    return pd.DataFrame(rows)


def spatial(file, e):
    # Reconstruct a signed map of the wave using the phase measured at the target.
    # Same frames: tests localization only. Also show offset-flux residuals.
    with fits.open(file) as h:
        a = h[1].data
        t = a["TIME"].astype(float) - e.time
        v = a["FLUX"].astype(float)
        x, y = WCS(h[2].header).world_to_pixel_values(*targets[e["name"]])
        i = (
            (a["QUALITY"] == 0)
            & np.isfinite(v).all(axis=(1, 2))
            & (t >= 0.75)
            & (t < 1.5)
        )
        t = t[i]
        v = v[i]
        b, c = np.indices((7, 7))
        r = (b - y) ** 2 + (c - x) ** 2
        delta = v - np.median(v, axis=0)
        delta -= np.median(delta[:, r > 5], axis=1)[:, None, None]
        a = delta.reshape(len(t), -1)
        u = 2 * np.pi * freq(e["name"]) * t
        X = np.c_[np.vander(t, 4), np.cos(u), np.sin(u)]
        slope = np.linalg.lstsq(X, a, rcond=None)[0][-2:]
        direction = slope @ np.exp(-r.ravel() / (2 * 0.7**2))
        z = ((direction / np.linalg.norm(direction)) @ slope).reshape(7, 7)
        return [x, y, *z.ravel()]


def maps(dest):
    out = []
    for e in pd.read_csv(dest / "rises.csv").itertuples():
        if e.status in ["screen", "gap"]:
            continue
        p = C / f"{e.name}_{e.sector}.fits"
        out.append([e.event, *spatial(p, pd.Series(e._asdict()))])
    pd.DataFrame(out, columns=["event", "x", "y"] + list(range(49))).to_csv(
        dest / "wave.csv", index=False
    )


def morphology():
    w = pd.read_csv(HERE / "wave.csv").set_index("event")
    d = pd.read_csv(HERE / "images.csv").set_index("event")
    i, j = np.indices((7, 7))
    out = []
    for key, t in w.iterrows():
        x, y = t.x, t.y
        r = np.hypot(i - y, j - x)
        v = t.iloc[2:].values.reshape((7, 7))
        flux = d.loc[key].values.reshape((7, 7))

        def cos(a, b):
            return a.ravel() @ b.ravel() / np.linalg.norm(a) / np.linalg.norm(b)

        iy, ix = np.unravel_index(v.argmax(), v.shape)
        out.append(
            [
                key,
                cos(v, flux),
                cos(v[r <= 2], flux[r <= 2]),
                np.hypot(iy - y, ix - x),
                cos(flux[r <= 2], np.exp(-(r[r <= 2] ** 2) / 0.98)),
            ]
        )
    return pd.DataFrame(out, columns=["event", "all", "central", "distance", "shape"])


def rivals(d, t0):
    # Fit a continuous phase over 18–54 h. Separate cubic trend per 18-hour half.
    a = d[(d.t >= t0 + 0.75) & (d.t < t0 + 2.25)]
    t = a.t.values - t0
    y = a.y.values
    ok = abs(y - median_filter(y, size=7)) < 8 * max(0.1, np.median(abs(np.diff(y))))
    t = t[ok]
    y = y[ok]
    if len(t) < 60 or np.ptp(t) < 1.3:
        return [np.nan] * 5

    def solve(t, y, f):
        c = np.vander(t - 1.5, 4)
        m = (t >= 1.5)[:, None]
        bg = np.c_[c * m, c * ~m]
        z = np.c_[bg, np.cos(t * 2 * np.pi * f), np.sin(t * 2 * np.pi * f)]

        def rss(x):
            return np.sum((y - x @ np.linalg.lstsq(x, y, rcond=None)[0]) ** 2)

        return (rss(bg) / rss(z) - 1) * (len(y) - 10)

    def peak(t, y):
        from scipy.optimize import minimize_scalar

        p = minimize_scalar(
            lambda f: -solve(t, y, f), bounds=(55.9, 57.0), method="bounded"
        )
        return 1440 / p.x

    q = np.floor((t - 0.75) * 8)
    jk = [peak(t[q != i], y[q != i]) for i in np.unique(q)]
    return [
        peak(t, y),
        np.std(jk) * np.sqrt(len(jk) - 1),
        solve(t, y, 1440 / 25.51),
        solve(t, y, 1440 / 25.03),
        len(t),
    ]
