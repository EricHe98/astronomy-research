"""Replay from line cutouts and transit spectra. No network or cache."""

from itertools import permutations

import keck
import measure as m
import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr


def visits(z):
    d = pd.DataFrame(
        z["visits"], columns="wr t graw n sn theta window gate flag bgate bflag".split()
    )
    d["g"] = d.graw.where((d.n >= 5) & (d.sn >= 20))
    d["offset"] = 0.977 / 0.05893 * np.cos(np.deg2rad(d.theta - 74.7))
    d["wr"] = d.wr.astype(int)
    d["transit"] = z["transit"].astype(str)
    d["cycle"] = np.floor((d.t - m.T0) / m.P)
    field = {}
    template = {}
    for b in ["bp", "rp"]:
        controls = z[b + "_field"].astype(float)
        ref = np.median([m.reference(controls[z["field"] == i]) for i in range(8)], axis=0)
        template[b] = ref
        vals = m.index(controls, ref)[0]
        field[b] = np.array([np.nanmedian(vals[z["field"] == i]) for i in range(8)])
        d[b], d[b + "cont"], d[b + "tilt"] = m.index(z[b].astype(float), ref)
    return d, field, template


def grouped(d):
    return m.group(d.dropna(subset=["g", "t"]).drop(columns="transit"))


def rank_exact(x, y):
    # Enumerate the smaller historical samples, count ties inclusively.
    a = rankdata(x)
    a -= a.mean()
    b = rankdata(y)
    b -= b.mean()
    hit = total = 0
    from itertools import islice

    it = permutations(b)
    while part := list(islice(it, 5000)):
        hit += int(np.sum(abs(np.array(part) @ a) >= abs(a @ b) - 1e-10))
        total += len(part)
    return float(spearmanr(x, y).statistic), hit / total


def spectra(z):
    frames = []
    for inst in ["lris", "nirspec"]:
        a = pd.DataFrame(
            z[inst + "_frame"], columns="hjd xc yc peak counts error slit ra dec clip".split()
        )
        a["key"] = z[inst + "_key"]
        a["night"] = a.key.str[3:11]
        a["band"] = a.key.str[:2]
        t = keck.values(a, dict(zip(a.key, z[inst].astype(float))))
        if inst == "lris":
            for r in [7, 10, 13]:
                t["dx" + str(r)] = keck.displacement(z["spatial"].astype(float), r)
        frames.append(t)
    f = pd.concat(frames, ignore_index=True)
    n = f.groupby(["night", "band"], as_index=False).median(numeric_only=True)
    # Leave the all-exposure measurement intact and check excluding clipped
    # or exceptionally faint traces before forming nightly estimates.
    n["clean"] = (
        f[(f["clip"] == 0) & (f.counts >= 500)].groupby("night").ew.median().reindex(n.night).values
    )
    n["n"] = f.groupby("night").size().loc[n.night].values
    n["low"] = f.groupby("night").ew.min().loc[n.night].values
    n["high"] = f.groupby("night").ew.max().loc[n.night].values
    all_s = pd.DataFrame(z["asas"], columns=["hjd", "mag", "large", "err", "err1", "exact"])
    s = all_s[all_s.exact == 1]
    for label, span, mag, table in [
        ("V", 3, "mag", s),
        ("day", 1, "mag", s),
        ("week", 7, "mag", s),
        ("large", 3, "large", s),
        ("all617", 3, "mag", all_s),
    ]:
        n[label] = [table.loc[abs(table.hjd - t) <= span, mag].median() for t in n.hjd]
    n["year"] = n.night.str[:4].astype(int)
    n["number"] = [(abs(s.hjd - t) <= 3).sum() for t in n.hjd]
    n["lag"] = [(s.hjd - t).iloc[np.argmin(abs(s.hjd - t))] for t in n.hjd]
    return f, n


def clusters(n, col="V", ew="ew"):
    c = n.dropna(subset=[col, ew]).copy().sort_values("hjd")
    g = c.groupby((c.hjd.diff() > 7).cumsum())
    return g.median(numeric_only=True)


def historical(n):
    for k, d in n.groupby("band"):
        z = clusters(d)
        r, p = rank_exact(z.ew, z.V)
        yield (
            k,
            len(z),
            r,
            p,
            [spearmanr(z.ew[z.year != i], z.V[z.year != i]).statistic for i in (z.year).unique()],
        )


def slit(f):
    # Reconstruct slit projection directly from commanded nods. Sky location
    # of an object along positive detector y is minus the pointing shift.
    nights = []
    for night in ["20030801", "20030824"]:
        g = f[f.night == night]
        xy = (
            np.column_stack(
                [(g.ra - g.ra.mean()) * np.cos(np.deg2rad(g.dec.mean())), g.dec - g.dec.mean()]
            )
            * 3600
        )
        unit = -np.polyfit(g.yc - g.yc.mean(), xy, 1)[0]
        pa = np.degrees(np.arctan2(*unit)) % 360
        scale = np.linalg.norm(unit)
        shift = 0.977 * np.cos(np.deg2rad(pa - 74.7)) / scale
        nights.append([pa, scale, shift, g.dx10.median(), g.ew.median()])
    return np.array(nights)


def signed_groups(q):
    # Orbit-cluster score test under independent symmetric cycle contributions.
    w = q.dropna(subset=["rp"])
    score = (w.g - w.g.mean()) * (w.rp - w.rp.mean())
    values = score.groupby(w.cycle).sum().to_numpy()
    from itertools import product

    null = np.array(list(product([-1, 1], repeat=len(values)))) @ values
    return np.sum(abs(null) >= abs(values.sum()) - 1e-13), len(null)


def matched(z, d, ref):
    # A clean side of the dispersed overlap. Only within 5 degrees of
    # a faint scan and away from the neighbour's flux peak.
    x = d[d.wr == 104].reset_index().rename(columns={"index": "i"})
    v = x.dropna(subset=["rp", "theta", "g"]).copy()
    v["date"] = (v.t.diff() > 1).cumsum()
    rows = []
    grid = np.arange(0, 61, 0.25)
    ratio = 10 ** (0.4 * (z["field_g"] - 14.34))
    spectra = z["rp"].astype(float)
    for day, dim in v[(v.g >= 13) & (v.offset < -7)].groupby("date"):
        bright = v[(v.g < 12) & (abs(v.theta - dim.theta.median()) < 5)]
        all_cases = []
        for sub in (bright, dim):
            raw = spectra[sub.i]
            cases = [raw]
            for w, r in zip(z["templates"], ratio):
                leaked = np.stack(
                    [r * np.interp(m.GRID + m.CENTER["rp"] - h, grid, w) for h in sub.offset]
                )
                cases.append(raw - leaked)
            # Collapse transits within each group, then take the median
            # across comparison groups.
            values = []
            for ys in cases:
                assert (ys > 0).all()
                a, b, c = m.index(ys, ref)
                values.append(
                    pd.DataFrame(dict(a=a, b=b, c=c))
                    .groupby(sub.date.to_numpy())
                    .median()
                    .median()
                    .to_numpy()
                )
            all_cases.append(np.array(values))
        base, low = all_cases
        scale = low[:, 1] / base[:, 1]
        # Apply smooth differential extinguishing screens to observed
        # bright-state samples at the observed continuum ratio.
        wl = np.interp(
            m.GRID + 45.36,
            np.arange(41.0, 51.0),
            [924.3, 937.9, 951.8, 966.0, 980.3, 994.9, 1009.7, 1024.7, 1039.9, 1055.3],
        )
        screens = []
        for power in [0, 1, 2, 3, 4, 5, 6]:
            trial = spectra[bright.i] * scale[0] ** ((971.0 / wl) ** power)
            y = m.index(trial, ref)[0]
            screens.append(pd.Series(y).groupby(bright.date.to_numpy()).median().median())
        rows.append(
            dict(
                day=dim.t.median(),
                angle=dim.theta.median(),
                n=bright.date.nunique(),
                faint=low[0, 0],
                bright=base[0, 0],
                ratio=scale[0],
                fixed=base[0, 0] / scale[0],
                screen_lo=min(screens),
                screen_hi=max(screens),
                min_delta=np.min(base[:, 0] - low[:, 0]),
                max_delta=np.max(base[:, 0] - low[:, 0]),
            )
        )
    return pd.DataFrame(rows)


def overlap_null(z, d, ref, shift=False):
    """Real control shapes at target geometry. Smooth reddening and
    a shifted field-star contaminant with the outer star's G brightness.
    These are stress tests, not draws from a fitted population."""
    primary = grouped(d[d.wr == 104]).dropna(subset=["offset", "rp"])
    g = primary.g.to_numpy()
    x = g - g.mean()
    observed = primary.rp.to_numpy()
    obs = x @ observed / (x @ x) / np.median(observed)
    off = primary.offset.to_numpy()
    grid = np.arange(0, 61, 0.25)
    shifts = np.array(
        [
            [
                np.interp(m.GRID + m.CENTER["rp"] - h, grid, t) * 10 ** (0.4 * (mag - 14.34))
                for h in off
            ]
            for t, mag in zip(z["templates"], z["field_g"])
        ]
    )
    att = 10 ** (-0.4 * 0.45 * (g - g.min()))
    out = []
    for wr, star in d[(d.wr > 0) & ~d.wr.isin([104, 155])].groupby("wr"):
        good = star.dropna(subset=["rp", "g"]).sort_values("t")
        y = z["rp"][good.index].astype(float)
        a, b, c = m.index(y, ref)
        # Align to typical bright-state continuum, keeping real scatter
        # and the actual contrast of each WR comparison.
        y = y / b[:, None] * 17000 * np.exp((0.045 - np.median(c)) * m.GRID)
        y = pd.DataFrame(y).groupby((good.t.diff() > 1).cumsum().to_numpy()).median().to_numpy()
        if shift:
            # Force a common weak mean feature, keeping absolute
            # group-to-group variations. Deliberately adverse control.
            y = y.copy()
            med = np.median(m.index(y, ref)[0])
            y[:, abs(m.GRID) <= 1.5] += (
                (0.11 - med)
                * 17000
                * ref[abs(m.GRID) <= 1.5]
                * np.exp(0.045 * m.GRID[abs(m.GRID) <= 1.5])
            )
            assert y.min() > 0
        selection = (np.arange(len(y))[:, None] + np.arange(len(x))) % len(y)
        for power in (0, 3, 6):
            extinction = att[:, None] ** ((971 / (971 + 14.3 * m.GRID)) ** power)
            cases = y[selection] * extinction
            for i, leak in enumerate([np.zeros_like(shifts[0]), *shifts]):
                v = m.index((cases + leak).reshape(-1, len(m.GRID)), ref)[0].reshape(len(y), len(x))
                med = np.median(v, axis=1)
                b = v @ x / (x @ x) / med
                usable = med > 0.05
                out.append(
                    dict(
                        wr=wr,
                        power=power,
                        field=i,
                        n=usable.sum(),
                        extreme=(usable & (b <= obs)).sum(),
                        median=np.median(b),
                    )
                )
    return pd.DataFrame(out)


def ledger(d):
    rows = []
    for w, s in d.groupby("wr"):
        q = grouped(s)
        r = m.evaluate(q)
        row = dict(
            WR=w,
            crossings=len(s),
            G=s.g.count(),
            red=s.rp.count(),
            blue=s.bp.count(),
            groups=len(q),
            usable=q.rp.count(),
            **r,
        )
        rows.append(row)
    return pd.DataFrame(rows)


def dilution(z, f):
    """Would a shifted copy of a measured stellar PSF be hidden by the slit extraction?"""
    a = f[f.band == "LR"]
    night = a.night == "20030801"
    cut = z["spatial"][night.to_numpy()].astype(float)
    profile = 0.5 * (cut[:, 0] + cut[:, 2])
    v = np.arange(-32, 33)
    ratio = a.loc[night, "ew"].median() / a.loc[a.night == "20030824", "ew"].median()
    model = []
    for separation in [2.5, slit(f)[0, 2], 3.5]:
        offset = np.array([np.interp(v - separation, v, y, left=0, right=0) for y in profile])
        continuum = ratio * profile + (1 - ratio) * offset
        sim = np.stack([continuum, continuum + profile, continuum], axis=1)
        for radius in [7, 10, 13]:
            model.append(
                (
                    separation,
                    radius,
                    np.median(keck.displacement(sim, radius)),
                    np.median(keck.displacement(cut, radius)),
                )
            )
    return np.array(model)
