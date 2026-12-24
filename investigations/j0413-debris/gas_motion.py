"""Measure infrared motion against an independent local Gaia reference frame."""

import numpy as np
import pandas as pd
from astropy.io import fits
from gas_spx import P
from scipy.spatial import cKDTree

SOURCE = 3297624010960666624
RA, DEC = 63.360476391155466, 7.352405372873938


def xy(a, b):
    return np.stack([(a - RA) * np.cos(np.deg2rad(DEC)), b - DEC], 1) * 3600.0


def raw():
    g = pd.read_csv(P / "field.csv")
    coords = xy(g.ra, g.dec)
    g["near"] = cKDTree(coords).query(coords, k=2)[0][:, 1]
    g["rad"] = np.linalg.norm(coords, axis=1)
    g = g[
        (g.near > 8)
        & (g.rad < 650)
        & (g.ruwe < 1.4)
        & (g.ipd_frac_multi_peak <= 3)
        & (np.hypot(g.pmra, g.pmdec) < 120)
    ].copy()
    # Split reference and validation subsets before looking at IR residuals.
    g["ref"] = (g.source_id % 7 < 4) & (g.source_id != SOURCE)
    coords = xy(g.ra, g.dec)
    out = []
    for f in sorted((P / "untimely").glob("0640p075_w?_e???.cat.fits.gz")):
        with fits.open(f) as h:
            q = h[1].data
            wc = xy(q["ra"], q["dec"])
            sep, i = cKDTree(wc).query(coords)
            ok = sep < 2.0
            a = g[ok].copy()
            a["rx"], a["ry"] = ((wc[i[ok]] - coords[ok]) * 1000.0).T
            for k in "band flux dflux fracflux qf nm rchi2 flags_unwise flags_info EPOCH FORWARD MJDMEAN".split():
                a[k.lower()] = q[k][i[ok]].astype(float)
            out.append(a)
    t = pd.concat(out, ignore_index=True)
    t["t"] = (t.mjdmean - 57388.5) / 365.25
    t["sn"] = t.flux / t.dflux
    t["mag"] = 22.5 - 2.5 * np.log10(t.flux)
    t["good"] = (
        (t.qf > 0.9)
        & (t.fracflux > 0.75)
        & (t.rchi2 < 3.5)
        & (t.sn >= 7)
        & (t.nm >= 5)
        & (t.flags_unwise == 0)
    )
    t.to_parquet(P / "detections.parquet")
    return t


def register(t):
    t = t[t.good].copy()
    t["group"] = t.band * 10 + t.forward
    t["year"] = np.floor(t.t + 0.5).astype(int)
    for x, y in [("rx", "pmra"), ("ry", "pmdec")]:
        t["delta"] = t[x] - t[y] * t.t
        ref = t[t.ref & (t.sn >= 18)].groupby(["band", "epoch"]).delta.agg(["median", "size"])
        if ref["size"].min() < 10:
            raise ValueError("few fields")
        t = t.join(ref.rename(columns={"median": "bias", "size": "refs"}), on=["band", "epoch"])
        t[x] = t[x] - t.bias
        t = t.drop(columns=["bias", "delta", "refs"])
    return t


def solve(t):
    # Within each band and scan direction allow a free astrometric offset.
    z = t[["t", "rx", "ry"]] - t.groupby("group")[["t", "rx", "ry"]].transform("mean")
    v = z.t.to_numpy()
    return v @ z[["rx", "ry"]].to_numpy() / (v @ v)


def fit(t, band=0):
    a = t[~t.ref] if not band else t[(~t.ref) & (t.band == band)]
    q = a[a.source_id == SOURCE].copy()
    v = solve(q)
    truth = q[["pmra", "pmdec"]].iloc[0].to_numpy()
    jack = []
    for year in sorted(q.year.unique()):
        jack.append(solve(q[q.year != year]))
    jack = np.array(jack)
    jkcov = np.cov(jack.T, ddof=0) * (len(jack) - 1)
    # Hold out other point sources with the nearest per-epoch signal to noise.
    comp = []
    for source, b in a.groupby("source_id"):
        if source == SOURCE or len(b) < 0.70 * len(q) or b.t.max() - b.t.min() < 8.0:
            continue
        dv = solve(b) - b[["pmra", "pmdec"]].iloc[0].to_numpy()
        err = np.log(b.sn.median() / q.sn.median())
        comp.append([abs(err), *dv, err])
    u = np.array(sorted(comp))[:30]
    if len(u) < 8:
        raise ValueError("too few comparisons")
    # Guard against over-precise bright-control fits. Keep the most discrepant stars.
    residuals = u[:, 1:3] * np.maximum(1.0, np.exp(u[:, 3, None]))
    rms = residuals.T @ residuals / len(u)
    # Add positive eigenmodes of the control covariance not covered by the jackknife.
    val, vec = np.linalg.eigh(rms - jkcov)
    cov = jkcov + (vec * np.maximum(val, 0)) @ vec.T
    err = np.sqrt(np.diag(cov))

    def loss(f):
        return (v - truth * f) @ np.linalg.solve(cov, v - truth * f)

    proj = lambda x: x @ np.linalg.solve(cov, truth) / loss0
    loss0 = truth @ np.linalg.solve(cov, truth)
    return dict(
        n=len(q),
        groups=len(jack),
        sn=q.sn.median(),
        mean_motion=v,
        err=err,
        truth=truth,
        annual_DE=jack,
        jack=jkcov,
        control=rms,
        ncontrols=len(u),
        control_sn_range=q.sn.median()
        * np.exp(u[:, 3]).take([np.argmin(u[:, 3]), np.argmax(u[:, 3])]),
        cov=cov,
        scale=proj(v),
        scale_err=1 / np.sqrt(loss0),
        stat_motion=loss(1),
        stat_static=loss(0),
        stat_blend=loss(0.2),
        larger=np.sum(proj(residuals) >= proj(v)),
    )


def ukframe():
    # Tie the 2005 K frame to moving Gaia stars. Compare target with disjoint faint checks.
    from gas_spx import ARC, POS

    g = pd.read_csv(P / "field.csv").dropna(subset=["pmra", "pmdec"])
    g = g[(g.ruwe < 1.4) & (g.ipd_frac_multi_peak <= 3)]
    k = pd.read_csv(P / "gcs.csv").iloc[0]
    field = pd.read_csv(P / "ukfield.csv")
    u = field[
        (field.framesetid == k.framesetid)
        & (field.kpperrbits == 0)
        & (field.mergedclass == -1)
        & (field.kapermag3 > 12)
    ].copy()
    pred = (g[["ra", "dec"]].values - POS) * ARC + g[["pmra", "pmdec"]].values * (
        k.epoch - 2016.0
    ) / 1000
    obs = (u[["ra", "dec"]].values - POS) * ARC
    sep, i = cKDTree(obs).query(pred)
    ok = (sep < 0.7) & (cKDTree(pred).query(pred, k=2)[0][:, 1] > 5.0)
    dr = obs[i] - pred
    same = (g.source_id == SOURCE).values
    target = np.flatnonzero(same)[0]
    assert ok[target] and u.iloc[i[target]].sourceid == k.sourceid
    bright = ok & ~same & (u.kapermag3.values[i] < 16.0)
    faint = ok & ~same & (abs(u.kapermag3.values[i] - k.kapermag3) < 0.8)
    bias = np.median(dr[bright], axis=0)
    check = dr[faint] - bias
    # Use positional RMS including the offset of the check stars.
    return dict(
        n=len(u),
        ref=int(bright.sum()),
        check=int(faint.sum()),
        bias=bias,
        raw=dr[target],
        offset=dr[target] - bias,
        propagated=pred[target],
        cov=check.T @ check / len(check),
        rms=np.sqrt(np.mean(check**2, axis=0)),
        quantiles=np.percentile(np.linalg.norm(check, axis=1), [50, 90, 95, 100]),
    )
