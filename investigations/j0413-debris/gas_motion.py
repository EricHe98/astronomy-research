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
    gcs = pd.read_csv(P / "gcs.csv")
    match = gcs[gcs.sourceid == 442399812861]
    assert len(match) == 1 and match.framesetid.iloc[0] == 442381638589
    k = match.iloc[0]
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


def wise_history(raw):
    """One measurement per half-year coadd, with a separate zero point per field."""
    results = {}
    for band in (1, 2):
        a = raw[
            (raw.band == band)
            & (raw.qf > 0.9)
            & (raw.fracflux > 0.75)
            & (raw.rchi2 < 3.5)
            & (raw.nm >= 5)
            & (raw.flags_unwise == 0)
        ].copy()
        # No target S/N cut. Comparison stars must be present in all 16 catalogues.
        a = a[a.groupby("source_id").mag.transform("count") == 16].copy()
        a["avg_sn"] = a.groupby("source_id").sn.transform("median")
        a["change"] = a.mag - a.groupby("source_id").mag.transform("mean")
        ref = a[a.ref & (a.avg_sn > 18)]
        zp = ref.groupby("epoch").change.median()
        assert len(zp) == 16 and ref.source_id.nunique() >= 10
        a["dm"] = a.change - a.epoch.map(zp)
        q = a[a.source_id == SOURCE].sort_values("epoch")
        assert len(q) == 16

        def score(b):
            b = b.sort_values("epoch")
            t = b.t.to_numpy()
            X = np.column_stack((np.ones(len(b)), b.forward, t))

            def solve(ok):
                return np.linalg.lstsq(X[ok], b.dm.to_numpy()[ok], rcond=None)[0][-1]

            slope = solve(np.ones(len(b), bool))
            return [b.sn.median(), slope, b.dm.std(ddof=1)]

        controls = []
        for sid, b in a[~a.ref & (a.source_id != SOURCE)].groupby("source_id"):
            controls.append([str(sid), *score(b)])
        comp = sorted(controls, key=lambda z: abs(np.log(z[1] / q.sn.median())))[:30]
        u = np.array([v[1:] for v in comp])
        sn, slope, scatter = score(q)
        assert len(u) >= 8
        # Do not discount large deviations from fainter comparison stars.
        residuals = u[:, 1:] * np.maximum(1, u[:, 0, None] / sn)
        years = np.floor(q.t + 0.5).astype(int)
        omit = np.array([score(q[years != yr])[1] for yr in np.unique(years)])
        rms = np.sqrt(np.mean(residuals[:, 0] ** 2))
        jk = np.std(omit) * np.sqrt(len(omit) - 1)
        results[band] = dict(
            ref=ref.source_id.nunique(),
            comparison=comp,
            columns="source_id median_SN slope_mag_yr scatter_mag",
            slope=slope,
            scatter=scatter,
            first_pair_excluded=score(q.iloc[2:])[1],
            last_pair_excluded=score(q.iloc[:-2])[1],
            jack=jk,
            control_rms=rms,
            error=max(jk, rms),
            n_as_steep=sum(abs(residuals[:, 0]) >= abs(slope)),
            n_as_variable=sum(residuals[:, 1] >= scatter),
            year_deletions=omit,
            epoch=q.epoch.values,
            mjd=q.mjdmean.values,
            scan=q.forward.values,
            mag=q.mag.values,
            dm=q.dm.values,
            sigma=1.085736 / q.sn.values,
            zp=zp.values,
            median_sn=sn,
        )
    return results


def absolute(t, uk, checks, sed):
    # One absolute mean per WISE band. Learn their cross-band covariance on
    # disjoint Gaia stars. Do not also multiply by the WISE slope likelihood.
    from scipy.linalg import block_diag
    from scipy.special import expit

    t = t[~t.ref].copy()
    t["east"] = (t.rx - t.t * t.pmra) / 1000
    t["north"] = (t.ry - t.t * t.pmdec) / 1000

    def row(q):
        v = q.groupby("band")
        return v[["east", "north"]].mean().values.ravel(), v.sn.median().values, v.t.mean().values

    x, sn, times = row(t[t.source_id == SOURCE])
    comp = []
    for sid, q in t.groupby("source_id"):
        if sid == SOURCE or len(q) < 24 or q.groupby("band").size().min() < 10:
            continue
        r, m, _ = row(q)
        comp.append((np.linalg.norm(np.log(m / sn)), str(sid), r, m))
    comp = sorted(comp)[:30]
    assert len(comp) >= 8
    diffs = np.stack([r * np.repeat(np.maximum(m / sn, 1), 2) for _, _, r, m in comp])
    cov = diffs.T @ diffs / len(diffs)
    mu = checks["0"]["motion"]
    q = checks["0"]["channels"]
    star = np.stack(
        [uk["propagated"], *(times[:, None] * mu), mu * (checks["0"]["mean_year"] - 2016)]
    )
    obs = np.vstack([uk["offset"], x.reshape(2, 2), q["offset"]])
    field = np.stack([c["channels"]["offset"] for k, c in checks.items() if k != "0"])
    # Keep raw field offsets in the covariance even if consistent with photon noise.
    spcov = q["cov"] + q["jack_cov"] + field.T @ field / len(field)
    base = block_diag(uk["cov"], cov, spcov)

    def fit(floors, frac, points=(0, 1, 2, 3)):
        idx = np.repeat(np.isin(np.arange(4), points), 2)
        V = base + np.diag(np.repeat(np.square(floors), 2))
        W = np.linalg.inv(V[idx][:, idx])
        A = np.vstack([f * np.eye(2) for f in frac])[idx]
        move = obs.ravel()[idx]
        static = (obs + frac[:, None] * star).ravel()[idx]
        z = np.linalg.solve(A.T @ W @ A, A.T @ W @ static)
        r = static - A @ z
        dm = move @ W @ move
        ds = r @ W @ r
        return dict(
            floors=floors,
            frac=frac,
            indices=points,
            best_position=z,
            chi_moving=dm,
            chi_fixed=ds,
            moving_weight=expit(0.5 * (ds - dm) + np.log([1.0, 1 / 99])),
        )

    frac = np.r_[sed["excess"] / sed["observed"], 0.87]
    return dict(
        star=star,
        offset=obs,
        base_cov=base,
        wise_control_ids=[x[1] for x in comp],
        wise_control_errors=diffs,
        reference=fit([0.06, 0.12, 0.12, 0.12], frac),
        stress=fit([0.15, 0.30, 0.30, 0.30], frac),
        diluted=fit([0.15, 0.30, 0.30, 0.30], np.array([0.50, 0.75, 0.80, 0.75])),
        endpoints=fit([0.06, 0.12, 0.12, 0.12], frac, [0, 3]),
    )


def forced_epochs():
    """Independent-of-detection NEOWISE measurements, including the last seven visits."""
    import warnings

    from astropy.wcs import WCS, FITSFixedWarning
    from gas_spx import ARC, POS
    from source import neo_files

    table, files = neo_files()
    table["file"] = files
    table = table.sort_values(["mjd_obs", "band"])
    table["season"] = (table.mjd_obs.diff() > 60).cumsum()
    assert table.season.max() == 20
    # Select field references and held-out controls by Legacy Surveys flux and isolation.
    d = pd.read_csv(P / "deep.csv")
    off = (d[["ra", "dec"]].values - POS) * ARC
    bright = d.flux_w1.values
    near = cKDTree(off[bright > 5]).query(off, k=2)[0][:, 1]
    rad = np.linalg.norm(off, axis=1)
    ok = (rad < 116) & (near > 8)
    ref = np.where(ok & (bright > 150) & (d.type == "PSF"))[0]
    check = np.where(ok & (bright > 20) & (bright < 90) & (rad > 1))[0]
    target = rad.argmin()
    ids = np.r_[target, ref, check]
    assert rad[target] < 0.1 and len(ref) >= 3 and len(check) >= 5
    g = pd.read_csv(P / "field.csv").dropna(subset=["pmra", "pmdec"])
    xyz = (g[["ra", "dec"]].values - POS) * ARC
    dist, index = cKDTree(xyz).query(off)
    pm = np.zeros_like(off)
    pm[dist < 1] = g[["pmra", "pmdec"]].values[index[dist < 1]] / 1000
    off[dist < 1] = xyz[index[dist < 1]]
    neighbors = [
        np.nonzero(
            (np.linalg.norm(off - off[i], axis=1) < 22) & (bright > 5) & (np.arange(len(d)) != i)
        )[0]
        for i in ids
    ]
    frames = []
    for r in table.itertuples():
        result = dict(
            name=r.file.name, mjd=r.mjd_obs, band=r.band, quality=r.qual_frame, epoch=r.season
        )
        frames.append(result)
        if r.qual_frame <= 0:
            continue
        with fits.open(r.file, memmap=False) as h, warnings.catch_warnings():
            warnings.simplefilter("ignore", FITSFixedWarning)
            image = h[0].data.astype(float)
            header = h[0].header
            assert header["BAND"] == r.band and abs(header["MJD_OBS"] - r.mjd_obs) < 0.001
            loc = POS + (off + pm * ((r.mjd_obs - 57388.5) / 365.25)) / ARC
            pix = WCS(header, naxis=2).all_world2pix(loc, 0)
        sig = (6.1 if r.band == 1 else 6.4) / 2.355 / 2.75
        yy, xx = np.indices(image.shape)

        def measure(i, others, sigma):
            x, y = pix[i]
            region = ((xx - x) ** 2 + (yy - y) ** 2 < 6**2) & np.isfinite(image)
            if region.sum() < 60 or ((xx[region] - x) ** 2 + (yy[region] - y) ** 2 < 4).sum() < 10:
                return np.nan
            dx, dy = xx[region] - x, yy[region] - y
            centers = pix[np.r_[i, others]]
            R = (xx[region, None] - centers[:, 0]) ** 2 + (yy[region, None] - centers[:, 1]) ** 2
            models = np.exp(-0.5 * R / sigma**2)
            models = models[:, models.max(0) > 0.1]
            X = np.column_stack([models, np.ones(len(dx)), dx, dy])
            amp = np.linalg.lstsq(X, image[region], rcond=1e-5)[0][0]
            return (
                amp
                * 2
                * np.pi
                * sigma**2
                * 10 ** (-0.4 * r.magzp)
                * 1e6
                * (309.54 if r.band == 1 else 171.787)
            )

        phot = [measure(i, nn, sig) for i, nn in zip(ids, neighbors)]
        phot += [measure(target, neighbors[0], 1.12 * sig)]
        result["flux"] = [v if np.isfinite(v) else None for v in phot]
    groups = {}
    for band in [1, 2]:
        rows = [r for r in frames if r["band"] == band and "flux" in r]
        z = np.array([r["flux"] for r in rows], float)
        epoch = np.array([r["epoch"] for r in rows])
        quality = np.array([r["quality"] for r in rows])

        def epochs(use):
            # Signed amplitudes, no significance cut. Median to resist transient
            # bad pixels. Flux scale determined from separate bright stars.
            q = np.stack([np.nanmedian(z[use & (epoch == e)], axis=0) for e in range(21)])
            y = q / np.nanmedian(q, axis=0)
            zp = np.nanmedian(y[:, 1 : len(ref) + 1], axis=1)
            light = y / zp[:, None]
            assert np.all(np.isfinite(light[:, [0, -1]]))
            return light, zp

        light, zp = epochs(quality > 0)
        strict, _ = epochs(quality == 10)

        # Compare the seven latest survey passes with the 14 earlier NEOWISE
        # passes. Keep both scan directions separate. Delete whole survey years.
        def contrast(y, use):
            return np.mean(
                [
                    np.nanmean(y[use & (e >= 14) & (e % 2 == j)], axis=0)
                    - np.nanmean(y[use & (e < 14) & (e % 2 == j)], axis=0)
                    for j in (0, 1)
                ],
                axis=0,
            )

        e = np.arange(21)
        delta = contrast(light, e >= 0)
        alt = contrast(strict, e >= 0)
        years = e // 2
        loo = np.array([contrast(light[:, 0], years != j) for j in np.unique(years)])
        jack = np.std(loo) * np.sqrt(len(loo) - 1)
        control = delta[len(ref) + 1 : -1]
        rms = np.sqrt(np.mean(control**2))
        shift = max(abs(delta[0] - delta[-1]), abs(delta[0] - alt[0]))
        err = np.hypot(max(jack, rms), shift)
        groups[band] = dict(
            usable=np.isfinite(z[:, 0]).sum(),
            counts=np.bincount(epoch[np.isfinite(z[:, 0])]),
            reference=zp,
            relative=light,
            late_minus_early=delta,
            strict=alt[0],
            jack=jack,
            control_rms=rms,
            profile_quality=shift,
            error=err,
            controls_as_large=np.sum(abs(control) >= abs(delta[0])),
            yr_deletions=loo,
        )
    return dict(
        order="target, reference, comparison, target with 12% wider PSF",
        nref=len(ref),
        check=len(check),
        offsets=off[ids],
        bands=groups,
        frames=frames,
    )
