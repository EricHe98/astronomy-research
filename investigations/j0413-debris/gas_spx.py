"""Forced SPHEREx L2 point-source fits. No use of the all-sky cube or flux selection."""

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from gas_sample import D
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import map_coordinates, spline_filter
from scipy.spatial.distance import cdist

P = D / "j0413"
RA, DEC = 63.360476391155466, 7.352405372873938
ARC = np.array([3600 * np.cos(np.deg2rad(DEC)), 3600])
POS = np.array([RA, DEC])


def field():
    d = pd.read_csv(P / "deep.csv")
    xy = (d[["ra", "dec"]].values - POS) * ARC
    f = d.filter(regex="^flux_").max(axis=1).to_numpy()
    r = np.linalg.norm(xy, axis=1)
    ids = np.where((r < 99) & ((f > 6) | (r < 16)))[0]
    ids = ids[np.argsort(r[ids])]
    # Target then three nearby bright stellar controls, then nuisance positions.
    c = ids[(f[ids] > 500) & (r[ids] < 55)]
    assert len(c) == 3 and r[ids[0]] < 0.1
    ids = np.r_[ids[0], c, [i for i in ids[1:] if i not in c]]
    # Blank controls separated from visible neighbours and each other.
    grid = np.mgrid[-64:65:4, -64:65:4].reshape(2, -1).T
    grid = grid[np.linalg.norm(grid, axis=1) < 66]
    dist = cdist(grid, xy[f > 2]).min(axis=1)
    blank = []
    for i in range(8):
        pt = grid[dist.argmax()]
        blank.append(pt)
        dist = np.minimum(dist, np.linalg.norm(grid - pt, axis=1) * 0.8)
    off = np.vstack((xy[ids], blank))
    g = pd.read_csv(P / "field.csv").dropna(subset=["pmra", "pmdec"])
    delta = cdist(off, (g[["ra", "dec"]].values - POS) * ARC)
    m = delta.argmin(axis=1)
    keep = delta.min(axis=1) < 1
    pm = np.zeros_like(off)
    pm[keep] = g[["pmra", "pmdec"]].values[m[keep]] / 1e3
    off[keep] = (g[["ra", "dec"]].values[m[keep]] - POS) * ARC
    return off, pm, d.iloc[ids[:4]].reset_index(drop=True)


def solve(a, b):
    cov = np.linalg.pinv(a.T @ a, hermitian=True, rcond=1e-10)
    x = cov @ (a.T @ b)
    return x, np.sqrt(np.maximum(0, cov.diagonal())), b - a @ x


def extract(fname, scene):
    off, pm, _ = scene
    with fits.open(fname, memmap=False) as h:
        hd = h[1].header
        mjd = hd["MJD-AVG"]
        record = dict(file=fname.name, mjd=mjd, det=hd["DETECTOR"], status="quality")
        if any(hd[k] != "Pass" for k in ("L1DQAFLG", "L2DQAFLG")):
            return record
        wc = WCS(hd, naxis=2)
        p = off + pm * ((mjd - 57388.5) / 365.25)
        xy = wc.all_world2pix(POS + p / ARC, 0)
        x, y = xy[0]
        xc, yc = x + 1 - hd["CRPIX1A"], y + 1 - hd["CRPIX2A"]
        tab = h["WCS-WAVE"].data[0]
        wl, bw = RegularGridInterpolator(
            (tab["Y"].astype(float), tab["X"].astype(float)), tab["VALUES"], bounds_error=False
        )([[yc + 1, xc + 1]])[0]
        if not np.isfinite(wl):
            return dict(record, status="edge")
        record.update(wl=wl, bw=bw)
        # Local tangent plane, arcsec per pixel and solid angle
        jac = np.diff(wc.all_pix2world([[x + 1, y], [x, y], [x, y + 1]], 0), axis=0) * ARC
        jac[0] *= -1
        conv = abs(np.linalg.det(jac)) * (np.pi / 648000) ** 2 * 1e12
        img = h[1].data.astype(float) * conv
        var = h["VARIANCE"].data.astype(float) * conv**2
        flags = h["FLAGS"].data.astype(np.int64)
        ok = ((flags & ~(2**21 + 2**12)) == 0) & np.isfinite(img + var) & (var > 0)
        yy, xx = np.indices(img.shape)
        ok &= np.hypot(xx - x, yy - y) < 13
        if ok.sum() < 150:
            return dict(record, status="masked")
        t = h["EPSF"].data
        nearest = np.argmin((t["XCENTER"] - xc) ** 2 + (t["YCENTER"] - yc) ** 2)
        epsf = spline_filter(t["EPSF"][nearest].astype(float))
        center = (epsf.shape[0] - 1) / 2

        def render(loc, scale=1.0):
            sx = xx[None, :, :] - loc[:, 0, None, None]
            sy = yy[None, :, :] - loc[:, 1, None, None]
            psf = map_coordinates(
                epsf, [center + sy * 5 / scale, center + sx * 5 / scale], order=3, prefilter=False
            )
            den = psf.sum(axis=(1, 2))
            return (psf / np.where(den > 0, den, 1)[:, None, None]).reshape(len(loc), -1).T

        plane = np.stack([np.ones_like(xx), xx - x, yy - y], axis=2).reshape(-1, 3)
        sig = np.sqrt(var[ok])
        b = img[ok] / sig

        def mat(a):
            return np.column_stack((a, plane))[ok.ravel()] / sig[:, None]

        a0 = render(xy)
        frac = (a0[ok.ravel(), :4] ** 2).sum(axis=0) / np.maximum(
            1e-9, (a0[:, :4] ** 2).sum(axis=0)
        )
        if frac[0] < 0.65:
            return dict(record, status="core", fraction=frac[0])
        a = mat(a0)

        def shifts(loc):
            return np.hstack(
                [
                    (render(loc + u) - render(loc - u))[ok.ravel()] / (0.04 * sig[:, None])
                    for u in np.eye(2) * 0.02
                ]
            )

        # Refine a common translation on the bright stars alone, target held fixed.
        ast = np.column_stack((a, shifts(xy[1:4])))
        coef, err, _ = solve(ast, b)
        good = (frac[1:] > 0.75) & (coef[1:4] > 10 * err[1:4]) & (err[1:4] > 0)
        shift = np.zeros(2)
        if good.any():
            shift = np.median(coef[-6:].reshape(2, 3)[:, good] / coef[1:4][good], axis=1)
            if np.linalg.norm(shift) > 0.25:
                shift *= 0
        xy += shift
        a0 = render(xy)
        a = mat(a0)
        # Robust rejection confined to distant sky, never the central radius.
        coef, err, res = solve(a, b)
        keep = (np.abs(res) < 6) | (np.hypot(xx - x, yy - y)[ok] < 3)

        def fit(a):
            return solve(a[keep], b[keep])

        coef, err, res = fit(a)
        if err[0] < 1e-7:
            return dict(record, status="singular")
        close = np.linalg.norm(off, axis=1) < 16
        close[0] = False
        loose = fit(mat(a0[:, ~close]))[0][0]
        broad = fit(mat(render(xy, 1.08)))[0][0]
        deriv = shifts(xy[:1])
        # Store the quadratic form for the target and its two derivatives
        # after projecting out all neighbours and the background.
        nuisance = a[keep, 1:]
        q = np.column_stack((a[keep, 0], deriv[keep], b[keep]))
        q -= nuisance @ np.linalg.lstsq(nuisance, q, rcond=1e-6)[0]
        H = q.T @ q
        # Two more Gaia stars inside 64 arcsec, neither used for frame shifts.
        # As for J0413, do not clip their own cores when fitting their centers.
        checks = {}
        for i in np.flatnonzero(
            (np.arange(len(off)) > 3) & (np.linalg.norm(off, axis=1) < 64) & np.any(pm != 0, axis=1)
        ):
            if (a0[ok.ravel(), i] ** 2).sum() < 0.65 * (a0[:, i] ** 2).sum():
                continue
            use = keep | (np.hypot(xx - xy[i, 0], yy - xy[i, 1])[ok] < 3)
            q = np.column_stack((a[use, i], shifts(xy[i : i + 1])[use], b[use]))
            nuisance = np.delete(a[use], i, axis=1)
            q -= nuisance @ np.linalg.lstsq(nuisance, q, rcond=1e-6)[0]
            checks[str(i)] = q.T @ q
        record.update(
            check_H=checks,
            status="ok",
            fraction=frac[0],
            nref=int(good.sum()),
            shift=shift @ jac,
            flux=coef[0],
            error=err[0],
            blank=coef[-11:-3],
            blank_error=err[-11:-3],
            control=coef[1:4],
            control_error=err[1:4],
            control_frac=frac[1:],
            loose=loose,
            broad=broad,
            H=H,
            jac=jac,
            rms=np.std(res),
        )
        return record


def run():
    import json

    scene = field()
    files = sorted((P / "spx").glob("level2_*.fits"))
    out = P / "extract"
    out.mkdir(exist_ok=True)
    for i, f in enumerate(files):
        dest = out / (f.stem + ".json")
        # Re-extract every image on replay, even if an older result exists.
        d = extract(f, scene)
        dest.write_text(json.dumps(d, default=lambda a: a.tolist(), allow_nan=False))
    print(len(files), flush=True)


def rows():
    import json

    a = pd.DataFrame(
        [json.loads(f.read_text()) for f in sorted((P / "extract").glob("level2*.json"))]
    )
    a["season"] = np.searchsorted([61055, 61240], a.mjd)
    return a


def group(b):
    f = b.flux.to_numpy()
    w = b.error.to_numpy() ** -2
    s = w.sum()
    n = len(b)
    m = w @ f / s
    err = s**-0.5
    z = (f - m) * np.sqrt(w)
    empirical = err * np.sqrt(z @ z / max(n - 1, 1))
    # Apply the same inverse-variance estimator at each blank's own position.
    # A masked blank can have almost no information even when the target is clean.
    be = np.stack(b.blank_error)
    wb = (be > 1.0e-5) / np.maximum(1.0e-5, be) ** 2
    blank = (wb * np.stack(b.blank)).sum(axis=0) / wb.sum(axis=0)
    original = w @ np.stack(b.blank) / s
    pos = np.unique(b.season.values)
    loo = []
    for epoch in pos:
        other = b.season.values != epoch
        if other.any():
            loo.append((w[other] @ f[other]) / w[other].sum())
    jack = np.std(loo) * np.sqrt(len(pos) - 1) if loo else 0.0
    variants = np.array([w @ b[k].to_numpy() / s for k in ["loose", "broad"]])
    profile = max(abs(m - variants))
    # Avoid summing the same sky noise twice. A separate, correlated profile scale.
    random = max(err, empirical, np.sqrt(np.mean(blank**2)), jack)
    control = np.stack(b.control)
    cw = np.stack(b.control_error)
    valid = (np.stack(b.control_frac) > 0.75) & (cw > 1e-5)
    wt = valid / np.maximum(cw, 0.1) ** 2
    return dict(
        n=n,
        mean=m,
        wl=w @ b.wl / s,
        formal=err,
        scatter=empirical,
        blank=blank,
        target_weighted_blanks=original,
        jack=jack,
        variants=variants,
        control=(wt * control).sum(axis=0) / np.maximum(1e-12, wt.sum(axis=0)),
        noise=random,
        scale=profile,
        total=np.hypot(random, profile),
    )


def centroid(b):
    # Optimize a common flux per detector in the linearized positional model.
    h = np.stack(b.H)
    jac = np.linalg.inv(np.stack(b.jac))
    tmpl = b.det.to_numpy()

    def design(delta):
        vec = np.column_stack((np.ones(len(h)), delta @ jac))
        a = np.einsum("ij,ijk,ik->i", vec, h[:, :3, :3], vec)
        y = np.einsum("ij,ij->i", vec, h[:, :3, 3])
        return a, y

    from scipy.optimize import minimize

    def score(d):
        a, y = design(d)
        return -np.sum(np.bincount(tmpl, y) ** 2 / np.maximum(1e-10, np.bincount(tmpl, a)))

    def gradient(d):
        a, y = design(d)
        flux = (np.bincount(tmpl, y) / np.maximum(1e-10, np.bincount(tmpl, a)))[tmpl]
        vec = np.column_stack((np.ones(len(h)), d @ jac))
        residual = h[:, 1:3, 3] - flux[:, None] * np.einsum("ijk,ik->ij", h[:, 1:3, :3], vec)
        return -2 * np.einsum("i,ijk,ik->j", flux, jac, residual)

    fit = minimize(score, [0.0, 0.0], jac=gradient, method="BFGS", tol=1e-5)
    method = "BFGS"
    if not fit.success:
        method = "Powell"
        fit = minimize(score, fit.x, method=method, tol=1e-8)
    if not fit.success or not np.all(np.isfinite(fit.x)):
        raise RuntimeError(f"centroid failed on {len(h)} images: {fit.message}")
    x = fit.x
    e = np.eye(2) * 0.005
    curvature = np.array(
        [
            [
                (score(x + i + j) - score(x + i - j) - score(x - i + j) + score(x - i - j))
                / (4 * 0.005**2)
                for i in e
            ]
            for j in e
        ]
    )
    if np.linalg.eigvalsh(curvature).min() <= 0:
        raise RuntimeError("centroid curvature is not positive definite")
    residual = np.linalg.solve(curvature, gradient(x))
    assert np.linalg.norm(residual) < 1e-4, "centroid not stationary"
    return dict(
        optimizer=method,
        success=bool(fit.success),
        remaining_step_arcsec=np.linalg.norm(residual),
        offset=x,
        cov=2 * np.linalg.inv(curvature),
        gain=score([0.0, 0.0]) - score(x),
        count=len(h),
    )


def flux_epoch(b):
    # Use signed forced fluxes, never clipping negative readings. Weighting
    # the pass epochs by their total flux is equivalent to this calculation.
    assert b.flux.sum() > 0
    mjd = np.average(b.mjd, weights=b.flux)
    assert b.mjd.min() <= mjd <= b.mjd.max()
    return 2016.0 + (mjd - 57388.5) / 365.25


def spectrum(a):
    hist = a.groupby(["season", "status"]).size().to_dict()
    b = a.query("status=='ok'").copy()
    b["channel"] = np.searchsorted([1.12, 1.64, 1.90, 2.15, 2.45, 2.85, 3.27, 3.82, 4.42], b.wl)

    def blocks(frame):
        return [
            dict(channel=int(i), unregistered=int((j.nref == 0).sum()), **group(j))
            for i, j in frame.groupby("channel")
        ]

    x = {}
    for key, t in [
        ("short", b.query("wl<1.65")),
        ("red", b.query("wl>2.45")),
        ("red_no6", b.query("wl>2.45 & det!=6")),
    ]:
        c = centroid(t)
        by = [centroid(j) for _, j in t.groupby("season")]
        loo = (
            [centroid(t[t.season != i])["offset"] for i in sorted(t.season.unique())]
            if len(by) > 1
            else [c["offset"]]
        )
        c["passes"] = by
        c["mean_year"] = flux_epoch(t)
        c["seasons"] = [
            dict(season=int(i), n=len(g), flux=g.flux.sum(), year=flux_epoch(g))
            for i, g in t.groupby("season")
        ]
        c["jack"] = np.std(loo, axis=0) * np.sqrt(len(by) - 1)
        x[key] = c
    return dict(
        counts={f"{i}/{s}": int(n) for (i, s), n in hist.items()},
        bins=blocks(b),
        passes=[blocks(t) for _, t in b.groupby("season")],
        centroid=x,
        controls=field()[2][["flux_w1", "flux_w2"]].to_numpy() * 3.631,
        blanks=field()[0][-8:],
    )


def astrometry(a):
    red = a[(a.status == "ok") & (a.wl > 2.45)].copy()
    off, pm, _ = field()
    out = {}
    for key in ["0"] + sorted(set.union(*(set(v) for v in red.check_H))):
        q = red.copy()
        if key != "0":
            q = q[q.check_H.map(lambda x: key in x)].copy()
            q["H"] = q.check_H.map(lambda x: x[key])

        def stats(df):
            r = centroid(df)
            r["pass_offsets"] = np.stack([centroid(g)["offset"] for _, g in df.groupby("season")])
            loo = [centroid(df[df.season != s])["offset"] for s in sorted(df.season.unique())]
            r["jack_cov"] = np.cov(loo, rowvar=False, ddof=0) * (len(loo) - 1)
            return r

        by_detector = stats(q)
        q["det"] = np.searchsorted([2.85, 3.27, 3.82, 4.42], q.wl)
        out[key] = dict(
            offset_2016=off[int(key)],
            motion=pm[int(key)],
            detector=by_detector,
            channels=stats(q),
            with_reference=centroid(q[q.nref > 0]),
            mean_year=flux_epoch(q) if key == "0" else 2016 + (q.mjd.mean() - 57388.5) / 365.25,
        )
    return out


if __name__ == "__main__":
    run()
