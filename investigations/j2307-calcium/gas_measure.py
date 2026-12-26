"""Post-selection measurement in native pixels, positive widths for emission."""

import numpy as np
from gas_lines import CA, C, scatter
from gas_source import DESI, LABELS, TARGET, P, desi_band, fits, spectra
from scipy.linalg import solve_triangular


def edges(w):
    mid = (w[1:] + w[:-1]) / 2
    return np.r_[w[0] - (mid[0] - w[0]), mid, w[-1] + (w[-1] - mid[-1])]


def region(data, centers=CA, degree=2, exclude=23, strict=False, sky=False):
    w, y, iv, mask = data
    b = edges(w)
    valid = (w > centers[0] - 175) & (w < centers[-1] + 180) & np.isfinite(y + iv) & (iv > 0)
    if strict:
        valid &= mask == 0
    w, y, iv = w[valid], y[valid], iv[valid]
    if len(w) < 75:
        raise ValueError("coverage")
    d = np.abs(w[:, None] - centers).min(1)
    ok = (d > exclude) & (w > centers[0] - 170) & (w < centers[-1] + 175)
    for l in [8130, 8205, 8469, 8502, 8546, 8601, 8667, 8753, 8865, 9017, 9231]:
        ok &= abs(w - l) > 11
    for lo, hi in [(7590, 7700), (8100, 8350), (8920, 9130), (9270, 9630)]:
        ok &= ~((w >= lo) & (w < hi))
    if ok.sum() < 32:
        raise ValueError("sidebands")
    wt = np.minimum(iv, np.quantile(iv[ok], 0.90))
    X = np.vander((w - np.mean(centers)) / 200, degree + 1, increasing=True)
    # Keep the sidebands fixed, apart from clipping extreme cosmic rays there.
    fit = ok.copy()
    for _ in range(4):
        if fit.sum() < 24:
            raise ValueError("short baseline")
        A = X[fit]
        B = A.T * wt[fit]
        if np.linalg.cond(B @ A) > 1e5:
            raise ValueError("condition")
        cov = np.linalg.inv(B @ A)
        line = X @ (cov @ (B @ y[fit]))
        res = (y - line) * np.sqrt(wt)
        scale = max(1.0, scatter(res[fit]))
        okfit = fit.copy()
        fit = ok & (np.abs(res) < 4 * scale)
    step = np.median(np.diff(w))
    # Bound correlations using sums on several scales in the sidebands.
    for size in [6, 12, 20]:
        n = max(2, int(round(size / step)))
        pair = (np.convolve(okfit, np.ones(n), "valid") == n) & (
            w[n - 1 :] - w[: 1 - n] < step * (n - 0.4)
        )
        if pair.sum() >= 20:
            s = np.convolve(res, np.ones(n), "valid")[pair] / np.sqrt(n)
            scale = max(scale, scatter(s), np.sqrt(np.mean(s * s)))
    v = C * (w[:, None] / centers - 1)
    j = np.argmin(abs(v), axis=1)
    v = v[np.arange(len(w)), j]
    a = abs(v) < 730
    if np.any(np.bincount(j[a], minlength=3) < 7):
        raise ValueError("gaps")
    if not sky and (np.any(line[a] <= 0) or np.median(line[a] * np.sqrt(wt[a])) < 0.4):
        raise ValueError("continuum")
    norm = line[a] if not sky else np.full(a.sum(), 1.0)
    # The detection statistic tests zero excess. In that null hypothesis F=C.
    # For EW and profile fits use d(F/C-1)/dC=-F/C**2, including the independent
    # 2% continuum floor per line. Freeze a common local signal estimate across
    # all profile families so the Gaussian normalizations remain comparable.
    same = j[a, None] == j[a][None, :]
    direct = scale**2 * np.diag(1 / wt[a] / norm**2)
    cont = scale**2 * (X[a] @ cov @ X[a].T) / np.outer(norm, norm)
    ratio = np.ones_like(norm)
    if not sky:
        cont += 0.02**2 * same
        kernel = same * np.exp(-0.5 * ((v[a, None] - v[a][None, :]) / 100.0) ** 2)
        smooth = kernel * (wt[a] * norm**2)
        ratio = (smooth @ (y[a] / norm)) / smooth.sum(1)
    # Sky spectra are additive residuals, with no division by a fitted continuum.
    null_cov = direct + cont
    noise = direct + cont * np.outer(ratio, ratio)
    left = b[:-1][valid][a]
    right = b[1:][valid][a]
    return dict(
        v=v[a],
        j=j[a],
        w=w[a],
        y=(y[a] - line[a]) / norm,
        cov=noise,
        null_cov=null_cov,
        flux_ratio=ratio,
        scale=scale,
        dl=right - left,
        step=step,
        base=line[a],
        lo=left,
        hi=right,
        snr=np.median(line[a] * np.sqrt(wt[a])),
    )


def measures(r):
    v = r["v"]
    y = r["y"]
    j = r["j"]
    cov = r["null_cov"]
    pred = np.exp(-0.5 * ((v[:, None] - np.array([-450.0, 450.0])) / 155.0) ** 2).sum(1)
    L = np.linalg.cholesky(cov)

    def gls(sel):
        u = solve_triangular(L, pred * sel, lower=True)
        data = solve_triangular(L, y, lower=True)
        return (u @ data) / np.linalg.norm(u)

    # Retrospective diagnostic. Inverse-covariance filtering of a deep, narrow
    # absorption core can return positive wing contrast despite net absorption.
    # Keep the original contrast. Also test emission with nonnegative weights.
    def score(sel):
        wt = pred * sel / np.diag(cov)
        return (wt @ y) / np.sqrt(wt @ cov @ wt)

    mat = np.array([r["dl"] * (j == k) for k in range(3)])
    ew = mat @ y
    err = np.sqrt(np.diag(mat @ r["cov"] @ mat.T))
    total = np.sum(mat, axis=0)
    return dict(
        gls=gls(True),
        z=score(True),
        wing=score(abs(v) > 165),
        members=[score(j == k) for k in range(3)],
        ew=ew,
        err=err,
        total=ew.sum(),
        sigma=np.sqrt(total @ r["cov"] @ total),
        sigma_null=np.sqrt(total @ cov @ total),
        snr=r["snr"],
        scale=r["scale"],
        pixel_widths=mat.sum(1),
    )


def summary(data):
    base = measures(region(data))
    alt = []
    for degree, dist in [(1, 23), (2, 26), (3, 24)]:
        r = measures(region(data, degree=degree, exclude=dist))
        alt.append([r["total"], r["sigma"], r["z"]])
    try:
        strict = measures(region(data, strict=True))
    except ValueError:
        strict = None
    sys = max(abs(x[0] - base["total"]) for x in alt)
    base.update(alternatives=alt, strict=strict, combined_error=np.hypot(sys, base["sigma"]))
    return base


def fixed_control(data, sky=False):
    try:
        r = region(data, sky=sky)
    except ValueError:
        return None
    q = measures(r)
    return [q["z"], q["gls"], q["total"], q["snr"], *q["members"]]


def detectors():
    """All blank skies and science fibers sharing the target spectrograph."""
    from gas_source import BOSS_PLATE, DESI_FRAME

    results = {}
    for label, file in [("BOSS", BOSS_PLATE), ("DESI", DESI_FRAME)]:
        with fits.open(P / file) as h:
            t = h[5].data
            y, iv, mask = [e.data for e in h[:3]]
            if label == "BOSS":
                hd = h[0].header
                w = 10 ** (hd["COEFF0"] + hd["COEFF1"] * np.arange(y.shape[1]))
                fibers = t["FIBERID"]
                use = fibers > 500
                assert fibers[517] == 518 and abs(t["RA"][517] - 346.97053) < 1e-5
                idx = 517
            else:
                w = h["WAVELENGTH"].data
                fibers = t["FIBER"]
                use = t["FIBERSTATUS"] == 0
                idx = np.flatnonzero(t["TARGETID"] == TARGET).item()
            for i in np.flatnonzero(use):
                sky = t["OBJTYPE"][i].strip() == "SKY"
                data = (
                    w.astype(float),
                    y[i].astype(float),
                    np.where(mask[i] == 0, iv[i], 0.0).astype(float),
                    mask[i],
                )
                key = label + ("_target" if i == idx else "_sky" if sky else "_object")
                results.setdefault(key, {})[str(fibers[i])] = fixed_control(data, sky)
    return results


def fields():
    import pandas as pd
    from gas_blind import extract
    from gas_sample import D

    di = {}
    with fits.open(P / DESI) as h:
        e = h["EXP_FIBERMAP"].data
        t = h["FIBERMAP"].data
        match = (
            (e["EXPID"] == 101427) & (e["FIBER"] // 500 == 1398 // 500) & (e["FIBERSTATUS"] == 0)
        )
        sel = (
            np.isin(t["TARGETID"], e["TARGETID"][match])
            & (t["COADD_NUMEXP"] == 1)
            & (t["TARGETID"] != TARGET)
        )
        for kind in ["TGT", "SKY", ""]:
            vals = {
                str(t["TARGETID"][i]): fixed_control(desi_band(h, i), sky=kind != "TGT")
                for i in np.flatnonzero(sel & (t["OBJTYPE"] == kind))
            }
            di["DESI_" + kind] = vals
    from gas_archive import getfile

    ids = [
        70863605,
        70861793,
        70863872,
        70865680,
        70870169,
        70865281,
        70866073,
        70865900,
        70865958,
        70895631,
        70865861,
        70864159,
        70870300,
    ]
    if (D / "same_field.csv").exists():
        df = pd.read_csv(D / "same_field.csv")
        sub = df[df.tag_star.str.startswith("a74bd20adea14056df")]
        assert set(ids) == set(sub.sdss_id)
    di["Sloan"] = {}
    for key in ids:
        getfile(str(key))
        di["Sloan"][str(key)] = fixed_control(extract(str(key), "apo25m"))
    di.update(detectors())
    return di


def shifts(data):
    out = {}
    for shift in range(-600, 601, 25):
        if min(abs((CA[:, None] + shift) - CA).ravel()) < 43:
            continue
        try:
            out[shift] = measures(region(data, centers=CA + shift))["z"]
        except ValueError:
            out[shift] = None
    return out


if __name__ == "__main__":
    for name, data in zip(LABELS, spectra(), strict=True):
        s = summary(data)
        print(
            name,
            "fixed, wing, each, total, stat, all, scale:",
            np.round(
                [
                    s["z"],
                    s["wing"],
                    *s["members"],
                    s["total"],
                    s["sigma"],
                    s["combined_error"],
                    s["scale"],
                ],
                2,
            ),
            "alt",
            np.round(s["alternatives"], 2)[:, 2],
            "strict",
            round(s["strict"]["z"], 2) if s["strict"] else None,
        )
        x = [v for v in shifts(data).values() if v is not None]
        print("offsets", len(x), np.round([min(x), max(x), np.std(x)], 2))
    for k, v in fields().items():
        x = [a[0] for a in v.values() if a is not None]
        if len(x):
            print(k, len(v), len(x), np.round([min(x), max(x), np.std(x)], 2))
