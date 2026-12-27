"""Forced photometry in detector pixels, no threshold on target brightness."""

import sys
import warnings

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from infrared import POS, ROOT, bary, field, frames, path
from scipy.ndimage import map_coordinates, shift, spline_filter
from scipy.spatial import cKDTree

warnings.filterwarnings("ignore", category=FITSFixedWarning)
F0 = {1: 309.54e6, 2: 171.787e6}  # microJy, Vega
Y, X = np.mgrid[-10:11, -10:11]
D = np.hypot(X, Y)


def positions(key, band):
    cat = field(key)
    xy = cat[["ra", "dec"]].to_numpy()
    mag = cat[f"w{band}mpro"].to_numpy()
    mag = np.where(np.isfinite(mag), mag, 19.0)
    scale = 3600 * np.array([np.cos(np.deg2rad(POS[key][1])), 1])
    off = (xy - POS[key]) * scale
    radius = np.linalg.norm(off, axis=1)
    i = np.argmin(radius)
    assert radius[i] < 1
    if key == "ayj":
        xy[i] = POS[key]
    # Catalogue centroids for mid-epoch CC Com. Allow motion in the PSF fit.
    tree = cKDTree(off)

    def isolated(j):
        others = tree.query_ball_point(off[j], 17.0)
        return all(t == j or mag[t] > mag[j] + 3.0 for t in others)

    refs = [
        j for j in np.argsort(mag) if 8.8 < mag[j] < 14.7 and 35 < radius[j] < 420 and isolated(j)
    ][:35]
    loc = {key: (xy[i], i)}
    if key == "ayj":
        j = np.argmin(np.where((radius < 18) & (mag < 12), mag, np.inf))
        assert 12 < radius[j] < 13
        loc["bright"] = (xy[j], j)
        for m in range(1, 8):
            a = m * np.pi / 4
            z = off[j] + np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]]) @ (-off[j])
            if tree.query(z)[0] > 4:
                loc[f"ring{m}"] = (POS[key] + z / scale, -1)
        # Nearby stars of similar W1 brightness. Keep the same positions in W2.
        for j in np.argsort(radius):
            if (
                40 < radius[j] < 290
                and 15.8 < cat.w1mpro.iloc[j] < 16.8
                and tree.query(off[j], k=2)[0][1] > 8.0
            ):
                loc[cat.source_name.iloc[j]] = (xy[j], j)
                if len(loc) >= 48:
                    break
    return xy, mag, refs, loc


def psf(im, pix, refs, mag, zp):
    subset, offsets, scale = [], [], []
    for j in refs:
        x, y = pix[j]
        a, b = np.rint([x, y]).astype(int)
        if not (10 <= a < im.shape[1] - 10 and 10 <= b < im.shape[0] - 10):
            continue
        data = im[b + Y, a + X].astype(float)
        if not np.isfinite(data[D <= 2.5]).all():
            continue
        data -= np.nanmedian(data[D >= 8])
        data[~np.isfinite(data)] = 0.0  # missing wings in PSF stars only
        dx, dy = x - a, y - b
        for _ in range(6):
            # Gaussian-weighted centroids suppress background companions.
            w = data * np.exp(-((X - dx) ** 2 + (Y - dy) ** 2) / (2 * 1.55**2))
            if w.sum() <= 0:
                break
            dx, dy = (w * X).sum() / w.sum(), (w * Y).sum() / w.sum()
        if np.hypot(a + dx - x, b + dy - y) > 0.75:
            continue
        stamp = shift(data, [-dy, -dx], order=3)
        flux = stamp[D <= 5].sum()
        ratio = flux * 10 ** (0.4 * (mag[j] - zp))
        if 0.5 < ratio < 1.5:
            offsets.append([a + dx - x, b + dy - y])
            scale.append(ratio)
            subset.append(stamp / flux)
        if len(subset) == 14:
            break
    if len(subset) < 3:
        return None
    profile = np.median(subset, axis=0)
    profile /= profile[D <= 5].sum()
    profile[D > 9] = 0
    return (spline_filter(profile), np.median(offsets, axis=0), np.median(scale), len(subset))


def measure(im, p, pix, mag, pt, idx, deriv=True):
    a, b = np.rint(pt).astype(int)
    if not (7 <= a < im.shape[1] - 7 and 7 <= b < im.shape[0] - 7):
        return (np.nan,) * 3
    x, y = X[D <= 7] + a, Y[D <= 7] + b
    z = im[y, x]
    ok = np.isfinite(z)
    if not ok[np.hypot(x - pt[0], y - pt[1]) <= 1.25].all() or ok.sum() < 100:
        return (np.nan,) * 3
    x, y, z = x[ok], y[ok], z[ok]
    near = np.flatnonzero(np.sum((pix - pt) ** 2, axis=1) < 9.5**2)
    near = near[near != idx]
    active = np.vstack([pt, pix[near]])
    if np.min(np.linalg.norm(active[1:] - pt, axis=1), initial=99) < 1.35:
        return (np.nan,) * 3
    bright = (
        np.r_[idx >= 0 and mag[idx] < 13, mag[near] < 13] if deriv else np.zeros(len(active), bool)
    )

    # A target plus every catalogue neighbour and a local sky plane. Jointly
    # solve the two first derivatives for bright stars, independent in each frame.
    def design(points):
        return map_coordinates(
            p,
            [y[:, None] - points[:, 1] + 10, x[:, None] - points[:, 0] + 10],
            order=3,
            prefilter=False,
        )

    A = design(active)
    for step in np.eye(2) * 0.025:
        if bright.any():
            A = np.c_[A, (design(active[bright] + step) - design(active[bright] - step)) / 0.05]
    A = np.c_[A, np.ones(len(x)), x - a, y - b]
    u, _, rank, _ = np.linalg.lstsq(A, z, rcond=None)
    if rank != A.shape[1]:
        return (np.nan,) * 3
    weight = np.linalg.solve(A.T @ A, np.eye(A.shape[1])[0]) @ A.T
    # Independent injection kernel. Circular and mildly broadened compared
    # with the observed asymmetric PSF. Use actual scene-specific weights.
    fake = np.exp(-((x - pt[0]) ** 2 + (y - pt[1]) ** 2) / (2 * 1.05**2))
    return u[0], np.linalg.norm(weight), weight @ fake / fake.sum()


def reduce(key="CC", reserve=False, band=1, stage="control"):
    cat, mag, refs, loc = positions(key, band)
    src = list(loc)
    d = frames(key, reserve, band).copy()
    d["tdb"] = bary(d.mjd_obs, key)
    rec = []
    for row in d.itertuples():
        img, hdr = fits.getdata(path(key, row), header=True)
        assert abs(hdr["MJD_OBS"] - row.mjd_obs) < 1.0e-6 and hdr["BAND"] == band
        w = WCS(hdr)
        pix = w.all_world2pix(cat, 0, quiet=True)
        out = {
            "scan": row.scan_id,
            "frame": row.frame_num,
            "t": row.tdb,
            "qual": row.qual_frame,
            "sign": int(np.sign(w.pixel_scale_matrix[1, 1])),
        }
        rec.append(out)
        ret = psf(img, pix, refs, mag, row.magzp)
        if ret is None:
            continue
        p, offset, scale, nref = ret
        pix += offset
        pts = w.all_world2pix([loc[k][0] for k in src], 0, quiet=True) + offset
        unit = F0[band] * 10 ** (-0.4 * row.magzp) / scale
        rms = 0.5 * np.diff(np.nanpercentile(img, [16, 84]))[0]
        out.update(ref=nref, scale=scale, rms=rms * unit, dx=offset[0], dy=offset[1])
        for k, pt in zip(src, pts):
            if key == "ayj" and (k == key) == (stage == "control"):
                continue
            idx = loc[k][1]
            flux, err, transfer = measure(img, p, pix, mag, pt, idx)
            out[k] = flux * unit
            if k == key or k.startswith("ring"):
                out[k + "_transfer"] = transfer
                out[k + "_sigma"] = rms * err * unit
            if k == "ayj":
                out["fixed"] = measure(img, p, pix, mag, pt, idx, False)[0] * unit
    ledger = pd.DataFrame(rec)
    ledger.to_csv(ROOT / f"{key}-{band}-{stage}-{int(reserve)}.csv", index=False)
    print(
        key,
        band,
        stage,
        "frames, PSF, median references",
        len(d),
        ledger.ref.count(),
        ledger.ref.median(),
        flush=True,
    )
    if key == "CC":
        from astropy.timeseries import LombScargle

        a = ledger.dropna(subset=["CC"])
        freq, power = LombScargle(a.t, a.CC).autopower(
            minimum_frequency=2, maximum_frequency=48, samples_per_peak=10
        )
        j = np.argmax(power)
        print(
            "CC", len(a), a.CC.quantile([0.05, 0.5, 0.95]).to_list(), freq[j], 1 / freq[j], power[j]
        )
    return ledger


if __name__ == "__main__":
    reduce(
        "ayj" if "--star" in sys.argv else "CC",
        "--reserve" in sys.argv,
        2 if "--w2" in sys.argv else 1,
        "signal" if "--signal" in sys.argv else "control",
    )
