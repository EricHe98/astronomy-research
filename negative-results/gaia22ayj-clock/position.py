"""Retrospective NEOWISE difference image without a fitted source at the WD."""

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from forced import F0, positions, psf
from infrared import POS, ROOT, frames, path
from pulses import ledger, samples
from scipy.ndimage import map_coordinates
from transfer import optical

ARC = np.arange(-18, 18.01, 1.0)
E, N = np.meshgrid(ARC, ARC)
SCALE = np.array([np.cos(np.deg2rad(POS["ayj"][1])), 1]) * 3600
LOC = POS["ayj"] + np.c_[E.ravel(), N.ravel()] / SCALE


def stamps(reserve, band=1):
    d = ledger(band, reserve, True)
    f = frames("ayj", reserve, band)
    cat, mag, refs, loc = positions("ayj", band)
    out = []
    for r, i in zip(f.itertuples(), d.itertuples(), strict=True):
        if i.saa <= 0 or not np.isfinite(i.ayj):
            continue
        data, h = fits.getdata(path("ayj", r), header=True)
        w = WCS(h)
        p, off, scale, _ = psf(data, w.all_world2pix(cat, 0, quiet=True), refs, mag, r.magzp)
        points = w.all_world2pix(LOC, 0) + off
        bx, by = w.all_world2pix([loc["bright"][0]], 0)[0] + off
        # Fit only the core of the bright star (<2.8 px), well outside the
        # target centre. No template or mask tied to the expected WD flux.
        y, x = np.indices(data.shape)
        mask = (np.hypot(x - bx, y - by) < 2.8) & np.isfinite(data)
        if mask.sum() < 14:
            continue

        def template(x, y, p=p, bx=bx, by=by):
            def p0(sy, sx):
                return map_coordinates(p, [y - by + 10 - sy, x - bx + 10 - sx], prefilter=False)

            return np.column_stack(
                [p0(0, 0), (p0(0.02, 0) - p0(-0.02, 0)) / 0.04, (p0(0, 0.02) - p0(0, -0.02)) / 0.04]
            )

        mat = template(x[mask], y[mask])
        b = np.linalg.lstsq(np.c_[mat, np.ones(len(mat))], data[mask], rcond=None)[0]
        # Resample the same detector pixels in both the raw and subtracted image.
        # Bilinear interpolation inherits all four neighbouring validity flags.
        pix = np.floor(points).astype(int)
        total = np.zeros(len(pix))
        resid = total.copy()
        for u, v in [(0, 0), (1, 0), (0, 1), (1, 1)]:
            a, c = (pix + [u, v]).T
            wt = (1 - abs(a - points[:, 0])) * (1 - abs(c - points[:, 1]))
            a, c = np.clip(a, 0, data.shape[1] - 1), np.clip(c, 0, data.shape[0] - 1)
            z = data[c, a] - np.nanmedian(data)
            total += wt * z
            resid += wt * (z - template(a, c) @ b[:3])
        bad = np.any((pix < 0) | (pix + 1 >= np.array(data.shape[::-1])), axis=1)
        total[bad] = resid[bad] = np.nan
        factor = F0[band] * 10 ** (-0.4 * r.magzp) / scale
        out.append((i.t, i.rms, total * factor, resid * factor))
    return out


def maps(data, c):
    t, e, raw, resid = [np.array(q) for q in zip(*sorted(data))]
    u = samples(t) @ c / np.sqrt(c @ c / 2)
    group = np.cumsum(np.r_[0, np.diff(t) > 5])
    w = np.isfinite(resid) / e[:, None] ** 2
    num, den = [], []
    for g in np.unique(group):
        m = group == g
        a = w[m]
        prof = u[m, None] - (u[m] @ a) / np.maximum(a.sum(axis=0), 1.0e-12)
        num.append(np.sum(a * prof * np.nan_to_num(resid[m]), axis=0))
        den.append(np.sum(a * prof**2, axis=0))
    num, den = np.array(num), np.array(den)
    N0, D0 = num.sum(axis=0), den.sum(axis=0)
    delta = N0 / np.maximum(D0, 1.0e-10)
    err = ((N0 - num) / np.maximum(D0 - den, 1.0e-10)).std(axis=0) * np.sqrt(len(num) - 1)
    return np.array([np.nanmedian(raw, axis=0), delta, err, w.astype(bool).sum(axis=0)]).reshape(
        4, *E.shape
    )


if __name__ == "__main__":
    from calibrate import photometry
    from model import setup
    from obtain import TARGET

    z = setup(photometry(*next(iter(TARGET.items()))))
    c = optical(z[~z.event])[0]
    obs = []
    for part in (False, True, 2):
        row = stamps(part)
        obs.extend(row)
        print("images", part, len(row), flush=True)
    for label, data in [
        ("reserve", [r for r in obs if r[0] >= 56000 and not 58119 <= r[0] < 59580]),
        ("all", obs),
    ]:
        result = maps(data, c)
        np.save(ROOT / f"{label}.npy", result)
        src, delta, e, n = result
        for r in [4.0, 9.0, 20.0]:
            j = np.argmax(np.where(np.hypot(E, N) < r, delta, -np.inf))
            print(label, r, "E,N,amplitude,sd", E.flat[j], N.flat[j], delta.flat[j], e.flat[j])
        print("centre", result[:, 18, 18])
