"""Independent aperture differences on registered images and field controls."""

import sys

import numpy as np
from scipy.ndimage import gaussian_filter

from register import C, aligned
from scene import ANCHOR, load, scale


def centers():
    stars = np.load(C / "stars.npy")
    # Comparison stars and a second set offset from them, without a brightness cut on late visits.
    z = stars[np.amax(abs(stars), axis=1) < 133]
    blank = z + [6, 8]
    blank = blank[
        (np.linalg.norm(blank, axis=1) > 17)
        & (np.min(np.linalg.norm(blank[:, None] - stars, axis=2), axis=1) > 4)
    ]
    return np.vstack([ANCHOR, z, blank]), len(z)


def extract(g, cen, cached=None):
    # CIC at 1/3 px + 0.53 px Gaussian. Clip CRs against the stack, on native samples.
    from scipy.ndimage import map_coordinates

    allp = []
    ally = []
    allv = []
    ii = []
    for row in g.itertuples():
        if cached is None:
            f = aligned(row.f)
            q = f.here(cen)
            x, y, d, ok = f.agg(q, 10)
            jac = f.jac + f.trans[1:]
            uv = (np.stack([x, y], axis=2) - q[:, None, :]) @ np.linalg.inv(jac)
            factor = abs(np.linalg.det(jac)) / scale(f)
        else:
            # DQ selected at export. The same central site can be rebuilt
            # without the full exposures, independently of the PSF fit.
            jac = np.array([[row.a, row.b], [row.c, row.d]])
            z = cached[row.offset : row.offset + row.count]
            uv = (z[:, :2] @ np.linalg.inv(jac))[None, :, :]
            d = z[None, :, 2]
            ok = (np.max(abs(z[:, :2]), axis=1) < 10.5)[None, :]
            factor = abs(np.linalg.det(jac)) / row.e_njy
        ok &= np.amax(abs(uv), axis=2) < 7.95
        ij = np.nonzero(ok)[0]
        # nJy per common pixel of sky. Subtract the frame background outside the core.
        a = np.where(ok & (np.sum(uv**2, axis=2) > 25), d, np.nan)
        import warnings

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            bg = np.nanmedian(a, axis=1)
        sky = bg[ij]
        allp.append(uv[ok] * 3 + 24)
        ally.append((d[ok] - sky) * factor)
        allv.append(np.sqrt(np.maximum(sky, 10) + 25) * factor)
        ii.append(ij)
    p = np.vstack(allp)
    y = np.concatenate(ally)
    e = np.concatenate(allv)
    i = np.concatenate(ii)
    shape = (len(cen) if cached is None else 1, 49, 49)
    base = p.astype(int)
    frac = p - base
    idx = []
    wt = []
    for a, b in [(0, 0), (0, 1), (1, 0), (1, 1)]:
        idx.append((i * 49 + base[:, 1] + b) * 49 + base[:, 0] + a)
        wt.append(np.abs(frac[:, 0] - (1 - a)) * np.abs(frac[:, 1] - (1 - b)))

    def smooth(w):
        s = sum(
            np.bincount(ind, w * t, minlength=np.prod(shape))
            for ind, t in zip(idx, wt, strict=True)
        )
        return gaussian_filter(s.reshape(shape), (0, 1.6, 1.6), mode="constant")

    valid = np.isfinite(y) & (abs(y) < np.maximum(70, 14 * e))
    for _ in range(3):
        w = np.where(valid, 1 / e**2, 0)
        b = smooth(w)
        model = smooth(w * np.nan_to_num(y)) / np.maximum(b, 1e-10)
        m = map_coordinates(model, [i, p[:, 1], p[:, 0]], order=1, mode="nearest")
        valid = np.abs(y - m) < (4.2 * e + 0.62 * np.abs(m))
    return np.where(b > 1e-5, model, np.nan), b


def ap(m, rad=1.65):
    y, x = np.mgrid[-24:25, -24:25] / 3
    rho = np.hypot(x, y)
    r = rho < rad
    s = (rho >= 3) & (rho <= 5)
    return (np.mean(m[..., r], axis=-1) - np.mean(m[..., s], axis=-1)) * r.sum() / 9


def run(late):
    import pandas as pd

    g = load()[0]
    cen, n = centers()
    rows = []
    for label, q in g.groupby("band"):
        if label[:4] in ("2010", "2013", "2014", "2018", "2020") or (
            label.startswith("2025") and not late
        ):
            continue
        dest = C / (label + "-ap.npz")
        if not dest.exists():
            m, b = extract(q, cen)
            np.savez_compressed(dest, m=m.astype("f4"), b=b.astype("f4"))
        m = np.load(dest)["m"].astype(float)
        signal = ap(m)
        print(
            label,
            len(signal),
            signal[:6].round(1),
            np.nanpercentile(signal[1 : n + 1], [5, 50, 90]).round(1),
            flush=True,
        )
        np.save(C / (label + "-sn.npy"), m[0])
        for j, (u, v) in enumerate(cen):
            rows.append(
                [
                    label,
                    j,
                    "SN" if not j else ("star" if j <= n else "offset"),
                    u,
                    v,
                    signal[j],
                ]
            )
    pd.DataFrame(rows, columns=["band", "id", "kind", "x", "y", "ap"]).to_csv(
        C / "apertures.csv", index=False, float_format="%.6f"
    )


if __name__ == "__main__":
    run("--late" in sys.argv)
