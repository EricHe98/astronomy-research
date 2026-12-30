"""Small source-centred HST cutouts, midtimes and detector-to-sky transforms."""

import warnings
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import least_squares
from obtain import CACHE, images, get, visit, fits, WCS

R = 37
Y, X = np.mgrid[-R : R + 1, -R : R + 1]


def primary(a):
    # Initial robust near-axis maximum, then fit the unsaturated core and
    # wings with an empirical Moffat profile. Coordinates in x,y order.
    y, x = np.array(a.shape) // 2
    sub = a[y - 112 : y + 112, x - 112 : x + 112]
    g = gaussian_filter(np.clip(sub, -10, 4000), 1.85)
    i, j = np.unravel_index(g.argmax(), g.shape)
    i += y - 112
    j += x - 112
    b = a[i - R : i + R + 1, j - R : j + R + 1].astype(float)
    b -= np.median(b[np.hypot(X, Y) > 31])
    sat = b.max() > 56000 and (b[33:42, 33:42] > 50000).any()
    ok = (np.hypot(X, Y) < 7) & (b < 48500)
    if sat:
        ok &= abs(X) > 1.5

    def res(z):
        u, v, amp, w, s = z
        model = amp * (1 + ((X[ok] - u) ** 2 + (Y[ok] - v) ** 2) / w**2) ** (-s)
        return (b[ok] - model) / np.sqrt(25.0 + np.maximum(model, 0))

    # Bleeding along the detector column can displace the maximum.
    fit = least_squares(
        res,
        [0, 0, max(100, b.max()), 1.45, 2.0],
        loss="soft_l1",
        f_scale=2.5,
        x_scale="jac",
        bounds=([-5, -7, 10, 0.45, 1.15], [5, 7, 1.0e7, 3, 4]),
    )
    assert fit.success
    return j, i, b, sat, fit.x


def cut(r):
    key = r["obs_id"]
    p = CACHE / (key + ".npz")
    if not p.exists():
        with fits.open(get(r)) as f:
            h = f[0].header
            im = f["SCI"].data
            t = (h["EXPSTART"] + h["EXPEND"]) / 2
            j, i, b, sat, pars = primary(im)
            x, y = pars[:2] + [j, i]
            dq = f["DQ"].data[i - R : i + R + 1, j - R : j + R + 1]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                w = WCS(f["SCI"].header, f)
                dif = np.array([[1, 0], [-1, 0], [0, 1], [0, -1], [0, 0]])
                u = w.all_pix2world([x, y] + dif, 0)
            mat = np.column_stack([(u[0] - u[1]) * 0.5, (u[2] - u[3]) * 0.5]) * 3600000
            mat[0] *= np.cos(np.deg2rad(u[4, 1]))
            assert -1700 < np.linalg.det(mat) < -1400
            np.savez_compressed(
                p,
                im=b.astype("f4"),
                dq=dq,
                pars=pars,
                t=t,
                mat=mat,
                mid=[x, y],
                sat=sat,
            )
    with np.load(p) as f:
        return {**r, **dict(f)}


def align(b):
    return map_coordinates(
        b["im"].astype(float), [Y + R + b["pars"][1], X + R + b["pars"][0]], order=3
    )


def groups(recs, field=visit):
    return {
        k: [v for v in recs if field(v) == k] for k in dict.fromkeys(map(field, recs))
    }


def stack(block):
    vals = np.stack([align(b) / b["t_exptime"] for b in block])
    return np.median(vals, axis=0)


def available(sample):
    return [
        cut(r) for r in images(sample) if (CACHE / (r["obs_id"] + "_flc.fits")).exists()
    ]


if __name__ == "__main__":
    import sys

    for sample in sys.argv[1:]:
        for k, z in groups(available(sample)).items():
            a = np.array([v["pars"] for v in z])
            print(
                k,
                len(z),
                np.sum([v["sat"] for v in z]),
                np.median(a, 0).round(2),
                np.ptp(a[:, :2], 0).round(2),
            )
