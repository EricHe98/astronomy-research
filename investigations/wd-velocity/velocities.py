"""Measure a velocity per integration. No target, period or orbit inputs to fit()."""

import sys
import time
from collections import defaultdict

import numpy as np
import pandas as pd
from archive import LEGACY, P, S, sha, tag
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d, median_filter

C = 299792.458
LINES = np.array([6564.614, 4862.683, 4341.684, 4102.892])
VEL = np.arange(-1050.0, 1051.0, 15.0)
WIDTH = np.array([190, 330, 560, 900, 1400, 2100, 3150, 4600])


def read(path, row=None):
    seq = defaultdict(list)
    with fits.open(path) as h:
        if path.name in LEGACY:
            assert (
                int(h[0].header["PLATEID"]),
                int(h[0].header["MJD"]),
                int(h[0].header["FIBERID"]),
            ) == tuple(map(int, path.stem.split("-")[1:]))
            exts = h[4:]
        else:
            obj = h[2].data[0]
            assert int(obj["SDSS_ID"]) == row.sdss_id and int(obj["CATALOGID"]) == row.CATALOGID
            assert int(obj["MJD"]) == row.MJD and int(obj["FIELD"]) == row.FIELD
            exts = h[5:]
        for ext in exts:
            a = ext.header
            s = float(a["EXPTIME"])
            mid = float(a["TAI-BEG"]) + s * 0.5
            w = 10.0 ** np.asarray(ext.data["loglam"], float)
            f = np.asarray(ext.data["flux"], float)
            iv = np.asarray(ext.data["ivar"], float)
            ok = np.isfinite(f + w + iv) & (iv > 0)
            # Guard large isolated single-pixel excursions. Retain the noise in neighbours.
            dev = f - median_filter(f, 5)
            ok &= dev**2 * np.maximum(iv, 0) < 64.0
            seq[int(a["EXPOSURE"])].append((mid, s, w[ok], f[ok], iv[ok]))
    z = []
    for num, arms in seq.items():
        t, s = arms[0][:2]
        assert all(abs(y[0] - t) < 2 and abs(y[1] - s) < 2 for y in arms)
        output = []
        for rest in LINES:
            u = []
            for _, _, w, f, iv in arms:
                k = np.abs(w / rest - 1) < 0.026
                if k.sum() < 55:
                    continue
                v = C * np.log(w[k] / rest)
                u.append((v, f[k], iv[k]))
            output.append(max(u, key=lambda y: len(y[0])) if u else None)
        z.append((t, s, num, output))
    return sorted(z)


def model(v, s):
    # A Stark-like broad profile plus a narrower core. Width selected per
    # transition and sequence. All epochs have independent continua and depths.
    r2 = (v / s) ** 2
    return 1 / (1 + r2) + 0.16 / (1 + 10 * r2)


def gain(v, f, iv, width, trial):
    iv = np.minimum(iv, np.quantile(iv, 0.975))
    X = np.stack((np.ones_like(v), v / 8000), axis=1)
    g = X.T * iv
    q = np.linalg.inv(g @ X)
    y = iv * (f - X @ (q @ (g @ f)))
    u = model(v[None, :] - trial[:, None], width)
    d = u @ g.T
    denom = (u * u) @ iv - ((d @ q) * d).sum(1)
    proj = np.minimum(u @ y, 0)
    return proj**2 / np.maximum(denom, 1e-10)


def fit(lines):
    curves = np.zeros((len(lines), 4, len(VEL)))
    widths = []
    for k in range(4):
        active = [(i, y[k]) for i, y in enumerate(lines) if y[k] is not None]
        if not active:
            widths.append(0)
            continue
        test = np.zeros((len(WIDTH), 11))
        for _, d in active:
            test += gain(*d, np.repeat(WIDTH, 11)[:, None], np.tile(VEL[::14], len(WIDTH))).reshape(
                len(WIDTH), -1
            )
        width = WIDTH[np.argmax(test.max(1))]
        widths.append(int(width))
        for i, d in active:
            curves[i, k] = gain(*d, width, VEL)
    return curves, widths


def center(g):
    j = int(np.argmax(g))
    if j < 3 or j >= len(g) - 3:
        return np.nan, np.inf
    # three point interpolation, profile curvature on a 45 km/s scale
    den = 2 * g[j] - g[j - 1] - g[j + 1]
    if den <= 0:
        return np.nan, np.inf
    vel = VEL[j] + 7.5 * (g[j + 1] - g[j - 1]) / den
    q = 2 * g[j] - g[j - 3] - g[j + 3]
    return (vel, np.sqrt(2 * 45**2 / q)) if q > 0 else (vel, np.inf)


def measure(seq, delta=None):
    lines = [x[3] for x in seq] if delta is None else inject(seq, delta)
    curves, widths = fit(lines)
    out = []
    for i, (t, s, num, _) in enumerate(seq):
        g = curves[i]
        vel, err = center(g.sum(0))
        parts = [center(x) for x in g]
        jk = [center(g.sum(0) - x)[0] for x in g]
        n = int(sum(g.max(axis=1) > 16))
        out.append(
            dict(
                t=t,
                s=s,
                exp=num,
                v=vel,
                err=err,
                lines=n,
                good=n >= 2 and err < 100 and abs(vel) < 980,
                **{f"v{k}": p[0] for k, p in enumerate(parts)},
                **{f"e{k}": p[1] for k, p in enumerate(parts)},
                **{f"omit{k}": x for k, x in enumerate(jk)},
                **{f"w{k}": x for k, x in enumerate(widths)},
            )
        )
    return out


def inject(seq, delta):
    # Shift and smear an empirical, denoised mean absorption spectrum.
    # Leave native times, pixel masks, residual structure and actual noise in place.
    copy = [[None] * 4 for _ in seq]
    for k in range(4):
        grid = np.arange(-8000.0, 8001.0, 45.0)
        signal = np.zeros(len(grid))
        weight = np.zeros(len(grid))
        keep = []
        for i, (_, _, _, data) in enumerate(seq):
            if data[k] is None:
                continue
            v, f, iv = data[k]
            level = np.median(f[np.abs(v) > 5000])
            if not level > 0:
                continue
            a = np.interp(grid, v, iv, left=0, right=0) * level**2
            signal += a * np.interp(grid, v, f / level)
            weight += a
            keep.append((i, level))
        sel = weight > 0
        if not sel.any():
            continue
        template = gaussian_filter1d(np.interp(grid, grid[sel], signal[sel] / weight[sel]), 2.2)
        for i, level in keep:
            v, f, iv = seq[i][3][k]
            shifted = np.interp(v[None, :] - delta[i, :, None], grid, template).mean(0)
            copy[i][k] = (v, f + level * (shifted - np.interp(v, grid, template)), iv)
    return copy


def reduce_one(row):
    # Allows reduction to overlap a slow download. Archive writes are atomic.
    until = time.monotonic() + 180
    while not (S / row.FILE).is_file():
        if time.monotonic() >= until:
            raise FileNotFoundError(row.FILE)
        time.sleep(2)
    a = read(S / row.FILE, row)
    return [dict(tag=row.tag, file=row.FILE, **m) for m in measure(a)]


def run(mode):
    if mode == "legacy":
        rows = [
            dict(tag=tag(name), file=name, **m) for name in LEGACY for m in measure(read(S / name))
        ]
    else:
        from concurrent.futures import ProcessPoolExecutor

        x = pd.read_parquet(P / "sample.parquet")
        x = x[x["set"].isin(["long", "control"] if mode == "pilot" else ["hunt"])]
        from types import SimpleNamespace

        with ProcessPoolExecutor(4) as pool:
            rows = []
            for count, z in enumerate(
                pool.map(
                    reduce_one, [SimpleNamespace(**d) for d in x.to_dict("records")], chunksize=4
                )
            ):
                rows.extend(z)
                if (count + 1) % 250 == 0:
                    print("measured", count + 1, flush=True)
    f = P / (mode + "_measured.csv")
    pd.DataFrame(rows).to_csv(f, index=False, float_format="%.11f", lineterminator="\n")
    print(mode, len(rows), sha(f))


if __name__ == "__main__":
    for key in sys.argv[1:]:
        run(key)
