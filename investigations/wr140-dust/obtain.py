"""MAST MIRI retrieval. Keep full mosaics outside Git."""

import hashlib
from pathlib import Path

import numpy as np

C = Path("../../data/cache")
EPOCHS = ("jw01349-o058_t001", "jw03823-o004_t009")
FILTERS = ("f770w", "f1500w", "f2100w")


def get(epoch, band):
    import requests
    from astropy.io import fits
    from astropy.wcs import WCS

    name = f"{EPOCHS[epoch]}_miri_{band}_i2d.fits"
    path = C / name
    C.mkdir(exist_ok=True, parents=True)
    if not path.exists():
        import time

        for i in range(4):
            try:
                r = requests.get(
                    "https://mast.stsci.edu/api/v0.1/Download/file",
                    params={"uri": "mast:JWST/product/" + name},
                    timeout=(18, 110),
                )
                r.raise_for_status()
                assert r.content.startswith(b"SIMPLE") and len(r.content) % 2880 == 0
                with fits.open(__import__("io").BytesIO(r.content)) as h:
                    assert (
                        h["SCI"].data.size > 500000
                        and h[0].header["FILTER"].lower() == band
                    )
                path.write_bytes(r.content)
                break
            except (requests.RequestException, AssertionError, OSError) as exc:
                if i == 3:
                    raise
                print(name, str(exc)[:100], flush=True)
                time.sleep(i * 3 + 2)
    with fits.open(path) as h:
        im = h["SCI"].data
        hdr = h[0].header
        sc = h["SCI"].header
        print(
            name,
            im.shape,
            hdr["TARG_RA"],
            hdr["TARG_DEC"],
            sc.get("PA_V3"),
            sc.get("MJD-AVG"),
            hdr["CAL_VER"],
            hashlib.sha256(im.astype(">f4").tobytes()).hexdigest(),
            flush=True,
        )
        return im.astype(float), WCS(sc, fix=False), hdr.copy(), sc.copy()


"""Star-relative registration and small, reusable MIRI cutouts."""
from scipy.ndimage import gaussian_filter1d, map_coordinates


def coordinates(w, p):
    x, y = w.all_world2pix(p["TARG_RA"], p["TARG_DEC"], 0)
    return np.array([x, y]), np.linalg.inv(w.pixel_scale_matrix * 3600)


def sample(im, origin, inv, e, n):
    x = origin[0] + inv[0, 0] * e + inv[0, 1] * n
    y = origin[1] + inv[1, 0] * e + inv[1, 1] * n
    return map_coordinates(im, [y, x], order=1, mode="constant", cval=np.nan)


def orientation(im, origin, inv):
    # Three bright opposing pairs, with sixfold symmetry.
    phi = np.deg2rad(np.arange(0, 360, 0.2))[None, :]
    rr = np.arange(9, 30, 0.16)[:, None]
    y = sample(im, origin, inv, rr * np.sin(phi), rr * np.cos(phi))
    y = np.log(0.3 + np.maximum(y - np.nanpercentile(y, 10, axis=1)[:, None], 0))
    hp = y - gaussian_filter1d(y, 23, axis=1, mode="wrap")
    q = np.nanmedian(hp, axis=0)
    return q.reshape(6, -1).sum(0).argmax() * 0.2


def stars():
    import io

    import pandas as pd
    import requests

    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    params = {
        "-source": "I/355/gaiadr3",
        "-c": "305.11657 +43.85452",
        "-c.rs": "95",
        "-out": "Source,RA_ICRS,DE_ICRS,Plx,pmRA,pmDE,Gmag,BP-RP,RUWE",
        "-out.max": 5000,
    }
    f = C / "field.tsv"
    if not f.exists():
        b = requests.get(url, params=params, timeout=(25, 80))
        b.raise_for_status()
        assert b"Source" in b.content
        f.write_bytes(b.content)
    lines = [
        s
        for s in f.read_text(encoding="utf8").splitlines()
        if s.strip() and not s.startswith("#")
    ]
    a = pd.read_csv(
        io.StringIO("\n".join(lines[:1] + lines[3:])),
        sep="\t",
        dtype={"Source": str},
        na_values=[" "],
        skipinitialspace=True,
    )
    return a


def register(im, w, p, s, stars, sigma):
    from scipy.optimize import least_squares

    origin, _inv = coordinates(w, p)
    dt = (s["MJD-AVG"] - 57388.5) / 365.25
    ra = stars.RA_ICRS + stars.pmRA.fillna(0) * dt / 3.6e6 / np.cos(
        np.radians(stars.DE_ICRS)
    )
    dec = stars.DE_ICRS + stars.pmDE.fillna(0) * dt / 3.6e6
    x, y = w.all_world2pix(ra, dec, 0)
    star = stars.Gmag.argmin()
    r0 = np.array([x[star], y[star]])
    assert np.linalg.norm(r0 - origin) < 4
    rows = []
    for i in np.argsort(stars.Gmag):
        if (
            not np.isfinite(x[i] + y[i])
            or min(x[i], y[i], im.shape[1] - x[i], im.shape[0] - y[i]) < 20
            or np.hypot(x[i] - r0[0], y[i] - r0[1]) < 125
        ):
            continue
        size = int(4 * sigma + 4)
        u, v = np.meshgrid(np.arange(-size, size + 1), np.arange(-size, size + 1))
        ix, iy = np.rint(x[i]).astype(int) + u, np.rint(y[i]).astype(int) + v
        cut = im[iy, ix]
        if not np.isfinite(cut).all():
            continue
        du, dv = ix - x[i], iy - y[i]

        def psf(dx, dy, du=du, dv=dv):
            return np.exp(-0.5 * ((du - dx) ** 2 + (dv - dy) ** 2) / sigma**2)

        def residual(t, u=u, v=v, cut=cut, psf=psf):
            a, b, g, dx, dy, amp = t
            return (a + b * u + g * v + amp * psf(dx, dy) - cut).ravel()

        c = gaussian_filter1d(gaussian_filter1d(cut, sigma, axis=1), sigma, axis=0)
        mid = (du**2 + dv**2) < 4**2
        yy, xx = np.unravel_index(np.where(mid, c, -np.inf).argmax(), c.shape)
        b0 = np.median(cut)
        height = 2 * (c[yy, xx] - b0)
        scatter = 1.4826 * np.median(abs(cut - b0))
        if height < 2 * scatter:
            continue
        best = least_squares(
            residual,
            [b0, 0, 0, du[yy, xx], dv[yy, xx], height],
            loss="soft_l1",
            f_scale=scatter,
        )
        if not best.success:
            continue
        dx, dy, peak = best.x[3:]
        snr = peak / (1.4826 * np.median(abs(best.fun)))
        if snr > 6 and np.hypot(dx, dy) < 4:
            rows.append([i, x[i], y[i], dx, dy, snr])
    return r0, np.array(rows)


def cutout(epoch, band, field):
    im, w, p, s = get(epoch, band)
    k = FILTERS.index(band)
    origin, inv = coordinates(w, p)
    theta = orientation(im, origin, inv)
    ref, rows = register(im, w, p, s, field, [1.04, 1.90, 2.65][k])
    assert len(rows) >= 3
    # Constant pointing offset, no information about the dust used.
    shifts = rows[:, 3:5]
    center = np.median(shifts, axis=0)
    sel = np.linalg.norm(shifts - center, axis=1) < 0.75
    assert sel.sum() >= 3
    center = np.median(shifts[sel], axis=0)
    xy = ref + center
    angles = np.radians(ANGLE[None, :] + np.array([0, -180])[:, None, None])
    cube = sample(
        im, xy, inv, np.sin(angles) * RADIUS[:, None], np.cos(angles) * RADIUS[:, None]
    )
    # Preserve the science values to 1/2000 in asinh units, with a blank code.
    raw = np.arcsinh(cube / 0.05) * 2000
    assert np.nanmax(abs(raw)) < 32767
    compact = np.where(np.isfinite(raw), np.rint(raw), -32768).astype("<i2")
    dt = (s["MJD-AVG"] - 57388.5) / 365.25
    de = field.DE_ICRS + field.pmDE.fillna(0) * dt / 3.6e6
    ra = field.RA_ICRS + field.pmRA.fillna(0) * dt / 3.6e6 / np.cos(
        np.deg2rad(field.DE_ICRS)
    )
    j = field.Gmag.argmin()
    assert field.Source.iloc[j] == "2081261372633822592"
    stars_en = (
        np.c_[(ra - ra.iloc[j]) * np.cos(np.radians(de.iloc[j])), de - de.iloc[j]]
        * 3600
    )
    delta = np.linalg.solve(inv, xy - origin)
    meta = np.r_[
        s["MJD-AVG"],
        s["PA_V3"],
        theta,
        delta,
        sel.sum(),
        np.std(shifts[sel], axis=0) * 0.111,
        xy,
    ]
    print(
        band,
        "mjd, roll, spikes mod 60, target offset, stars, scatter, x,y",
        meta.round(4),
        flush=True,
    )
    return {
        "map": compact,
        "meta": meta,
        "field": stars_en,
        "ties": np.c_[rows, sel],
        "sha": np.array(hashlib.sha256(im.astype(">f4").tobytes()).hexdigest()),
    }


if __name__ == "__main__":
    import argparse

    from patterns import ANGLE, RADIUS

    a = argparse.ArgumentParser()
    a.add_argument("epoch", type=int, choices=(0, 1))
    a.add_argument("--write", action="store_true")
    opt = a.parse_args()
    field = stars()
    values = {}
    for b in FILTERS:
        values.update({b + "_" + k: v for k, v in cutout(opt.epoch, b, field).items()})
    path = Path(str(2022 + opt.epoch) + ".npz")
    if opt.write:
        with path.open("xb") as f:
            np.savez_compressed(f, **values)
    with np.load(path) as old:
        for k, v in values.items():
            if k.endswith("_sha"):
                assert old[k] == v
            else:
                np.testing.assert_allclose(old[k], v, atol=2e-6, rtol=0)
