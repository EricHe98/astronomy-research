"""Spatial widths from STIS, independent of dispersion-axis velocities."""

import numpy as np

from archive import mast
from hubble import transform

IDS = ["od9z030" + k + "0" for k in "123456789abc"] + [
    "odck0" + k + "0" + j + "0" for k in "12" for j in "45"
]
SPACING = 50.804
X = np.arange(-24, 25) * SPACING
BAND = np.array([[4933, 4981], [4981, 5033], [4835, 4887], [4740, 4810], [5080, 5180]])


def strips():
    from astropy.io import fits

    rows = []
    for i, name in enumerate(IDS):
        with fits.open(mast(name + "_sx2.fits")) as h:
            hdr = h["SCI"].header
            info = h[0].header
            assert info["OPT_ELEM"] == "G430L" and info["APERTURE"] == "52X2"
            assert (
                info["TARGNAME"]
                == (["NOVA-DEL-2013"] * 12 + ["GD71"] * 2 + ["GD153"] * 2)[i]
            )
            np.testing.assert_allclose(hdr["CD2_2"] * 3600000, SPACING, atol=0.002)
            if i < 12:
                assert abs(hdr["PA_APER"] + 120.35) < 0.01
            base = round(hdr["CRPIX2"] - 1 + 1000 * info["POSTARG2"] / SPACING)
            xx = (
                hdr["CRVAL1"]
                + (np.arange(h["SCI"].data.shape[1]) + 1 - hdr["CRPIX1"]) * hdr["CD1_1"]
            )
            keep = (xx >= 4700) & (xx < 5200)
            yy = h["SCI"].data[base - 24 : base + 25, keep]
            dq = h["DQ"].data[base - 24 : base + 25, keep]
            rows.append([xx[keep], yy, dq])
    wave, flux, flags = map(np.stack, zip(*rows, strict=True))
    assert np.all(wave == wave[0])
    return wave[0], flux, flags


def profiles(wave, flux, flags, mask=0):
    f = np.ascontiguousarray(np.where(flags & mask, np.nan, flux.astype(float)))
    # For flag sensitivities preserve each wavelength's weight by interpolating
    # isolated defects spectrally within its spatial row.
    if mask:
        for row in f.reshape(-1, len(wave)):
            ok = np.isfinite(row)
            if ok.sum() >= 3:
                row[~ok] = np.interp(wave[~ok], wave[ok], row[ok])
    assert np.isfinite(f).all()
    cols = np.array([(wave >= lo) & (wave < hi) for lo, hi in BAND])
    blue = f[:, :, cols[3]].mean(2)
    red = f[:, :, cols[4]].mean(2)
    out = []
    for sel in cols[:3]:
        alpha = (wave[sel].mean() - wave[cols[3]].mean()) / (
            wave[cols[4]].mean() - wave[cols[3]].mean()
        )
        c = (1 - alpha) * blue + alpha * red
        line = f[:, :, sel].sum(2)
        line[:12] -= c[:12] * sel.sum()
        out.append(line)
    return np.stack([out[0] + out[1], *out, blue, red])


def widths(y):
    # Barycenter and spatial second moment in the specified ±0.4 arcsec.
    # Include fractional edge pixels and integrate over the pixel extent.
    y = y / y.max(axis=-1, keepdims=True)
    y = y - np.median(y[..., [0, 1, -2, -1]], axis=-1, keepdims=True)
    mu = X[np.argmax(y, axis=-1)][..., None]
    for _ in range(6):
        lo = np.maximum(X - SPACING / 2, mu - 400)
        hi = np.minimum(X + SPACING / 2, mu + 400)
        h = np.maximum(hi - lo, 0)
        w = y * h
        w /= w.sum(-1, keepdims=True)
        mu = (w * (lo + hi) / 2).sum(-1, keepdims=True)
    return np.sqrt((w * (((lo + hi) / 2 - mu) ** 2 + h * h / 12)).sum(-1))


def transfer(y, stack, aperture=12, halfwidth=600, core=False):
    # Compare the measured oxygen shape with the empirical PSF from each
    # standard after applying Hubble's oxygen transfer along the STIS slit.
    # Low-frequency moduli remove the four position offsets and overall flux.
    freq = np.array([1, 1.5, 2, 2.5, 3]) / 1000
    f, vis = transform(stack, -120.35, aperture)
    scale = np.arange(0.5, 1.601, 0.002)
    sky = np.interp(scale[:, None] * freq, f, vis)
    prediction = np.abs(sky)
    v = []
    for row in y:
        row = row - np.median(row[[0, 1, -2, -1]])
        x = X - X[np.argmax(row)]
        ok = abs(x) <= halfwidth
        v.append(
            np.abs(row[ok] @ np.exp(2j * np.pi * np.outer(x[ok], freq))) / sum(row[ok])
        )
    v = np.array(v)
    test = v[:12, None, :]
    point = v[None, 12:, :]
    if core:
        # Retrospective. Let a central, unresolved line component coexist
        # with an enlarged template. Weight each standard and spectrum equally.
        fraction = np.arange(201) / 500
        m = np.abs((1 - fraction[:, None, None]) * sky + fraction[:, None, None])
        mse = (
            np.mean(test**2, axis=(0, 1))
            - 2 * m * test.mean((0, 1)) * point.mean((0, 1))
            + m**2 * np.mean(point**2, axis=(0, 1))
        ).mean(-1)
        return fraction[mse.argmin(0)], np.sqrt(mse.min(0))
    m = prediction[:, None, None, :] * point
    q = np.mean((test - m) ** 2, axis=3)
    return scale, q, np.mean((test - point) ** 2, axis=2)


def report_stis(a, stack):
    p = profiles(*a)
    w = widths(p)
    for j, k in enumerate(["oxygen", "4959", "5007", "Hb", "blue", "red"]):
        print(
            k,
            "spatial RMS (mas), med/min/max, standards",
            np.round(np.r_[np.percentile(w[j, :12], [50, 0, 100]), w[j, 12:]], 2),
        )
    scale, q, null = transfer(p[0], stack)
    f = scale[q.argmin(0)]
    means = q.mean(axis=(1, 2))
    print(
        "STIS scale, per standard, per visit, all range",
        scale[means.argmin()],
        scale[q.mean(axis=1).argmin(0)],
        scale[q.reshape(len(scale), 3, -1).mean(2).argmin(0)],
        f.min(),
        f.max(),
    )
    print(
        "RMS visibility mismatch point / unchanged / expansion / best",
        np.sqrt([null.mean(), means[250], means[314], means.min()]),
    )
    extra, rms = transfer(p[0], stack, core=True)
    print("extra central light, remaining error at 1.128", extra[314], rms[314])
    np.testing.assert_allclose([extra[314], rms[314]], [0.168, 0.01530], atol=1e-5)
    for bit in (8192, 256 | 8192, 16 | 8192 | 256 | 1024):
        masked = profiles(*a, mask=bit)[0]
        e = transfer(masked, stack)[1].mean(axis=(1, 2))
        print("DQ sensitivity", bit, np.median(widths(masked)[:12]), scale[e.argmin()])
    for name, v, r, h in [
        ("blue pseudo-continuum", np.vstack([p[0, :12], p[4, :12]]), 12, 600),
        ("red pseudo-continuum", np.vstack([p[0, :12], p[5, :12]]), 12, 600),
        ("cleaner 4959 only", p[1], 12, 600),
        ("5007 only", p[2], 12, 600),
        ("smaller image aperture", p[0], 10, 600),
        ("larger image aperture", p[0], 14, 600),
        ("narrower spectrum", p[0], 12, 400),
        ("wider spectrum", p[0], 12, 800),
    ]:
        e = transfer(v, stack, r, h)[1].mean(axis=(1, 2))
        print(name, scale[e.argmin()], np.sqrt(e[[250, 314]]))
    return w, scale[means.argmin()]
