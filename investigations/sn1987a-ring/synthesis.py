"""Reduced line maps, spatial spectra and F150W closure from independent IFUs."""

import numpy as np
import requests
from astropy.io.votable import parse_single_table
from scipy.ndimage import gaussian_filter

from arc import aperture, epochs
from ring import load
from spectra import (
    NAMES,
    C,
    align,
    channel_factor,
    continuum,
    cube,
    get,
    header,
    integrate,
)
from verify import windows


def response():
    p = C / "f150.xml"
    if not p.exists():
        r = requests.get(
            "https://svo2.cab.inta-csic.es/theory/fps/fps.php",
            params={"ID": "JWST/NIRCam.F150W"},
            timeout=60,
        )
        r.raise_for_status()
        p.write_bytes(r.content)
    t = parse_single_table(p).to_table()
    return np.array([np.array(t["Wavelength"]) * 1.0e-4, t["Transmission"]])


def synthetic(n, m, xy, d, curve):
    # Synthetic surface brightness integrated across photon response. only G140M covers full band continuously
    w, _, off, ny, nx, wav = header(n)
    i, j = np.searchsorted(wav, curve[0, [0, -1]])
    file = C / (n + ".wide")
    if not file.exists():
        file.write_bytes(
            get(n + "_s3d.fits", off + 4 * i * ny * nx, off + 4 * j * ny * nx - 1)
        )
    z = (
        np.memmap(file, mode="r", shape=(j - i, ny, nx), dtype=">f4")
        .reshape(j - i, -1)
        .astype(float)
    )
    wn = wav[i:j]
    w = aperture(m, xy, (ny, nx), d)[6]
    coverage = np.isfinite(z) @ w / w.sum()
    throughput = np.interp(wn, *curve) / wn
    flux = (
        (np.nan_to_num(z) @ w)
        * 1e12
        * abs(np.linalg.det(m))
        / 206264.806**2
        / np.maximum(coverage, 0.001)
    )
    return np.array([wn, flux, coverage, throughput])


def pack(n, data, curve):
    z, v, m, xy = cube(n)
    d, corr = align(n, z, v, m, xy, data)
    if "miri" in n:
        # Retrospective stress. Pass the same HST scenes through the MIRI matcher.
        optical = [dict(q, band="444") for q in epochs(data, 657)]
        q, c = align(n, z, v, m, xy, optical)
        alt, _ = integrate(n, z, v, m, xy, q)
        print(n, "F657N shift mas, correlation and fast flux", np.linalg.norm(q - d)*1000, c, alt[windows(v)[0],6].sum())
    a = {"v": v, "m": m, "xy": xy, "offset": d, "registration": corr}
    assert np.max(np.abs(d)) < 0.36
    if "g140m" in n:
        a["wideband"] = synthetic(n, m, xy, d, curve)
    if "miri" not in n:
        wav = 1.644 * (1 + (v + 286.7) / 299792.458)
        a["microJy"] = (
            np.interp(wav, *curve)
            * wav
            / 2.99792458e6
            * 1e5
            / np.trapezoid(curve[1] / curve[0], curve[0])
        )
    k = windows(v)
    for label, lo, hi, start in [
        ("arc", 0.68, 1.08, 1),
        ("wide", 0.40, 1.30, 1),
        ("half", 0.40, 1.30, 0),
    ]:
        f, cover = integrate(n, z, v, m, xy, d, lo, hi, start=start)
        a[label] = f.astype("f4")
        a[label + "_cover"] = cover[k.any(axis=0)].min(axis=0)
    # Continuum-subtracted line map, conservative control maps and positional challenges
    b, s = continuum(z, v)
    resid = z - b - v[:, None, None] * s
    a["maps"] = np.array([np.nan_to_num(resid[g]).mean(axis=0) for g in k], dtype="f4")
    # Retain the frequency-weighted spatial integral and first moment for
    # arbitrary apertures. The display maps above remain in MJy / sr.
    red = np.nan_to_num(resid[k[0]]).reshape(k[0].sum(), -1)
    weight = channel_factor(n, m, v)[k[0]]
    a["red_flux"] = (weight @ red).reshape(z.shape[1:]).astype("f4")
    a["red_moment"] = ((weight * v[k[0]]) @ red).reshape(z.shape[1:]).astype("f4")
    a["valid"] = np.isfinite(resid[k.any(axis=0)]).all(axis=0)

    # Registration, pixel phase, continuum, seeing, spectral extraction.
    def val(arr=z, center=d, **opts):
        f, _ = integrate(n, arr, v, m, xy, center, **opts)
        return k @ f

    a["step"] = val(step=32)
    a["shift"] = np.stack(
        [
            val(center=d + radius * np.array([np.cos(t), np.sin(t)]))
            for radius in (0.05, 0.10)
            for t in np.arange(8) * np.pi / 4
        ]
    )
    a["continuum"] = np.stack(
        [val(low=l, high=h) for l, h in [(4000, 4550), (4500, 5100), (4250, 5250)]]
    )
    # An extra FWHM ~0.14 arcsec (NIRSpec) or 0.18 (MIRI), no interpolation of bad flux values.
    smooth = gaussian_filter(np.nan_to_num(z), (0, 0.60, 0.60)) / np.maximum(
        gaussian_filter(np.isfinite(z).astype(float), (0, 0.60, 0.60)), 0.01
    )
    a["blur"] = val(arr=smooth)
    a["wave"] = np.stack(
        [
            np.array(
                [
                    (v >= i) & (v < j)
                    for i, j in [(1300, 3200), (1500, 3000), (1050, 3650)]
                ]
            )
            @ a["arc"]
        ]
    )
    return a


def provenance():
    import csv
    import warnings
    from hashlib import sha256

    from astropy.io import fits

    from native import VISITS
    from obtain import select

    src = [(r["name"], [r["name"] + ".dat"]) for r in select("all")]
    for v in VISITS:
        for i in range(1, 10):
            f = f"jw{v}_{i:05d}_nrcb1_cal.fits"
            src.append((f, [f + ".dat"]))
    for n in NAMES:
        src.append(
            (n + "_s3d.fits", [n + ".slice"] + ([n + ".wide"] if "g140m" in n else []))
        )
    with open("sources.csv", "w", newline="") as fh, warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rows = csv.writer(fh, lineterminator="\n")
        rows.writerow(
            ["product", "utc_date", "cal_ver", "context", "photflam", "science_sha256"]
        )
        for n, files in src:
            hd = fits.getheader(C / (n + ".head"))
            h = fits.getheader(C / (n + ".head"), 1)
            digest = sha256()
            for f in files:
                digest.update((C / f).read_bytes())
            rows.writerow(
                [
                    n,
                    hd.get("DATE-BEG", hd.get("DATE-OBS")),
                    hd.get("CAL_VER"),
                    hd.get("CRDS_CTX"),
                    h.get("PHOTFLAM", ""),
                    digest.hexdigest(),
                ]
            )
        rows.writerow(
            [
                "SVO JWST/NIRCam.F150W",
                "",
                "",
                "",
                "",
                sha256((C / "f150.xml").read_bytes()).hexdigest(),
            ]
        )


def collect():
    data = load()
    curve = response()
    out = {}
    for i, n in enumerate(NAMES):
        ans = pack(n, data, curve)
        out.update({str(i) + "_" + k: x for k, x in ans.items()})
        print(
            n,
            ans["offset"],
            ans["arc_cover"].min(),
            ans["half_cover"].min(),
            flush=True,
        )
    np.savez_compressed("lines.npz", **out)


if __name__ == "__main__":
    collect()
    provenance()
