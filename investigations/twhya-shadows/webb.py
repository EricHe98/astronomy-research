"""Independent profile reduction from Lin et al.'s published NIRCam images."""

import hashlib
import json
from pathlib import Path

import numpy as np

from stis import DIST, PA, RINGS

BANDS = ["F200W", "F444W"]
ALL = ["F200W", "F356W", "F444W"]
CACHE = Path("../../data/cache")
ZEN = "https://zenodo.org/api/records/21522601/files/dreamjade/twhya-v0.3.0.zip/content"


def annuli(filt):
    from astropy.io import fits

    CACHE.mkdir(parents=True, exist_ok=True)
    p = CACHE / (filt + ".fits")
    if not p.exists():
        import zipfile

        import requests

        z = CACHE / "lin-v0.3.0.zip"
        if not z.exists():
            r = requests.get(ZEN, timeout=(20, 180))
            r.raise_for_status()
            assert len(r.content) == 241319926
            assert (
                hashlib.md5(r.content, usedforsecurity=False).hexdigest()
                == "2280d1d67b1cc0fc7d1ec6ccc3cb192d"
            )
            z.write_bytes(r.content)
        with zipfile.ZipFile(z) as f:
            p.write_bytes(f.read("dreamjade-twhya-c6ad9d1/source/" + p.name))
    with fits.open(p) as f:
        assert f[0].data.shape == (650, 650, 2)
        a = f[0].data[:, :, 1]  # Figure 9 plane, before deconvolution
        step = f[0].header["PIXSCALE"]
        y, x = np.indices(a.shape) - 324.5
        angle = np.rad2deg(np.arctan2(-x, y)) % 360
        r = np.hypot(x, y)
        out = {}
        for rho in RINGS:
            mask = abs(r - rho / DIST / step) <= 1.5
            # Use a finite ring of only the angles and brightness samples.
            out[filt + str(rho)] = np.stack([angle[mask], a[mask]])
        if filt == "F356W":
            # Keep both planes around both annuli to test center sensitivity.
            out["F356Wcut"] = f[0].data[282:368, 282:368, :].copy()
        return out, {
            "sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
            "pixscale": step,
        }


def run(check=False):
    data = {}
    meta = {}
    for f in ALL:
        out, meta[f] = annuli(f)
        data.update(out)
    if check:
        with np.load("webb.npz") as prior:
            assert set(prior.files) == set(data) | {"meta"}
            assert json.loads(prior["meta"].item()) == meta
            for k, value in data.items():
                np.testing.assert_allclose(prior[k], value, atol=1e-10, rtol=0)
        print("All three NIRCam maps, input hashes and all annular samples agree.")
        return
    np.savez_compressed("webb.npz", **data, meta=json.dumps(meta))


def profile(filt, rho):
    with np.load("webb.npz") as f:
        angle, flux = f[filt + str(rho)]
    order = angle.argsort()
    x = angle[order]
    # Match the beam-sized circular window in Lin et al., Figure 9.
    windows = flux[order][
        (np.arange(len(order))[:, None] + np.arange(-22, 23)) % len(order)
    ]
    a = np.nanmean(windows, axis=1)
    a /= np.nanmean(a)
    extrema = x[[np.nanargmin(a), np.nanargmax(a)]]
    v = np.array([np.nanmean(a[(x >= t - 2.5) & (x < t + 2.5)]) for t in PA])
    return v / v.mean(), extrema


def middle():
    from compare import harmonic
    from measure import metric

    with np.load("webb.npz") as z:
        cut = z["F356Wcut"]
        step = json.loads(z["meta"].item())["F356W"]["pixscale"]
    for rho in RINGS:
        out = []
        for plane in [1, 0]:
            for smoothed in [True, False]:
                for dx, dy in [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)]:
                    y, x = np.indices(cut.shape[:2]) - 42.5
                    x -= dx
                    y -= dy
                    ring = abs(np.hypot(x, y) - rho / DIST / step) <= 1.5
                    phi = np.degrees(np.arctan2(-x[ring], y[ring])) % 360
                    order = np.argsort(phi)
                    flux = cut[:, :, plane][ring][order]
                    phi = phi[order]
                    if smoothed:
                        w = (np.arange(len(order))[:, None] + np.arange(-22, 23)) % len(
                            order
                        )
                        flux = np.nanmean(flux[w], axis=1)
                    func = np.nanmean if smoothed else np.nanmedian
                    v = np.array([func(flux[phi // 5 == j]) for j in range(72)])
                    v = v / np.nanmean(v)
                    if not out:
                        np.testing.assert_allclose(
                            v, profile("F356W", rho)[0], atol=1e-6
                        )
                    out.append(np.r_[metric(v)[:4], harmonic(v)])
        z = np.array(out)
        print(
            "3.56 um",
            rho,
            "nominal, deconvolved, variant extremes",
            z[[0, 10]],
            z.min(0),
            z.max(0),
        )
        good = (
            (z[:, 2] > 1)
            & (z[:, 2] > z[:, 0])
            & (z[:, 3] > 0)
            & (z[:, 4] >= 205)
            & (z[:, 4] <= 265)
        )
        assert good.sum() == (9 if rho == 88 else 6)
        if rho == 88:
            np.testing.assert_allclose(
                z[0, :5], [0.8804, 0.9949, 1.1589, 0.1965, 227.007], atol=0.002
            )
            assert np.all((z[:, 2] > 1) & (z[:, 2] > z[:, 0]) & (z[:, 3] > 0))


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("--check", action="store_true")
    run(p.parse_args().check)
