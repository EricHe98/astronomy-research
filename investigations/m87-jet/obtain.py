"""Read public north-up Hubble mosaics from MAST. Keep the observing stages separate."""

import hashlib
import io
import time
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter, map_coordinates, maximum_filter

C = Path("../../data/cache")
CORE = [187.705930, 12.39112]
ROT = np.deg2rad(20.0)
ROTATE = np.array([[np.cos(ROT), np.sin(ROT)], [-np.sin(ROT), np.cos(ROT)]])


def section(uri):
    """Fetch only SCI rows near M87. Check every inclusive byte range."""
    import requests

    def byte_range(start, size):
        p = C / (uri.split("/")[-1] + f".{start}-{size}")
        if not p.exists():
            for attempt in range(4):
                try:
                    r = requests.get(
                        "https://mast.stsci.edu/api/v0.1/Download/file/",
                        params={"uri": uri},
                        headers={"Range": f"bytes={start}-{start + size - 1}"},
                        timeout=(20, 120),
                    )
                    r.raise_for_status()
                    if (
                        r.status_code != 206
                        or not r.headers["Content-Range"].startswith(
                            f"bytes {start}-{start + size - 1}/"
                        )
                        or len(r.content) != size
                    ):
                        raise ValueError("Wrong FITS byte range")
                    p.write_bytes(r.content)
                    break
                except (requests.RequestException, ValueError):
                    if attempt == 3:
                        raise
                    time.sleep(3 + attempt * 4)
        assert p.stat().st_size == size
        return p.read_bytes()

    C.mkdir(parents=True, exist_ok=True)
    path = C / uri.split("/")[-1]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(
            path if path.exists() else io.BytesIO(byte_range(0, 288000))
        ) as hd:
            header = hd["SCI"].header
            start = hd["SCI"].fileinfo()["datLoc"]
            assert hd[0].header["TELESCOP"] == "HST" and header["BITPIX"] == -32
            wcs = WCS(header)
            scale = wcs.pixel_scale_matrix[1, 1] * 3600
            np.testing.assert_allclose(
                3600 * wcs.pixel_scale_matrix, np.diag([-scale, scale]), atol=1e-6
            )
            assert 0.025 < scale < 0.06
            px, py = wcs.all_world2pix([CORE], 0)[0]
            nr, nc = header["NAXIS2"], header["NAXIS1"]
            r = round(34 / scale)
            cy, cx = np.rint([py, px]).astype(int)
            ly, hy = max(0, cy - r), min(nr, cy + r + 1)
            lx, hx = max(0, cx - r), min(nc, cx + r + 1)
            assert hy > ly and hx > lx
            if path.exists():
                data = hd["SCI"].data[ly:hy, lx:hx]
            else:
                block = byte_range(start + 4 * nc * ly, (hy - ly) * nc * 4)
                data = np.frombuffer(block, ">f4").reshape(-1, nc)[:, lx:hx]
            digest = hashlib.sha256(data.astype(">f4").tobytes()).hexdigest()
            return data.astype(float), np.array([px - lx, py - ly]), scale, digest


def positions(img, origin, pix):
    """Fit compact peaks with iterated local tapered centroids. Return jet coordinates."""
    img = np.nan_to_num(img)
    sm = gaussian_filter(img, 0.042 / pix)
    y, x = np.indices(img.shape)
    r = np.hypot(x - origin[0], y - origin[1]) * pix
    iy, ix = np.unravel_index(np.where(r < 1.7, sm, -np.inf).argmax(), r.shape)
    # During the HST-1 flare the brightest peak can be downstream of the nucleus.
    # The second peak must lie upstream by the historical HST-1 separation.
    ahead = ROTATE @ np.array([x.ravel() - ix, y.ravel() - iy]) * pix
    mask = ((ahead[0] > -1.08) & (ahead[0] < -0.70) & (abs(ahead[1]) < 0.17)).reshape(
        img.shape
    )
    candidate = np.argmax(np.where(mask, sm, -np.inf))
    if (
        sm.flat[candidate] > 0.25 * sm[iy, ix]
        and maximum_filter(sm, size=5).flat[candidate] == sm.flat[candidate]
    ):
        iy, ix = np.unravel_index(candidate, sm.shape)
    center = np.array([ix, iy])
    # Exclude the entire jet and all pixels within 2 arcsec of the nucleus.
    xx, yy = (ROTATE @ (np.array([x.ravel() - ix, y.ravel() - iy]) * pix)).reshape(
        2, *img.shape
    )
    hp = sm - gaussian_filter(img, 0.19 / pix)
    good = (np.abs(yy) > 1.7) | (xx < -2) | (xx > 23)
    good &= (np.hypot(xx, yy) > 2) & (np.hypot(xx, yy) < 31)
    sd = 1.4826 * np.median(abs(hp[good & (img != 0)]))
    peak = (maximum_filter(hp, 2 * int(0.16 / pix) + 1) == hp) & good & (hp > 3 * sd)
    iy, ix = np.where(peak)
    idx = np.argsort(-hp[iy, ix])[:750]
    # Each cluster is measured relative to its local sky and represented once.
    ys, xs = np.mgrid[-8:9, -8:9]
    cand = []
    for a, b in zip(ix[idx], iy[idx], strict=True):
        im = img[b - 8 : b + 9, a - 8 : a + 9]
        if im.shape != (17, 17) or (im == 0).mean() > 0.15:
            continue
        filt = hp[b - 8 : b + 9, a - 8 : a + 9]
        z = filt - np.median(filt[(xs**2 + ys**2) > 36])
        cx = cy = 0
        for _ in range(10):
            rr = (xs - cx) ** 2 + (ys - cy) ** 2
            f = np.maximum(z, 0) * np.exp(-0.5 * rr * (pix / 0.068) ** 2)
            if f.sum() <= 0:
                break
            cx = np.sum(f * xs) / f.sum()
            cy = np.sum(f * ys) / f.sum()
        if f.sum() <= 0 or np.hypot(cx, cy) * pix > 0.1:
            continue
        X, Y = ROTATE @ ((np.array([a + cx, b + cy]) - center) * pix)
        cand.append([X, Y, hp[b, a] / sd, pix * np.sqrt((rr * f).sum() / f.sum())])
    # Fit nucleus from the light above a local annular background. Diagnostic only.
    x0, y0 = center
    q = img[y0 - 8 : y0 + 9, x0 - 8 : x0 + 9]
    g = np.maximum(q - np.median(q[(xs**2 + ys**2) > 36]), 0)
    g *= np.exp(-0.5 * (xs * xs + ys * ys) * (pix / 0.12) ** 2)
    shift = ROTATE @ (np.array([(g * xs).sum(), (g * ys).sum()]) * pix / g.sum())
    return center, np.array(cand), shift


def measure(uri):
    version = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()[:8]
    p = C / (uri.split("/")[-1] + "." + version + ".roi.npz")
    if p.exists():
        return p
    img, origin, pix, digest = section(uri)
    center, cat, nuc = positions(img, origin, pix)
    # Put each visit on a 25 mas grid. Registration is a separate operation.
    y, x = np.mgrid[-112:113, -52:521] * 0.025
    xy = ROTATE.T @ np.stack([x.ravel(), y.ravel()]) / pix + center[:, None]
    roi = map_coordinates(np.nan_to_num(img), xy[::-1], order=3, cval=np.nan).reshape(
        y.shape
    )
    invalid = maximum_filter(~np.isfinite(img) | (img == 0), size=5)
    roi[map_coordinates(invalid, xy[::-1], order=0, cval=True).reshape(y.shape)] = (
        np.nan
    )
    np.savez_compressed(
        p, roi=roi.astype("f4"), cat=cat, nuc=nuc, pix=pix, digest=digest
    )
    print(p.name, len(cat), np.round(nuc, 3), np.isfinite(roi).mean(), flush=True)
    return p
