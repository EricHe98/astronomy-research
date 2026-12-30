"""Retrospective cross-instrument check using two independent XMM/MOS pointings."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from scipy.ndimage import map_coordinates, gaussian_filter
from profiles import CACHE, u, v, project, stack, strip, offset, brightness, measure
import requests

MOS = [(i, j) for i in ["0722600101", "0740880201"] for j in (1, 2)]


def files(i, j):
    return [CACHE / f"P{i}M{j}S00{j}{q}.FTZ" for q in ("MIEVLI0000", "EXPMAP4000")]


def fetch(pair):
    i, j = pair
    for f in files(i, j):
        if f.is_file():
            continue
        r = requests.get(
            f"https://heasarc.gsfc.nasa.gov/FTP/xmm/data/rev0/{i}/PPS/{f.name}",
            timeout=120,
        )
        r.raise_for_status()
        tmp = f.with_suffix(".tmp")
        tmp.write_bytes(r.content)
        with fits.open(tmp) as a:
            assert a[0].header["OBS_ID"] == i and a[0].header["INSTRUME"] == f"EMOS{j}"
        tmp.replace(f)


def mos(i, j, screen=True):
    event, exp = files(i, j)
    with fits.open(event) as a:
        h = a["EVENTS"].header
        d = a["EVENTS"].data
        assert (
            h["OBS_ID"] == i
            and h["INSTRUME"] == f"EMOS{j}"
            and h["SUBMODE"] == "PrimeFullWindow"
        )
        good = (
            (d["FLAG"] == 0)
            & (d["PATTERN"] <= 12)
            & (d["PI"] >= 1000)
            & (d["PI"] < 7000)
        )
        # EPIC event files include soft proton flares. Screen on hard singles,
        # entirely outside the source band, in complete 100 s blocks.
        seconds = h["TSTOP"] - h["TSTART"]
        if screen:
            high = (
                (d["PI"] > 10000)
                & (d["PI"] < 12000)
                & (d["PATTERN"] == 0)
                & (d["FLAG"] == 0)
            )
            k = np.floor((d["TIME"] - h["TSTART"]) / 100).astype(int)
            nb = int(seconds // 100)
            ok = (k >= 0) & (k < nb)
            accepted = np.bincount(k[ok & high], minlength=nb) <= 20
            good &= ok & accepted[np.clip(k, 0, nb - 1)]
            seconds = accepted.sum() * 100
        w = WCS(naxis=2)
        for attr, base in [
            ("crval", "TCRVL"),
            ("cdelt", "TCDLT"),
            ("crpix", "TCRPX"),
            ("ctype", "TCTYP"),
        ]:
            setattr(w.wcs, attr, [h[base + str(k)] for k in (6, 7)])
        sky = WCS(naxis=2)
        sky.wcs.ctype = w.wcs.ctype
        sky.wcs.crpix = [0, 0]
        sky.wcs.cdelt = [1 / 3600, 1 / 3600]
        sky.wcs.crval = [165.4375, -61.0277]
        pos = np.stack(
            sky.all_world2pix(*w.all_pix2world(d["X"][good], d["Y"][good], 1), 1), -1
        )
        # Fit only the unresolved core. The trailing wind complicates a wide centroid.
        edges = np.arange(-19.75, 20.26, 0.5)
        core = np.histogram2d(*pos.T, bins=[edges, edges])[0]
        z = gaussian_filter(core, 4.0)
        c = edges[np.array(np.unravel_index(z.argmax(), z.shape))] + 0.25
        assert np.linalg.norm(c) < 8
        hist = np.histogram2d(*project(pos - c).T, bins=[u, v])[0]
        date = Time(h["DATE-OBS"]).mjd + h["ONTIME"] / 172800
    with fits.open(exp) as a:
        img = a[0]
        xy = (
            project(
                np.stack(
                    np.meshgrid(u[:-1] + 0.5, v[:-1] + 0.5, indexing="ij"), axis=-1
                )
            )
            + c
        )
        # The orthogonal PA transform is its own inverse.
        pix = WCS(img.header, naxis=2).all_world2pix(
            *sky.all_pix2world(*np.moveaxis(xy, -1, 0), 1), 0
        )
        time = map_coordinates(img.data, pix[::-1], order=1)
    n, e = strip(hist[..., None], time, rad=1.5)
    return n, e * seconds, np.r_[date, c, good.sum(), seconds]


def compare(data, late):
    n, t, m = map(np.array, zip(*data))
    x, y = strip(*stack(late), rad=1.5)
    n = np.array([n.sum(axis=0), x])
    e = np.array([t.sum(axis=0) / sum(vv.max() for vv in t), y])

    # Smooth both, with an extra MOS-like core convolution on the sharper image.
    def delta(a, b):
        return offset(a, gaussian_filter(b, sigma=3.0, axes=(-1,)), width=4.0)

    a, b = brightness(n, e)
    trial = np.random.default_rng(311).poisson(n[:, None], size=(2, 512, *n.shape[1:]))
    l, r = brightness(trial, e[:, None])
    return delta(a, b), delta(l, r).std(axis=0), e[0, :, 30:-30].mean(axis=1)


if __name__ == "__main__":
    with ThreadPoolExecutor(3) as t:
        list(t.map(fetch, MOS))
