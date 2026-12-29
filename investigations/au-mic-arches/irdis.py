"""Differential imaging of IRDIS archive cubes at the fixed Hubble disk PA."""

import io
import os
import subprocess
from functools import partial

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter, map_coordinates, median_filter

from obtain import name, order
from stis import U, V, basis


def first_frame(i):
    path = name(i)
    if not path.exists():
        path = path.with_suffix(".prefix")
    with path.open("rb") as f:
        compressed = f.read(9400000)
    cmd = (["wsl.exe", "-d", "Ubuntu-20.04", "--exec"] if os.name == "nt" else []) + [
        "gzip",
        "-dc",
    ]
    # A truncated .Z stream may exit nonzero. The hashed prefix must contain a full plane below.
    p = subprocess.run(cmd, input=compressed, capture_output=True, check=False)
    data = io.BytesIO(p.stdout)
    h = fits.Header.fromfile(data)
    assert (h["NAXIS1"], h["NAXIS2"], h["BITPIX"], h["ESO INS4 DROT2 MODE"]) == (
        2048,
        1024,
        -32,
        "ELEV",
    )
    a = (
        np.frombuffer(p.stdout, dtype=">f4", count=2048 * 1024, offset=data.tell())
        .reshape(1024, 2048)
        .astype(np.float32)
    )
    start, end = h["ESO TEL PARANG START"], h["ESO TEL PARANG END"]
    offset = ((end - start) + 180) % 360 - 180
    angle = start + offset * 0.5 / h["NAXIS3"] + 135.99 - 1.75
    assert np.isfinite(a).all() and len(p.stdout) >= data.tell() + a.nbytes
    return a, angle, h


def prepare(i, central=False):
    return prepare_frame(*first_frame(i), central=central)


def prepare_frame(im, angle, h, central):
    off = [h["ESO INS1 DITH POSX"], h["ESO INS1 DITH POSY"]]
    parts, ctr = [], []
    for d in np.hsplit(im, 2):
        y, x = np.where(d > 16000)
        if central:
            # Restrict to the stellar core region so isolated hot pixels elsewhere cannot dominate.
            near = (abs(x - 490) < 55) & (abs(y - 510) < 55)
            x, y = x[near], y[near]
        ctr.append([np.median(x), np.median(y)] if len(x) >= 15 else [np.nan, np.nan])
        small = d[130:890, 108:868]
        parts.append(gaussian_filter(median_filter(small, 3), 1.0))
    return np.array(parts), np.array(ctr) - [108, 130], off, angle


def raw(y, items=None, central=False):
    if items is None:
        items = order(y)
    images, centers, offsets, angles = map(
        np.array, zip(*map(partial(prepare, central=central), items))
    )
    return assemble(y, items, central, images, centers, offsets, angles)


def assemble(y, items, central, images, centers, offsets, angles):
    valid = np.isfinite(centers[:, :, 0]).sum(axis=0)
    assert min(valid) > len(items) / 2, (y, valid)
    ctr = np.nanmedian(centers - offsets[:, None, :], axis=0)
    mad = np.nanmedian(np.abs(centers - offsets[:, None, :] - ctr), axis=0)
    print(
        y,
        len(items),
        ctr.flatten(),
        np.round(angles[[0, -1]], 1),
        "center valid/MAD",
        valid,
        mad.flatten(),
        flush=True,
    )
    if central:
        assert mad.max() <= 3, y
    # Input angles rotate sky to detector. The reference center is common up to measured dithers.
    data = []
    for im, off in zip(images, offsets):
        pair = []
        for d, (x, yc) in zip(im, np.rint(ctr + off).astype(int)):
            b = d[yc - 348 : yc + 349, x - 348 : x + 349]
            pair.append(b)
        data.append(pair)
    return np.array(data), angles, items


def process(data, angles, filt=16, exclusion=17, rotate=0):
    # Stellar halo filtering on detector, subtract a median of other orientations.
    stack = data - gaussian_filter(data, (0, 0, filt, filt))
    samples = []
    for k, angle in enumerate(angles):
        X, Y = basis(angle + rotate)
        co = np.array(
            [
                348 + (Y[0] * U + Y[1] * V) / (0.01225 * 1.0062),
                348 + (X[0] * U + X[1] * V) / 0.01225,
            ]
        )
        others = np.abs((angles - angle + 90) % 180 - 90) > exclusion
        assert others.sum() >= 1
        pair = []
        for j in range(2):
            pix = map_coordinates(stack[k, j], co, order=1)
            ref = np.median(
                [map_coordinates(d, co, order=1) for d in stack[others, j]], axis=0
            )
            pair.append(pix - ref)
        samples.append(pair)
    return np.array(samples)


def implant(data, angles, t, height=0.070, width=0.14, scale=1.0, shade=0):
    # Perturb the local disk at two opposing positions before ADI.
    # Dimming central surface separates a warp from a new bright clump.
    X, Y = np.meshgrid(
        np.arange(-348, 349) * 0.01225, np.arange(-348, 349) * 0.01225 * 1.0062
    )
    out = data.copy()
    for i, ang in enumerate(angles):
        a, b = basis(ang)
        x = X * a[0] + Y * b[0]
        w = X * a[1] + Y * b[1]
        inside = (abs(abs(x) - t) < 0.75) & (abs(w) < 0.6)
        x = x[inside]
        w = w[inside]
        h = height * np.exp(
            -0.5 * ((abs(x) - t) / np.where(abs(x) < t, width * 0.8, width * 1.2)) ** 2
        )
        v = w - shade
        # Raw disk peak set from the recovered ridge, allowing for high-pass loss.
        amp = scale * 32.0 * (2.0 / t) ** 1.5 * np.where(x > 0, 1.0, 1.3)
        bump = amp * (
            np.exp(-0.5 * ((v - h) / 0.095) ** 2) - np.exp(-0.5 * (v / 0.095) ** 2)
        )
        for im in out[i]:
            im[inside] += bump
    return out


def all_planes(row):
    """Decompress once and rotate each integration at its own mid-angle."""
    i = row["product"]
    path = name(i)
    cube = subprocess.run(
        ["gzip", "-dc", path], stdout=subprocess.PIPE, check=True
    ).stdout
    with fits.HDUList.fromstring(cube) as hd:
        h, pixels = hd[0].header, hd[0].data
        assert (h["ESO INS4 DROT2 MODE"], h["ESO DET NDIT"], h["EXPTIME"]) == (
            "ELEV",
            11,
            16.0,
        ), i
        assert pixels.shape == (11, 1024, 2048) and np.isfinite(pixels).all()
        start, end = h["ESO TEL PARANG START"], h["ESO TEL PARANG END"]
        offset = (end - start + 180) % 360 - 180
        for j, plane in enumerate(pixels):
            angle = start + offset * (j + 0.5) / len(pixels) + 135.99 - 1.75
            yield prepare_frame(plane.astype(np.float32), angle, h, central=True)


def nightly(y, rows):
    """Use bounded RAM. One on-disk array per DIT index across the night."""
    import tempfile
    from pathlib import Path

    with tempfile.TemporaryDirectory() as tmp:
        n = len(rows)
        items = [q["product"] for q in rows]
        images = [
            np.memmap(Path(tmp) / str(j), dtype="f4", mode="w+", shape=(n, 2, 760, 760))
            for j in range(11)
        ]
        centers, offsets, angles = (
            np.empty((11, n, 2, 2)),
            np.empty((11, n, 2)),
            np.empty((11, n)),
        )
        for k, row in enumerate(rows):
            for j, (pix, c, o, angle) in enumerate(all_planes(row)):
                images[j][k], centers[j, k], offsets[j, k], angles[j, k] = (
                    pix,
                    c,
                    o,
                    angle,
                )
        for j in range(11):
            data, theta, _ = assemble(
                y, items, True, images[j], centers[j], offsets[j], angles[j]
            )
            yield data, theta
