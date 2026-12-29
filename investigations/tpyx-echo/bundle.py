"""Re-extract compact evidence after hubble.py and muse.py. Never overwrite the reference."""

import csv
import warnings
import numpy as np
from matplotlib.path import Path as Polygon
from forecast import XY
from hubble import C, VISITS, FLASH
from velocity import obs, extract, benchmarks
from patches import S, build, phot, masks, calibrate, association, POLY
import flash

OFFSETS = np.array(
    [
        [0.0, 0.0],
        [0.2, 0],
        [-0.2, 0],
        [0, 0.2],
        [0, -0.2],
        [0.4, 0],
        [-0.4, 0],
        [0, 0.4],
        [0, -0.4],
    ]
)


def rotated(points, angle):
    a = np.radians(angle)
    return points @ np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])


def spectra(o, positions, l=0):
    def single(p):
        y, c = extract(o, p, line=l)
        return y if y is not None else np.full(80, np.nan)

    return np.array([single(p) for p in positions])


def polygon(o, images):
    cube, _, X, Y = o
    out = []
    for j, p in enumerate(masks()):
        x, y = p
        u = images[
            :, np.rint(y / S + 250).astype(int), np.rint(x / S + 250).astype(int)
        ]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            delta = np.nanmean(u[1:3] if j < 2 else u[3:6], axis=0) - np.nanmean(
                u[6:10], axis=0
            )
        weight = np.maximum(np.nan_to_num(delta), 0)
        xx, yy = p * (1 + 10.65 / 145)
        col = np.rint((xx - X[0, 0]) / (X[0, 1] - X[0, 0])).astype(int)
        row = np.rint((yy - Y[0, 0]) / (Y[1, 0] - Y[0, 0])).astype(int)
        v = cube[:, :, row, col]
        out.append([v.mean(axis=2), np.average(v, weights=weight, axis=2)])
    return np.array(out)


def gaia():
    import requests

    p = C / "gaiadr4z.csv"
    if not p.exists():
        q = (
            "SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,ruwe,"
            "phot_g_mean_mag,ipd_frac_multi_peak,tentative_parallax_bias,astrometric_excess_noise,bp_rp "
            "FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
            "CIRCLE('ICRS',136.17294,-32.37986,0.001))"
        )
        req = requests.get(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
            timeout=120,
        )
        req.raise_for_status()
        (row,) = csv.DictReader(req.text.splitlines())
        assert row["source_id"] == "5628258258606112768"
        p.write_bytes(req.content)
    with p.open() as stream:
        (row,) = csv.DictReader(stream)
    assert row["source_id"] == "5628258258606112768"
    return row


def package():
    images = build()
    out = dict(
        phot=np.array([phot(images, t) for t in range(0, 360, 5)]),
        association=association(images),
        implants=calibrate(images),
        flash=flash.build(),
    )
    # Keep continuum residual surface brightness, masked pixels and plate scale for figure/replay.
    # The two independent choices of echo epoch are stored separately.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        base = np.nanmean(images[6:10], axis=0)
        out["echo"] = np.float32(
            [np.nanmean(q, axis=0) - base for q in (images[1:3], images[3:6])]
        )
    for key in ("name", "mjd", "sha256"):
        out[key] = np.array(
            [np.load(C / f"stamp{k}.npz")[key].item() for k in VISITS + FLASH]
        )
    row = gaia()
    for key, item in row.items():
        out[key] = item if key == "source_id" else float(item)
    for k in range(3):
        o = obs(k)
        pos = XY * (1 + (10.45 if k == 2 else 10.65) / 145)

        def put(key, value):
            out[key + str(k)] = np.asarray(value)

        put("hash", np.load(C / f"spec{k}.npz")["hashes"])
        put("v", o[1])
        put("target", [spectra(o, pos, l) for l in range(3)])
        put("cover", [extract(o, p)[1] for p in pos])
        if k == 2:
            continue
        put("star", [extract(o, [0, 0], line=l)[0] for l in range(3)])
        put("wings", polygon(o, images))
        put("offset", [spectra(o, pos + d) for d in OFFSETS])
        put("ring", [spectra(o, rotated(pos, t)) for t in range(0, 360, 5)])
        put("ref", spectra(o, benchmarks()))
        put(
            "blank",
            [
                spectra(
                    o,
                    [
                        r * np.array([np.cos(t), np.sin(t)])
                        for t in np.linspace(0, 2 * np.pi, 96, endpoint=False)
                    ],
                )
                for r in [9, 20]
            ],
        )
        _, v, X, Y = o
        corner = (np.array(POLY[0]) - [1092, 929]) * [1, -1] / 31.5 * (1 + 10.65 / 145)
        sel = (
            Polygon(corner)
            .contains_points(np.c_[X.ravel(), Y.ravel()])
            .reshape(X.shape)
        )
        put("across", spectra(o, np.c_[X[sel], Y[sel]]))
        put(
            "ridges",
            spectra(o, np.array([[0, 5.6], [0, -5.3], [3.3, 0]]) * (1 + 10.65 / 145)),
        )
    np.savez_compressed(C / "extracted.npz", **out)


if __name__ == "__main__":
    package()
