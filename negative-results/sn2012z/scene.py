"""Joint fit of unresampled star images. Flux densities in observed nJy."""

import sys

import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates

# SN pin from 2013 F555W. McCully+14 Extended Data 1, S2 through S13.
ANCHOR = np.array([-0.563, -0.938])
SOURCES = np.array(
    [
        [0.39641, 14.9390],
        [0.40280, 14.9402],
        [0.39483, 14.8102],
        [0.38460, 15.0314],
        [0.41013, 14.9362],
        [0.37564, 15.0702],
        [0.41970, 14.8454],
        [0.37049, 14.6690],
        [0.36477, 15.0634],
        [0.39605, 15.4062],
        [0.37904, 14.5218],
        [0.37556, 14.4202],
        [0.36527, 14.5054],
    ]
)
STARS = (SOURCES - SOURCES[0]) * [300 * np.cos(np.deg2rad(15.387483)), -20]


def scale(f):
    # Electrons per nJy at each local pixel area, for a 10-pixel PSF normalization.
    acs = f.v["f"][0] == "j"
    nominal = 0.0495 if acs else 0.03962
    pam = (0.05 / nominal) ** 2 / abs(np.linalg.det(f.jac))
    ee = (
        {"F435W": 0.907, "F555W": 0.914, "F814W": 0.914}
        if acs
        else {"F555W": 0.91, "F814W": 0.89}
    )[f.v["band"].split("-")[-1]]
    return (
        f.v["exp"]
        * 2.99792458e-14
        / (f.v["photflam"] * f.h["PHOTPLAM"] ** 2)
        * ee
        / pam
    )


def box(f, center=ANCHOR, hw=12):
    c = f.here(np.atleast_2d(center))[0]
    x, y, d, ok = f.agg(c[None, :], hw)
    return np.stack([x[ok] - c[0], y[ok] - c[1], d[ok]], axis=1)


def export(late):
    from controls import at_site
    from register import GROUPS, C, aligned

    rows = []
    stamps = []
    donor = []
    psfs = []
    for band, roots in GROUPS.items():
        if band.startswith("2025") and not late:
            continue
        for r in roots:
            if r == "j9r78brbq":
                continue
            f = aligned(r)
            z = box(f)
            reg = np.load(C / (r + "-xy.npz"))
            j = f.jac + f.trans[1:]
            rows.append(
                dict(
                    **f.v,
                    offset=len(stamps),
                    count=len(z),
                    a=j[0, 0],
                    b=j[0, 1],
                    c=j[1, 0],
                    d=j[1, 1],
                    e_njy=scale(f),
                    ties=int(reg["n"]),
                    focus=int(reg["j"]),
                    dx=f.trans[0, 0],
                    dy=f.trans[0, 1],
                    rmsx=reg["rms"][0],
                    rmsy=reg["rms"][1],
                )
            )
            donor.extend(at_site(f, z))
            stamps.extend(z)
            psfs.append(f.kernel)
    psf = np.array(psfs)
    assert np.max(abs(psf)) < 0.3276
    np.savez_compressed(
        "scene.npz",
        k=np.rint(psf * 1e5).astype("i2"),
        data=np.asarray(stamps, dtype="f4"),
        donor=np.asarray(donor, dtype="f4"),
    )
    pd.DataFrame(rows).to_csv("exposures.csv", index=False, float_format="%.11g")


def load():
    frames = pd.read_csv("exposures.csv")
    with np.load("scene.npz") as d:
        psf = d["k"] * 1e-5
        stamps = d["data"].astype(float)
    return frames, psf, stamps


def components(row, k, stamps, stars=STARS):
    z = stamps[row.offset : row.offset + row.count]
    j = np.array([[row.a, row.b], [row.c, row.d]])
    pos = z[:, :2] @ np.linalg.inv(j)
    a = profiles(k, z[:, :2], stars @ j) * row.e_njy
    return pos, a, z[:, 2]


def profiles(k, p, stars):
    delta = p[:, None, :] - stars
    return map_coordinates(
        k, [50 + 4 * delta[:, :, 1], 50 + 4 * delta[:, :, 0]], prefilter=False
    )


def design(frames, psf, stamps, stars=STARS):
    return [components(r, psf[r.Index], stamps, stars) for r in frames.itertuples()]


def solve(comp, radius=10.0, nstar=11, plane=1, detail=False):
    # Profile a separate additive background per exposure by Schur complement.
    blocks = []
    for p, a, y in comp:
        q = (p * p).sum(axis=1) < radius**2
        p = p[q]
        a = a[q, :nstar]
        y = y[q]
        b = np.column_stack((np.ones(len(p)), p))[:, : 1 + 2 * plane]
        m = np.median(y)
        err = np.sqrt(np.maximum(m, 10.0) + 25)
        blocks.append([a, b, y, err, np.abs(y - m) < max(200.0, 18 * err)])
    for cut in (7.0, 5.0, 4.5, 4.5, 4.5):
        normal = np.zeros((nstar, nstar))
        rhs = np.zeros(nstar)
        cache = []
        for a, b, y, e, ok in blocks:
            w = ok / e**2
            proj = np.linalg.solve((b.T * w) @ b, b.T * w)
            az = a - b @ (proj @ a)
            normal += (az.T * w) @ az
            rhs += (az.T * w) @ y
            cache.append(proj)
        cov = np.linalg.pinv(normal, rtol=1e-9, hermitian=True)
        flux = cov @ rhs
        chi = 0
        dof = -nstar
        for block, proj in zip(blocks, cache, strict=True):
            a, b, y, _, ok = block
            model = a @ flux + b @ (proj @ (y - a @ flux))
            sig = np.sqrt(np.maximum(model, 10.0) + 25 + (0.035 * (a @ flux)) ** 2)
            res = (y - model) / sig
            chi += np.sum(res[ok] ** 2)
            dof += ok.sum() - b.shape[1]
            block[3:] = sig, np.abs(res) < cut
    if detail:
        return blocks, chi, dof
    return flux, np.sqrt(cov.diagonal()) * max(1, np.sqrt(chi / dof)), chi, dof


def benchmark():
    frames, k, z = load()
    for label, g in frames.groupby("band"):
        c = design(g, k, z)
        fl, err, chi, dof = solve(c)
        print(
            label,
            len(g),
            f"{fl[0]:.2f} +/- {err[0]:.2f}",
            "AB",
            round(31.4 - 2.5 * np.log10(max(0.01, fl[0])), 3),
            "others",
            fl[1:5].round(1),
            round(chi / dof, 2),
        )


if __name__ == "__main__":
    if "--export" in sys.argv:
        export("--late" in sys.argv)
    benchmark()
