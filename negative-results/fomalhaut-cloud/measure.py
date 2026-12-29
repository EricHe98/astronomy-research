"""Full image-to-score replay. Coordinates are tangent-plane east and north."""

import hashlib
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from motion import T0, TH, TW, predictions
from score import (
    EVEN,
    ODD,
    PRED,
    STAR,
    center,
    controls,
    field,
    norm,
    reduce,
    sites,
    stamp,
    trials,
)
from stis import TRAIN, A, B, C, R, S, frame, mat
from webb import BANDS, POS, STEP, J, filt, mosaic, name, sample, testweb, xygrid

LATE = [102, 103, 104, 108, 109]
END = np.array([-9.621, 8.720])
VIS = ODD + EVEN


def later(points=None, psf=None):
    # Each subarray position sees a different static PSF. Build two disjoint reference libraries.
    return np.concatenate(
        [reduce(g, g, points, psf) for g in [[102, 103, 104], [108, 109]]]
    )


def separate():
    return np.concatenate([reduce(g, TRAIN[i::2]) for i, g in enumerate([ODD, EVEN])])


def locations():
    # Retrospective. PR 73 measured the same GO-9079 photons on the native detector.
    # Propagate their rounded July estimate from the published 2023 position.
    july = np.array([-9.595, 8.616])
    august = A + (july - A) * (TH - T0) / (TW - T0)
    return np.array([A, PRED, predictions(TH)["circular"], august])


def paired_controls(stack):
    """Same sky translations of every path in both disjoint halves."""
    tracks = locations()
    offset = controls() - S * np.rint(PRED / S)
    # Keep the entire old-to-new footprint away from the source.
    offset = np.vstack([np.zeros(2), offset[np.linalg.norm(offset, axis=1) > 0.75]])
    blocks = []
    for half in np.split(stack, 2):
        samples = []
        for pos in tracks:
            row = trials(half, pos + offset)
            samples.append(np.where(row[:, :, -1].all(1), norm(row)[:, 0, 0], np.nan))
        blocks.append(np.asarray(samples).T)
    return np.column_stack([offset, *blocks]).astype("f")


def test(d, src):
    ctl = controls()
    ctl = ctl[np.linalg.norm(ctl - src, axis=1) > 0.36]
    rows = trials(d, np.vstack([src, ctl]))
    return np.c_[
        np.vstack([src, ctl]), norm(rows).reshape(-1, 4), rows[:, :, -1].all(1)
    ].astype("f")


def savecut(d, src):
    x, y = np.rint(R + src / S).astype(int)
    return d[:, y - 39 : y + 40, x - 39 : x + 40].astype("f")


def injected(z, fun, psf):
    a = trials(z, sites())
    sim = fun(sites(), psf)
    b = trials(sim, sites())
    ok = b[:, :, -1].all(1) & a[:, :, -1].all(1)
    positions = np.full_like(sites(), np.nan)
    for j in np.flatnonzero(ok):
        pos = sites()[j]
        x, y = np.rint(R + pos / S).astype(int)
        small = sim[:, y - 20 : y + 21, x - 20 : x + 21]
        delta = S * (np.array([x, y]) - 20 - R)
        positions[j] = center(small, pos - delta - R * S) + delta + R * S
    return np.c_[
        sites(),
        ok,
        b[:, 0, 0] - a[:, 0, 0],
        norm(b)[:, 0, 0],
        norm(b)[:, :, 1].max(axis=1),
        positions - sites(),
    ]


def hubble(out):
    years = [
        (
            "train",
            A,
            lambda: reduce(TRAIN, TRAIN),
            lambda p, f: reduce(TRAIN, TRAIN, p, f),
        ),
        (
            "one",
            B,
            lambda: reduce([33], TRAIN),
            lambda p, f: reduce([33], TRAIN, p, f),
        ),
        (
            "all",
            PRED,
            lambda: reduce(VIS, TRAIN),
            lambda p, f: reduce(VIS, TRAIN, p, f),
        ),
        ("late", END, later, later),
    ]
    psf = stamp()
    out["profile"] = psf
    out["meta"] = np.vstack([frame(v)[0] for v in TRAIN + [33] + VIS + LATE])
    out["field"] = np.array(
        [
            field(v, STAR if v != 33 else np.array([5.1, -13.08]))[0]
            for v in TRAIN + [33]
        ]
    )
    for key, src, fun, inject in years:
        d = fun()
        out[key] = savecut(d, src)
        out[key + "_test"] = test(d, src)
        print(key, out[key + "_test"][0], flush=True)
        if key == "all":
            extras(out, d)
            out["odd_test"] = test(d[:3], src)
            out["even_test"] = test(d[3:], src)
            out["rivals"] = trials(d, np.array(list(predictions(TH).values())))
            out["detector"] = np.stack([mat(frame(v)[0][0, 1]) @ src / S for v in VIS])
        for w in [0.0, 1.3] if key in ("train", "all") else [0.0]:
            k = key + ("_broad" if w else "_compact")
            out[k] = injected(d, inject, ndi.gaussian_filter(psf, w) * 0.84)
            m = out[k]
            m = m[m[:, 2] == 1]
            print(
                k,
                len(m),
                np.sum(m[:, 4] >= 4),
                np.round(np.median(m[:, 3]), 4),
                np.round(np.std(m[:, 6:], 0), 4),
                flush=True,
            )
    for key, fun in [
        ("valid", lambda: reduce(VIS, TRAIN, strict=True)),
        ("sep", separate),
        ("internal", lambda: reduce(VIS, VIS)),
        ("clipped", lambda: reduce(VIS, TRAIN, stat="clipped")),
        ("small", lambda: reduce(VIS, TRAIN, width=3)),
        ("large", lambda: reduce(VIS, TRAIN, width=6)),
    ]:
        d = fun()
        out[key] = savecut(d, PRED)
        if key in ("internal", "sep", "valid"):
            out[key + "_test"] = test(d, PRED)
        if key == "sep":
            out["paired"] = paired_controls(d)
            out["split1_test"] = test(d[:3], PRED)
            out["split2_test"] = test(d[3:], PRED)


def web_response(b, info, extra=0.0):
    # 1 microJy Airy source from 6.5 m unobscured aperture, sampled on detector grid, broadened for jitter/resampling.
    from scipy.special import j1

    wl = float(b[1:4]) / 100
    res = []
    yi, xi = np.mgrid[-6:6, -6:6]
    fine = (xygrid(xi, yi) + 0.5) / 12
    j, i = np.mgrid[-22:23, -22:23]
    for row in info:
        c = row[1:3]
        mat = row[-4:].reshape(2, 2)
        sc = np.linalg.norm(mat[0])
        q = c + np.linalg.solve(mat, POS)
        diff = xygrid(i, j) + (np.rint(q) - q)
        alpha = (
            np.linalg.norm(diff[:, :, None, None, :] + fine, axis=-1)
            * sc
            * np.pi
            * 6.5
            / (wl * 0.206265)
        )
        image = np.mean((2 * j1(alpha) / alpha) ** 2, axis=(2, 3))
        image = ndi.gaussian_filter(image / image.sum(), np.hypot(0.35, extra / sc))
        place = J + POS / STEP
        coords = (
            (xygrid(i, j) + np.rint(place) - place) * STEP @ np.linalg.inv(mat).T
            + (q - np.rint(q))
            + 22
        )
        shift = sample(image, coords) * (STEP / sc) ** 2
        flat = shift - filt(shift, 4)
        res.append(
            [
                sample(filt(flat, s), np.array([22 + place - np.rint(place)]))[0]
                for s in (1, 2)
            ]
        )
    return np.mean(res, axis=0)


def webb(out):
    for b in BANDS:
        im, reg = mosaic(b)
        if b == "f090w":
            out["web_rivals"] = np.stack(
                [testweb(im[1], p)[0] for p in predictions(60869.12).values()]
            )
        out[b + "_reg"] = reg
        out[b + "_resp"] = np.stack([web_response(b, reg, w) for w in [0, 0.05]])
        for key, stack in zip(["high", "roll"], im):
            row, n = testweb(stack)
            out[b + key] = row
            out[b + key + "_ranks"] = np.array(
                [
                    len(n),
                    (n[:, 0, 0] >= row[0, 0]).sum(),
                    (n[:, :, 1].max(1) >= row[:, 1].max()).sum(),
                ]
            )
            if b == "f090w":
                out["f090w" + key + "_controls"] = n[:, :, :2].astype("f")
        y, x = np.rint(J + POS[::-1] / STEP).astype(int)
        out[b + "_stamps"] = im[:, :, y - 51 : y + 52, x - 51 : x + 52].astype("f")
        print(
            b,
            out[b + "roll"][:, 0],
            out[b + "roll"][:, 3] * 3 / out[b + "_resp"][0],
            flush=True,
        )


def extras(out, d):
    # Retrospective control for the difference in sampling phase between the frozen grid and the forecast.
    points = controls() + PRED - S * np.rint(PRED / S)
    points = points[np.linalg.norm(points - PRED, axis=1) > 0.36]
    a = trials(d, points)
    out["matched"] = norm(a[a[:, :, -1].all(1)]).astype("f")
    # Check all DQ masks at the measured peak, before resampling.
    from astropy.io import fits

    flags = []
    pos = center(d, PRED)
    for v in VIS:
        for path in sorted(C.glob(f"oeyw{v}*_sx2.fits")):
            with fits.open(path) as f:
                h = f[1].header
                m = frame(v)[0]
                xy = m[np.argmin(abs(m[:, 2] - h["EXPSTART"])), 4:6]
                x, y = np.rint(xy + mat(h["ORIENTAT"]) @ pos / S).astype(int)
                box = f["DQ"].data[y - 3 : y + 4, x - 3 : x + 4]
                flags.append(
                    [v, x, y, box[3, 3], (box == 16).sum(), (box & ~16 != 0).sum()]
                )
    out["flags"] = np.array(flags)


def provenance():
    files = (
        sorted(C.glob("oeyw*_sx2.fits"))
        + sorted(C.glob("of9a*_sx2.fits"))
        + [C / (name(v, b) + ".dat") for b in BANDS for v in BANDS[b]]
    )
    assert len(files) == 159
    import io

    with io.StringIO() as f:
        f.write("product,range,sha256\n")
        for p in files:
            source = p.name.removesuffix(".dat")
            byte_range = "full"
            if p.suffix == ".dat":
                from webb import read, wcs

                header = (C / (source + ".head")).read_bytes()
                f.write(f"{source},0-115199,{hashlib.sha256(header).hexdigest()}\n")
                _, im, _, a = read(source)
                offset = wcs(C / (source + ".head"))[1] + 4 * im.shape[1] * a
                byte_range = f"{offset}-{offset + p.stat().st_size - 1}"
            f.write(
                f"{source},{byte_range},{hashlib.sha256(p.read_bytes()).hexdigest()}\n"
            )
        assert f.getvalue() == Path("inputs.csv").read_text(encoding="utf8"), (
            "Inputs differ. Inspect calibration versions before comparing."
        )


def main():
    out = {}
    hubble(out)
    webb(out)
    provenance()
    np.savez_compressed(C / "replay.npz", **out)
    with np.load("evidence.npz") as reference:
        assert set(out) == set(reference.files)
        for k, x in out.items():
            np.testing.assert_allclose(
                x, reference[k], rtol=1e-5, atol=3e-5, equal_nan=True, err_msg=k
            )
        print("Full archive replay passed", len(out), "arrays.", flush=True)


if __name__ == "__main__":
    main()
