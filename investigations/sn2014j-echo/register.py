"""Internal registration using the galaxy outside the echo search."""

import json
import sys

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.signal import fftconvolve

from echo import STEP, N, encode, median, smooth, xx, yy
from extract import prepare
from obtain import CAL, GROUPS, RED, UV, C


def hp(a):
    a = np.clip(a, -10, 300)
    v = smooth(a, 1.25, 0.53) - smooth(a, 6)
    return np.nan_to_num(np.clip(v, -18, 18))


def register(a, ref):
    u = hp(a)
    t = ref
    # Mask the reference core for the initial search. Refine only in the outer annulus.
    corr = fftconvolve(u, t[::-1, ::-1], mode="same")
    peak = np.unravel_index(np.argmax(corr), corr.shape)
    shift = np.array(peak) - N
    quality = corr[peak] / np.sqrt(np.sum(u * u) * np.sum(t * t))
    assert quality > 0.32 and max(abs(shift)) < 50, (shift, quality)
    sel = (xx * xx + yy * yy > 3.65**2) & (xx * xx + yy * yy < 8.8**2)
    yi, xi = np.array(sel.nonzero())[:, ::3]
    b = np.array([yi, xi])
    x = np.stack([np.ones(len(yi)), yy[yi, xi] / 8, xx[yi, xi] / 8])
    vals = t[yi, xi]
    par = np.zeros((2, 3))
    par[:, 0] = shift
    du, dv = np.gradient(u)

    def sample(img):
        return map_coordinates(img, b + par @ x, order=1)

    for j in range(8):
        y = sample(u)
        dy = sample(du)
        dx = sample(dv)
        r = vals - y
        w = (1 + (r / (6 if j < 2 else 3)) ** 2) ** -0.5
        J = np.vstack([x * dy, x * dx, y])
        delta = np.linalg.lstsq(J.T * w[:, None], r * w, rcond=None)[0]
        par += delta[:6].reshape(2, 3)
    # Measure remaining quadrant shifts with one common linearization.
    m = []
    for i in [-1, 1]:
        for j in [-1, 1]:
            k = (i * x[1] > 0) & (j * x[2] > 0)
            m.append(
                np.linalg.lstsq(
                    J[[0, 3, 6]][:, k].T * w[k, None], r[k] * w[k], rcond=None
                )[0][:2]
            )
    return par, quality, np.std(m, axis=0)


def shift(a, par, strict=False):
    # Interpolate only the valid footprint. Null pixels in the stack stay masked.
    xy = (
        np.array([yy, xx]) / STEP
        + N
        + np.einsum("ij,jkl->ikl", par, [np.ones_like(yy), yy / 8, xx / 8])
    )
    ok = np.isfinite(a)
    wt = map_coordinates(ok.astype(float), xy, order=1)
    if strict:
        return np.where(
            wt > 1 - 1e-8, map_coordinates(np.where(ok, a, 0), xy, order=1), np.nan
        )
    approx = smooth(np.clip(a, -50, 500), 1, 0.05)
    # Fill small holes before the spline. Exclude pixels that depended strongly on the fill.
    filled = np.where(ok, a, np.nan_to_num(approx))
    val = map_coordinates(filled, xy, order=3)
    return np.where(wt > 0.65, val, np.nan)


def reference():
    base = median([prepare(r)[0] for r in GROUPS["before"]], 0)
    return np.where(xx * xx + yy * yy > 3.65**2, hp(base), 0.0)


def stack(a, ts, noise=115):
    """Reject sparse cosmic rays and coadd with exposure weights."""
    core = median(a, 0)
    # Expected rate error from counts and ~4 electrons of read/background noise.
    t = ts[:, None, None]
    sigma = np.sqrt(
        (np.maximum(core, 0) * noise * t + 16 * noise**2) / t**2 + (0.065 * core) ** 2
    )
    rr = a - core
    w = np.where(np.isfinite(a) & (abs(rr) < 5 * sigma), t, 0)
    total = w.sum(0)
    return np.where(total > 0, np.nansum(a * w, 0) / np.maximum(total, 1), np.nan)


def run(key, ref):
    rows = []
    images = []
    for root in GROUPS[key]:
        a, info = prepare(root)
        par, q, drift = register(a, ref)
        rows.append(
            dict(
                info,
                key=key,
                correlation=q,
                transform=par.tolist(),
                std_pix=drift.tolist(),
            )
        )
        images.append(shift(a, par))
    ts = np.array([r["duration"] for r in rows])
    images = np.array(images)
    # Same optical working value as the training fit. UV has a different inverse sensitivity.
    noise = (
        np.median([r["photflam"] * 1e18 / 0.03962**2 for r in rows])
        if key in UV
        else np.median([r["photflam"] * 1e18 / 0.05**2 for r in rows])
        if key in RED
        else 115
    )
    a = stack(images, ts, noise)
    print(
        key,
        len(images),
        ts.sum(),
        np.nanmedian(a).round(1),
        np.std([r["std_pix"] for r in rows]),
        par[:, 0].round(2),
        flush=True,
    )
    np.savez_compressed(
        C / f"registered-{key}.npz",
        image=a.astype("f4"),
        parts=images.astype("f4"),
        log=json.dumps(rows, allow_nan=False),
    )


def repeat_october(log, cache=C):
    """Second pass on the background AND October image at the original registration."""
    from astropy.io import fits
    from extract import warp
    from obtain import digest

    result = {}
    for bits in [80, 336]:
        pre = []
        ts = []
        for row in log:
            if row["key"] not in ("before", "4275"):
                continue
            path = cache / (row["root"] + "_flc.fits")
            assert digest(path) == row["sha256"]
            with fits.open(path, memmap=False) as h:
                rate, _ = warp(h, good_bits=bits)
            a = shift(rate.astype("f4").astype(float), np.array(row["transform"]))
            if row["key"] == "before":
                pre.append(a)
                ts.append(row["duration"])
            else:
                current = encode(a)
        pair = dict(oct80=current, before80=encode(stack(np.array(pre), np.array(ts))))
        if bits == 80:
            result = pair
        else:
            for key in pair:
                # Only the working ring and controls need agree, not distant saturated pixels.
                same = (xx**2 + yy**2) < (10.8**2)
                np.testing.assert_array_equal(pair[key][same], result[key][same])
    return result


def package(keys, check=False):
    """Small replay inputs. Preserve all interpolated holes and both exposure splits."""

    data = {}
    log = []
    for key in keys:
        with np.load(C / f"registered-{key}.npz") as f:
            rows = json.loads(f["log"].item())
            for row in rows:
                row.setdefault("east", 0.0)
                row.setdefault("north", 0.0)
            log.extend(rows)
            data[key] = encode(f["image"].astype(float))
            if key in ("before", "4073"):
                t = np.array([r["duration"] for r in rows])
                a = f["parts"].astype(float)
                for tag, idx in [("a", slice(0, 2)), ("b", slice(2, 4))]:
                    data[key + tag] = encode(stack(a[idx], t[idx]))
    data.update(repeat_october(log))
    with np.load(C / "registered-4073.npz") as f:
        exposure = np.array([r["duration"] for r in log if r["key"] == "4073"])
        data["march3"] = encode(stack(f["parts"][:3].astype(float), exposure[:3]))
    if check:
        from obtain import digest

        with open("exposures.json", encoding="utf8") as f:
            reference = json.load(f)
        assert [row["root"] for row in log] == [row["root"] for row in reference]
        for row, baseline in zip(log, reference):
            root = row["root"]
            assert (
                baseline["sha256"] == row["sha256"] == digest(C / (root + "_flc.fits"))
            ), root
            np.testing.assert_allclose(
                row["transform"], baseline["transform"], atol=1e-6
            )
        with np.load("fields.npz") as ref:
            assert set(data) == set(ref.files)
            for k, arr in data.items():
                np.testing.assert_array_equal(arr, ref[k], err_msg=k)
        print("PASS", len(log), "archive digests and", len(data), "registered fields")
        return
    np.savez_compressed("fields.npz", **data)
    with open("exposures.json", "w", encoding="utf8", newline="\n") as f:
        json.dump(log, f, allow_nan=False, indent=1)
        f.write("\n")


def strict_test():
    """Check all contributing bilinear pixels, before stacking and subtraction."""
    from echo import THETA, differ, radius, ridge, samples
    from verify import load

    log, _, cc, t = load()
    rf = radius(228, t["4073"])

    def reduce(key, plant=False):
        images, ts = [], []
        for row in log:
            if row["key"] != key:
                continue
            pix, info = prepare(row["root"])
            assert info["sha256"] == row["sha256"]
            transform = np.array(row["transform"])
            if plant:
                # Undo the alignment to put an artificial arc in the opposite
                # sector of each native tangent-plane grid before resampling.
                matrix = np.eye(2) + transform[:, 1:] * (STEP / 8)
                y, x = (
                    np.linalg.inv(matrix)
                    @ (np.stack([yy, xx]).reshape(2, -1) - STEP * transform[:, :1])
                ).reshape(2, *xx.shape)
                x -= cc[0]
                y -= cc[1]
                angle = np.arctan2(-x, -y)
                valid = (angle > np.deg2rad(60)) & (angle < np.deg2rad(170))
                offset = np.hypot(x, y) - rf - 0.035 * np.sin(5 * angle)
                pix += 4 * valid * np.exp(-0.5 * (offset / 0.085) ** 2)
            images.append(shift(pix, transform, strict=True))
            ts.append(row["duration"])
        assert len(images) == 4
        return stack(np.array(images), np.array(ts))

    base = reduce("before")
    clean = differ(reduce("4073"), base, outside=cc)[0]
    added = differ(reduce("4073", True), base, outside=cc)[0]
    row = ridge(clean, cc, rf)
    profiles = samples(added - clean, [rf], cc, THETA)[1]
    print("Strict ridge", row, "median increment for planted 4", np.nanmedian(profiles))
    np.testing.assert_allclose(
        [*row[:4], np.nanmedian(profiles)], [2.296, 2.460, 0, 360, 3.277], atol=0.002
    )


if __name__ == "__main__":
    if sys.argv[1:] == ["--strict"]:
        strict_test()
        raise SystemExit
    if sys.argv[1:] in (["--bundle"], ["--check"]):
        package(list(GROUPS), check=sys.argv[1] == "--check")
    else:
        ref = reference()
        for key in CAL if sys.argv[1:] == ["training"] else sys.argv[1:]:
            if key in ("uv", "red"):
                with np.load(C / f"registered-{key}pre.npz") as f:
                    bandref = np.where(
                        xx**2 + yy**2 > 3.65**2, hp(f["image"].astype(float)), 0.0
                    )
                run(key, bandref)
            else:
                run(key, ref)
