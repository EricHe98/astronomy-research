"""Post-unsealing diagnostics. None changes the SAP estimator or its gates."""

import json

import numpy as np

from calibrate import concise
from score import dump, evaluate, load
from transits import ALL_CENTERS, ALL_SECTORS, fit, shape


def pixels(i, record):
    from astropy.io import fits

    from obtain import fetch, manifest, stamp

    s = ALL_SECTORS[i]
    obs = manifest()[s]
    path = fetch(
        f"pixel{s}.fits",
        "https://mast.stsci.edu/api/v0.1/Download/file/",
        {"uri": "mast:TESS/product/" + obs + "_tp.fits"},
    )
    with fits.open(path) as h:
        assert h[0].header["TICID"] == 260128333
        a = h[1].data
        t = a["TIME"].astype(float)
        good = (a["QUALITY"] == 0) & np.isfinite(t)
        pix = a["FLUX"].astype(float)
        error = a["FLUX_ERR"].astype(float)
        # A different set of photons (the deep stellar eclipse) identifies
        # the pixel response and supplies a comparison source location.
        primary = [r[1] + r[2] / 1440 for r in record["eclipses"] if r[0] == "A"]
        primary = min(primary, key=lambda c: abs(c - ALL_CENTERS[i]))
        good |= (a["QUALITY"] == 4096) & (abs(t - primary) < 0.4)
        keep = good & ((abs(t - ALL_CENTERS[i]) < 0.8) | (abs(t - primary) < 0.4))
        digest = stamp([t[keep], pix[keep], error[keep]])
        med = np.nanmedian(pix[keep], axis=0)
        row, col = np.unravel_index(np.nanargmax(med), med.shape)
        y, x = np.indices(med.shape)
        inside = np.hypot(y - row, x - col) <= 2.5
        good &= np.all(np.isfinite(pix[:, inside] + error[:, inside]), axis=1)

        def diff(center, dur):
            k = good & (abs(t - center) < 0.39)
            dt = t[k] - center
            w = (
                np.clip((0.116 - abs(dt)) / 0.044, 0, 1)
                if dur is None
                else shape(dt, dur, i, 120)
            )
            # Linear regression on the entire window, including a quadratic
            # local background per pixel. Retain negative difference pixels.
            design = np.column_stack([np.ones(len(dt)), dt, dt**2, -w])
            assert np.linalg.matrix_rank(design) == 4 and np.sum(w > 0.5) > 50
            coef = np.linalg.pinv(design)[-1]
            image = coef @ pix[k][:, inside]
            cx, cy = [image @ v[inside] / image.sum() for v in (x, y)]
            return image, np.array([cx, cy])

        star, cs = diff(primary, None)
        r = record["fits"]["sap"]
        planet, cp = diff(r["mid"], r["h"])
        weights = star / np.nanmedian(error[keep][:, inside] ** 2, axis=0)
        series = pix[good][:, inside] @ weights
        e = np.sqrt((error[good][:, inside] ** 2) @ (weights**2))
        data = np.array([t[good], series, e, np.zeros(len(series)), np.zeros(len(series))])
        psf = fit(data, i)
        print(
            s,
            "cosine",
            round(planet @ star / np.linalg.norm(planet) / np.linalg.norm(star), 3),
            "offset px",
            np.round(cp - cs, 2),
            "profile",
            concise(psf, i),
            flush=True,
        )
        return {
            "pixel_sha": digest,
            "star": star.tolist(),
            "planet": planet.tolist(),
            "x": x[inside].tolist(),
            "y": y[inside].tolist(),
            "shift": (cp - cs).tolist(),
            "profile": concise(psf, i),
        }


def clocks(ref, test):
    from sky import RADII, motion, refine

    a = ref["fits"][4]["params"]
    fn = motion(a, 4050)
    residual = []
    for star in ("A", "B"):
        for s in ALL_SECTORS[10:]:
            for name, t, d, _ in test[str(s)]["eclipses"]:
                if star != name:
                    continue
                if name == "A":
                    pred = refine(fn, a, [t], RADII[1], body=1)[0, 0]
                else:
                    from scipy.optimize import minimize_scalar

                    def dist(u):
                        q = fn(u)[0]
                        xy = q[:2, :2] + q[:2, 3:5] * q[:2, 2:3] / 173.1446327
                        return ((xy[0] - xy[1]) ** 2).sum()

                    z = minimize_scalar(
                        dist,
                        bounds=(t - 0.04, t + 0.04),
                        method="bounded",
                        options={"xatol": 1.0e-8},
                    )
                    pred = z.x
                residual.append([int(s), star, t, d + (t - pred) * 1440])
    print("eclipses", [(r[0], r[1], round(r[3], 2)) for r in residual])
    return residual


def package():
    from obtain import C

    ref = load()
    test = load("test.json.gz")
    images = {str(s): pixels(i, test[str(s)]) for i, s in enumerate(ALL_SECTORS) if i >= 10}
    result = {
        "pixel": images,
        "stellar": clocks(ref, test),
        "retried": json.loads((C / "retried.json").read_text()),
        "updated": json.loads((C / "updated.json").read_text()),
    }
    print("converged", sum(v[4] for b in result["retried"] for v in b))
    test["audit"] = result
    dump("test.json.gz", test)
    ref["refits"] = result["retried"]
    evaluate(ref, test)


if __name__ == "__main__":
    package()
