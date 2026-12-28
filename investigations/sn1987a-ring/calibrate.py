"""Stress calibration on a real Hubble scene, independent of infrared profiles."""

import numpy as np

from ring import M, agg, band, change, fftconvolve, load, map_coordinates


def inject(count=100):
    rng = np.random.default_rng(87066)
    h = [a for a in band(load(), 625) if a["time"] < 60000]
    y, x = np.mgrid[-76:77, -76:77]
    yy, xx = np.mgrid[-15:16, -15:16]
    u, v = (np.linalg.inv(M) @ np.stack((x, y)).reshape(2, -1)).reshape(2, 153, 153)
    theta = np.arctan2(v, u)
    r = np.maximum(np.hypot(u, v), 0.1)

    def psf():
        a = rng.uniform(0.9, 1.1)
        w = rng.uniform(2.35, 3.4)
        ang = rng.uniform(0, 2 * np.pi)
        k = np.exp(
            -0.5
            * (
                (a * (yy * np.cos(ang) + xx * np.sin(ang))) ** 2
                + ((yy * np.sin(ang) - xx * np.cos(ang)) / a) ** 2
            )
            / w**2
        )
        return k / k.sum()

    def blur(z):
        p = psf()
        s = fftconvolve(z, p, mode="same")
        # sky noise, PSF estimation errors and residual centroid errors
        return {
            "scene": s + rng.normal(0, 0.003 * np.percentile(s, 99.5), s.shape),
            "psf": 0.88 * p + 0.12 * psf(),
        }

    out = []
    for i in range(count):
        im = h[i % len(h)]["scene"]
        early = blur(im)
        coef = rng.normal(0, 0.11, (4, 1, 1))
        gain = np.exp(
            (
                coef
                * np.cos(
                    theta * np.arange(1, 5)[:, None, None]
                    + rng.uniform(0, 6.283, (4, 1, 1))
                )
            ).sum(axis=0)
        )
        dx, dy = rng.normal(0, 0.25, 2)
        q = []
        for trial in (0, 10, 40):
            f = 1 - trial / (20 * r)
            z = map_coordinates(im, [76 + y * f - dy, 76 + x * f - dx])
            q.append(agg(change(early, blur(z * gain))))
        out.append(q)
    return np.array(out)


if __name__ == "__main__":
    x = inject()
    print(
        "5,50,95",
        np.percentile(x, [5, 50, 95], axis=0),
        "over 15",
        np.sum(x >= 15, axis=0),
    )
