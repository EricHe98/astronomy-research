"""Inject expanding empirical nebulae against fixed stellar light and unrelated field noise."""

import numpy as np
import pandas as pd
from scipy import ndimage as nd

from flow import T1, T2, fit, loc, quality, ratecontrast, table, vec
from obtain import C
from track import H, R, cut, pick


def get(l):
    return np.load(C / f"grid{l}.npy")


def published():
    # Banovetz et al. (2021), arXiv 2101.05288 p4 Fig 3 right. pdftoppm
    # -scale-to 4380 -x 1800 -y 345 -W 1220 -H 1110. Ten tie stars,
    # then 39 visually separable arrow bases. Multiple arrows overlap.
    anchors = np.array(
        [
            [117, -72, 766, 635],
            [111, 243, 756, 108],
            [-26, -46, 523, 594],
            [48, -169, 647, 798],
            [190, -243, 891, 919],
            [-274, -206, 109, 858],
            [-223, 59, 196, 420],
            [353, -118, 1164, 711],
            [-322, 243, 29, 108],
            [-147, -264, 322, 961],
        ]
    )
    T = np.linalg.lstsq(
        np.c_[anchors[:, :2], np.ones(len(anchors))], anchors[:, 2:], rcond=None
    )[0]
    pt = np.array(
        [
            [358, 139],
            [206, 221],
            [241, 234],
            [208, 260],
            [852, 152],
            [890, 140],
            [910, 94],
            [922, 186],
            [937, 162],
            [947, 149],
            [1056, 191],
            [1119, 205],
            [1095, 539],
            [1028, 615],
            [1056, 701],
            [1063, 717],
            [1058, 748],
            [1122, 758],
            [1115, 781],
            [950, 984],
            [824, 986],
            [779, 1049],
            [703, 1006],
            [681, 953],
            [499, 993],
            [406, 951],
            [356, 903],
            [305, 919],
            [293, 919],
            [324, 861],
            [228, 835],
            [145, 782],
            [118, 726],
            [193, 711],
            [222, 731],
            [189, 590],
            [171, 562],
            [125, 561],
            [154, 532],
        ]
    )
    pts = np.rint((pt - T[2]) @ np.linalg.inv(T[:2])).astype(int)

    return pts


def fake(a, c, b, p):
    # Select control patches away from the remnant without conditioning on shift.
    k = np.random.default_rng(1771)
    sky = k.integers(-550, 551, size=(4000, 2))
    sky = sky[np.linalg.norm(sky, axis=1) > 468]
    z = cut(b, sky)
    ok = (np.max(z, axis=(1, 2)) < 0.18) & (np.min(z, axis=(1, 2)) > -0.12)
    assert ok.sum() > 30
    noise = z[ok] - np.median(z[ok], axis=(1, 2))[:, None, None]
    first = cut(a, p).astype(float)
    fixed = nd.gaussian_filter(cut(c, p) + 0.001, (0, 0.8, 0.8)) * 2.8
    line = nd.gaussian_filter(first, (0, 0.67, 0.67)) - fixed
    rows = []
    for rate in [0, 0.33, 0.575]:
        for rep in range(4):
            dxy = rate * p * T2 / 1000
            # Vary brightness, mix a gradient and perturb the sampling and PSF.
            mag = k.uniform(0.55, 1.40, (len(p), 1, 1))
            y, x = np.mgrid[-H : H + 1, -H : H + 1]
            gradient = 1 + np.einsum(
                "ij,jkl->ikl", k.normal(0, 0.012, size=(len(p), 2)), [x, y]
            )
            obs = (
                np.array(
                    [
                        nd.shift(f, d[::-1], order=3)
                        for f, d in zip(line, dxy, strict=True)
                    ]
                )
                * gradient
                * mag
                + fixed
            )
            obs += noise[k.integers(len(noise), size=len(p))]
            sim = table(p, first, obs, T2)
            good = quality(sim, 0.88)
            error = np.linalg.norm(vec(sim) - rate * loc(sim), axis=1) * T2
            rows.append(
                [
                    rate,
                    rep,
                    int(good.sum()),
                    fit(sim[good])[0],
                    ratecontrast(sim[good]),
                    (error[good] > 25).sum(),
                    np.median(error[good]),
                ]
            )
    return pd.DataFrame(
        rows,
        columns=["input", "draw", "pass", "rate", "contrast", "over25", "median_mas"],
    )


def test_stars(tag, img):
    w = np.load(C / f"reg{tag}.npy")
    u = w[w[:, 7] == 0]
    # Registration holdouts. Include outliers in the reported tail.
    d = np.linalg.norm(u[:, 5:7], axis=1) * 50
    print(tag, "holdouts", len(d), np.percentile(d, [50, 90]), (d > 25).sum())
    pts = np.rint(u[:, 1:3]).astype(int)
    g = table(pts, cut(get("03"), pts), cut(img, pts), T1 if tag == "13" else T1 + T2)
    sel = quality(g, 0.88)
    print(
        "star translations",
        sel.sum(),
        g.rad[sel].median(),
        (np.abs(g.rad[sel]) > 2.5).sum(),
        fit(g[sel]),
    )
    return g


def holes(cube):
    # Only for the individual-exposure robustness check. Interpolate small DQ holes,
    # withhold any patch for which a dependency is over two pixels away.
    for image in cube:
        bad = ~np.isfinite(image)
        if bad.any():
            d, near = nd.distance_transform_edt(bad, return_indices=True)
            image[bad & (d <= 2.05)] = image[tuple(near)][bad & (d <= 2.05)]
    return cube


def export_maps(a, b, z, c):
    """Keep the older 300-unit grids exactly recoverable for fixed comparisons."""
    trimmed = {}
    for tag, img in zip(
        ["first", "middle", "last", "continuum"], [a, b, z, c], strict=True
    ):
        data = img[R - 462 : R + 463, R - 462 : R + 463].astype(float)
        # Use odd 3x finer codes on the initial map to recover subpixel-scale
        # peak choices. Rounding these codes / 3 restores the original grid.
        scale = 900 if tag == "first" else 300
        q = np.rint(scale * np.arcsinh(data / 0.03))
        assert np.nanmax(np.abs(q)) < 32768
        trimmed[tag] = np.where(np.isfinite(data), q, -32768).astype("<i2")
    for tag in ["13", "25"]:
        # Accepted training stars beyond the entire patch-selection annulus.
        stars = np.load(C / f"reg{tag}.npy")
        keep = (stars[:, 8] > 0) & (np.hypot(*stars[:, 1:3].T) > 440)
        trimmed["outer" + tag] = stars[keep][:, [1, 2, 5, 6]].astype("<f4")
    np.savez_compressed("fields.npz", **trimmed)


def offline_export():
    from flow import TP
    from single import pairs

    a, b, c, z = [get(t) for t in ("03", "13", "cont", "25")]
    p = pick(a, c)
    pub = published()
    pc = get("PC")
    wfc = 0.6 * get("14a") + 0.4 * get("14b")
    new = pick((wfc - 0.006) * 4, c)
    coords = np.vstack((p, pub, new))
    types = np.repeat(["peak", "figure", "line"], [len(p), len(pub), len(new)])
    cat = pd.DataFrame(
        {
            "sample": types,
            "x": coords[:, 0],
            "y": coords[:, 1],
            "continuum": cut(c, coords, 6).max((1, 2)),
            "wide": cut(c, coords, 13).max((1, 2)),
        }
    )
    cat.to_csv("positions.csv", index=False, float_format="%.9g")
    export_maps(a, b, z, c)
    rows = []
    for t, m in [("13", b), ("25", z)]:
        q = test_stars(t, m)
        raw = np.load(C / ("reg" + t + ".npy"))
        raw = raw[raw[:, 7] == 0]
        q["check_mas"] = np.linalg.norm(raw[:, 5:7], axis=1) * 50
        rows.append(q.assign(test="star" + t))
    rows.append(
        table(p, cut(pc, p), cut(wfc, p), TP, s=1.35, span=7).assign(test="narrow")
    )
    pieces = {tag: pairs(tag) for tag in ("03", "13", "25")}
    for t1, t2, dt in [("03", "13", T1), ("13", "25", T2), ("03", "25", T1 + T2)]:
        for j in [0, 1, 2]:
            im = holes(cut(pieces[t1][j], p))
            other = holes(cut(pieces[t2][j], p))
            run = table(p, im, other, dt, span=7 if t1 == "03" and t2 == "25" else 5)
            rows.append(run.assign(test=f"{t1}-{t2}-{j}"))
    df = pd.concat(rows)
    df[["test", "x", "y", "dx", "dy", "rho", "s0", "s1", "cov", "check_mas"]].to_csv(
        "checks.csv.gz",
        float_format="%.8g",
        compression={"method": "gzip", "mtime": 0},
        index_label="id",
    )
    fake(a, c, b, p).to_csv("calibration.csv", index=False, float_format="%.8g")
    meta = pd.concat(
        [
            pd.read_csv(C / f"info{t}.csv", dtype={"tag": str})
            for t in ["03", "13", "cont", "14a", "14b", "25"]
        ]
    )
    meta.to_csv("archive.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    offline_export()
