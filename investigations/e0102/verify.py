"""Offline reproduction of three clocks, censored positions and sensitivity tests."""

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from flow import (
    SITES,
    T1,
    T2,
    TP,
    center,
    compare,
    dilation,
    examine,
    fit,
    jk,
    loc,
    loss,
    quality,
    ratecontrast,
    table,
    vec,
)
from reserve import earlier, test
from track import R, cut, info, motion, pick


def maps(selection=False):
    with np.load("fields.npz") as f:
        for k in ("first", "continuum") if selection else ("first", "middle", "last"):
            c = f[k]
            assert c.shape == (925, 925)
            q = np.full((2 * R + 1, 2 * R + 1), np.nan)
            v = c.astype(float)
            if k == "first" and not selection:
                v = np.rint(v / 3)
            scale = 900 if selection and k == "first" else 300
            q[R - 462 : R + 463, R - 462 : R + 463] = np.where(
                c == -32768, np.nan, 0.03 * np.sinh(v / scale)
            )
            yield q


def data(verbose=False):
    a, b, c = maps()
    cat = pd.read_csv("positions.csv")
    p = pick(*maps(selection=True))
    np.testing.assert_array_equal(
        p, cat.loc[cat["sample"] == "peak", ["x", "y"]].values
    )
    x, y, z = [cut(f, p) for f in (a, b, c)]
    old, _ok, models = earlier(p, x, y)
    late, total, use, fast = test(p, x, y, z, verbose)
    return cat, p, (a, b, c), old, late, total, use, fast, models


def other():
    d = pd.read_csv("checks.csv.gz")
    for tag, q in d.groupby("test"):
        if tag == "narrow":
            dt = TP
        elif tag.startswith("03-13") or tag == "star13":
            dt = T1
        elif tag.startswith("13-25"):
            dt = T2
        else:
            dt = T1 + T2
        assert not q.id.duplicated().any()
        q = q.sort_values("id").reset_index(drop=True)
        pos = info(q[["x", "y"]].values)
        t = motion(pd.concat([pos, q.drop(columns=["x", "y"])], axis=1), dt)
        t["u"] = 50 * t.dx / dt
        t["v"] = 50 * t.dy / dt
        if tag == "narrow":
            ok = (t.rho >= 0.80) & (t[["dx", "dy"]].abs().max(axis=1) < 6.8)
        else:
            ok = quality(t, 0.88 if tag.startswith("star") else 0.85)
        yield tag, t, ok


def diam(d):
    # Relative velocities of opposite patches. A translation or choice of centre cancels.
    v = vec(d)
    x = loc(d)
    i, j = np.where(np.triu(np.linalg.norm(x[:, None] - x[None, :], axis=-1) > 25, k=1))
    diff = x[i] - x[j]
    rate = np.sum(diff * (v[i] - v[j]), axis=1) / np.sum(diff**2, axis=1)
    return np.median(rate)


def sensitivities(cat, p, images, old, late, total, use, fast, models):
    a, b, c = images
    for tag, g in [
        ("outer", late[use & (late.r > 10)]),
        ("fast", late[use & fast]),
        (
            "fastest22",
            late[use & old.index.isin(old[quality(old)].nlargest(22, "speed").index)],
        ),
        ("full", total[use]),
    ]:
        print(tag, len(g), fit(g)[0], compare(g, models).mean().values.round(3))
    print(
        "speed distribution", total.speed[use].quantile([0, 0.16, 0.5, 0.84, 1]).values
    )
    print("annual opposite pairs", jk(total[use], diam))
    print("rate vs assumed centre")
    for tag, site in SITES.items():
        d = total[use]
        beta = fit(d, site)
        print(tag, beta[0], np.mean(loss(d, beta)))
    for name in ["figure", "line"]:
        sel = cat[cat["sample"] == name].reset_index(drop=True)
        points = sel[["x", "y"]].values
        for image, dt, span in [(b, T1, 5), (c, T1 + T2, 7)]:
            d = table(points, cut(a, points), cut(image, points), dt, span=span)
            valid = (
                sel.continuum < 0.03
                if name == "figure"
                else (d.rho >= 0.88) & (d[["dx", "dy"]].abs().max(axis=1) < span - 0.2)
            )
            print(
                name,
                dt,
                len(sel),
                len(d[valid]),
                d.speed.median(),
                d.speed[valid].median(),
                d.speed[valid].max(),
                jk(d[valid], lambda w: fit(w)[0]),
            )
    for r in [4, 5, 9, 10]:
        d = table(p, cut(a, p), cut(c, p), T1 + T2, r=r, span=7)
        print("radius", r, fit(d[use])[0])
    print("reverse", -fit(table(p, cut(c, p), cut(a, p), T1 + T2, span=7)[use])[0])
    for gate in [0.022, 0.013]:
        keep = use & (cat.wide.iloc[: len(p)] < gate)
        print(
            "continuum",
            gate,
            sum(keep),
            [round(float(fit(d[keep])[0]), 4) for d in (old, late, total)],
        )
    for tag, t, good in other():
        if tag.startswith("star"):
            print(
                tag,
                len(t),
                (t.check_mas > 25).sum(),
                t.check_mas.median(),
                good.sum(),
                (t.rad[good].abs() > 2.5).sum(),
                fit(t[good])[0],
            )
        else:
            assert np.array_equal(p, t[["x", "y"]].values)
            if tag == "narrow":
                examine(t[good], tag)
                print("loss", compare(t[good], models).mean().values)
            else:
                keep = good & use
                print(tag, keep.sum(), fit(t[keep])[0] if keep.sum() >= 15 else None)
    cal = pd.read_csv("calibration.csv")
    print(
        cal.groupby("input").agg(
            {
                "rate": ["min", "max"],
                "pass": "sum",
                "over25": "sum",
                "median_mas": "median",
            }
        )
    )
    print(
        "outcomes",
        old.index[~quality(old)].tolist(),
        late.index[~use & quality(old)].tolist(),
    )
    for j in (1, 10, 75, 104):
        d = total.loc[j]
        print(
            j,
            "radial shift",
            d.rad * (T1 + T2),
            "predictions",
            [
                np.dot(
                    d[["x", "y"]].values.astype(float) / np.hypot(d.x, d.y),
                    d[["x", "y"]].values.astype(float) * 0.05 * r,
                )
                * (T1 + T2)
                for r in [0.33, 1000 / 1948, 1000 / 1738]
            ],
        )


def centroid(img, p, r=4):
    yy, xx = np.mgrid[-r : r + 1, -r : r + 1]
    q = img[R + p[1] + yy, R + p[0] + xx].astype(float)
    sel = np.hypot(xx, yy) < r + 0.3
    if np.linalg.norm(np.asarray(p) - [209, 263]) > 4:
        sel &= np.hypot(xx + p[0] - 208.74, yy + p[1] - 262.98) > 4.5

    def loss(t):
        a, b, h, sx, sy, tilt, o, u, v = t
        i, j = (xx - a) / sx, (yy - b) / sy
        return (
            q
            - o
            - u * xx
            - v * yy
            - h * np.exp(-0.5 * (i * i + j * j + 2 * tilt * i * j))
        )[sel]

    amp = np.percentile(q[sel], 92) - np.median(q[sel])
    t = least_squares(
        loss,
        [0, 0, amp, 1.6, 1.6, 0, np.median(q), 0, 0],
        bounds=(
            [-2.9, -2.9, 0, 0.65, 0.65, -0.85, -np.inf, -np.inf, -np.inf],
            [2.9, 2.9, np.inf, 4, 4, 0.85, np.inf, np.inf, np.inf],
        ),
        loss="soft_l1",
        f_scale=0.012,
    )
    return t.x


def profile(images):
    # Banovetz Fig. 2. Inspect the same triplet and the neighbouring star independently
    # of the translation score. Follow the local peak within each fit.
    base = np.array([[188, 257], [203, 256], [202, 249], [209, 263]])
    out = []
    for r in (3, 4, 5):
        seq = []
        for img in images:
            row = []
            for p in base:
                xy = p.copy()
                for _ in range(2):
                    xy = p + np.rint(np.clip(xy - p, -4, 4)).astype(int)
                    xy = xy + centroid(img, xy, r)[:2]
                row.append(xy)
            seq.append(row)
        seq = np.array(seq)
        out.append(seq)
    return np.array(out)


def geometry(d):
    # Descriptive checks. The old report compared absolute speeds by azimuth.
    inside = d.slow
    out = []
    for key in ("speed", "r", "tan"):
        a = d[inside].groupby("sector")[key].median().mean()
        b = d[~inside].groupby("sector")[key].median().mean()
        out.extend([a, b, b - a])
    out.extend([np.median(d.tan), np.median(np.abs(d.tan))])
    return np.array(out)


def report_geometry(old, late, total, use):
    for tag, g in [
        ("early", old[quality(old)]),
        ("late", late[use]),
        ("long", total[use]),
    ]:
        estimates, err = jk(g, geometry)
        print(
            "geometry",
            tag,
            "inside/outside",
            g.slow.sum(),
            (~g.slow).sum(),
            "speed, radius, tangent (in, out, difference), overall signed and absolute tangent",
            estimates.round(3),
            err.round(3),
        )
        print("outward", sum(g.rad > 0), "above 8", sum(g.speed > 8))
    for g in [old[quality(old)], late[use], total[use], total.dropna(subset=["rho"])]:
        print(
            "sample",
            len(g),
            "mean/max speed",
            g.speed.mean(),
            g.speed.max(),
            "rate",
            jk(g, lambda w: fit(w)[0]),
            "r",
            g.r.median(),
        )
    print("misses, diagnostic only", total.loc[~use, ["rho", "rad", "speed"]])
    for tag, d, good in other():
        if tag == "narrow":
            print("missing narrow", sum(d.rho.isna()))


def adversary(cat, p, images, old, late, total, use, fast, models):
    # Retrospective. Profile the origin separately at each fixed scale, granting
    # both short times a full two-parameter refit on the reserved data.
    from scipy.optimize import minimize

    from flow import weights

    for d in (late[use], total[use]):
        for k in [1000 / 1948, 1000 / 1738]:

            def score(b, k=k, d=d):
                return np.average(loss(d, np.r_[k, 0.0, b]), weights=weights(d))

            res = minimize(score, [0.0, 0.0])
            assert res.success
            print("profiled", round(1000 / k), -res.x / k, res.fun)
        print("mean losses", np.average(loss(d, fit(d)), weights=weights(d)))
    # Increase all radial motion by 10 percent, larger than the injection bias,
    # then repeat the reserved comparison on the original early forecasts.
    work = late[use].copy()
    work[["u", "v"]] *= 1.10
    print("padded loss", compare(work, models).mean().values)
    r = profile(images)
    rel = r - r[:, :, 3:4]
    changes = (
        np.linalg.norm(rel[:, 1:] - rel[:, :1], axis=-1)
        * 50
        / np.array([T1, T1 + T2])[None, :, None]
    )
    print("Fig 2 checks by radius", changes.round(2))
    print("control displacement", np.linalg.norm(r[:, 2, 3] - r[:, 0, 3], axis=1) * 50)
    print("extrapolation", np.array([1700, 1738, 2600]) * fit(total[use])[0] / 1000)
    print("matched rates", np.percentile(np.abs(total.rate[use]), [10, 50, 90]))
    print("time", 1000 / fit(total[use])[0])
    print(
        "pair number",
        np.sum(
            np.triu(
                np.linalg.norm(
                    loc(total[use])[:, None] - loc(total[use])[None, :], axis=-1
                )
                > 25,
                k=1,
            )
        ),
    )
    print("retained", use.sum(), "prefix old", quality(old).sum(), "narrow")


def check_continuum(cache):
    """Compare archived and reprocessed F550M without updating the reference."""
    meta = pd.read_csv(cache / "infocont.csv").iloc[0]
    ledger = pd.read_csv("archive.csv").set_index("tag")
    accepted = {
        ledger.loc["cont", "sha"],
        "50eea290a6de4fb13ed4c780c375bd6c6fb6e66fbb7fed60af4a8317c64b92f0",
    }
    if meta.sha not in accepted:
        raise ValueError(f"Unreviewed F550M revision {meta.sha}")
    initial, cont = maps(selection=True)
    new = np.load(cache / "gridcont.npy")
    raw = np.load(cache / "grid03.npy")
    np.testing.assert_array_equal(pick(raw, new), pick(initial, cont))
    print("F550M", meta.sha, "same 129 peaks")


def geometry_sensitivity(p, old, late, total, use):
    """Refit the residual affine terms beyond 22 arcsec, keeping the same matches."""
    from scipy.ndimage import gaussian_filter

    design = lambda xy: np.column_stack([np.ones(len(xy)), xy / R])
    delta = []
    with np.load("fields.npz") as data:
        for k, n in [("outer13", 125), ("outer25", 231)]:
            stars = data[k].astype(float)
            assert len(stars) == n and np.all(np.hypot(*stars[:, :2].T) > 440)
            fit_resid = np.linalg.lstsq(design(stars[:, :2]), stars[:, 2:], rcond=None)[
                0
            ]
            delta.append(design(p) @ fit_resid)
    rates = []
    for d, dt, offset in [
        (old, T1, delta[0]),
        (late, T2, delta[1] - delta[0]),
        (total, T1 + T2, delta[1]),
    ]:
        corrected = d.copy()
        corrected[["u", "v"]] -= 50 * offset / dt
        rates.append(fit(corrected[use])[0])
    print("Outer stars only, rates", rates)
    np.testing.assert_allclose(rates, [0.33855, 0.32618, 0.33014], atol=0.0001)
    y, x = p[:, ::-1].T + R
    line, reference = [
        gaussian_filter(np.nan_to_num(f), 1.1)[y, x] for f in maps(selection=True)
    ]
    for ceiling, count, rate in [(0.05, 121, 0.33187), (0.03, 119, 0.33273)]:
        keep = use & (reference / line < ceiling)
        estimate = fit(total[keep])[0]
        print("Smoothed continuum/line", ceiling, keep.sum(), estimate)
        assert keep.sum() == count and abs(estimate - rate) < 0.0001


def audit(cat, p, images, old, late, total, use, fast, models):
    geometry_sensitivity(p, old, late, total, use)
    # Fixed illustrations around reported ages, not draws from a common age likelihood.
    for age, error, reference in [
        (1738, 175, [8.462, 6.524, 4.979, 3.753]),
        (1948, 395, [8.587, 4.710, 2.433, 1.397]),
    ]:
        clocks = age + error * np.arange(-1, 3)
        losses = compare(
            late[use], {t: np.array([1000 / t, 0.0, 0.0, 0.0]) for t in clocks}
        ).mean()
        print("Age sensitivity", losses.to_dict())
        np.testing.assert_allclose(losses, reference, atol=0.001)
    assert tuple(cat.groupby("sample").size()) == (39, 182, 129)
    assert len(p) == 129 and use.sum() == 124 and use[fast].sum() == 63
    assert old.index[~quality(old)].tolist() == [12, 126]
    assert old.index[~use & quality(old)].tolist() == [61, 104, 106]
    assert np.array_equal(p, old[["x", "y"]].values)
    assert late.loc[use, "sector"].nunique() == 17

    def close(v, b, e=0.0006):
        np.testing.assert_allclose(v, b, atol=e, rtol=0)

    close(
        [
            fit(old[quality(old)])[0],
            fit(late[use])[0],
            fit(total[use])[0],
            diam(total[use]),
        ],
        [0.3385, 0.3256, 0.3298, 0.3277],
    )
    close(
        [ratecontrast(old[quality(old)]), ratecontrast(late[use])], [-0.0127, -0.0323]
    )
    close(center(fit(total[use])), [0.859, 0.685], 0.01)
    close(
        compare(late[use], models).mean().values,
        [1.208, 1.186, 1.698, 6.524, 4.710, 1.632],
        0.004,
    )
    for subset in (use, use & fast, use & (late.r > 10)):

        def improvement(w):
            s = compare(w, models)
            return np.array(
                [(s.scale1948 - s.free).mean(), (s.scale1738 - s.free).mean()]
            )

        val, se = jk(late[subset], improvement)
        print("gain", subset.sum(), val, se)
        assert (val > 3 * se).all()
        if subset.sum() == 63:
            close([*val, *se], [3.275, 5.322, 0.384, 0.438])
        if subset.sum() == 101:
            close(val[1], 5.347)
    for tag, d, k in other():
        if tag == "narrow":
            assert k.sum() == 75
            close(fit(d[k])[0], 0.3218)
        elif tag.startswith("star"):
            assert (d.check_mas > 25).sum() == {"star13": 4, "star25": 8}[tag]
            assert abs(fit(d[k])[0]) < 0.01
        else:
            assert k[use].sum() >= 80 and 0.29 < fit(d[k & use])[0] < 0.37
    a = pd.read_csv("calibration.csv")
    assert len(a) == 12 and (abs(a.input - a.rate) < 0.04).all()
    assert a["pass"].min() >= 120
    assert (pd.read_csv("archive.csv").sha.str.len() == 64).all()
    close(total.loc[use, "speed"].median(), 4.127, 0.005)
    # Reproduce only the numerical geometry in Banovetz et al. sections 2-3.
    # This cannot recover their handpicked trajectories or the 22 fastest knots.
    x = loc(old) - SITES["Finkelstein"]
    r = np.linalg.norm(x, axis=1)
    cosine = np.sum(x * vec(old), axis=1) / (r * old.speed)
    similar = quality(old) & (r > 8) & (cosine >= np.cos(np.deg2rad(20)))
    print(
        "Published geometry only",
        similar.sum(),
        old.speed[similar].mean(),
        old.speed[similar].max(),
        (similar & use).sum(),
        fit(late[similar & use])[0],
    )
    assert similar.sum() == 101 and (similar & use).sum() == 100
    close(
        [
            old.speed[similar].mean(),
            old.speed[similar].max(),
            fit(late[similar & use])[0],
        ],
        [4.471, 6.849, 0.3258],
    )
    # Retrospective selection stress on pixels, independently of motion matching.
    result = dilation(images, *maps(selection=True), p)
    close(result[:, 2], [0.34, 0.32, 0.12, 0.33, 0.34, 0.11, 0.34, 0.34, 0.11])
    close(result[6:8, :2], [[24970, 16], [1873, 9]])
    close(
        result[6:8, 5:9],
        [[0.6303, 0.9071, 0.8182, 0.7521], [0.4833, 0.7278, 0.6460, 0.5899]],
    )
    close(result[6:8, 9:], [[16, 16], [8, 8]])
    print(
        "PASS · 127 forecasts, 124 returns. Slower pattern scale replicated. Directional lag unresolved."
    )


def ledger(bundle):
    # Store the same quantities read from the registered maps. Keep rejected positions.
    cat, _p, images, old, _late, _total, use, _fast, _ = bundle
    rows = cat[["sample", "x", "y", "continuum", "wide"]].copy()
    for name, block in rows.groupby("sample", sort=False):
        indices = block.index
        points = block[["x", "y"]].values
        if name == "peak":
            rows.loc[indices, "status"] = np.where(
                ~quality(old), "early miss", np.where(use, "test", "late miss")
            )
        elif name == "figure":
            rows.loc[indices, "status"] = np.where(
                block.continuum < 0.03, "comparison", "crowded"
            )
        else:
            rows.loc[indices, "status"] = "sensitivity"
        a, b, c = [cut(q, points) for q in images]
        for tag, one, two, dt, span in [
            ("early", a, b, T1, 5),
            ("last", b, c, T2, 5),
            ("full", a, c, T1 + T2, 7),
        ]:
            if name != "peak" and tag == "last":
                continue
            d = table(points, one, two, dt, span=span)
            for key in ("u", "v", "rho"):
                rows.loc[indices, tag + "_" + key] = d[key].values
    return rows


if __name__ == "__main__":
    import sys

    if "--continuum" in sys.argv:
        from obtain import C

        check_continuum(C)
        raise SystemExit
    bundle = data(True)
    if "--export" in sys.argv:
        ledger(bundle).to_csv("positions.csv", index=False, float_format="%.9g")
    else:
        # The independent 2014 selection includes weak correlations for which the
        # subpixel optimizer differs by up to 0.00066 mas/yr across platforms.
        rebuilt, reference = ledger(bundle), bundle[0]
        alt = reference["sample"] == "line"
        xy = [k for k in reference if k.endswith(("_u", "_v"))]
        pd.testing.assert_frame_equal(
            rebuilt.loc[alt, xy],
            reference.loc[alt, xy],
            check_exact=False,
            rtol=0,
            atol=0.001,
        )
        pd.testing.assert_frame_equal(
            rebuilt.loc[~alt],
            reference.loc[~alt],
            check_exact=False,
            rtol=0,
            atol=0.0001,
        )
        pd.testing.assert_frame_equal(
            rebuilt.loc[alt].drop(columns=xy),
            reference.loc[alt].drop(columns=xy),
            check_exact=False,
            rtol=0,
            atol=0.0001,
        )
    sensitivities(*bundle)
    report_geometry(bundle[3], bundle[4], bundle[5], bundle[6])
    adversary(*bundle)
    audit(*bundle)
