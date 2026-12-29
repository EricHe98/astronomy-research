"""Independent native-frame processing of the same Webb visit, with additional bands."""

import argparse
import json
from pathlib import Path
import numpy as np

CS = np.array([-9588.0, 8415.0])
W25 = np.array([-9610.0, 8619.0])
W26 = np.array([-9623.0, 8732.0])


def sites(target, forecast, pix=30):
    # Parallel translations of the SAME search footprint. Start on integer
    # pixels, preserving the subpixel phases of the forecasts.
    dx, dy = (forecast - target) / pix
    n = int(np.ceil(150 / pix))
    ix, iy = np.rint(target / pix).astype(int)
    yy, xx = np.mgrid[-n - 1 : int(np.ceil(dy)) + n + 2, -n - 2 : n + 3]
    d = np.stack([xx + ix, yy + iy], axis=-1)
    # The circular prediction is inside this stadium. Include the entire arc.
    u = d - target / pix
    f = np.clip((u @ np.array([dx, dy])) / (dx * dx + dy * dy), 0.0, 1.0)
    inside = np.linalg.norm(u - f[..., None] * [dx, dy], axis=-1) <= 150 / pix
    belt = (
        [-15.0, 217.0] if dy * pix > 260 else ([-10.0, 140.0] if dy * pix < 209 else [-10.0, 145.0])
    )
    inside |= np.linalg.norm(u * pix - belt, axis=-1) <= 150
    return d[inside]


def read(root=Path(__file__).parent):
    with np.load(root / "maps.npz", allow_pickle=False) as f:
        maps = {k: f[k].astype(float) for k in f}
    return maps, json.loads((root / "audit.json").read_text(encoding="utf8"))


def contest(a, f=W25, matched=False, dense=False):
    # Coordinates relative to the exact forecast, not to a rounded absolute cell.
    x, y = sites(CS - f, np.zeros(2), 30).T
    if matched:
        keep = np.isfinite(a[175 + y, 185 + x])
        x, y = x[keep], y[keep]
    c = a[175 + y, 185 + x]
    if dense:
        u, v = np.mgrid[-159:157, -165:65]
    else:
        u, v = np.mgrid[-159:157:11, -165:65:17]
    use = u**2 + v**2 >= 23**2
    # Stream the footprint to avoid a 100 MB indexing temporary.
    u, v = u[use], v[use]
    assert 0 <= 175 + y.min() + u.min() and 175 + y.max() + u.max() < a.shape[0]
    assert 0 <= 185 + x.min() + v.min() and 185 + x.max() + v.max() < a.shape[1]
    s = np.full(len(u), -np.inf)
    for i, j in zip(y, x):
        np.maximum(s, a[175 + i + u, 185 + j + v], out=s)
    valid = np.isfinite(s)
    s = s[valid]
    radius = np.hypot(f[0] + 30 * v[valid], f[1] + 30 * u[valid]) / 1000
    annulus = abs(radius - np.linalg.norm(f) / 1000) < 0.2
    k = np.nanargmax(c)
    return {
        "fixed": a[175, 185],
        "peak": c[k],
        "loc": f + 30 * np.array([x[k], y[k]]),
        "exceed": np.sum(s >= c[k]),
        "total": len(s),
        "max_null": np.max(s),
        "area": len(c),
        "coverage": np.isfinite(c).sum(),
        "radius": [radius.min(), radius.max()],
        "near_radius": [sum(s[annulus] >= c[k]), sum(annulus)],
    }


def combined(z):
    a = np.clip(z[:8], -4, 4)
    return a.sum(0) / np.sqrt(8), np.minimum(a[::2].sum(0), a[1::2].sum(0)) / 2


def center(a):
    # 3x3 interpolation on the common 30 mas grid, evaluate once at the
    # maximum cell of the combined score.
    y, x = np.mgrid[-1:2, -1:2]
    b = a[174:177, 184:187]
    coef = np.linalg.lstsq(
        np.stack([x * x, y * y, x * y, x, y, x**0], -1).reshape(-1, 6),
        b.ravel(),
        rcond=None,
    )[0]
    u, v, w, g, h, _ = coef
    return W25 - 30 * np.linalg.solve([[2 * u, w], [w, 2 * v]], [g, h])


def photometry(d, correlated=False):
    # The scatter between rolls is an empirical floor. Add uncertainty in
    # throughput and an aperture/PSF allowance to the selected larger error.
    flux = np.array([0.29, 0.29, 0.15, 0.15, 0.097, 0.097, 0.075, 0.075, 0.29])
    lo, tr, hi = np.nanpercentile(d["added"] / flux[:, None], [16, 50, 84], axis=1)
    val = d["flux"] / tr
    error = d["noise"] / tr
    result = []
    for k in range(0, 9, 2):
        s = slice(k, k + 2)
        mean = val[s].mean()
        noise = np.mean(error[s]) if correlated else np.linalg.norm(error[s]) / len(val[s])
        stat = max(noise, np.ptp(val[s]) / 2)
        cal = np.hypot(0.15, np.mean((hi - lo)[s] / (2 * tr[s])))
        result.append([mean, np.hypot(stat, mean * cal)])
    return tr, val, np.array(result)


def fake(d):
    v = np.clip(d["fake"][:8], -4, 4)
    a = v.sum(0) / np.sqrt(8)
    b = np.minimum(v[::2].sum(0), v[1::2].sum(0)) / 2
    y, x = np.mgrid[-3:4, -3:4]
    k = np.nan_to_num(a, nan=-100).reshape(len(a), -1).argmax(1)
    ix = np.arange(len(k))
    dx, dy = x.ravel()[k], y.ravel()[k]
    peak = a[ix, dy + 3, dx + 3]
    err = 30 * (np.c_[dx, dy] + np.rint(d["places"] / 30)) - d["places"]
    return peak, b[:, 3, 3], err


def subtraction_audit(d, book):
    """Same search footprint and controls across all reductions, no re-centering the injections."""
    full = combined(d["web"])[1]
    split = d["disjoint"]
    z = np.vstack([full[None], split.min(1)])
    # Enforce identical coverage in the four maps for target AND controls.
    z[:, ~np.isfinite(z).all(0)] = np.nan
    results = [contest(row, matched=True) for row in z]
    print("Common support, full / unpaired / odd / even", results)
    assert all(r["area"] == 135 and r["total"] == 64 for r in results)
    np.testing.assert_array_equal([r["exceed"] for r in results], [0, 43, 30, 44])
    np.testing.assert_allclose(z[:, 175, 185], [4.142, 0.262, 1.235, 1.071], atol=0.001)
    raw = np.clip(d["channel"], -4, 4).reshape(3, 4, 2).sum(1) / 2
    np.testing.assert_allclose(raw, split[:, :, 175, 185], atol=0.001)
    flux = np.repeat([0.29, 0.15, 0.097, 0.075], 2)
    throughput = np.nanmedian(d["increment"] / flux[None, :, None], axis=2)
    weak = d["checks"].min(1)
    base = combined(d["fake"])[1][:, 3, 3]
    common = np.isfinite(weak).all(0) & np.isfinite(base)
    strong = common & (base >= full[175, 185])
    below = weak <= z[1:, 175, 185, None]
    print(
        "Injected flux fractions",
        throughput,
        "all valid / strong",
        common.sum(),
        strong.sum(),
    )
    print(
        "Strong implant medians / counts as weak",
        np.median(weak[:, strong], axis=1),
        below[:, strong].sum(1),
    )
    assert (
        common.sum(),
        strong.sum(),
        below[:, common].all(0).sum(),
        below[:, strong].all(0).sum(),
    ) == (113, 76, 5, 0)
    np.testing.assert_array_equal(below[:, strong].sum(1), [1, 2, 3])
    np.testing.assert_allclose(
        np.median(weak[:, strong], axis=1), [2.579, 2.787, 2.971], atol=0.001
    )
    assert len(book["quality"]) == 40
    flags = d["dq"].astype(int)
    assert flags.shape == (8, 5, 2, 7, 7)
    bits = [np.count_nonzero(flags & n) for n in [1, 2, 4]]
    assert bits == [40, 980, 128] and np.all(flags[:2] & 2)
    trimmed = d["jump"][:, 1] / d["noise"][:8]
    print("DQ counts DNU, saturation, jump", bits, "jump omission at fixed noise", trimmed)
    np.testing.assert_allclose(
        trimmed,
        [3.195, 3.040, 1.470, 3.057, 2.336, np.nan, 3.143, np.nan],
        atol=0.001,
        equal_nan=True,
    )
    red = np.clip(d["web"][2:8], -4, 4)
    q = contest(np.minimum(red[::2].sum(0), red[1::2].sum(0)) / np.sqrt(3))
    print("Without F090W", q)
    broad = contest(full, dense=True)
    omitted = contest(np.minimum(red[::2].sum(0), red[1::2].sum(0)) / np.sqrt(3), dense=True)
    assert (broad["exceed"], broad["total"]) == (0, 30345)
    assert (omitted["exceed"], omitted["total"]) == (9, 30872)
    np.testing.assert_allclose(
        [broad["peak"], broad["max_null"], omitted["peak"], omitted["max_null"]],
        [4.142, 3.941, 3.310, 3.893],
        atol=0.00051,
    )
    assert broad["near_radius"] == [0, 1029] and omitted["near_radius"] == [0, 1031]
    print("30 mas grid, all four bands then excluding F090W", broad, omitted)
    assert (q["total"], q["exceed"]) == (168, 0) and np.isclose(q["fixed"], 2.932, atol=0.001)


def replay(d, b):
    assert len(b["inputs"]) == 156
    assert [(i["exceed"], i["total"]) for i in b["f200"]] == [(213, 325), (186, 201), (80, 153)]
    subtraction_audit(d, b)
    print("F200W", [(i["program"], i["exceed"], i["total"]) for i in b["f200"]])
    assert all(i["exceed"] / i["total"] > 0.01 for i in b["f200"])
    z = d["web"]
    joint, weak = combined(z)
    assert contest(joint, dense=True)["exceed"] == 61
    np.testing.assert_allclose(center(joint), [-9595, 8616], atol=0.6)
    span = (60869 - 60206) / 357.7
    north_error = np.hypot((span - 1) * 21, span * 22)
    np.testing.assert_allclose(north_error, 44.5, atol=0.1)
    print("North error of July forecast in mas", north_error)
    for k in range(0, 8, 2):
        print("Webb band", k, contest(z[k : k + 2].sum(0) / np.sqrt(2)))
    july = contest(z[-1], W26, dense=True)
    assert (july["total"], july["exceed"]) == (56987, 4244)
    np.testing.assert_allclose(july["fixed"], -0.291, atol=0.001)
    print("July 2026, 5 F090W dithers, one orientation", july)
    print("unbounded", contest(z[:8].sum(0) / np.sqrt(8)))
    for roll in (0, 1):
        print("roll", roll, contest(np.clip(z[roll:8:2], -4, 4).sum(0) / 2))
    print("joint", contest(joint), "weaker roll", contest(weak))
    assert (
        contest(joint)["exceed"],
        contest(weak)["exceed"],
        contest(weak)["total"],
    ) == (1, 0, 167)
    assert np.isclose(joint[175, 185], 6.48, atol=0.01)
    assert np.nanargmax(weak) == 175 * weak.shape[1] + 185
    assert np.allclose(d["flux"], z[:, 175, 185] * d["noise"], atol=0.0002)
    assert np.allclose(d["leave"][:, -1], d["flux"][:8])
    print(
        "dither losses and shape",
        np.clip(d["leave"] / d["noise"][:8, None], -4, 4).sum(0) / np.sqrt(8),
    )
    print("throughput and fluxes", photometry(d))
    print("fully correlated noise stress", photometry(d, True)[2])
    assert np.allclose(photometry(d)[2][:, 0], [0.313, 0.120, 0.058, 0.085, -0.076], atol=0.001)
    assert np.isfinite(z[:8]).all(0).sum() == 67097
    peaks, low, err = fake(d)
    ok = np.isfinite(peaks)
    print(
        "fake stars",
        len(ok),
        ok.sum(),
        np.sum((peaks > 5) & (np.linalg.norm(err, axis=1) < 45)),
        np.percentile(err[ok], [16, 84], axis=0),
        np.sum(low >= 4),
    )
    assert np.sum((peaks > 5) & (np.linalg.norm(err, axis=1) < 45)) == 113


if __name__ == "__main__":
    par = argparse.ArgumentParser()
    par.add_argument("--archive", type=Path, default=Path(__file__).parent)
    args = par.parse_args()
    d, b = read(args.archive)
    if args.archive.resolve() != Path(__file__).parent.resolve():
        # Refuse silent input changes even if the headline test still passes.
        saved, ref = read()
        assert b["inputs"] == ref["inputs"], "Different upstream product or range"
        assert b["quality"] == ref["quality"], "Different DQ ranges"
        assert len(b["f200"]) == len(ref["f200"]) == 3
        for measured, expected in zip(b["f200"], ref["f200"], strict=True):
            for key in ("program", "visit", "dxy", "exceed", "total"):
                assert measured[key] == expected[key], key
            for key in ("flux", "fixed", "best"):
                np.testing.assert_allclose(measured[key], expected[key], rtol=1e-6, atol=1e-8)
        for k, info in ref["mosaic"].items():
            assert b["mosaic"][k]["sha256_science"] == info["sha256_science"]
        assert d.keys() == saved.keys()
        for k, v in d.items():
            np.testing.assert_allclose(v, saved[k], atol=1e-4, rtol=1e-5, equal_nan=True, err_msg=k)
    replay(d, b)
