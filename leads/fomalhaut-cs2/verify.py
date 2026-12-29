"""Offline replay from per-epoch Hubble contrasts and individual Webb scores."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

from positions import H25, W25, W26, sites, trials
from stis import CS, CS1, PIX, search


def read(root=Path(".")):
    with np.load(root / "maps.npz", allow_pickle=False) as f:
        maps = {k: f[k].astype(float) for k in f}
    return maps, json.loads((root / "audit.json").read_text(encoding="utf8"))


def contest(a, f=W25, matched=False):
    # Coordinates relative to the exact forecast, not to a rounded absolute cell.
    x, y = sites(CS - f, np.zeros(2), 30).T
    if matched:
        keep = np.isfinite(a[175 + y, 185 + x])
        x, y = x[keep], y[keep]
    c = a[175 + y, 185 + x]
    u, v = np.mgrid[-159:157:11, -165:65:17]
    use = u**2 + v**2 >= 23**2
    tab = a[175 + y[:, None] + u[use], 185 + x[:, None] + v[use]]
    valid = np.isfinite(tab).all(0)
    s = tab[:, valid].max(0)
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
        noise = (
            np.mean(error[s]) if correlated else np.linalg.norm(error[s]) / len(val[s])
        )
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


def model(dt, origin):
    # Circular comparison in deprojected belt coordinates.
    angle = np.deg2rad(-23.8)
    mat = np.array(
        [[np.sin(angle), -np.cos(angle)], [np.cos(angle), np.sin(angle)]]
    ) @ np.diag([1, np.cos(np.deg2rad(66))])
    xp, yp = np.linalg.solve(mat, origin)
    omega = np.sqrt(1.92 / 135.33**3) * 2 * np.pi

    def circle(sign):
        a = sign * omega * dt
        return mat @ np.array(
            [xp * np.cos(a) + yp * np.sin(a), yp * np.cos(a) - xp * np.sin(a)]
        )

    ua = origin / np.linalg.norm(origin)
    return {
        "published": origin + np.array([-12, 110]) * (365.25 * dt / 357.7),
        "belt": circle(1),
        "reverse": circle(-1),
        "fixed": origin,
        "radial": origin + ua * (ua @ np.array([-12, 110])) * (365.25 * dt / 357.7),
    }


def motion(d):
    old = search(d["discovery"], CS)["peak"]
    new = center(combined(d["web"])[0])
    dt = (60869 - 60206) / 365.25
    # Conservative working errors per axis, not formal centroid errors.
    sigma = np.hypot(25, 30)
    ds = new - old
    velocity = ds / dt
    radius = 7.704 * np.linalg.norm(old) / 1000
    scale = 4.74047 * 7.704 / 1000
    alt = model(dt, old)
    alt["background"] = old - np.array([719.72, -233.77])
    # Also profile out the scalar speed for ANY straight radial trajectory.
    unit = old / np.linalg.norm(old)
    alt["radial_fit"] = old + unit * (unit @ ds)
    return {
        "old": old,
        "new": new,
        "displacement": ds,
        "sigma": sigma,
        "velocity": velocity,
        "speed": np.linalg.norm(velocity) * scale,
        "uncertainty": sigma / dt * scale,
        "projected_au": radius,
        "vc": 29.7847 * np.sqrt(1.92 / radius),
        "rivals": {k: [*v, np.linalg.norm(new - v) / sigma] for k, v in alt.items()},
    }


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
    print(
        "DQ counts DNU, saturation, jump", bits, "jump omission at fixed noise", trimmed
    )
    np.testing.assert_allclose(
        trimmed,
        [3.195, 3.040, 1.470, 3.057, 2.336, np.nan, 3.143, np.nan],
        atol=0.001,
        equal_nan=True,
    )
    red = np.clip(d["web"][2:8], -4, 4)
    q = contest(np.minimum(red[::2].sum(0), red[1::2].sum(0)) / np.sqrt(3))
    print("Without F090W", q)
    assert (q["total"], q["exceed"]) == (168, 0) and np.isclose(
        q["fixed"], 2.932, atol=0.001
    )


def replay(d, b):
    assert len(b["inputs"]) == 316
    subtraction_audit(d, b)
    for g, loc in [("cs1", CS1), ("discovery", CS), ("test", CS)]:
        im = d[g]
        q = search(im, H25 if g == "test" else loc)
        res = trials(im, loc, loc + (H25 - CS))
        res.pop("null")
        print(g, q, res)
        if g != "test":
            assert np.linalg.norm(q["peak"] - loc) < PIX and q["snr"] > 4
        if g != "cs1":
            raw = d[g + "_plants"]
            for width in [2.1, 2.8]:
                z = raw[raw[:, 2] == width]
                print(
                    "implants",
                    width,
                    len(z),
                    np.sum((z[:, 5] >= 4) & (np.hypot(z[:, 3], z[:, 4]) < PIX)),
                    np.percentile(z[:, 3:5], [16, 84], axis=0),
                )
    assert (res["exceed"], res["count"]) == (11, 654)
    assert np.isclose(res["peak"], 3.3643, atol=0.001)
    assert min(v["at_full"] for v in b["deletions"] + b["splits"]) > 0
    assert b["strict"]["exceed"] == 58 and b["external"]["exceed"] == 0
    print("F200W", [(i["program"], i["exceed"], i["total"]) for i in b["f200"]])
    assert all(i["exceed"] / i["total"] > 0.01 for i in b["f200"])
    z = d["web"]
    joint, weak = combined(z)
    for k in range(0, 8, 2):
        print("Webb band", k, contest(z[k : k + 2].sum(0) / np.sqrt(2)))
    print("2026", contest(z[-1], W26))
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
    assert np.allclose(
        photometry(d)[2][:, 0], [0.313, 0.120, 0.058, 0.085, -0.076], atol=0.001
    )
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
    sol = motion(d)
    print(sol)
    assert (
        3.7 < sol["speed"] < 4.2
        and sol["rivals"]["belt"][-1] < 3
        and sol["rivals"]["fixed"][-1] > 4
    )
    assert np.allclose(sol["displacement"], [7.90, 194.37], atol=0.02)
    u = (61242 - 60206) / 663
    print(
        "MJD 61242 extrapolation, per-axis error, belt",
        sol["old"] + u * sol["displacement"],
        np.hypot((1 - u) * 25, u * 30),
        model(663 * u / 365.25, sol["old"])["belt"],
    )
    for k, pos in model((60869 - 60206) / 365.25, CS).items():
        x, y = (pos - W25) / 30
        print(k, pos, map_coordinates(joint, [[y + 175], [x + 185]], order=1)[0])
    print(
        "PASS — Hubble missed its cutoff. Webb weakens on disjoint exposures. Motion remains inconclusive."
    )


if __name__ == "__main__":
    par = argparse.ArgumentParser()
    par.add_argument("--archive", type=Path, default=Path("."))
    args = par.parse_args()
    d, b = read(args.archive)
    if args.archive.resolve() != Path.cwd():
        # Refuse silent input changes even if the headline test still passes.
        saved, ref = read()
        assert b["inputs"] == ref["inputs"], "Different upstream product or range"
        assert b["quality"] == ref["quality"], "Different DQ ranges"
        for k, info in ref["mosaic"].items():
            assert b["mosaic"][k]["sha256_science"] == info["sha256_science"]
        assert d.keys() == saved.keys()
        for k, v in d.items():
            np.testing.assert_allclose(
                v, saved[k], atol=1e-4, rtol=1e-5, equal_nan=True, err_msg=k
            )
    replay(d, b)
