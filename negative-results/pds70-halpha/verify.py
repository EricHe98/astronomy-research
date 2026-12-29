"""Offline replay of the PDS 70 F656N analysis."""

import argparse

import numpy as np
from scipy.ndimage import maximum_filter

from assess import GROUPS, budget, byroll, calibrate, coords, inputs, roster, scan
from hold import disjoint, measure, predict
from rivals import alternatives, shape, track
from trial import stress, transfer

UNIT = 7.3 / 2.41


def compute(d, known=None):
    """Recompute all three successive fits. Only the short replay reads saved trials."""
    out = {}
    for n in (2, 3, 4):
        print("Cumulative epochs", n, flush=True)
        rows, data = roster(d, GROUPS[:n])
        m = calibrate(rows, data)
        q = transfer(m) if known is None else known[f"trial{n}"]
        out[f"budget{n}"] = budget(m, q)
        out[f"roll{n}"] = byroll(m, n - 1)
        if n == 3:
            out["track"], out["track_grid"] = track(m, out["budget3"][0, 1::2])
        if known is not None:
            continue
        out[f"trial{n}"] = q
        out[f"response{n}"] = stress(rows, data, m)
        out["xy"], out[f"corr{n}"] = scan(m)
        if n == 2:
            out["roll1"] = byroll(m, 0)
            out["shape20"] = shape(m, 0, 0, 4.65)
            out["shape24"] = shape(m, 1, 1, 1.94)
        if n == 3:
            out["shape25"] = shape(m, 2, 1, 2.74)
            out["rivals"] = alternatives(m)
        for epoch in GROUPS[n:]:
            frozen = predict(m, *roster(d, [epoch]))
            out[f"predict{n}_{epoch}"] = measure(frozen)
            out[f"map{n}_{epoch}"] = scan(frozen)[1][0]
    if known is None:
        feb = roster(d, ["feb"])
        solo = calibrate(*feb)
        out["solo"] = measure(solo)
        out["shape_solo"] = shape(solo, 0, 1, 2.41)
        out["split"] = disjoint(*feb)
    return out


def screen(t):
    x = t[t[:, 1] > 80, 0]
    return np.array(
        [
            t[0, 0],
            np.median(x),
            x.std(ddof=1),
            (t[0, 0] - np.median(x)) / x.std(ddof=1),
            sum(x >= t[0, 0]),
            len(x),
        ]
    )


def recentered(e, n, k, p):
    z = standard(e[f"corr{n}"])[k]
    scores = []
    for j in range(0, 360, 10):
        q = coords(n, j)[k, p]
        if j and min(np.linalg.norm(coords(n)[k] - q, axis=1)) <= 80:
            continue
        scores.append(z[np.linalg.norm(e["xy"] - q, axis=2) <= 40].max())
    return sum(v >= scores[0] for v in scores[1:])


def standard(a):
    return (a - np.median(a, axis=-1, keepdims=True)) / a.std(axis=-1, keepdims=True)


def peak(o, im, q):
    idx = np.argwhere(maximum_filter(im, (7, 9), mode=("nearest", "wrap")) == im)
    pts = o[tuple(idx[np.argsort(-im[tuple(idx.T)])].T)]
    dist = np.linalg.norm(pts - q, axis=1)
    rank = np.where(dist <= 40)[0]
    return len(pts), int(rank[0] + 1) if len(rank) else 0, dist.min()


def backgrounds(t):
    """Sensitivity to smooth structure fitted outside both planet windows."""
    ang = np.deg2rad(np.arange(0, 360, 10))
    ok = t[:, 1] > 80
    result = []
    for order in (1, 2, 3):
        a = np.column_stack(
            [np.ones(36)]
            + [fn(ang * k) for k in range(1, order + 1) for fn in (np.cos, np.sin)]
        )
        resid = t[:, 0] - a @ np.linalg.lstsq(a[ok], t[ok, 0], rcond=None)[0]
        result.append([resid[0], resid[ok].std(ddof=a.shape[1])])
    return np.array(result)


def illumination(d, e, star):
    """Retrospective scale of isotropically reflected F656N light, in au."""
    _, data = roster(d, ["feb"])
    # Independent DQ audit in a 1.5-pixel radius about the fixed c coordinate.
    y, x = np.mgrid[-11:12, -11:12]
    uv = np.linalg.inv(data["cd"]) @ coords(3)[-1, 1] + data["xy"]
    near = np.hypot(x - uv[:, 0, None, None], y - uv[:, 1, None, None]) < 1.5
    assert np.all((near & (data["dq"] == 0)).any(axis=(1, 2)))
    flags, counts = np.unique(data["dq"][near], return_counts=True)
    assert dict(zip(flags, counts, strict=True)) == {0: 1229, 16: 132, 4096: 4}
    # Unit scattering efficiency, isotropic phase function. Stellar rate is
    # the measured 30-pixel aperture. This ignores aperture loss and extinction.
    rate, error = e["budget3"][:2, 5]
    deblended = backgrounds(e["trial3"][:, 5])[-1, 0]
    rho = np.linalg.norm(coords(3)[-1, 1]) * 112.4 / 1000
    r_iso = 2 * np.array([rho, 34.0, 34.0]) * np.sqrt([rate, rate, deblended] / star)
    print("Effective radii, projected, 34 au, background-subtracted at 34 au", r_iso)
    np.testing.assert_allclose(r_iso, [1.21, 1.78, 1.23], rtol=0, atol=0.005)
    np.testing.assert_allclose(r_iso[1] * error / (2 * rate), 0.23, rtol=0, atol=0.005)
    np.testing.assert_allclose((r_iso[1] / 1.2) ** 2, 2.21, rtol=0, atol=0.005)
    np.testing.assert_allclose((r_iso[1] / 3.5) ** 2, 0.26, rtol=0, atol=0.005)


def tracks(e):
    """Reproduce the paired score differences. Scores are not chi-square tails."""
    t = e["track"]
    motion = t[:, [2, 10, 18]] - t[:, [6, 14, 22]]
    controls = motion[t[:, 1] > 80]
    np.testing.assert_allclose(t[0, 3:6], e["budget3"][0, 1::2], rtol=1e-8)
    np.testing.assert_allclose(t[0, [2, 6]], [553.81, 521.52], rtol=0, atol=0.01)
    assert len(controls) == 24
    right = np.sum(controls[:, 1] > 0), np.sum(controls[:, 2] < 0)
    assert right == (18, 18)
    assert controls[:, 2].max() < motion[0, 0]
    print("Moving minus fixed sky gain", motion[0, 0], "correct injections", right)
    grid = e["track_grid"]
    np.testing.assert_allclose(grid[0, 3:11], t[0, 2:10], rtol=1e-8)
    for k in (0, 1):
        part = grid[grid[:, 0] == k]
        assert len(part) == 13
        best = part[:, [3, 7, 11, 12]].max(axis=0)
        expected = [[667.07, 650.64, 652.72, 644.33], [959.02, 942.23, 944.68, 932.49]]
        np.testing.assert_allclose(best, expected[k], atol=0.005, rtol=0)
        print("Shared translation, width", k, "all and dark 2020", best.round(2))
    for name, trial, nominal in zip(
        ["early fit", "solo", "extreme", "inner", "March"],
        [e["predict2_feb"], e["solo"], *e["split"], e["predict3_march"]],
        [20, 27, 6, 4, 0],
        strict=True,
    ):
        row = trial[:, 1]
        ctrl = row[row[:, 1] > 80]
        response = np.median(ctrl[:, 2:], axis=0)
        injected = ctrl[:, 0, None] - np.median(ctrl[:, 0]) + 2.41 * ctrl[:, 2:]
        recovered = (injected > 3 * ctrl[:, 0].std(ddof=1)).sum(0)
        print(
            "Transfer",
            name,
            response.round(3),
            "high recovered",
            recovered,
            "of",
            len(ctrl),
        )
        assert recovered[1] == nominal
        assert len(ctrl) == 28 and len(response) == 3 and np.all(response > 0)


def recentered_background(e):
    """Retrospective change in c's reference level, without moving the aperture.

    The pre-specified amplitude uses no offset. This sensitivity subtracts the
    median control at each epoch within the same three-epoch stellar fit.
    """
    j = [3, 5]
    b = e["budget3"][:, j]
    zero = np.array([screen(e["trial3"][:, k])[1] for k in j])
    rate = b[0] - zero
    err = np.hypot(b[2:].max(axis=0), rate * np.hypot(0.10, 0.15))
    return zero, rate, err


def check(d, e):
    # Rounding tolerances are for comparing printed values only.
    def agree(x, y, tol=0.01):
        np.testing.assert_allclose(x, y, rtol=0, atol=tol)

    def tail(t, observed):
        v = screen(t)
        assert v[4] == observed
        return v

    stars = []
    for k, name in enumerate(GROUPS):
        rows, _ = roster(d, [name])
        assert len(rows) == [162, 216, 192, 24][k]
        assert sum(r["t"] for r in rows) == [3240, 12888, 10560, 1416][k]
        stars.append(np.median([r["rate"] for r in rows]))
        n = max(2, k + 1)
        b = e[f"budget{n}"][:, 2 * k : 2 * k + 2]
        for p in range(2):
            trial = e[f"trial{n}"][:, 2 * k + p]
            stats = tail(trial, [[0, 0], [6, 0], [4, 0], [25, 4]][k][p])
            assert recentered(e, n, k, p) == [[0, 1], [8, 0], [14, 0], [26, 12]][k][p]
            info = peak(e["xy"], standard(e[f"corr{n}"])[k], coords(n)[k, p])
            count, rank, _ = info
            assert rank == [[1, 0], [0, 1], [0, 1], [0, 0]][k][p]
            if rank:
                assert stats[3] > 3 and count == [8, 7, 9][k]
            agree(stats[0], b[0, p], 1e-8)
            ctrl = trial[trial[:, 1] > 80]
            trials = ctrl[:, 0, None] - stats[1] + ctrl[:, 2:] * [5.7, 2.41][p]
            recovered = int((trials > 3 * stats[2]).sum())
            if k < 3:
                assert recovered == [[135, 132], [113, 100], [31, 137]][k][p]
            print(
                name,
                "bc"[p],
                "flux ± scale",
                np.round(b[:2, p] * UNIT, 3),
                "angular",
                stats.round(3),
                "peaks, rank (0 missed), distance",
                info,
                "injections",
                recovered,
                trials.size,
            )
    feb = e["budget3"][:2, 4:] * UNIT
    mar = e["budget4"][:2, 6:] * UNIT
    agree(feb, [[13.64, 8.30], [7.33, 2.15]])
    agree(mar, [[-10.08, 6.30], [9.34, 5.89]])
    agree(e["roll3"][:, 3], [2.37, 2.68, 2.75, 3.47])
    agree(e["response3"][-1], 0.95)
    illumination(d, e, stars[-2])
    tracks(e)
    scale = stars[-1] / stars[-2]
    for a in [1, scale]:
        print(
            "March distance", a, abs(mar[0] - a * feb[0]) / np.hypot(mar[1], a * feb[1])
        )
    agree(backgrounds(e["trial3"][:, 5])[:, 0], [1.858, 1.54, 1.31])
    agree(backgrounds(e["solo"][:, 1])[:, 0], [2.926, 3.008, 2.496])
    agree(backgrounds(e["trial2"][:, 3])[:, 0], [1.769, 0.95, -0.267])
    a = e["trial3"]
    for j in [1, 3]:
        ok = (a[:, 5, 1] > 80) & (a[:, j, 1] > 80)
        v, err = e["budget3"][:2]
        assert (a[ok, 5, 0] - a[ok, j, 0]).std(ddof=1) < np.hypot(err[5], err[j])
        agree((v[5] - v[j]) / np.hypot(err[5], err[j]), {1: 2.64, 3: 1.44}[j])
    agree(
        e["budget2"][:2] * UNIT, [[14.07, 2.17, 3.91, 5.88], [3.74, 1.39, 4.07, 2.17]]
    )
    agree(e["budget4"][0, 5] * UNIT, 8.25)
    agree(e["shape25"][0, 5:7], [-1.03, 7.07])
    for j, lo, hi in [
        (1, 1.0, 21),
        (3, 1.0, 15),
        (4, 1.2, 0),
        (5, 1.0, 32),
        (7, 2.41, 1),
    ]:
        b = e[f"trial{max(2, 1 + j // 2)}"][:, j]
        x = b[b[:, 1] > 80]
        assert (
            np.count_nonzero(
                x[:, 0, None] - np.median(x[:, 0]) + lo * x[:, 2:]
                > 3 * x[:, 0].std(ddof=1)
            )
            == hi
        )
    high, low = [
        abs(feb[0, 1] - v) / np.hypot(feb[1, 1], s) for v, s in [(7.3, 1.3), (3.1, 0.3)]
    ]
    agree([high, low], [0.40, 2.39])
    zero, rate, err = recentered_background(e)
    z = (rate[1] * UNIT - 3.1) / np.hypot(err[1] * UNIT, .3)
    rise = rate[1] - rate[0]
    print("c: backgrounds, adjusted rates, errors, Feb vs 2018, rise/errors",
          zero, rate, err, z, rise, rise / np.linalg.norm(err))
    agree(zero, [-.349,.204],.001)
    agree([rate[1] * UNIT,z,rise],[7.68,2.18,.69])
    # Time and orientation are confounded in the original two-epoch fit.
    rows, _ = roster(d, [GROUPS[1]])
    roll = e["roll2"]
    epochs = []
    for row in roll:
        mjd = [r["mjd"] for r in rows if round(r["angle"]) == row[0]]
        assert len(mjd) == row[1]
        months = {str(np.datetime64("1858-11-17") + np.timedelta64(int(t), "D"))[:7] for t in mjd}
        assert len(months) == 1
        epochs.append(months.pop())
    for month in sorted(set(epochs)):
        group = roll[np.array(epochs) == month]
        values = group[:,3]
        print(month, "orientation, c rate", group[:,[0,3]])
        agree([values.min(), values.max()], {"2024-04":[1.148,1.687], "2024-05":[3.692,4.144]}[month],.001)
    assert high < 2 and low < 3
    agree(tail(e["predict2_feb"][:, 1], 0)[3], 2.90)
    tail(e["predict3_march"][:, 1], 7)
    agree(tail(e["solo"][:, 1], 0)[3], 5.75)
    agree([tail(t[:, 1], 0)[3] for t in e["split"]], [2.74, 3.09])
    h = e["rivals"][:, :, :, 3].max(2)
    ok = e["trial3"][:, 5, 1] > 80
    agree(h[0], [564.18, 485.29, 474.64, 828.67, 719.99, 703.88])
    for i in (0, 3):
        delta = h[:, i] - h[:, i + 1 : i + 3].max(1)
        assert delta[0] > delta[ok].max()
    for name, count in zip(
        ["shape20", "shape24", "shape25", "shape_solo"], [131, 6, 11, 2], strict=True
    ):
        z = e[name]
        assert np.count_nonzero(z[z[:, 0] > 80, 7:] >= z[0, 4] - z[0, 3]) == count
    print("State distances", high, low, ". Source passed, state and size unresolved.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument(
        "--full",
        action="store_true",
        help="Repeat injections, scans and alternative fits too",
    )
    mode.add_argument(
        "--write", action="store_true", help="Rebuild evidence after running checks"
    )
    args = p.parse_args()
    d = inputs()
    if args.write:
        e = compute(d)
        check(d, e)
        np.savez_compressed("evidence.npz", **e)
    else:
        with np.load("evidence.npz") as f:
            e = dict(f)
        now = compute(d, None if args.full else e)
        if args.full:
            assert e.keys() == now.keys()
        for name, value in now.items():
            np.testing.assert_allclose(
                value, e[name], rtol=2e-7, atol=1e-7, err_msg=name
            )
        check(d, e)
    print("PASS")
