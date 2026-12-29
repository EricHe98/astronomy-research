"""Offline checks from published delays, extracted profiles and HST residuals."""

from pathlib import Path
import sys
import hashlib
import numpy as np
from numpy.testing import assert_allclose as close
from forecast import XY, REGION, ANGLE, D_PC, speed, bracket, DELAY, LOW, HIGH
from velocity import benchmarks, profile, injection
from geometry import test_geometry, distance, lag
from flash import RADII
from patches import masks, S

HERE = Path(__file__).resolve().parent


def peaks(v, Y):
    return np.array([profile(v, y)[0][0] for y in Y])


def group(u):
    return np.stack(
        [u[..., (0, 2)].mean(-1), u[..., (1, 3)].mean(-1), u[..., (4, 5)].mean(-1)],
        axis=-1,
    )


def hst(data):
    t = data["mjd"] - 55665.29
    print("WFC3 days since eruption", t.round(2))
    assert len(t) == 19 and np.all(np.diff(t[:10]) > 0)
    im = data["echo"]
    ph = data["phot"]
    ex = ph[:, :, 4]
    rank = (ex[1:] >= ex[0]).sum(axis=0)
    print("angular controls", rank, "of 71")
    assert np.array_equal(rank, [0, 11, 8, 20, 0, 0])
    for j, (x, y) in enumerate(masks()):
        flux = im[
            int(j >= 2),
            np.rint(y / S + 250).astype(int),
            np.rint(x / S + 250).astype(int),
        ]
        pos = np.average([x, y], axis=1, weights=np.maximum(np.nan_to_num(flux), 0))
        close(pos, ph[0, j, :2], atol=1e-5)
        close(np.nanmean(flux), ex[0, j], atol=2e-8)
        close(pos * ANGLE[j] / np.linalg.norm(pos), XY[j], atol=1e-5)
    print(
        "HST radius, residual x1000",
        np.round(ph[0, :, 2], 2),
        np.round(1000 * ex[0], 2),
    )
    a = data["association"]
    print(
        "F658N rotations at least as bright", np.sum(a[:, 1:] >= a[:, 0, None], axis=1)
    )
    inj = data["implants"]
    print(
        "30 implants",
        inj[:, :, 1].max(),
        "arcsec max error, mean residual <=0",
        np.sum(inj[:, :, 0] <= 0),
    )
    assert (
        inj.shape == (5, 6, 3)
        and inj[:, :, 1].max() < 0.21
        and np.sum(inj[:, :, 0] <= 0) == 2
    )
    for g in data["flash"]:
        for j, (sector, ix) in enumerate([(18, 1), (54, 1), (0, 2)]):
            ir = np.nanargmax(g[:, sector, ix])
            diff = g[ir, :, ix] - g[ir, :, 3 - ix]
            print(
                "NSW"[j],
                round(RADII[ir], 1),
                "arcsec F656N change, sector scatter x1000",
                np.round([diff[sector] * 1000, np.nanstd(diff) * 1000], 2),
            )
            assert (
                diff[sector] > np.nanstd(diff)
                and abs(RADII[ir] - [5.6, 5.3, 3.3][j]) < 0.11
            )


def score_range(d, obs, err, subset):
    """Exact extremal sector sum with shared (age, systemic) for a subset.

    Delay and radial endpoints are independent by patch. The distance to the
    allowed prediction interval is convex in (inverse age, systemic), so a
    constrained least-squares minimum and the four corners suffice.
    """
    from scipy.optimize import least_squares
    from itertools import product

    lo = speed(d, DELAY - LOW, ANGLE + 0.2)[subset]
    hi = speed(d, DELAY + HIGH, ANGLE - 0.2)[subset]
    scale = np.sqrt(2) * err[subset]  # two members in each sector

    def residual(x, worst=False):
        s, g = x
        a = (s * lo + g - obs[subset]) / scale
        b = (s * hi + g - obs[subset]) / scale
        if worst:
            return np.maximum(abs(a), abs(b))
        return np.maximum(a, 0) + np.minimum(b, 0)

    limits = ([145 / 165, 60], [145 / 130, 120])
    fit = least_squares(residual, [1, 90], bounds=limits, gtol=1e-12)
    assert fit.success
    corners = list(product(*zip(*limits)))
    best = 2 * fit.cost
    assert all(best <= np.sum(residual(x) ** 2) + 1e-6 for x in corners)
    worst = max(np.sum(residual(x, True) ** 2) for x in corners)
    return best, worst


def doppler(data):
    cube = []
    shift = []
    ridge = []
    for k in (0, 1, 2):
        v = data[f"v{k}"]
        spec = data[f"target{k}"]
        cover = data[f"cover{k}"]
        good = cover >= 0.70
        print("MUSE", k, "coverage", cover.round(2))
        assert np.array_equal(good, [True] * 6 if k < 2 else [False] * 5 + [True])
        for i in np.where(good)[0]:
            ps = [profile(w, s[i])[0] for w, s in zip(v, spec)]
            if k < 2:
                assert ps[0][0][1] >= 5
                if i == 0:
                    for oxygen in ps[1:]:
                        assert oxygen[0][0] > 400 and oxygen[0][1] >= 5
                        assert oxygen[1][0] < 0 and oxygen[1][1] >= 5
            print(REGION[i], *[np.round(z, 1).tolist() for z in ps])
        if k == 2:
            assert abs(ps[0][0][0] - 269.3) < 0.2
            continue
        ref = peaks(v[0], data[f"ref{k}"])
        mid = [
            np.median(ref[(ref[:, 1] >= 5) & (benchmarks()[:, 0] * a > 0), 0])
            for a in (-1, 1)
        ]
        print("E/W", np.round(mid, 1), "midpoint", round(np.mean(mid), 2))
        assert mid[1] - mid[0] > 400 and abs(np.mean(mid) - 90) > 70
        blanks = data[f"blank{k}"]
        check = injection(v[0], blanks[0], k)
        print(
            "9 arcsec",
            check,
            "20 arcsec >=5",
            np.sum(peaks(v[0], blanks[1])[:, 1] >= 5),
        )
        assert check == [(10, 766, 683, 768), (13, 766, 644, 768)][k]
        hb = peaks(v[0], spec[0])[:, 0]
        star = data[f"star{k}"][0]
        flank = (abs(v[0] - 90) > 1250) & (abs(v[0] - 90) < 2100)
        scale = np.median(spec[0][:, flank], axis=1) / np.median(star[flank])
        stress = peaks(v[0], spec[0] - 2 * scale[:, None] * star)[:, 0]
        print("subtract twice continuum-scaled binary", np.round(stress - hb, 2))
        assert abs(stress - hb).max() < 2
        for l in (0, 1, 2):
            p = peaks(v[l], spec[l])[:, 0]
            poly = np.stack(
                [
                    peaks(v[l], u)[:, 0]
                    for u in data[f"wings{k}"][:, :, l, :].transpose(1, 0, 2)
                ]
            )
            print("polygon, weighted", l, np.round(poly, 1))
            assert np.all(poly[:, 0] < -130 if l == 0 else poly[:, 0] > 400)
            assert p[0] < -150 if l == 0 else p[0] > 400
        across = peaks(v[0], data[f"across{k}"])
        print(
            "N1 blue over all spaxel-centered apertures",
            np.sum(across[:, 0] < 0),
            len(across),
        )
        shift.append(np.stack([peaks(v[0], q)[:, 0] for q in data[f"offset{k}"]]))
        cube.append(np.stack([peaks(v[0], q) for q in data[f"ring{k}"]]))
        ridge.append(peaks(v[0], data[f"ridges{k}"])[:, 0])
    cube = np.array(cube)
    h = cube[:, :, :, 0].mean(axis=0)
    good = (cube[:, :, :, 1] >= 5).all(axis=(0, 2))
    assert good.sum() == 66
    err = np.maximum(60.0, abs(np.asarray(shift) - h[0]).max(axis=(0, 1)))
    print("HB km/s", h[0].round(2), "scales", err)
    close(err, 60)
    close(h[0], [-155.66, -62.57, -49.56, 26.40, 246.96, 285.44], atol=0.02)
    for d in distance(data):
        print(
            "pc",
            round(d),
            "at gamma=0 days",
            np.round(lag(d, ANGLE, h[0]), 1),
            "at +90",
            np.round(lag(d, ANGLE, h[0], 90), 1),
        )
        print(
            "F656N ridge additional response days",
            np.round(
                [164.59, 164.59, 215.57]
                - lag(d, np.array([5.6, 5.3, 3.3]), np.mean(ridge, axis=0)),
                1,
            ),
        )
    print("west minus mean N/S", h[0, 4:].mean() - h[0, :4].mean())
    for d in [*D_PC, None]:
        p = speed(d) if d else np.zeros(6)
        print("pc", d, "W-N/S", round(p[4:].mean() - p[:4].mean(), 1))
        for g in (90, 105.66, 28, 0):
            cost = group(((h - g - p) / err) ** 2)
            rank = ((cost.sum(1) <= cost[0].sum()) & good).sum() - 1
            print(
                "gamma",
                g,
                "NS west",
                np.round([cost[0, :2].sum(), cost[0, 2]], 2),
                "as good /65",
                rank,
            )
            if g == 90 and d:
                close(
                    cost[0, :2].sum(),
                    {2600: 108.65, 3550: 64.40, 4800: 15.11}[d],
                    atol=0.01,
                )
            if d == 4800 and g == 90:
                assert rank == 7 and abs(h[0, -1] - g - p[-1]) > 120
        if d:
            # Lower envelope, each patch allowed its own age and systemic within the shared ranges.
            # Also report simultaneous fits at the nominal and alternate systemic velocities above.
            limits = np.array(
                [
                    score_range(d, h[0], err, part)
                    for part in (slice(4), slice(4, 6), slice(6))
                ]
            )
            print("shared nuisance bounds NS / W / all", limits.round(3))
            close(
                limits[2],
                {2600: [73.75, 196.45], 3550: [37.37, 133.82], 4800: [3.86, 54.19]}[d],
                atol=0.006,
            )
            assert limits[2, 0] >= limits[:2, 0].sum() - 1e-6
            low, high = bracket(d)
            print(
                "optimistic absolute misses over gamma 60-120",
                np.round(
                    np.maximum.reduce([low + 60 - h[0], h[0] - high - 120, np.zeros(6)])
                ),
            )
    return h[0]


def main():
    src = HERE / "extracted.npz"
    assert (
        hashlib.sha256(src.read_bytes()).hexdigest()
        == "a22e61d34fa605e89123941203cf57f1d8c36f4e31899087cc7b46065bb871a6"
    )
    with np.load(src, allow_pickle=False) as data:
        if "--compare" in sys.argv:
            with np.load(
                HERE.parents[1] / "data/cache/extracted.npz", allow_pickle=False
            ) as rebuilt:
                assert set(data.files) == set(rebuilt.files)
                for key in data.files:
                    if data[key].dtype.kind in "US":
                        np.testing.assert_array_equal(data[key], rebuilt[key])
                    else:
                        close(
                            data[key],
                            rebuilt[key],
                            rtol=2e-5,
                            atol=1e-7,
                            equal_nan=True,
                            err_msg=key,
                        )
        assert data["source_id"].item() == "5628258258606112768"
        assert (
            abs(data["ra"] - 136.172928) < 1.0e-5
            and abs(data["dec"] + 32.379861) < 1.0e-5
        )
        assert abs(data["parallax_error"] - 0.021116287) < 1e-6
        close(data["parallax"], 0.3270224, atol=1e-6)
        close(data["tentative_parallax_bias"], -0.05740411, atol=1e-6)
        hst(data)
        doppler(data)
        test_geometry(data)
        assert data["cover2"][4] < 0.7 and data["cover2"][5] > 0.95
    print("PASS. No distance selected. Echo geometry conditional on published lags.")


if __name__ == "__main__":
    main()
