"""Retrospective checks. All numeric inputs are tracked, no archive/cache imports."""

import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import shift
from scipy.optimize import least_squares

root = Path(__file__).resolve().parent
# Gaia DR4 projected offsets (north, east), at the 2017.5 reference epoch.
offset = np.array([5.113, -3.889]) / 1.375
Y, X = np.mgrid[-10:11, -10:11]
core = np.hypot(X, Y) <= 8.5


def lin(m, p, n):
    use = core & np.isfinite(m + p + n)
    design = np.array([p, n, np.ones_like(p)])[:, use].T
    return np.linalg.lstsq(design, m[use], rcond=None)[0]


def phot(maps, mags, exclude=-1):
    # Reference stamps were divided by the frame's field zero point.
    # Derive the actual PSF for each visit. Preserve the WISE flux scale.
    rel = 10 ** (-0.4 * (mags - 10))
    bank = maps[1:] / rel[:, None, None]
    idx = np.arange(len(bank)) != exclude
    psf = np.nanmedian(bank[idx], axis=0)
    assert np.isfinite(psf).all()
    second = shift(psf, offset)
    return lin(maps[0], psf, second), psf, bank


def fit_visits(path=root / "visits.npz"):
    data = np.load(path)
    rows = []
    stacks = []
    for j, (mjd, b, n) in enumerate(data["meta"]):
        b = int(b)
        ok = data["counts"][j, 1:] >= 4
        maps = data["maps"][j].astype(float)[np.r_[True, ok]]
        mag = data["mags"][ok, b - 1]
        coeff, p, bank = phot(maps, mag)
        # Control fits include a fictitious second star in the same direction.
        # Each tested star is removed from the PSF bank.
        control = {}
        for k, name in enumerate(data["controls"][ok]):
            _, pk, _ = phot(maps, mag, k)
            control[name] = lin(bank[k], pk, shift(pk, offset))[0]
        rows.append(
            dict(
                t=mjd,
                band=b,
                n=int(data["counts"][j, 0]),
                primary=coeff[0],
                other=coeff[1],
                **control,
            )
        )
        stacks.append((maps[0], p))
    return pd.DataFrame(rows), stacks


def diffs(df, stacks):
    # Subtract a static two-star scene through each visit's own PSF,
    # then localize any unexplained light without fixing its position.
    stats = []
    plots = []
    for i in np.flatnonzero(df.t.between(58530, 58760)):
        assert 320 < df.iloc[i].t - df.iloc[i - 4].t < 410
        curr, prev = df.iloc[i], df.iloc[i - 4]
        image, p = stacks[i]
        old, q = stacks[i - 4]
        diff = image - old - prev.primary * (p - q) - prev.other * shift(p - q, offset)
        diff -= np.nanmedian(diff[~core])
        use = core & np.isfinite(diff)

        def cost(dx):
            z = shift(p, dx)[use]
            a = diff[use]
            a = a - a.mean()
            z = z - z.mean()
            return a - (a @ z) / (z @ z) * z

        a, b = [
            least_squares(cost, start, bounds=(-6, 6), diff_step=1e-4)
            for start in (np.array([0.02, 0.02]), offset)
        ]
        assert a.success and b.success
        best = min([a, b], key=lambda v: v.cost)
        # Ratio of map residual sums is descriptive. Pixels are correlated.
        ratio = np.sum(cost(offset) ** 2) / np.sum(cost(np.zeros(2)) ** 2)
        stats.append(
            [
                curr.t,
                curr.band,
                curr.primary / prev.primary - 1,
                curr.other / prev.other - 1,
                *best.x * 1.375,
                np.linalg.norm(best.x) * 1.375,
                ratio,
            ]
        )
        plots.append(diff)
    return np.array(stats), np.array(plots)


def scatter(df):
    out = []
    for b, g in df.groupby("band"):
        d = g.iloc[:, 3:] / g.iloc[:, 3:].shift(2) - 1
        # Visit-level RMS, with all control changes retained. Use the
        # larger of the field ensemble and the target before/after the event.
        ctl = d.iloc[:, 2:].to_numpy().flatten()
        event = g.t.between(58530, 58760)
        quiet = d.primary[~(event | event.shift(2, fill_value=False))].dropna().values
        out.append(
            [
                b,
                np.isfinite(ctl).sum(),
                np.nanmedian(ctl),
                np.nanmean(ctl**2) ** 0.5,
                np.mean(quiet**2) ** 0.5,
            ]
        )
    return np.array(out)


ob = json.loads(gzip.decompress((root / "optical.json.gz").read_bytes()))
lo, hi = 55197 + 3377.773, 55197 + 3509.265


def asassn(key="good", band="g"):
    a = pd.DataFrame(ob[key])
    a = a[a.band == band].copy()
    # Same camera, adjacent quieter observing seasons. Leave out all of
    # 2018/19 and 2019/20. For recurrence use the other cameras' own medians.
    ref = a[a.t.between(57936, 58300) | a.t.between(59032, 59397)]
    cnt = ref.groupby("camera").size()
    baseline = ref.groupby("camera").mag.median()[cnt >= 10]
    a["dm"] = a.mag - a.camera.map(baseline)
    a = a.dropna(subset=["dm"])
    nights = a.groupby("day").agg(t=("t", "median"), dm=("dm", "median"))
    win = nights[nights.t.between(lo, hi)]
    noise = nights[nights.t.between(57936, 58300) | nights.t.between(59032, 59397)]
    # All other same-date seasons, retaining low nights.
    ctr = []
    for y in range(-2, 8):
        if y == 0:
            continue
        g = nights[nights.t.between(lo + 365.25 * y, hi + 365.25 * y)]
        if len(g) >= 3:
            ctr.append([y, len(g), g.dm.median()])
    floor = max(np.mean(noise.dm**2) ** 0.5, np.mean(np.array(ctr)[:, 2] ** 2) ** 0.5)
    return a, nights, win, noise, np.array(ctr), floor


def history():
    a = pd.DataFrame(ob["asas3"], columns=["field", "t", "mag", "err"])
    a = a[a.groupby("field").mag.transform("size") >= 10].copy()
    a["dm"] = a.mag - a.groupby("field").mag.transform("median")
    return a.groupby(a.t.astype(int)).median(numeric_only=True)


def gaia(key="dr4"):
    g = pd.DataFrame(ob[key]).sort_values("g_obs_time")
    g["t"] = g.g_obs_time + 55197.0
    for col in ("g_mag", "bp_mag", "rp_mag"):
        g[col] -= g.loc[g.t < 58400, col].median()
    return g


def season_range(nights):
    # Coverage experiment: move a flat 131 d, 0.15 mag dip across all
    # integer-day starts outside the known event, holding the zero points.
    x = nights.t.to_numpy()
    starts = np.arange(np.ceil(x.min()), np.floor(x.max() - 131) + 1)
    starts = starts[(starts + 131 < lo) | (starts > hi)]
    cuts = np.searchsorted(x, starts)
    ends = np.searchsorted(x, starts + 131, side="right")
    med = np.array(
        [
            np.median(nights.dm.to_numpy()[i:j]) if j - i >= 3 else np.nan
            for i, j in zip(cuts, ends)
        ]
    )
    return med


def optstats():
    for key in ("good", "inclusive"):
        a, n, w, r, c, s = asassn(key)
        z = season_range(n)
        print(
            key,
            len(n),
            len(w),
            len(r),
            w.dm.median(),
            w.t.diff().max(),
            s,
            len(z),
            np.isfinite(z).sum(),
            (z + 0.15 >= max(0.08, 3 * s)).sum(),
            (z >= max(0.08, 3 * s)).sum(),
        )
        print(c.round(4).tolist())
        print(a[a.t.between(lo, hi)].groupby("camera").dm.agg(["size", "median"]))
    g = gaia()
    d = g[g.t.between(lo - 0.10, 58770)]
    print(
        "Gaia",
        len(d),
        d.g_mag.min(),
        d.g_mag.max(),
        g[g.t < 58400].g_mag.std(),
        d.bp_mag.count(),
        (d.bp_mag - d.rp_mag).median(),
    )
    other = gaia("gnear")
    print("neighbour", other[other.t.between(lo - 0.10, 58770)].g_mag.median())
    print(
        "RV",
        pd.DataFrame(ob["rv"])
        .groupby(lambda i: 3377.76 <= ob["rv"][i]["obs_time_rv"] <= 3570)
        .radial_velocity.agg(["size", "median", "std"]),
    )
    h = history()
    print(
        "ASAS",
        len(h),
        h.groupby(pd.to_datetime(h.t, unit="D", origin="1858-11-17").dt.year).dm.agg(
            ["size", "max", lambda z: (z > 0.20).sum()]
        ),
    )


import csv
import math

target = "2995576720721521280"
known = "4066318531598567424"
stars = {str(v["source_id"]): v for v in json.loads(gzip.decompress((root / "ir.json.gz").read_bytes()))}
runs = json.loads((root / "runs.json").read_text())
with (root / "leads.csv").open(newline="") as f:
    old = {r["source_id"] for r in csv.DictReader(f) if r["scored"] == "True"}


# Gaia DR4 time zero JD 2455197.5 = MJD 55197.0. Ignore sub-day TCB/UTC
# differences for a months-long test. Check the original PR's +0.5 d below.
def score(visits, run, tolerance=45, offset=55197.0):
    start, end = run["t0"] + offset, run["t1"] + offset
    mid = (start + end) / 2
    closest = sorted(visits, key=lambda v: abs(v["mjd"] - mid))[:2]
    if len(closest) < 2 or any(abs(v["mjd"] - mid) > 183 for v in closest):
        return None
    x, y = sorted(closest, key=lambda v: v["mjd"])
    if y["mjd"] - x["mjd"] <= 90:  # disjoint previous-year windows
        return None
    changes, previous = [], []
    for point in (x, y):
        date = point["mjd"] - 365.25
        before = [
            v
            for v in visits
            if v["mjd"] < min(start, x["mjd"]) and abs(v["mjd"] - date) < tolerance
        ]
        if not before:
            return None
        ref = min(before, key=lambda v: abs(v["mjd"] - date))
        previous.append(ref["mjd"])
        for band in ("w1", "w2"):
            if not all(
                math.isfinite(v.get(band) or float("nan")) for v in (ref, point)
            ):
                return None
            changes.append(round(ref[band] - point[band], 6))
    return {
        "weakest_mag": min(changes),
        "first_mjd": x["mjd"],
        "second_mjd": y["mjd"],
        "ref1_mjd": previous[0],
        "ref2_mjd": previous[1],
        "start": start,
        "end": end,
        "w1_first": changes[0],
        "w2_first": changes[1],
        "w1_second": changes[2],
        "w2_second": changes[3],
    }


def compare(tolerance=45, offset=55197.0):
    ranked = []
    for sid, rr in runs.items():
        scores = [score(stars[sid].get("visits", []), r, tolerance, offset) for r in rr]
        valid = [r for r in scores if r]
        if valid:
            best = max(valid, key=lambda r: r["weakest_mag"])
            ranked.append(
                dict(
                    source_id=sid,
                    originally_scored=sid in old,
                    tested_dips=len(valid),
                    **best,
                )
            )
    ranked.sort(key=lambda r: -r["weakest_mag"])
    return ranked


def summary(ranked):
    main = [r for r in ranked if r["originally_scored"]]

    def rank(arr):
        val = next(r["weakest_mag"] for r in arr if r["source_id"] == target)
        return 1 + sum(r["weakest_mag"] > val for r in arr)

    return len(main), rank(main), len(ranked), rank(ranked)


def emitting_area(df):
    """Projected area needed if the February increment is thermal continuum."""
    star = ob["star"]
    d = 1000 / star["gaia_source4"][0]["parallax"] * 3.08567758149e16  # m
    r = star["astrophysical_parameters3"][0]["radius_flame"] * 6.957e8
    depth = 1 - 10 ** (-0.4 * asassn()[2].dm.median())
    omega = np.pi * (r / d) ** 2 * depth  # minimum opaque patch, sr
    nu = 299792458 / (1e-6 * np.array([3.4, 4.6]))
    h, k = 6.62607015e-34, 1.380649e-23

    def patch(temp):
        intensity = 2 * h * nu**3 / 299792458**2 / np.expm1(h * nu / (k * temp))
        return omega * intensity * 1e29  # mJy

    def visit(t):
        v = df[df.t.between(t - 2, t + 2)].set_index("band")
        assert len(v) == 2
        return v.loc[[1, 2], "primary"].to_numpy() * np.array([30.954, 17.1787])

    ref = visit(58173)
    extra = visit(58540) - ref
    err = ref * scatter(df)[:, 3:].max(axis=1)
    # Hold the temperature fixed in both reductions. These are not bounds
    # on the size of an off-centre, diffuse or evolving obscurer.
    ratios = np.array([extra / patch(1820), extra / patch(2500), (extra - 3 * err) / patch(2500)])
    print("February mJy from one 1820 K patch", patch(1820))
    print("W1/W2 areas in patches at 1820 K, 2500 K and 2500 K minus three floors", ratios)
    return ratios


def dust(df, changes):
    # Monochromatic F_nu. An added blackbody is a limiting description,
    # not a fit to the entire, permanently dusty system.
    from scipy.optimize import brentq

    wave = np.array([3.4, 4.6])

    def bb(t):
        return wave**-3 / np.expm1(14387.77 / (wave * t))

    scale = np.array([309.54, 171.787]) * 0.1  # mJy for a mag-10 source
    gains = changes[:, 2].reshape(2, 2)
    flux = df.loc[df.t.between(58160, 58390), "primary"].values.reshape(2, 2) * scale
    added = flux * gains
    floor = scatter(df)[:, 3:].max(axis=1)
    for change, err in zip(added, flux * floor):

        def temp(d):
            return (
                brentq(
                    lambda t: np.log(bb(t)[0] / bb(t)[1]) - np.log(d[0] / d[1]),
                    200,
                    20000,
                )
                if 0.01 < d[0] / d[1] < 1.79
                else np.nan
            )

        print(
            "Added mJy, empirical scale, illustrative colour temperature K:",
            change,
            err,
            temp(change),
        )
        print(
            "Direction of one-floor endpoint shifts:",
            [temp(change + s * err * np.array([1, -1])) for s in (-1, 1)],
        )
    wl = np.array([1.235, 3.4, 4.6, 12, 22])
    v = stars[target]
    f = np.array([1594, 309.54, 171.787, 31.674, 8.363]) * 10 ** (
        -0.4
        * np.array([v[k] for k in ["J", "W1_2010", "W2_2010", "W3_2010", "W4_2010"]])
    )
    print(
        "0.134 mag flux loss, opaque equivalent radius in stellar radii:",
        1 - 10 ** (-0.4 * 0.13405),
        np.sqrt(1 - 10 ** (-0.4 * 0.13405)),
    )
    for t in (6200, 7500, 8000):
        shape = wl**-3 / np.expm1(14387.77 / (wl * t))
        print("AllWISE / J-normalized star", t, (f / f[0] / shape * shape[0]).round(2))
        # Integrate nu F_nu over log wavelength. The common c cancels.
        star = f[0] * shape / shape[0]
        x = 14387.77 / (wl[0] * t)
        bol = f[0] / wl[0] * np.pi**4 / 15 * np.expm1(x) / x**4
        ratio = np.trapezoid(((f - star) / wl)[1:], np.log(wl[1:])) / bol
        print("Blended 3.4–22 micron excess / bolometric star", ratio)
        assert 0.036 < ratio < 0.059


def sweep():
    import ledger

    # Compare every column of the original selection under the corrected time origin.
    actual = ledger.build()
    pd.testing.assert_frame_equal(
        actual.reset_index(drop=True),
        pd.read_csv(root / "leads.csv"),
        check_dtype=False,
        rtol=1e-10,
        atol=1e-10,
    )
    assert len(ledger.c) == 5243 and len(stars) == len(runs) == 1556 and len(old) == 960
    assert (actual.source_id < 6_000_000_000_000_000_000).sum() == 1350
    assert ledger.c.source_id.is_unique and actual.source_id.is_unique
    counts = [0] * 4
    for sid in runs.keys() - old:
        vs = stars[sid].get("visits", [])
        if not vs:
            counts[0] += 1
        elif (
            max(sum(v["mjd"] < 55197 + r["t0"] - 730.5 for v in vs) for r in runs[sid])
            < 3
        ):
            counts[1] += 1
            counts[2] += int(
                all(pd.notna(stars[sid].get(k)) for k in ("W1_2010", "W2_2010"))
            )
        else:
            counts[3] += 1
    assert counts == [42, 551, 543, 3]
    print("No visits, insufficient baseline, with AllWISE, other", counts)
    assert len(actual[actual.scored]) == 960
    clean = actual[actual.clean_baseline]
    assert len(clean) == 880 and clean.scored.all()
    assert clean.iloc[0].source_id == 6029709019267704320
    assert np.isclose(clean.iloc[0].bright2_2nd, 0.101) and clean.iloc[0].bright1 < 0
    print("Clean tier count and maximum second W2 gain", len(clean), clean.bright2_2nd.max())
    first = actual[actual.scored].iloc[3]
    assert str(first.source_id) == target and np.isclose(first.bright2_2nd, 0.117)
    inj = pd.read_csv(root / "injections.csv")
    grouped = inj.groupby(["depth", "dur"]).both
    assert grouped.size().eq(900).all()
    assert grouped.sum().to_dict() == {
        (0.15, 250): 39,
        (0.20, 150): 464,
        (0.20, 400): 812,
        (0.40, 150): 623,
        (0.60, 90): 143,
    }
    assert inj.both.equals(inj.rec & inj["var"])
    # inject.py preserves three start times per depth/duration in each
    # contiguous 15-row block (one real pilot curve). Do not count these
    # as 900 different stars.
    shallow = inj.query("depth == 0.15 and dur == 250")
    assert np.array_equal(shallow.index % 15, np.tile([12, 13, 14], 300))
    assert shallow[["rec", "var", "both"]].sum().tolist() == [839, 40, 39]
    per_curve = shallow.both.to_numpy().reshape(-1, 3).sum(axis=1)
    assert np.bincount(per_curve).tolist() == [272, 19, 7, 2]
    print("0.15 mag, 250 days: epoch / selection proxy / both", 839, 40, 39,
          "recoveries per pilot star", np.bincount(per_curve))
    print(inj.groupby(["depth", "dur"]).both.agg(["size", "mean"]))
    ranked = compare()
    assert summary(ranked) == (951, 2, 1352, 3) and ranked[0]["source_id"] == known
    for tol in (30, 45, 60):
        for epoch in (55197.0, 55197.5):
            print(
                "Tolerance, origin, N/rank and expanded N/rank",
                tol,
                epoch,
                summary(compare(tol, epoch)),
            )
    lead = next(r for r in ranked if r["source_id"] == target)
    print("Retrospective", lead)
    assert abs(lead["weakest_mag"] - 0.069) < 1e-8
    assert abs(lead["start"] - lo) < 0.001 and abs(lead["end"] - hi) < 0.001
    assert not any(lo <= v["mjd"] <= hi for v in stars[target]["visits"])
    v = stars[target]["visits"]
    # All distinct windows are enumerated by breaking on coverage or nearest-pair
    # boundaries. Keep the actual length of the optical window.
    t = np.array([z["mjd"] for z in v])
    dur = hi - lo
    edges = np.unique(np.r_[t - 183, t + 183, (t[2:] + t[:-2]) / 2, t + dur / 2])
    off = set()
    for mid in (edges[1:] + edges[:-1]) / 2:
        check = score(v, dict(t0=mid - 55197 - dur / 2, t1=mid - 55197 + dur / 2))
        if check and not {lead["first_mjd"], lead["second_mjd"]}.intersection(
            check[k] for k in ("first_mjd", "second_mjd", "ref1_mjd", "ref2_mjd")
        ):
            off.add((check["first_mjd"], check["weakest_mag"]))
    print("Other pairs, maximum weakest gain", len(off), max(x[1] for x in off))
    return ranked


def check_ir():
    frames = np.load(root / "visits.npz")
    df, st = fit_visits()
    changes, maps = diffs(df, st)
    sc = scatter(df)
    print(
        "Visits and reference images per band",
        len(df),
        sum(len(x.split(",")) for x in frames["frames"]),
        sum(df.n),
    )
    print(df.iloc[:, :5].round(4).to_string(index=False))
    print(
        "MJD, band, fractional changes of target and neighbour, N/E/radius in arcsec, rival RSS ratio"
    )
    print(changes.round(4))
    print("Band, control N, median, control RMS and off-event target RMS")
    print(sc)
    print(
        "Change divided by larger RMS",
        changes[:, 2] / np.tile(sc[:, 3:].max(axis=1), 2),
    )
    print("Field-only ratios", changes[:, 2] / np.tile(sc[:, 3], 2))
    for b, g in df.groupby("band"):
        controls = g.iloc[:, 5:] / g.iloc[:, 5:].shift(2) - 1
        print(
            "Control changes at least this bright",
            b,
            [(controls >= x).sum().sum() for x in changes[changes[:, 1] == b, 2]],
        )
    assert np.array_equal(sc[:, 1], [190, 189])
    assert np.allclose(
        sc[:, 3:], [[0.014894, 0.020718], [0.019636, 0.026704]], atol=2e-6
    )
    sn = changes[:, 2] / np.tile(sc[:, 3:].max(axis=1), 2)
    assert (sn > 3).tolist() == [True, True, True, True]
    assert df.n.sum() == 419
    assert len(df) == 42 and frames["meta"][:, 2].sum() == 596
    assert sum(len(x.split(",")) for x in frames["frames"]) == 503
    alt = pd.DataFrame(frames["cubic_fits"], columns=frames["cubic_names"])
    assert np.array_equal(alt[["t", "band"]], df[["t", "band"]])
    gains = (alt.primary / alt.primary.shift(4) - 1)[alt.t.between(58530, 58760)]
    alt_sn = gains.to_numpy() / np.tile(scatter(alt)[:, 3:].max(axis=1), 2)
    radii = np.linalg.norm(frames["cubic_offsets"], axis=1)
    print("Local cubic 4x4 sensitivity: gains, ratios, offsets", gains.to_numpy(), alt_sn, radii)
    assert np.allclose(alt_sn, [3.381, 3.910, 2.145, 2.977], atol=0.001)
    assert (radii < 1).all() and alt.n.sum() == 250
    dust(df, changes)
    for reduction, expected in [
        (df, [[18.18, 18.16], [8.73, 9.90], [3.55, 1.68]]),
        (alt, [[16.46, 21.53], [7.91, 11.73], [0.89, 2.73]]),
    ]:
        np.testing.assert_allclose(emitting_area(reduction), expected, atol=0.01)
    return df, changes, sc


def checks():
    ranked = sweep()
    optstats()
    a, n, w, r, c, s = asassn()
    assert np.isclose(w.t.diff().max(), 82.458052)
    assert len(w) == 24 and len(r) == 189 and np.isclose(w.dm.median(), 0.13405)
    assert w.dm.median() > max(0.08, 3 * s) and np.isclose(s, 0.01817729)
    g = gaia()
    assert len(g) == 92 and len(g[g.t.between(lo - 0.1, 58770)]) == 12
    moved = season_range(n)
    assert (
        len(moved) == 2979
        and (moved + 0.15 >= 0.08).sum() == 2969
        and (moved >= 0.08).sum() == 16
    )
    flagged = asassn("inclusive")[2]
    assert len(flagged) == 32 and np.isclose(flagged.dm.median(), 0.12385)
    assert ob["star"]["gaia_source4"][0]["source_id"] == target
    assert np.isclose(
        gaia("gnear").loc[lambda x: x.t.between(lo - 0.1, 58770), "g_mag"].median(),
        0.0009975,
    )
    assert ob["single_source"] == [322, 326]
    assert len(history()) == 567
    coord = ob["star"]["gaia_source4"]
    n, e = (
        3600 * (coord[1]["dec"] - coord[0]["dec"]),
        3600 * (coord[1]["ra"] - coord[0]["ra"]) * np.cos(np.deg2rad(coord[0]["dec"])),
    )
    assert np.allclose(offset * 1.375, [n, e], atol=0.005)
    print(
        "Neighbour north and east in arcsec, distance pc",
        n,
        e,
        1000 / coord[0]["parallax"],
    )
    assert len(ob["rv"]) == 38 and not any(r["emission_lines"] for r in ob["rv"])
    df, ch, sc = check_ir()
    assert np.allclose(ch[:, 6], [0.4126, 0.3953, 0.3991, 0.3028], atol=0.004)
    assert np.all(ch[:, 6] < 2) and np.all(ch[:, 7] > 1)
    assert np.allclose(ch[:, 2], [0.1047, 0.0965, 0.0625, 0.1007], atol=0.0002)
    assert len(pd.read_csv(root / f"spherex-{target}.csv")) == 125
    return ranked, df, ch, sc


if __name__ == "__main__":
    checks()
    print("Offline checks passed.")
