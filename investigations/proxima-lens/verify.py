"""Offline Proxima replay. Output angles in mas and times in UTC unless labelled."""

import hashlib
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from plates import S1, S2, LENS, calibrate
from motion import (
    roll_design,
    roll_fit,
    visits,
    calibrators,
    motion,
    matrix,
    deflection,
)
from sphere import SIG, epoch, refit, relative, Z, NEAR, JD0
from astropy.time import Time

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "positions.npz"
HASH = "bf666cc87068cbaeeb47e629c2e67198e2dea4c2e17cda43ba0328de87fcee3c"


def read(path=SOURCE):
    with np.load(path, allow_pickle=False) as f:
        return {
            key: pd.DataFrame.from_records(f[key])
            for key in f.files
            if key != "lib_sha256"
        }


def gaia_fit(d, extra=None):
    a = d[d.yu.notna()].copy()
    axis = a[["s", "c"]].values
    X = np.c_[axis, axis * (a.jd.to_numpy()[:, None] - 2457936.875) / 365.25, a.p]
    if extra is not None:
        X = np.c_[X, extra]
    e = np.hypot(a.erru.to_numpy(), 0.4)
    y = a.yu.to_numpy() - a.defl.to_numpy()
    X = X / e[:, None]
    y = y / e
    groups = (a.jd.diff() > 1).cumsum().to_numpy()
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    jk = np.array(
        [
            np.linalg.lstsq(X[groups != k], y[groups != k], rcond=None)[0]
            for k in np.unique(groups)
        ]
    )
    chi = np.sum((y - X @ b) ** 2)
    se = np.maximum(
        jk.std(axis=0) * np.sqrt(len(jk) - 1),
        np.sqrt(
            np.linalg.inv(X.T @ X).diagonal() * max(1, chi / (len(y) - X.shape[1]))
        ),
    )
    return b, se, chi, jk


def baseline(v, star=S2):
    return v[(v.source_id == star) & (v.sep > 2000)].sort_values("mjd")


def halos(h, v, variants):
    results = []
    for event, star in [("icpc02", S2), ("icdc02", S1), ("icpc01", S1)]:
        a = v[(v.source_id == star) & (v.visit == event)]
        b, r, cov, _ = motion(baseline(v, star))
        d = a[["E", "N"]].values[0]
        u = d - a[["le", "ln"]].values[0]
        u /= np.linalg.norm(u)
        P = np.array([u, [-u[1], u[0]]])
        X = P @ matrix(a)
        fixed = P @ d - X @ b
        floor = max(0.444, np.sqrt(np.sum(r * r) / (r.size - 5)))
        hst = baseline(v, star)
        yr = (hst[["east", "north"]].values - deflection(hst, 0.12)).ravel()
        roll = roll_fit(hst, yr)[0]
        R = roll_design(hst)
        RX = P @ roll_design(a)
        roll_change = (RX @ roll - X @ b)[0]
        roll_noise = floor * np.sqrt((RX @ np.linalg.inv(R.T @ R) @ RX.T)[0, 0])
        pred = deflection(a, 0.12)[0] @ u
        # Use the control scatter floor and propagate the joint five-parameter uncertainty.
        track = np.sqrt(np.diag(X @ cov @ X.T)) * floor
        shift = np.max(
            np.abs(
                [
                    X @ (motion(baseline(w, star))[0] - b)
                    for _, w in variants.groupby("case")
                ]
            ),
            axis=0,
        )
        for name in ("median", "alternate", "none"):
            sel = h[(h.model == name) & (h.event == event)]
            real = sel[sel.actual == 1].iloc[0]
            ctl = (
                sel[(sel.actual == 0) & (sel.used >= 3)]
                .pivot(index="visit", columns="step", values="along")
                .dropna()
            )
            err = ctl[0].std()
            response = (ctl[1] - ctl[0]).median()
            observed = real.along + fixed[0]
            across = real.across + fixed[1]
            scale = np.sqrt(track[0] ** 2 + shift[0] ** 2 + err**2)
            results.append(
                [
                    event,
                    name,
                    real.used,
                    observed,
                    across,
                    pred,
                    len(ctl),
                    ctl[0].median(),
                    err,
                    response,
                    (ctl[0] >= observed).sum(),
                    (ctl[1] > 2 * err + ctl[0].median()).sum(),
                    track[0],
                    shift[0],
                    scale,
                    (observed - ctl[0].median()) * 0.12 / response,
                    scale * 0.12 / abs(response),
                    observed - roll_change,
                    roll_noise,
                ]
            )
    return pd.DataFrame(
        results,
        columns="event template n observed across expected groups bias scatter response greater power track shift stress signed width roll_observed roll_track".split(),
    )


def diagnostics(data, v, a, b, g):
    from motion import bright, repeats

    lens = data["stars"].set_index("source_id").loc[LENS]
    short, delta, lrms, dpi, djk, drms = bright(data["short"], a, lens)
    q = short.groupby("visit").median(numeric_only=True).sort_values("mjd")
    br = roll_fit(q, q[["re", "rn"]].to_numpy().ravel())
    sr = roll_fit(a, (a[["east", "north"]].values - deflection(a, 0.12)).ravel())
    annual = repeats(a)
    print(
        "Short lens", len(short), len(q), delta, lrms, "paired relative", dpi, djk, drms
    )
    print("Allow detector offsets: lens", br, "source", sr)
    print("Repeat rolls, mas/year", annual.round(4).to_string(index=False))
    print(
        "Repeat mean, SD",
        annual[["east", "north"]].mean().values,
        annual[["east", "north"]].std().values,
    )
    color = data["centres"].groupby("source_id").bp_rp.first()
    colors = g.mag.between(18, 20) & g.id.map(color).between(1.42, 2.42)
    for q in [g, g[g.mag.between(18, 20)], g[colors]]:
        print(
            "Field n, pm SD, pi median & SD",
            len(q),
            np.std(q[["de", "dn"]], axis=0).values,
            q.dp.median(),
            np.std(q.dp),
        )
    # Show both the nominal and a more permissive field tail count.
    stress = max(
        abs(motion(baseline(w))[0][4] - b[4])
        for _, w in data["variants"].groupby("case")
    )
    print(
        "Parallax stress shift, absolute raw tail, conservatively shifted tail",
        stress,
        sum(g.dp.abs() >= abs(3.25 - b[4])),
        sum(g.dp.abs() >= abs(3.25 - b[4]) - stress),
    )
    w = data["gaia"]
    w = w[(w.sid == S2) & w.yu.notna()]
    for name, sel in [
        ("all", w),
        ("no blends", w[w.blend == 0]),
        ("far", w[w.sep > 6000]),
        ("no correction", w.assign(defl=0)),
    ]:
        print("Gaia", name, len(sel), gaia_fit(sel)[0], gaia_fit(sel)[1])
    # Diagnose scan orientation / colour terms and remove the measured motion to profile parallax.
    phi = np.arctan2(w.s.to_numpy(), w.c.to_numpy())
    a2 = np.c_[np.cos(2 * phi), np.sin(2 * phi), np.cos(3 * phi), np.sin(3 * phi)]
    for name, extra in [("color", w[["color"]].values), ("angles", a2)]:
        mask = np.isfinite(extra).all(axis=1)
        b2, e2, ch, j2 = gaia_fit(w[mask], extra[mask])
        print("Gaia", name, mask.sum(), b2[4], e2[4], ch)
    # Compare annual shifts allowing the instrument frame to slide. No significance
    # is inferred by subtracting relative and absolute source parallaxes.
    for name, y in [("S2", a)]:
        o = (y[["east", "north"]].to_numpy() - deflection(y, 0.12)).ravel()
        m = matrix(y)
        for plx in [b[4], 1.7, 3.25, lens.parallax - 764.08]:
            obs = o - plx * m[:, -1]
            res = obs - m[:, :4] @ np.linalg.lstsq(m[:, :4], obs, rcond=None)[0]
            print(
                name,
                "fixed parallax",
                plx,
                "RMS per coordinate",
                np.sqrt(np.mean(res**2)),
            )
    return sr, br, dpi, annual


def compare(t, pr):
    rows = []
    for name, kw in [
        ("Table", {}),
        ("July time", {}),
        ("no July", dict(keep=np.arange(10) != NEAR)),
        ("no 2013", dict(keep=np.arange(10) != 0)),
        ("direct", dict(clean=True)),
        ("1 mas", dict(floor=1)),
        ("HST parallax", dict(pi=pr)),
        ("camera offsets", dict(offsets=True)),
        ("radial only", dict(method="radial")),
    ]:
        g = refit(Z[NEAR, 0] if name == "Table" else t, **kw)
        rows.append(
            [name, *[g[k] for k in ["pi", "mpi", "mass", "error", "cost", "dof"]]]
        )
    d = pd.DataFrame(
        rows, columns="case pi epi scale formal cost dof".split()
    ).set_index("case")
    d["rescaled"] = d.formal * np.maximum(1, np.sqrt(d.cost / d.dof))
    return d


def run(path=SOURCE, report=False):
    data = read(path)
    d = calibrate(data["centres"])
    v = visits(d)
    a = baseline(v)
    b, r, cov, jk = motion(a)
    g = calibrators(v[v.visit.isin(a.visit)])
    s = data["stars"].set_index("source_id")
    alt = {k: motion(baseline(p))[0][4] for k, p in data["variants"].groupby("case")}
    # A stress budget, not a pooled likelihood. Include the full largest distortion shift.
    sigma = max(
        np.std(g.dp),
        np.std(jk[:, 4]) * np.sqrt(len(jk) - 1),
        np.sqrt(cov[4, 4])
        * max(np.median(g.scatter), np.sqrt((r * r).sum() / (r.size - 5))),
    )
    systematic = np.max(np.abs(np.array(list(alt.values())) - b[4]))
    stress = np.hypot(sigma, systematic)
    t = epoch(data["eso"])
    results = compare(t, (s.loc[LENS].parallax - b[4], stress))
    e = halos(data["halo"], v, data["variants"])
    if report:
        print(
            "Frames",
            len(data["manifest"]),
            d.frame.nunique(),
            "assignments",
            len(d),
            "accepted",
            d.good.sum(),
        )
        print("Visits", len(a), "S2 far frames", a.n.sum(), "contributing by visit")
        print(
            d[d.source_id.isin([S1, S2])]
            .groupby([d.frame.str[:6], "source_id"])
            .good.sum()
            .unstack()
            .to_string()
        )
        print(
            "Controls by same season list",
            len(g),
            "median, RMS, percentiles",
            g.dp.median(),
            np.sqrt(np.mean(g.dp**2)),
            np.percentile(g.dp, [16, 84]),
        )
        for q in [g, g[g.mag.between(18, 20)], g[g.se < 0.2]]:
            print(
                "controls",
                len(q),
                "outlying",
                sum(q.dp.abs() >= abs(3.25 - b[4])),
                "median offsets/visit scatter",
                q[["dp", "de", "dn", "scatter"]].median().values,
                "SD",
                np.std(q.dp),
            )
        for star in [S2, S1]:
            h = baseline(v, star)
            m, res, c, j = motion(h)
            print(
                "HST",
                star,
                m,
                "rms, jackknife, formal factor",
                np.sqrt((res**2).sum() / (res.size - 5)),
                j.std(axis=0) * np.sqrt(len(j) - 1),
                np.sqrt(c.diagonal()),
            )
            print(
                "Leave one & mass & far variants",
                j[:, 4].min(),
                j[:, 4].max(),
                [motion(h, x)[0][4] for x in (0, 0.20)],
                [(f, motion(h[h.visit != f])[0][4]) for f in ("ic3j01", "ic3j02")],
                motion(h[h.sep > 4000])[0][4],
            )
            w = data["gaia"]
            w = w[w.sid == star]
            k, err, cost, u = gaia_fit(w)
            print(
                "Gaia",
                star,
                len(w),
                w.yu.notna().sum(),
                len(u),
                w.sep.min(),
                k,
                err,
                cost,
                u[:, 4].min(),
                u[:, 4].max(),
            )
        print("Plate and PSF alternatives", alt, "Budget", sigma, systematic, stress)
        print("Archive midpoint estimate", t, Time(JD0 + t, format="jd").isot)
        print(results.round(4).to_string())
        for time in [Z[NEAR, 0], t, t - 0.024, t + 0.024]:
            fit = refit(time)
            dr = relative(time, b, s.loc[LENS])[NEAR]
            print(
                "time, mass, predicted displacement change, radial O-C before lensing",
                time,
                fit["mass"],
                fit["move"],
                np.linalg.norm(Z[NEAR, [1, 3]]) - np.linalg.norm(dr),
            )
        print(e.round(3).to_string(index=False))
    return data, d, v, a, b, g, alt, stress, results, e


def check(values, report):
    data, d, v, a, b, g, alt, stress, results, e = values
    from motion import repeats
    from sphere import external

    lens = data["stars"].set_index("source_id").loc[LENS]
    sr, br, dpi, annual = (
        diagnostics(data, v, a, b, g) if report else (None, None, None, repeats(a))
    )

    def near(x, target, tol=0.002):
        np.testing.assert_allclose(x, target, rtol=0, atol=tol)

    assert len(data["manifest"]) == data["manifest"].frame.nunique() == 120
    assert data["manifest"].sha256.nunique() == 120
    assert d.frame.nunique() == 63 and len(d) == 11469 and d.good.sum() == 9265
    assert len(a) == 10 and a.n.sum() == 47 and len(g) == 103
    assert set(g.id).isdisjoint([S1, S2, LENS])
    assert abs(g.dp.median()) < 0.4 and sum(g.dp.abs() >= abs(b[4] - 3.25)) == 2
    near(b[2:], [-7.9101, -2.5170, 0.37694])
    near(annual[["east", "north"]].mean(), [-7.7906, -2.6445])
    assert len(annual) == 3 and annual.pf_change.max() < 0.024
    w = data["gaia"]
    y = w[w.sid == S2]
    k, err, cost, u = gaia_fit(y)
    assert len(y) == 52 and len(u) == 22 and y.sep.min() > 3600
    near(k[2:], [-7.9567, -2.4747, -0.3522])
    near(err[2:], [0.2675, 0.4692, 0.7301])
    near(cost, 137.336, 0.02)
    if report:
        near(
            [sr[0][4], sr[1], sr[3], dpi, br[0][4]],
            [1.280, 3.511, 15.894, 764.103, -0.14],
            0.006,
        )
    sat = data["halo"].query("actual==1 and event=='icpc04'").iloc[0]
    assert (sat.n, sat.used, sat.saturated) == (5, 0, 37)
    assert not any(a.visit.isin(["icpc02", "icpc04"]))
    near(
        e.iloc[0][
            ["observed", "across", "expected", "bias", "scatter", "response"]
        ].to_numpy(float),
        [0.599, -0.116, 0.861, -0.135, 0.457, 0.832],
    )
    assert (e.iloc[0].groups, e.iloc[0].greater, e.iloc[0].power) == (11, 0, 3)
    near(stress, 1.13435)
    near(e.iloc[0][["roll_observed", "roll_track"]].to_numpy(float), [0.100, 0.647])
    near(alt["stationary_gdc"], 0.29574)
    near(e.iloc[0][["signed", "width"]].to_numpy(float), [0.106, 0.102])
    starts = data["eso"].mjd_obs.to_numpy()
    gaps = np.min(np.abs(starts[None, :] - 57112.15 - Z[1:, 0, None]), axis=1)
    assert np.delete(gaps, NEAR - 1).max() < 0.004 and gaps[NEAR - 1] > 0.49
    if report:
        print("Nearest ESO starts, days", gaps.round(5))
    t = epoch(data["eso"])
    near(t, 477.835542, 1e-6)
    near(
        results.scale,
        [0.1567, -0.0326, 0.0946, -0.0438, -0.0318, -0.0551, -0.0327, 0.1086, 0.4008],
        0.004,
    )
    near(results.cost.iloc[:2], [43.1483, 55.4169], 0.01)
    near(refit(t)["move"], [-6.3776, 6.0694])
    # A change of epoch affects the intercept and inferred motion, not just
    # the inverse square of the angular separation in the bending term.
    delta = np.stack(
        [
            motion(baseline(y))[0][2:] - b[2:]
            for _, y in data["variants"].groupby("case")
        ]
    )
    pmerr = np.hypot(
        np.std(g[["de", "dn"]].values, axis=0), np.max(np.abs(delta[:, :2]), axis=0)
    )
    near(pmerr, [0.221, 0.327])
    if report:
        print("PM stress scales", pmerr)
        print(
            "Re-extractions",
            np.column_stack([np.array(list(alt), dtype=object), np.round(delta, 5)]),
        )
    for i, when in enumerate([Z[NEAR, 0], t]):
        miss = refit(when, keep=np.arange(10) != NEAR)["resid"][NEAR]
        near(np.linalg.norm(miss), [3.5505, 5.4928][i], 0.004)
        ext = external(when, b, lens, g, delta)
        cams = external(when, b, lens, g, delta, True)
        near(
            ext,
            [[0.1321, 0.1272, 156.946, 15], [-0.0195, 0.1166, 131.918, 15]][i],
            0.006,
        )
        near(cams[0], [0.1121, 0.1090][i], 0.002)
        if report:
            print("One / two zero points, external path", when, ext, cams)
            print(
                "July excluded, miss east & north",
                miss,
                "delete each",
                np.round(
                    [refit(when, keep=np.arange(10) != j)["mass"] for j in range(10)], 4
                ),
            )
    if report:
        print(
            "PASS: Hubble paths and saturation, real halo transfers, Gaia scans and VLT sensitivities"
        )


def ledger(data, d, v):
    from plates import short_plates

    short = short_plates(data["short"]).groupby("visit").size()
    rows = []
    for star in [S1, S2]:
        h = baseline(v, star)
        b = motion(h)[0]
        for visit, sub in d[d.source_id == star].groupby(d.frame.str[:6]):
            r = sub[sub.good]
            p = v[(v.source_id == star) & (v.visit == visit)]
            if not len(p):
                row = [np.nan] * 6
            else:
                row = [
                    *p[["east", "north"]].values[0],
                    *(matrix(p) @ b),
                    *deflection(p, 0.12)[0],
                ]
            sample = r if len(r) else sub
            rows.append(
                [
                    star,
                    visit,
                    sample.mjd.median(),
                    len(sub),
                    len(r),
                    int(short.get(visit, 0)),
                    sample.sep.median(),
                    visit in h.visit.values,
                    *row,
                ]
            )
    return pd.DataFrame(
        rows,
        columns="source_id visit mjd_utc n_long good_long good_lens_short sep_mas far_fit east north unbent_e unbent_n deflection_e deflection_n".split(),
    ).sort_values(["source_id", "mjd_utc"])


def vlt_ledger(data, b):
    """Model inputs and external forecasts. No correction to the observed positions."""
    lens = data["stars"].set_index("source_id").loc[LENS]
    times = Z[:, 0].copy()
    times[NEAR] = epoch(data["eso"])
    d = relative(times[NEAR], b, lens)
    mu = 8.144 * 0.12 * (lens.parallax - b[4])
    shift = 0.5 * d * (np.sqrt(1 + 4 * mu / np.sum(d * d, axis=1))[:, None] - 1)
    return pd.DataFrame(
        dict(
            jd_printed=JD0 + Z[:, 0],
            jd_test=JD0 + times,
            observed_e=Z[:, 1],
            observed_n=Z[:, 3],
            model_e=Z[:, 2],
            model_n=Z[:, 4],
            sigma_proxy=SIG,
            external_unbent_e=d[:, 0],
            external_unbent_n=d[:, 1],
            expected_shift_e=shift[:, 0],
            expected_shift_n=shift[:, 1],
        )
    )


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("path", type=Path, nargs="?", default=SOURCE)
    output = p.add_mutually_exclusive_group()
    output.add_argument("--ledger", action="store_true")
    output.add_argument("--vlt", action="store_true")
    args = p.parse_args()
    if args.path.resolve() == SOURCE:
        assert hashlib.sha256(SOURCE.read_bytes()).hexdigest() == HASH
    report = not (args.ledger or args.vlt)
    values = run(args.path, report)
    check(values, report)
    if args.vlt:
        vlt_ledger(values[0], values[4]).to_csv(
            sys.stdout, index=False, float_format="%.8f", lineterminator="\n"
        )
    if args.ledger:
        ledger(*values[:3]).to_csv(
            sys.stdout, index=False, float_format="%.7f", lineterminator="\n"
        )
