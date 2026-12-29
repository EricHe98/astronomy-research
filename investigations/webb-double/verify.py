"""Replay the compressed observations with no network or archive cache."""

import argparse
import csv
import hashlib
import io
import json
from datetime import date
from pathlib import Path

import coherent
import limits as lim
import numpy as np
import sky
import timing

HERE = Path(__file__).resolve().parent
PACKET = HERE / "observations.npz"
A, B = sky.A, sky.B


def load():
    with np.load(PACKET, allow_pickle=False) as archive:
        d = dict(archive)
    meta = json.loads(str(d.pop("meta")))
    assert len(meta["tess"]) == 43 and sum(r[2] for r in meta["tess"]) == 677348
    assert all(len(bytes.fromhex(r[3])) == 32 for r in meta["tess"])
    assert len(meta["controls"]) == len(set(meta["controls"])) == 24
    for k in ("clock", "blocks", "sap"):
        assert d[k][:, 2].sum() == 677348
    assert d["rv"].shape == (50, 11) and all(np.isfinite(t).all() for t in d.values())
    return d, meta


def ledger(d, meta):
    field = [d[f"C{j}"] for j in range(24)]
    tab = lim.empirical(d["HD"], field)
    raw = lim.empirical(d["HD"], field, False)
    other = lim.empirical(d["HD"], field, spec=B)
    cat = meta["catalogue"]
    params = {t["source_id"]: t for t in cat["gaia_source"]}
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(
        "label source_id G BP_RP records selected crossings null_chi2 gain fraction axis_mas tilt_deg ungrouped_gain ungrouped_fraction nss_period_days second_fraction".split()
    )
    for j, (sid, row, r) in enumerate(
        zip([meta["ids"]["HD"], *meta["controls"]], tab, raw, strict=True)
    ):
        info = params[sid]
        periods = sorted(a["period"] for a in cat["nss_two_body_orbit"] if a["source_id"] == sid)
        writer.writerow(
            [
                "HD" if j == 0 else f"C{j - 1}",
                sid,
                info["phot_g_mean_mag"],
                info["bp_rp"],
                int(row[0]),
                int(r[1]),
                int(row[1]),
                *[f"{i:.5f}" for i in [*row[2:], *r[3:5]]],
                "|".join(f"{p:.4f}" for p in periods),
                f"{other[j, 4]:.5f}",
            ]
        )
    return field, tab, out.getvalue()


def clocks(d, meta, detail):
    c = d["clock"]
    seed = timing.solve(c, broad=True)[0]
    ref = c[:, 0] < 73

    def rms(r):
        z = r[~ref, :3].mean(1) - r[~ref, 3:].mean(1)
        return np.sqrt(z @ z / len(z))

    values = [rms(timing.solve(c, ref, period=p, broad=True)[1]) for p in (None, 365.25)]
    for kind in ["Orbital", "OrbitalAlternative"]:
        spec = lim.catalogue(meta, kind)
        solution = timing.setup(c, ref, physical=True)([*spec[:3], spec[3] - 57000], True)
        print("Constrained delays", kind, solution[0][-2:])
        values.append(rms(solution[1]))
    np.testing.assert_allclose(values, [175.60, 358.52, 341.05, 239.39], atol=0.15)
    print("Held-out RMS (s), training orbit, annual, catalogue short and long", np.round(values, 2))
    norms = d["blocks"]
    groups = np.array_split(np.unique(norms[:, 0]), 11)
    preds = []
    for shared, lock, delays in [(False, A, [195.26, 239.77]), (True, B, [208.98, 225.79])]:
        pars = []
        for group in [[], *groups]:
            fit, _ = coherent.fit_flux(norms[~np.isin(norms[:, 0], group)], seed, shared)
            pars.append(fit)
        z = np.stack(pars)
        preds.extend(z)
        np.testing.assert_allclose(z[0, :6], [*lock[:3], lock[3] - 57000, *delays], atol=0.08)
        assert abs(z[0, 1] - lock[1]) < 0.0003 and abs(z[0, 0] - lock[0]) < 0.003
        q = z[:, 4] / z[:, 5]
        print("Common curvature", shared, "coherent", z[0, :7].round(4))
        print(
            "q, block min/max, jackknife scale",
            np.round([q[0], q[1:].min(), q[1:].max(), lim.jack(q[1:])], 4),
        )
        if detail:
            omit, _ = coherent.fit_flux(norms[norms[:, 0] != 77], seed, shared)
            print("Without sector 77", omit[:7].round(4), omit[4] / omit[5])
            print("Block deletions", np.c_[z[1:, :2], q[1:]].round(4))
            for name in ["clock", "sap"]:
                print(name, timing.solve(d[name], common=shared, broad=True)[0].round(3))
    if detail:
        print(
            "Leave one mode out, days",
            [round(float(timing.solve(c, omit=i, broad=True)[0][0]), 3) for i in range(6)],
        )
    return np.stack(preds)


def pair_separation(preds, day):
    t = (day - date(2000, 1, 1)).days + 51544.5
    vals = []
    for p in preds:
        u, v = sky.orbit(np.array([t]), sky.elements(*lim.spec_of(p)))
        rel = (4 * (p[0] / 365.25) ** 2) ** (1 / 3)
        proj = (p[4] + p[5]) / sky.LIGHT_AU
        vals.append((np.hypot(u, np.sqrt(1 - (proj / rel) ** 2) * v) * 8.368 * rel)[0])
    return np.array([min(vals), max(vals)])


def scene(x, meta):
    nb = sorted(meta["catalogue"]["neighbors"], key=lambda r: r["phot_g_mean_mag"])
    assert nb[0]["source_id"] == meta["ids"]["HD"]
    t, s = nb[:2]
    dx = 3600 * (s["ra"] - t["ra"]) * np.cos(t["dec"] * sky.RAD)
    dy = 3600 * (s["dec"] - t["dec"])
    z = x[:, 1] * sky.RAD
    dist = abs(dx * np.sin(z) + dy * np.cos(z))
    print(
        "Nearest catalogue entry, arcsec and flux ratio",
        np.hypot(dx, dy),
        10 ** ((t["phot_g_mean_mag"] - s["phot_g_mean_mag"]) / 2.5),
    )
    return dist


def skycheck(d, meta, x, preds, detail):
    short = lim.catalogue(meta, "Orbital")
    alt = lim.catalogue(meta, "OrbitalAlternative")
    for k, el in sky.BENCH.items():
        b = sky.select(d[k])
        test = sky.fit_orbit(b, sky.des(b, el[:4]))[0]
        assert abs(test[3] - el[4]) < 0.1 and test[5] > 500
        print(k, len(b), test.round(3))
    np.testing.assert_allclose(sky.scan(x)[:2], [384.62, 25.89], atol=0.03)
    print("Frequency scans", np.round([sky.scan(x), sky.scan(x, 15)], 4))
    print("Fixed fits (chi2, parallax, axis, inclination, node, gain) + free ellipse chi2")
    for s in [A, B, short, alt, (365.25, *A[1:]), (365.25, *B[1:])]:
        fit = sky.fit_orbit(x, sky.des(x, s))[0]
        print(s[0], fit.round(4), sky.orient(x, sky.elements(*s))[0].round(4))
    # Free sine and cosine on each sky axis, plus the five plate terms.
    annual = sky.orient(x, sky.elements(365.25, 0, 0, 57000))
    gain = sky.fit(x, np.empty((len(x), 0)))[0] - annual[0]
    print("Free circular annual (chi2, parallax, axis, tilt), gain, dof", annual, gain, len(x)-9)
    np.testing.assert_allclose([*annual[:3],gain], [14.8516,9.6302,1.3887,20.6816], atol=.0002)
    np.testing.assert_allclose(annual, sky.orient(x,sky.elements(365.25,0,0,57100)),atol=1e-7)
    dt = x[:, 0] - x[:, 0].mean()
    gap = 1 / short[0] - 1 / A[0]
    window = abs(np.exp(2j * (np.pi * dt * gap + np.deg2rad(x[:, 1]))).mean())
    print("Spin-2 window and alias", window, 365.25 / (365.25 / A[0] + 7.8))
    assert 0.962 < window < 0.964 and len(x) - 9 == 68
    print(
        "DR4 minus Brandt HGCA, east north (mas/yr)",
        np.array([-9.063126, 14.684889]) - [-8.987, 14.651],
    )
    row = next(
        a
        for a in meta["catalogue"]["nss_two_body_orbit"]
        if a["source_id"] == meta["ids"]["HD"] and a["solution_type"] == "Orbital"
    )
    assert [i for i in range(64) if int(row["flags"]) >> i & 1] == [49, 54, 55]
    for s in [A, B]:
        fit = sky.fit_orbit(x, sky.des(x, s))[0]
        assert fit[5] > 25 and 0.15 < fit[2] < 0.17
        print("Bound (axis, s_min, upper, pi, lower pi, chi2)", lim.bound(x, s).round(5))
        blocks = lim.local(x, s)
        print("Deletions with gain below 25", sum(blocks[:, 5] < 25), len(blocks))
        print(
            "Semester min/max, jackknife",
            np.round([blocks.min(0), blocks.max(0), lim.jack(blocks)], 4),
        )
        print(
            "Plate flips",
            lim.flip_null(x, s),
            "alias overlap",
            lim.compare_basis(x, s, short).round(4),
        )
        if detail:
            for inc in [32.0, 148.0]:
                print("Tilt test", sky.pole(x, s, inc)[0].round(3))
            v = x[x[:, 0] < 57902]
            r, Z, b = sky.linear(v, sky.des(v, s))
            signal = fit[2] * lim.coefficients(fit[4], fit[3])
            print(
                "EDR3-like window",
                len(v),
                "proper motion bias east, north",
                (b[2:4, 1:] @ signal)[::-1].round(4),
            )
    for rival, acc in [(None, False), (None, True), (short, False), (short, True)]:
        t = lim.stress(x, preds, rival, acc)
        print(
            "With short, acceleration",
            rival is not None,
            acc,
            "max axis, min pi, max fraction any/4 Suns, min chi2",
            np.r_[t[:, 0].max(), t[:, 1].min(), t[:, 2:4].max(0), t[:, 4].min()].round(5),
        )
        assert t[:, 0].max() < (1 if rival else 0.6)
        en = lim.envelope(x, preds, rival, acc)
        print(
            "Joint mass ratio and fraction",
            en[:, 0].min(),
            en[:, 0].max(),
            en[:, 1].min(),
            en[:, 2].max(),
        )
    dist = scene(x, meta)
    if detail:
        for z in [
            sky.select(d["HD"]),
            sky.unique_visits(sky.select(d["HD"], allccd=True)),
            *[sky.unique_visits(sky.select(d["HD"], floor=f)) for f in [0.05, 0.25]],
            x[dist > 0.6],
            *[x[x[:, 13] == j] for j in [0, 1]],
        ]:
            print(
                "Selection",
                len(z),
                sky.fit_orbit(z, sky.des(z))[0].round(4),
                lim.bound(z)[2].round(4),
            )
        angle = x[:, 1, None] * sky.RAD * np.arange(2, 8)
        wave = np.c_[np.sin(angle), np.cos(angle), x[:, 13]]
        for h in [
            x[:, 13],
            sky.quad(x),
            x[:, 14] * (x[:, 10] / np.median(x[:, 10]) - 1),
            wave,
            np.c_[wave, sky.des(x, short), sky.quad(x)],
        ]:
            print(
                "Nuisance",
                sky.fit_orbit(x, sky.des(x), h)[0].round(3),
                lim.bound(x, A, h)[2].round(3),
                lim.decomposition(x, d["band"], nuis=h)[9].round(2),
            )


def physical(d, x, meta, preds):
    rival = lim.catalogue(meta, "Orbital")
    print(
        "Temperature, L ratio, mass fraction, G reference/min/max, AU, preferred pole, mas, chi2, node, parallax"
    )
    for q in [0.773, 0.818, 0.864, 0.926, 0.975]:
        a = lim.decomposition(x, d["band"], q)
        print(q, a.round(4))
        if np.isclose(q, 0.818):
            np.testing.assert_allclose(a[[8, 9, 11]], [1.5075, 488.4, 7.2008], rtol=0.0003)
            lim.projected_example(x, a)
            w = x[x[:, 0] < 57902]
            b = sky.linear(w, sky.des(w))[2]
            bias = (b[2:4, 1:] @ (lim.coefficients(a[10], a[7]) * a[8]))[::-1]
            print(
                "Illustrative EDR3-window motion bias, profiled and nominal",
                bias,
                bias * 8.3684 / a[11],
            )
    for q, beta in [(0.818, 0.322), (0.818, 0.42), (0.93, 0.44), (0.98, 0.49)]:
        print("Illustrative IR sensitivity", q, beta, lim.ir_scale(q, beta))
    for mass in (3.7, 4.0, 4.1):
        a = lim.decomposition(x, d["band"], mass=mass, nuis=np.c_[sky.des(x, rival), sky.quad(x)])
        print(mass, "with rival and drift", a[6:].round(4))
    for m in [8, 9]:
        print(
            "Projected separation 2027", m, 15, pair_separation(preds, date(2027, m, 15)).round(2)
        )
    for s in [A, B, rival]:
        rows = lim.rvchecks(d["rv"], s)
        if s == A:
            assert abs(rows[0][1] + 1.75) < 0.01 and abs(rows[4][1] + 2.03) < 0.01
        print("RVS", s[0], "intercept, slope, formal & block errors, residual RMS")
        print(np.array([u[:5] for u in rows[: 9 if s == A else 4]]).round(3))
    t, y = d["rv"][:, :2].T
    slope = 2 * preds[12:, 6] * 299792.458 * 365.25 / (1.0e6 * 86400)
    trend = lim.regress(t, (t - sky.EPOCH) / 365.25, y, lim.velocity(t, B))
    print("If common drift is acceleration (km/s/yr)", slope[0], lim.jack(slope[1:]))
    print(
        "Gaia RVS trend at B", trend.round(4), "overlap", sum(t > d["blocks"][:, 1].min() + 57000)
    )
    assert 0.56 < slope[0] < 0.59 and abs(trend[1] + 0.053) < 0.003
    print(
        "Annual RV only",
        lim.regress(t, np.sin(t * sky.TAU / 365.25), y, np.cos(t * sky.TAU / 365.25)).round(3),
    )



def retrospective(d, meta):
    path = HERE / "calibration.npz"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == (
        "fb51c76fb7743a9e96990b4b08483fa8c014fcfd5c2059bc1bd98a577b7767a9")
    with np.load(path, allow_pickle=False) as f:
        ids, dr3, grid, obs = [f[k] for k in ("source_id", "dr3", "grid", "ratio")]
    assert ids.tolist() == [meta["ids"]["HD"], *meta["controls"]]
    cat = {row["source_id"]: row for row in meta["catalogue"]["gaia_source"]}
    hg = np.array([-8.987, 14.651])  # Brandt HGCA pmRAhg and pmDEhg in mas/yr

    def motion(x):
        chi, co, _ = sky.fit(x, np.empty((len(x), 0)))
        return co[[3, 2]], chi/(len(x)-5)

    offsets, quality = [], []
    for i, (sid, row) in enumerate(zip(ids, dr3, strict=True)):
        ra, dec, gx, gy, mag = row
        c = cat[sid]
        sep = 3600*np.hypot((c["ra"]-ra)*np.cos(np.deg2rad(dec)), c["dec"]-dec)
        assert sep < 0.5 and abs(mag-c["phot_g_mean_mag"]) < 0.2
        x = sky.unique_visits(sky.select(d["HD" if i == 0 else f"C{i-1}"]))
        pm, chi = motion(x[x[:, 0] < 57902])
        offsets.append(np.linalg.norm([gx, gy]-pm))
        quality.append(chi)
    x = sky.unique_visits(sky.select(d["HD"]))
    early = x[x[:, 0] < 57902]
    mu, _ = motion(early)
    assert len(early) == 37
    sem = np.floor((early[:, 0]-56890)/182.625)
    deletes = [np.linalg.norm(motion(early[sem != k])[0]-hg) for k in np.unique(sem)]
    others = np.array(offsets[1:])
    stable = others[np.array(quality[1:]) < 2]
    print("EDR3 vs early DR4, HG distance, semester min/max, field median",
          offsets[0], mu, np.linalg.norm(mu-hg), min(deletes), max(deletes), np.median(others))
    np.testing.assert_allclose([*mu, offsets[0], min(deletes), max(deletes)],
                               [-9.05455, 14.68107, 0.20314, 0.0288, 0.1203], atol=0.0001)
    assert (others >= offsets[0]).sum() == 4 and len(stable) == 16 and stable.max() < offsets[0]
    table = lim.optical_table(grid, obs)
    diff = lim.infrared_difference(table)
    print("BOSZ T1,T2, optical/UV RMS and nominal IR offsets", table.round(3))
    print("IR differences vs refitted single", diff.round(3))
    np.testing.assert_allclose(table[1, 2:], [1.179, 6.033, 1.836, 2.729], atol=0.002)
    np.testing.assert_allclose(diff, [[1.075,1.656], [1.009,1.482],
                                      [0.102,0.154], [0.008,0.012]], atol=0.002)
    variants = [dict(gravity=4.), dict(gravity=4.5), dict(metal=0.), dict(spline=False)]
    spread = np.array([lim.infrared_difference(lim.optical_table(grid, obs, **kw))
                       for kw in variants])
    print("IR variant range", spread.min(0).round(3), spread.max(0).round(3))
    assert abs(spread[:, 2:]).max() < 0.20


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--details", action="store_true")
    ap.add_argument("--table", type=Path)
    ap.add_argument("--figure", type=Path)
    args = ap.parse_args()
    d, meta = load()
    digest = hashlib.sha256(PACKET.read_bytes()).hexdigest()
    print("Archive packet", digest)
    assert digest == "3ddaec8ef6b16a01758c40346f6625f36b2304326d8848fc83d5c8b09b7f2902"
    retrospective(d, meta)
    field, tab, txt = ledger(d, meta)
    if args.table:
        args.table.write_bytes(txt.encode())
    else:
        assert (HERE / "controls.csv").read_text() == txt
    x = sky.unique_visits(sky.select(d["HD"]))
    assert len(x) == 77 and (tab[1:, 3] > 25).sum() == 4
    threshold = tab[1:, 4].max()
    print("Grouped target", tab[0].round(5), "max comparison fraction", threshold)
    assert threshold < 0.49 and 0.72 < tab[0, 4] < 0.73
    preds = clocks(d, meta, args.details)
    skycheck(d, meta, x, preds, args.details)
    physical(d, x, meta, preds)
    for s in [A, B]:
        threshold = lim.empirical(d["HD"], field, spec=s)[1:, 4].max()
        print("Clock-specific control maximum", s[0], threshold)
        assert abs(threshold - (0.485 if s is A else 0.5202)) < 0.0001
        a, f = lim.injections(x, field, threshold, s)
        print("Axis, trials, median, upper misses, free, known, worst node, known + fraction")
        print(np.round(a, 4))
        print(
            "Field misses, free, known, known + fraction", f[:, :, [3, 4, 5, 7]].sum(0).astype(int)
        )
        assert a[0, 4] < 20 and a[-2, 5] == a[-2, 1] and a[:, 3].max() < 15
    if args.figure:
        from chart import render

        render(d, x, meta, preds, args.figure)
    print(
        "PASS: 43 TESS sectors, 2 inclination benchmarks, 24 comparisons, 77 Gaia crossings and 50 RVS epochs."
    )


if __name__ == "__main__":
    main()
