"""Run from a clean checkout. No paths under data/cache or web clients needed."""

import argparse
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from model import HERE, Fit
from pulses import FORECAST, score, stats
from reserve import gain
from scipy.signal import lombscargle
from spectral import equal_power, compare, pairs, prepare, stats_spx
from transfer import injection, optical, transfer


def load():
    with ZipFile(HERE / "evidence.zip") as z:
        assert z.testzip() is None
        data = {f[:-4]: pd.read_csv(z.open(f)) for f in z.namelist()}
    return data


def wise(data, band, part=None):
    a = data[f"w{band}"]
    a = a[a.part.notna() if part is None else a.part.eq(part)].copy()
    a["visit"] = (a.t.diff() > 5).cumsum()
    return a


def physical(scale, unit):
    """Illustrative isotropic-equivalent scale and thermal reference, no dereddening."""
    from scipy.constants import c, h, k, parsec
    distance = 2500*parsec
    frequency = c/(.9225e-6)
    luminosity = 4*np.pi*distance**2 * frequency*(scale*unit)*1.e-32 * 1.e7
    blackbody = 2*h*frequency**3/c**2/np.expm1(h*frequency/(k*20000))
    photo = np.pi*blackbody*(.01*6.957e8/distance)**2*1.e32
    assert 1.45e32 < luminosity < 1.55e32 and 1.08<photo<1.11
    for T,R in [(6000,0.3),(50000,0.001)]:
        print("Illustrative emitter",T,R,photo*(R/.01)**2*np.expm1(h*frequency/(k*20000))/np.expm1(h*frequency/(k*T)))
    print(f"Short-wave scale {luminosity:.3g} erg/s, reference photosphere {photo:.2f} microJy")


def check(data, extra=False):
    z = data["ztf"]
    z = z[~z.event]
    c = optical(z)
    np.testing.assert_allclose(c[0], [5.8944, 25.9527, 31.0287, -33.7374], atol=0.0001)
    assert len(z) == 356 and sum(z.filtercode == "zr") == 277
    for k in ["reported", "steady", "free"]:
        x, q, cost = FORECAST["grid"][k][0]
        np.testing.assert_allclose(Fit(z).cost(x, q), cost, atol=0.001)
    g = pd.read_csv(HERE / "gaia.csv")
    r = gain(g, FORECAST)
    assert (r["n_early"], r["n_groups"], r["beaten_by"]) == (68, 26, 2)
    np.testing.assert_allclose([r["score"]["steady"],r["score"]["reported"],r["gain"]],[417.924,142.024,275.900],atol=.001)
    assert min(r["deletions"].values()) > 137
    print("Optical timing", len(z), len(g), round(r["gain"], 2))
    # Independent frequency implementation on the forced-image benchmark.
    cc = data["benchmark"].dropna(subset=["CC"])
    f = np.arange(2.0, 48.0, 1 / (10 * np.ptp(cc.t.to_numpy())))
    p = lombscargle(cc.t - cc.t.mean(), cc.CC - cc.CC.mean(), 2 * np.pi * f, normalize=True)
    period = 2 / f[p.argmax()]
    print("CC Com period (d, twice strongest)", round(period, 7))
    assert abs(period / 0.220686 - 1) < 0.001
    for band in [1, 2]:
        raw = data[f"w{band}"]
        assert not raw.duplicated(["scan", "frame"]).any()
        assert len(raw) == [393, 395][band - 1]
        assert (raw.status.eq("ok") == (raw.ayj.notna() & (raw.saa > 0))).all()
        tr, te, old = [wise(data, band, k) for k in (0, 1, 2)]
        trfit = score(stats(tr, "ayj"))
        held = score(stats(te, "ayj"), trfit["coef"])
        orig = score(stats(old, "ayj"), 0.34 * c[0])
        assert [trfit["n"], held["n"], orig["n"]] == [[82, 103, 23], [78, 95, 20]][band - 1]
        np.testing.assert_allclose(
            [trfit["gain"], held["gain"], orig["gain"]],
            [[5.546, 17.311, 4.697], [33.710, -2.247, 1.185]][band - 1],
            atol=0.002,
        )
        assert trfit["p"] > 0.01
        assert held["gain"]>0 if band==1 else held["gain"]<0
        if band==1:
            strict=score(stats(te,"ayj",saa=5),trfit["coef"])
            assert strict["gain"]>12 and strict["p"]<.004
            for section in [te[te.t<58119],te[te.t>=59580],te[te.sign==-1],te[te.sign==1]]:
                assert .51<transfer(stats(section,"ayj"),c[0])["alpha"]<.56
        if band == 1:
            assert [trfit["count"], held["count"], orig["count"]] == [1932, 4, 183]
            assert min(held["delete"]) > 11 and min(orig["terms"]) > 0
            for a in (tr, te):
                assert abs(injection(a, "ayj", c[0]) - 1) < 0.03
            assert not any(
                score(stats(te, k), trfit["coef"])["p"] <= held["p"]
                for k in te
                if k.startswith(("ring", "J", "bright")) and "_" not in k
            )
        print(f"W{band}", raw.status.value_counts().to_dict())
        for name, r, a in [("training", trfit, tr), ("reserved", held, te), ("2010", orig, old)]:
            s = transfer(stats(a, "ayj"), c[0])
            print(
                name,
                r["n"],
                "gain, p, scale, JK, formal",
                np.round([r["gain"], r["p"], s["alpha"], s["jack"], s["formal"]], 5),
            )
    # The 2010 field contains extreme off-source outliers near the SAA.
    # Report the actual field scatter, not the two-point jackknife alone.
    for part in [0, 1, 2]:
        a = wise(data, 1, part)
        for cut in [0, 5]:
            controls = [
                transfer(stats(a, k, saa=cut), c[0])["alpha"]
                for k in a
                if k.startswith(("J", "ring")) and "_" not in k
            ]
            print(
                "part",
                part,
                "SAA >",
                cut,
                "field rms",
                round(np.sqrt(np.mean(np.square(controls))), 4),
            )
    m = data["map_reserve"]
    assert tuple(m.loc[m.pulse.idxmax(), ["e", "n"]]) == (1, 0)
    a = prepare(data["spx"])
    assert (len(data["spx"]), len(a)) == (391, 371)
    assert a.groupby("det").size().tolist() == [59, 66, 60, 60, 66, 60]
    for group, pred in [
        (a.det <= 3, 1.0),
        (a.det == 4, 0.34),
        ((a.det == 4) & (a.wl >= 3), 0.34),
        (a.det >= 5, 0.34),
    ]:
        arg = stats_spx(a[group])
        r = score(arg, pred * c[0])
        t = transfer(arg, c[0])
        print(
            "SPHEREx",
            r["n"],
            "gain, p, scale, JK, formal",
            np.round([r["gain"], r["p"], t["alpha"], t["jack"], t["formal"]], 5),
        )
    for i in [1, 2, 3]:
        q = pairs(a, i)
        r = compare(q, c[0], reps=32768)
        print(
            "pair",
            i,
            i + 3,
            "n, informative windows",
            len(q),
            r["nvisit"],
            "scale, error, tail",
            np.round([r["alpha"], r["err"], r["tail"]], 6),
        )
        assert len(q) == [57, 65, 58][i - 1]
        # Each matched pair shares time and initial clock, but not detector noise.
        unit = np.linalg.norm(c[0]) / np.sqrt(2)
        contrast = np.array(
            [transfer(stats_spx(q), j)["alpha"] * np.linalg.norm(j) / np.sqrt(2) for j in c[1:]]
        )
        optical_err = contrast.std() * np.sqrt(len(contrast) - 1)
        print(
            "contrast, uncertainty (microJy rms)",
            round(unit * r["alpha"], 2),
            round(np.hypot(r["err"] * unit, optical_err), 2),
            "free-position",
            round(r["mobile"], 3),
        )
        assert abs(r["fake"]) < 0.015
        np.testing.assert_allclose(
            [r["alpha"], r["err"]],
            [[1.23153,.44324],[.77746,.96569],[.80900,1.52173]][i-1],
            atol=0.0002,
        )
        if i == 1:
            physical(r["blue"],unit)
            # Equal pulse power with no optical shape or phase constraint.
            for field, expected, minimum in [
                ("flux", [17.874, 1.710, .589, 1.111], 8.593),
                ("mobile", [7.475, 2.450, .870, 1.408], 2.987),
            ]:
                fit = equal_power(a, q, c[0], field)
                deletes = [equal_power(a, q[q.window != w], c[0], field)[0]
                           for w, block in q.groupby("window") if len(block) > 2]
                assert len(deletes) == 4
                np.testing.assert_allclose(fit, expected, atol=.001)
                np.testing.assert_allclose(min(deletes), minimum, atol=.001)
                print("Equal rms", field, fit.round(3), "deletions", np.round(deletes, 3))
            print("Pair scales by window",np.round(r["visits"],4))
            print("Paired control, nuisance and injected scales", {
               k:round(float(r[k]),4) for k in ["ctrl2","ctrl3","flex","wide","mobile",
               "raw","fake","leak","constant","quadratic"]})
            # Physical exposure IDs must refer to simultaneous exposures.
            assert np.max(np.abs(q.mjd-q.mjd_red)*86400)<.002
            assert min(r["visits"]) > 0 and r["tails"] == 42
            assert all(r[k] > 1.05 for k in ["wide", "flex", "raw", "constant", "quadratic"])
            field = []
            for j in range(4,20):
                col = f"field_{j}"
                qc = q.dropna(subset=[col])
                field.append(transfer(stats_spx(qc, col), c[0])["alpha"])
            assert np.max(np.abs(field)) < .474 and np.isclose(np.mean(np.square(field))**.5,.21677,atol=.00001)
            print("16 field projections",np.round(field,4),"RMS",np.mean(np.square(field))**.5)
            # Identical flux in the two channels must exactly cancel.
            twin = a.copy()
            twin["flux"] = np.cos(2*np.pi*twin.t.round(5))
            twin["flux"] = twin.groupby(twin.file.str.split("D").str[0]).flux.transform("first")
            assert abs(transfer(stats_spx(pairs(twin, 1)), c[0])["alpha"]) < 1.0e-12
    if extra:
        from pulses import control, inject
        from reserve import simulate
        from train import train

        th = train(data["ztf"], wide=True)
        for k in th["grid"]:
            np.testing.assert_allclose(th["grid"][k][0], FORECAST["grid"][k][0], atol=1.0e-4)
        simulate(z, g, FORECAST)
        control(wise(data, 1, 0))
        inject(wise(data, 1, 0))
    print("PASS")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--extended", action="store_true")
    p.add_argument("--figure", type=Path)
    args = p.parse_args()
    data = load()
    check(data, args.extended)
    if args.figure:
        from figure import draw

        draw(data, args.figure)
