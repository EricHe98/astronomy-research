"""Clean-clone tests and reproduction from the released data. No archive imports."""

import gzip
import hashlib
import io
import json
import os
from pathlib import Path

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
import pandas as pd
from pandas.testing import assert_frame_equal

from compare import calibrate, census, contrasts, follow_up, paired_power
from motion import astrometry, mass_function, near, scan, velocities
from spectra import bins, phot, summary, synthetic


def infrared(data):
    rows = {}
    clocks = {}
    for name, a in data["stars"].items():
        ir = a["ir"]
        inv = ir["inventory"]
        f = pd.DataFrame(**ir["frames"]).rename_axis("id").reset_index()
        assert set(f.id) <= inv.keys() and f.id.is_unique and len(f)
        assert (f.start < f.mjd).all() and (f.mjd < f.end).all()
        for z in f.itertuples():
            name0, lo, hi = inv[z.id]
            assert (
                f"D{z.det}_spx" in z.id
                and abs(z.start - lo) < 0.00002
                and abs(z.end - hi) < 0.00002
            )
        for k in ["overflow", "bloom", "fullsample", "truncated"]:
            if k not in f:
                f[k] = 0
        sat = (f.overflow > 0) | (f.bloom > 0)
        assert np.array_equal(sat, f.status == "saturated")
        assert sat.any() or len(f) == len(inv)
        assert not sat.any() or "flux" not in f
        # Audit every neighbour independently. A missing term or mixing
        # the brightest flux with another star's response fails this test.
        if "leak_flux" in f:
            for z in f[f.status == "ok"].itertuples():
                terms = [
                    v.split(":")
                    for v in (getattr(z, "neighbours", None) or "").split("|")
                    if v
                ]
                assert len({v[0] for v in terms}) == len(terms) == z.nclose
                assert np.isclose(
                    sum(abs(float(u) * float(w)) for _, u, w in terms),
                    z.leak_flux,
                    rtol=2e-7,
                )
        if name in (
            "P014",
            "P018",
            "P024",
            "P037",
            "P041",
            "P045",
            "P113",
            "P121",
            "P138",
        ):
            assert len(f) == len(inv)
        if "flux" not in f:
            # No flux-dependent statistic is defined for vetoed or unfit stars.
            v = dict(usable=int((f.status == "ok").sum()), passes=False)
        else:
            v = summary(f)
            if v["passes"]:
                clocks[name] = synthetic(
                    bins(phot(f)), data["rsr"], {k: 0.05 for k in range(1, 7)}
                )
        rows[name] = dict(
            dr1=sum(x[0] == "dr1" for x in inv.values()),
            qr3=sum(x[0] == "qr3" for x in inv.values()),
            checked=len(f),
            unchecked=len(inv) - len(f),
            core=int(sat.sum()),
            overflow=int((f.overflow > 0).sum()),
            bloom=int((f.bloom > 0).sum()),
            full=int((f.fullsample > 0).sum()),
            finast=int((f.finast != 0).sum()),
            edge=int(((f.status == "edge") | (f.truncated == 1)).sum()),
            fits=v["usable"],
            singular=int((f.status == "singular").sum()),
            corr_red=v.get("corr"),
            leak_frac=v.get("leak"),
            psf_frac=v.get("psf"),
            two_sides=v["passes"],
            infrared="core veto"
            if sat.any()
            else "crowding"
            if v.get("corr", 0) >= 0.8
            else "singular"
            if (f.status == "singular").any()
            else "flags only",
        )
    return pd.DataFrame.from_dict(rows, orient="index"), clocks


def unit():
    t = np.sort(np.random.default_rng(713).uniform(0, 1900, 81))
    p = scan(t, np.sin(2 * np.pi * t / 400), np.ones_like(t))
    assert (
        near(p["period"], 400)
        and p["power"] > 0.98
        and not near(200, 400)
        and near(200, 400, True)
    )
    assert scan(t[:9], t[:9], t[:9]) == {}
    assert paired_power(5, 5, 5, 1.0, 0) == 0  # 1/32 fails the first Holm step
    assert paired_power(6, 6, 6, 1.0, 0) == 1
    assert np.isclose(mass_function(1, 100, 0), 0.1036149)
    assert velocities([[1.1, 3, 2], [1.2, 7, 2], [2.0, 4, 3]])[1].tolist() == [5, 4]
    theta = t % 360
    pf = np.cos(t)
    al = np.column_stack(
        [t, theta, pf, 2 * pf + np.cos(np.radians(theta)), np.ones(len(t))]
    )
    assert np.isclose(astrometry(al)["five_plx"], 2.0)


def replay(data):
    unit()
    t, o = census(data)
    ir, clocks = infrared(data)
    t = t.join(ir)
    results = contrasts(t)
    for k, pair in results.items():
        for label, m in zip(["shell", "stellar"], pair, strict=True):
            assert len(set(b for _, b in m["pairs"])) == m["n"]
            t[k + "_" + label] = t.index.map(dict(m["pairs"]))
    for key, original in [("full_main", "base"), ("with_supp", "base"),
                          ("balanced_full_main", "balanced"), ("balanced_with_supp", "balanced")]:
        assert all(x["pairs"] == y["pairs"] for x, y in zip(results[key], results[original], strict=True))
    assert set(t.index[t.full_main & ~t.flag]) == {"P145"}
    assert set(t.index[t.with_supp & ~t.full_main]) == {"P002"}
    assert t.at["P145", "non_single_star"] == 2
    assert int((t.blind_hit & t.published_hit).sum()) == 3
    assert set(t.index[t.blind_hit & ~t.published_hit]) == {"P002", "P144"}
    assert t.groupby("sed").with_supp.sum().to_dict() == dict(disc=7, shell=2, stellar=4)
    assert [(results[k][1]["disc"], results[k][1]["control"]) for k in
            ("balanced", "balanced_full_main", "balanced_with_supp")] == [(4,3), (4,4), (5,4)]
    z = calibrate(data)
    t = t.join(z)
    t["above_null"] = (t.RV_power > t.threshold).astype("boolean")
    t.loc[t.threshold.isna(), "above_null"] = None
    assert t.pilot.sum() == 5 and t.two_sides.sum() == 1 and set(clocks) == {"P037"}
    assert (
        t.loc["P037", "corr_red"] > 0.8 and t.loc[t.sed == "disc", "core"].gt(0).all()
    )
    assert (
        t.published_hit.sum() == 7 and t.inc_supp.sum() == 8 and t.blind_hit.sum() == 5
    )
    assert len(z) == 46 and z.trials.sum() == 5888
    assert np.allclose([q["holm"] for q in results["base"]], [0.21875, 0.36328125])
    assert max(abs(v) for q in results["balanced"] for v in q["smd"]) <= 0.1
    same_window = {r["band"]: r["mjd"] for r in clocks["P037"] if r["v"] == 1}
    assert 15 < same_window[1] - same_window[2] < 15.2
    test = follow_up(data, o)
    test["power"] = {}
    for key in ("base", "balanced"):
        a, b = results[key]
        shared = len(set(dict(a["pairs"])) & set(dict(b["pairs"])))
        test["power"][key] = dict(shared=shared, rates={
            str(p): paired_power(a["n"], b["n"], shared, p) for p in (0.33, 0.60)
        })
    test["power"]["independent_equal_sizes"] = {
        str(n): {str(p): paired_power(n, n, 0, p) for p in (0.33, 0.60)}
        for n in (14, 18)
    }
    test["unique_products"] = len({k for star in data["stars"].values() for k in star["ir"]["inventory"]})
    assert test["unique_products"] == 26687 and (t.dr1 + t.qr3).sum() == 28218
    assert test["V534_flags"] == [49, 54, 55]
    assert 13 < test["V534_axis_radii"] < 15
    assert t.loc[["P024", "P113", "P014"], "singular"].tolist() == [323, 318, 310]
    assert t.loc[t.sed.eq("disc"), "astrometric_excess_noise"].median().round(3) == 0.111
    assert t.loc["P041", "permutation_holm"] < 0.012
    assert set(t.index[t.sed.eq("disc") & t.flag & t.balanced_shell.isna()]) == {"P045", "P132", "P153"}
    assert set(t.index[t.sed.eq("disc") & t.flag & t.balanced_stellar.isna()]) == {"P045", "P135"}
    assert t.loc["P145","added_fit"] == "PulsationSB1"
    assert o.loc[o.wd.eq("P145"), "Rlo"].item() > o.loc[o.wd.eq("P145"), "circular_max"].item()
    shell = t[t.sed.eq("shell")]
    test["shell_rv"] = [[len(g), int((g.N_RV >= 10).sum())] for g in
                        (shell[shell.Teff > 9000], shell[shell.Teff <= 9000])]
    assert test["shell_rv"] == [[14, 6], [15, 13]]
    print("Expanded counts and joint power", t.groupby("sed").with_supp.sum().to_dict(), test["power"])
    return t, o, results, clocks, test


def physical_crosschecks(t, o, data):
    """After the census. Never alter matching or remove a questionable flag."""
    from scipy.optimize import brentq

    disc = t[t.sed == "disc"]
    known = disc.benchmark_d.notna()
    assert known.sum() == (~known).sum() == 9
    assert disc.with_supp.sum() == 7 and disc.with_supp.equals(disc.inc_supp)
    assert (disc.loc[~known, "N_RV"] >= 10).sum() == 7
    print("Disc flags with supplementary fits, benchmark / remaining: 7/9 and 0/9")

    # A fit with M2 -> 0 maximises the space available but cannot produce
    # the observed K. At sin(i)=1 the mass function sets a lower limit to M2.
    def lobe(m, p, k, e):
        f = mass_function(p, k, e)
        m2 = brentq(lambda x: x**3 / (m + x)**2 - f, 0, 10)
        q = np.geomspace(0.001, m / m2, 4097)
        a = 215.032 * (m * (1 + 1 / q) * (p / 365.25)**2)**(1 / 3)
        x = np.cbrt(q)
        return max(a * (1 - e) * 0.49 * x**2 / (0.6 * x**2 + np.log1p(x)))

    v = o[o.wd == "P148"].iloc[0]
    oomen = (115.951, 12.4, 0.0)  # Oomen et al. (2018), SAO 173329
    sizes = [lobe(0.9, *oomen), lobe(0.9, v.P, v.K, v.e)]
    # This inverts a consistency relation, not a stellar-mass measurement.
    required = brentq(lambda m: lobe(m, *oomen) - v.R, 0.9, 10)
    np.testing.assert_allclose([*sizes, required], [50.21, 31.59, 3.015], atol=0.005)
    print("V421 CMa max lobe with velocities (Oomen / Gaia), implied M1 at R",
          sizes, required, v.R)

    # HR 4226. A common fundamental plus its third harmonic is a viable
    # alternative to two separate clocks. Keep the same errors and daily bins.
    star = data["stars"]["P041"]
    tr, rv, err = velocities(star["vel"])
    tg, mag = np.array(star["g"]).T
    for time, y, sigma, label in [(tr, rv, err, "RV"), (tg, mag, np.ones_like(mag), "G")]:
        def residual(periods):
            x = np.array([2 * np.pi * time / p for p in periods]).T
            design = np.column_stack([np.ones(len(time)), np.sin(x), np.cos(x)])
            coef = np.linalg.lstsq(design / sigma[:, None], y / sigma, rcond=None)[0]
            return np.sum(((y - design @ coef) / sigma)**2), np.hypot(coef[1], coef[-len(periods)])

        models = [[572], [1701], [1701, 572], [1701, 527], [1701, 567]]
        rss, amps = np.array([residual(ps) for ps in models]).T
        print("HD 93662", label, models, "weighted residual sums", rss, "first amplitudes", amps)
        if label == "RV":
            np.testing.assert_allclose(rss, [33.29, 17.73, 11.45, 11.97, 11.43], atol=0.005)
            # Minimum circular K for M2 >= 0.08, M1 <= 0.9 and i = 40-51 deg.
            kmin = ((0.08 * np.sin(np.radians(40)))**3 / 0.98**2
                    / mass_function(1701, 1, 0))**(1 / 3)
            np.testing.assert_allclose([amps[1], amps[2], kmin], [0.328, 0.364, 0.930], atol=0.001)
            print("Conditional stellar K floor, km/s", kmin)
        else:
            np.testing.assert_allclose(rss[2:], [0.0050773, 0.0050866, 0.0050607], atol=1e-7)


def products(data):
    t, o, r, clocks, tests = replay(data)
    physical_crosschecks(t, o, data)
    t = t.rename(columns={"G_alias": "G_alias_peak", "RV_alias": "RV_alias_peak"})
    assert t.loc[t.flag & (t.sed == "disc"), "published_hit"].all()
    assert t.permutation_holm.lt(0.05).sum() == 6
    for n, row in t.iterrows():
        ps = [float(v) for v in row.periods.split("|") if v]
        t.loc[n, "G_alias"] = "|".join(
            "near" if near(row.G_period, p, True) else "far" for p in ps
        )
        t.loc[n, "RV_alias"] = "|".join(
            ("near" if near(row.RV_period, p, True) else "far")
            if np.isfinite(row.RV_period)
            else "NA"
            for p in ps
        )
    t["RV_G_near"] = [
        near(x, y, True) if np.isfinite(x) else None
        for x, y in zip(t.RV_period, t.G_period, strict=True)
    ]
    t.index.name = "key"
    cols = """name sed dr4 flag full_main with_supp added_fit added_orbit_d pulsation_d solution periods G_alias RV_alias published_hit inc_supp blind_hit
    N_G amp G_period G_power G_alias_peak N_AL five_plx al_mad N_RV RV_period RV_power RV_alias_peak
    parallax parallax_error parallax_single parallax_error_single ruwe astrometric_excess_noise
    ipd_gof_harmonic_amplitude ipd_frac_multi_peak rv_nb_transits rv_std_dev rv_std_dev_robust rv_chisq_pvalue
    rv_mean_of_errors threshold above_null permuted_ge permutation_p permutation_holm RV_G_near trials null_hits K3_120 K3_400 K3_1200 K10_120 K10_400 K10_1200
    base_shell base_stellar balanced_shell balanced_stellar dr1 qr3 checked unchecked core overflow bloom
    full finast edge fits singular corr_red leak_frac psf_frac infrared""".split()
    ledger = t[cols]
    info = dict(
        contrasts=r,
        orbits=json.loads(o.to_json(orient="records", double_precision=12)),
        clocks=clocks,
        retrospective=tests,
    )
    print(
        "Matched pairs and one-sided Holm p", [(m["n"], m["holm"]) for m in r["base"]]
    )
    print("G visits, AL visits, RV days", t.N_G.sum(), t.N_AL.sum(), t.N_RV.sum())
    print(
        "Flags",
        t.groupby("sed").flag.sum().to_dict(),
        "Calibration totals",
        t["trials null_hits K3_120 K3_400 K3_1200 K10_120 K10_400 K10_1200".split()]
        .sum()
        .astype(int)
        .to_dict(),
    )
    print(
        "IR inventory",
        int((t.dr1 + t.qr3).sum()),
        "screened",
        t.checked.sum(),
        t.infrared.value_counts().to_dict(),
    )
    assert (t.dr1 + t.qr3 == t.checked + t.unchecked).all() and t.checked.sum() == 5787
    assert t.core.gt(0).sum() == 64 and t.bloom.gt(0).sum() == 47 and t.full.sum() == 4
    assert t.loc[t.sed == "disc", "core"].min() >= 2
    return t, ledger, info


def same(a, b):
    if isinstance(b, dict):
        assert a.keys() == b.keys()
        for k in b:
            same(a[k], b[k])
    elif isinstance(b, list):
        assert len(a) == len(b)
        for u, v in zip(a, b, strict=True):
            same(u, v)
    elif isinstance(b, float):
        assert np.isclose(a, b, rtol=2e-7, atol=1e-10), (a, b)
    else:
        assert a == b, (a, b)


def export(out, data):
    out.mkdir(parents=True, exist_ok=True)
    for k, names in dict(
        g="day mag",
        vel="day km_s sigma",
        al="day angle_deg parallax_factor along_mas sigma",
    ).items():
        pd.DataFrame(
            [[n, *z] for n, s in data["stars"].items() for z in s[k]],
            columns=["key", *names.split()],
        ).to_csv(out / (k + ".csv"), index=False)
    frames = []
    for n, a in data["stars"].items():
        ir = a["ir"]
        t = pd.DataFrame.from_dict(
            ir["inventory"], orient="index", columns=["release", "sia_start", "sia_end"]
        )
        t = t.join(pd.DataFrame(**ir["frames"]))
        t["status"] = t.status.fillna("not screened")
        frames.append(t.assign(key=n))
    pd.concat(frames).to_csv(out / "coverage.csv", index_label="product")


def main():
    import argparse

    p = argparse.ArgumentParser()
    args = p.add_mutually_exclusive_group()
    args.add_argument("--write", action="store_true")
    args.add_argument("--export", type=Path)
    opts = p.parse_args()
    buf = gzip.decompress(Path("epochs.json.gz").read_bytes())
    data = json.loads(buf)
    t, ledger, info = products(data)
    info["input_sha256"] = hashlib.sha256(buf).hexdigest()
    info["roster_sha256"] = hashlib.sha256(
        Path("sample.csv").read_text(encoding="utf8").encode()
    ).hexdigest()
    encoded = json.dumps(info, allow_nan=False, indent=1, sort_keys=True)
    if opts.write or opts.export:
        from figure import draw
    if opts.write:
        ledger.to_csv("ledger.csv", float_format="%.10g", lineterminator="\n")
        Path("checks.json").write_text(encoded + "\n", encoding="utf8", newline="\n")
        draw(t, data, info, Path("companions.png"))
    else:
        prev = pd.read_csv(
            "ledger.csv",
            index_col=0,
            dtype={"dr4": str},
            keep_default_na=False,
            na_values=[""],
        )
        current = pd.read_csv(
            io.StringIO(ledger.to_csv(float_format="%.10g")),
            index_col=0,
            dtype={"dr4": str},
            keep_default_na=False,
            na_values=[""],
        )
        assert_frame_equal(current, prev, check_exact=False, rtol=2e-7, atol=1e-10)
        same(json.loads(encoded), json.loads(Path("checks.json").read_text()))
        if opts.export:
            export(opts.export, data)
            draw(t, data, info, opts.export / "companions.png")
    print("PASS · 69 stars, full match, injections, epoch and exposure checks")


if __name__ == "__main__":
    main()
