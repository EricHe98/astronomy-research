"""Offline replay. Only --pack touches the public services or the raw cache."""

import argparse
import hashlib
import json
import zipfile
from pathlib import Path

import calibrate
import early
import field
import forecast
import joint
import numpy as np
import obtain
import pandas as pd
import physics
import simulate
from obtain import BENCH, HERE, C

ZIP = HERE / "timing.zip"
OUT = HERE / "evidence.json"


def pack():
    import prepare

    prepare.prepare()
    train = pd.read_csv(C / "train.csv", float_precision="round_trip")
    files = {"train": train, "external": physics.lin()}
    for k in BENCH + ["J0526"]:
        if k in BENCH:
            z = obtain.ztf(k)
            files[k + "-z"] = z[
                ["oid", "clean", "mag", "magerr", "t", "exptime", "mjd", "hjd", "hjd_resid"]
            ].copy()
        raw = obtain.ps(k)
        r = raw[
            [
                "detectID",
                "t",
                "utc",
                "obsTime",
                "expTime",
                "filterID",
                "sep",
                "psfQf",
                "psfQfPerfect",
            ]
        ].copy()
        for fl in ["psfFlux", "apFlux"]:
            scale = raw.groupby("filterID")[fl].transform("median")
            r[fl] = raw[fl] / scale
            r[fl + "Err"] = raw[fl + "Err"] / scale
        if k == "J0526":
            cone = field.query()
            r["image"] = r.detectID.map(cone.set_index("detectID").imageID)
            r["frame"] = r.image // 100
            for ap, name in [(False, "psf"), (True, "ap")]:
                _, refs = field.compare(cone, raw, ap)
                files[name] = refs[["objID", "imageID", "filterID", "frame", "relres"]].sort_values(
                    ["frame", "objID"]
                )
        files[k + "-p"] = r
    manifest = {}
    for file in sorted(C.iterdir()):
        if file.is_file() and (
            file.name
            in ["field.csv", "g.csv", "af.csv", "J0526_RV_bary_corrected.dat", "light_curves.zip"]
            or file.name.endswith(("-ps.csv", "-ztf.csv"))
        ):
            manifest[file.name] = hashlib.sha256(file.read_bytes()).hexdigest()
    with zipfile.ZipFile(ZIP, "w") as z:
        for k, f in files.items():
            s = f.to_csv(index=False, lineterminator="\n", float_format="%.17g")
            z.writestr(
                zipfile.ZipInfo(k + ".csv"),
                s.encode(),
                compress_type=zipfile.ZIP_DEFLATED,
                compresslevel=9,
            )
        z.writestr(zipfile.ZipInfo("sha256.json"), forecast.encode(manifest))


def read():
    with zipfile.ZipFile(ZIP) as z:
        assert z.testzip() is None
        return {
            name[:-4]: pd.read_csv(
                z.open(name),
                **(
                    {"float_precision": "round_trip"}
                    if int(pd.__version__.split(".")[0]) < 3
                    else {}
                ),
            )
            for name in z.namelist()
            if name.endswith(".csv")
        }


def datasets(files):
    p = files["J0526-p"]
    orig = calibrate.early(p)
    ap = calibrate.early(p, ap=True)
    return dict(
        original=orig,
        all52=calibrate.early(p, False),
        field=field.correct(orig, files["psf"]),
        aperture=field.correct(ap, files["ap"]),
        rawAp=ap,
    )


def run(data, extended):
    d = data["train"].query("clean")
    assert len(d) == 1126 and len(data["train"]) == 1271
    assert d.flagged.sum() == 2 and (d.filtercode == "G").sum() == 93
    f = json.loads(early.F.read_text())
    sets = datasets(data)
    raw = sets["original"]
    assert (len(raw), len(sets["all52"]), raw.night.nunique()) == (46, 52, 20)
    result = dict(
        sha256=hashlib.sha256(ZIP.read_bytes()).hexdigest(),
        frozen_sha256=hashlib.sha256(early.F.read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
    )
    base = early.evaluate(raw, f)
    result["frozen"] = base
    result["repeat"] = early.assess(raw, early.arrays(raw, f, 14, 1641))
    result["sensitivity"] = {
        k: early.assess(a, early.arrays(a, f)) for k, a in sets.items() if k != "original"
    }
    result["night_null"] = simulate.shifts(raw, f)
    first = d.loc[d.filtercode == "G", "t"].min()
    prior = raw[raw.t < first]
    assert len(prior) == 36 and d.g_obs_time.notna().sum() == 93
    assert data["train"].mjd.notna().sum() == data["train"].hjd.notna().sum() == 1178
    result["pre_gaia"] = dict(
        first=first,
        points=len(prior),
        **simulate.shifts(prior, f),
        fit=early.assess(prior, early.arrays(prior, f))["quadratic"],
    )
    result["benchmark"] = {}
    for k in BENCH:
        z = data[k + "-z"]
        periods = (
            obtain.blind(z) if extended else json.loads(OUT.read_text())["benchmark"][k]["periods"]
        )
        item = calibrate.control(k, periods, z, data[k + "-p"])
        assert item["cycles"] < 2 and item["null"] == 0 and z.hjd_resid.abs().max() < 0.1
        result["benchmark"][k] = dict(**item, periods=periods, hjd_check=z.hjd_resid.abs().max())
    result["controls"] = {}
    for name, k in [("field", "psf"), ("aperture", "ap")]:
        a = sets[name]
        result["controls"][name] = dict(
            stars=data[k].objID.nunique(),
            measurements=len(data[k]),
            min_stars=a.nctrl.min(),
            same_chip=a.sameccd.sum(),
            scatter=a.groupby("filterID").scatter.median().values,
        )
    r = joint.combine(d[d.filtercode != "G"], sets["field"])
    fits, grid = joint.variants(d, sets)
    g = fits["ground"]
    result["lag"] = {
        key: joint.phase_diagnostic(joint.combine(d[d.filtercode != "G"], sets[k]), fits[key])
        for k, key in [("field", "free"), ("aperture", "apFree")]
    }
    result["ps_chi"] = float(np.sum(joint.Joint(r).resid(g["v"])[r.filtercode == "PS"] ** 2))
    result["oc"] = joint.timing(r, g)
    result["external"] = physics.check(data["external"], g)
    result["physics"] = physics.mass(g, grid[15]["0.0"])
    # Prior analyst's sharpness exclusion. This is a sensitivity check only.
    legacy = r[r.id != 214529131]
    assert len(legacy) == len(r) - 1
    result["sharpness_check"] = joint.compare(legacy, jack=False)["v"][2]
    result["fits"] = {}
    for k, v in fits.items():
        keep = ("ground", "steady", "wobble", "free", "free0")
        result["fits"][k] = (
            v if k in keep else {x: v[x] for x in ("v", "chi", "dof", "err", "range")}
        )
    result["outer"] = grid
    # Falsifiable forecast at 1 January 2027 and 2029, relative to the
    # same reference as panel B. These are correlated model predictions.
    future = np.array([61406.0, 62137.0])
    result["future"] = {"bmjd": future}
    for key in ("ground", "wobble", "steady"):
        when, err = physics.delay(future, fits[key], 15 if key == "wobble" else None)
        result["future"][key] = dict(seconds=when, error=err)
    result["ground_minima"] = ground_minima(r, fits)
    result["score"] = {k: joint.wild(r, k == "free") for k in ["tied", "free"]}
    if extended:
        fit = forecast.freeze(d)
        for k, a in fit.items():
            np.testing.assert_allclose(a["mu"], f[k]["mu"], rtol=2e-4, atol=0.0002)
            np.testing.assert_allclose(a["chi"], f[k]["chi"], atol=0.0001)
            np.testing.assert_allclose(a["cov"], f[k]["cov"], rtol=0.006, atol=0.0002)
        result["aliases"] = {k: joint.aliases(r, k == "free") for k in ["tied", "free"]}
        result["grid_null"] = joint.global_null(r)
        result["injections"] = simulate.power(raw, f)
    return result


def ground_minima(data, fits):
    """Retrospective, same double-wave minimum for all ground-only clocks."""
    from scipy.optimize import brentq
    from clocks import P0, T0, phase
    dates = np.array([61406., 62137.])  # 1 Jan 2027 and 2029, TDB
    # One orbit past the minimum nearest midnight, with a common cycle label. A half orbit swaps minima.
    cycles = np.rint(2*((dates - T0)*86400 + 195)/P0).astype(int) + 2
    result = dict(half_cycles=cycles)
    for key, rate in [("ground", None), ("wobble", 0.), ("elm15", -4.86),
                      ("mid15", -6.69), ("high15", -8.14)]:
        years = None if rate is None else 15
        fit = fits[key] if key in fits else joint.compare(data, rate=rate, years=years)
        t = np.array([brentq(lambda s: phase(s, fit["v"], years) - n/2,
                             date-.02, date+.02) for n, date in zip(cycles, dates)])
        oc, err = physics.delay(t, fit, years)
        # Recover the same cycle independently from the linear reference.
        np.testing.assert_allclose((t-T0)*86400 - P0*cycles/2 + 195, oc, atol=.00001)
        result[key] = dict(chi=fit["chi"], bmjd=t, seconds=oc, error=err)
    return result


def check(a, b, path=""):
    if isinstance(b, dict):
        assert set(a) == set(b), path
        for k in a:
            check(a[k], b[k], path + "/" + k)
    elif isinstance(b, list) and b and isinstance(b[0], dict):
        assert len(a) == len(b)
        for x, y in zip(a, b):
            check(x, y, path)
    elif path.startswith("/outer/") and path.endswith("/v"):
        # The linear ephemeris and a long-period sine have correlated
        # coefficients. Compare what they actually predict over the baseline.
        from clocks import P0, phase

        years = int(path.split("/")[2])
        t = np.linspace(55236, 60949, 500)
        np.testing.assert_allclose(
            phase(t, a, years) * P0, phase(t, b, years) * P0, rtol=0, atol=0.02, err_msg=path
        )
        np.testing.assert_array_equal(np.asarray(a)[[2, 5]], np.asarray(b)[[2, 5]])
    elif path.startswith("/ground_minima/") and path.endswith("/bmjd"):
        np.testing.assert_allclose(a, b, rtol=0, atol=.02/86400, err_msg=path)
    elif path == "/fits/gaia/range":
        # The shortest single-survey deletion fits have shallow minima.
        np.testing.assert_allclose(a, b, rtol=0, atol=0.001, err_msg=path)
    elif isinstance(b, (str, int, bool)) or b is None:
        assert a == b, (path, a, b)
    else:
        np.testing.assert_allclose(a, b, rtol=0.0003, atol=0.0001, err_msg=path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pack", action="store_true")
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--extended", action="store_true")
    parser.add_argument("--figure", type=Path)
    args = parser.parse_args()
    if args.pack:
        pack()
    data = read()
    out = run(data, args.extended or args.write)
    serialized = forecast.encode(out)
    if args.write:
        OUT.write_text(serialized, encoding="utf8")
    saved = json.loads(OUT.read_text())
    if not args.extended and not args.write:
        for key in ("aliases", "grid_null", "injections"):
            del saved[key]
    check(json.loads(serialized), saved)
    if args.figure:
        from figure import draw

        draw(data, datasets(data), out, args.figure)
    g = out["fits"]["ground"]
    print("Frozen gains", {k: round(v["gain"], 3) for k, v in out["frozen"]["fit"].items()})
    print("Ground rate", round(g["v"][2], 4), "+/-", round(g["err"][2], 4), "in 1e-12 s/s")
    print("OK", len(saved), "evidence sections", out["sha256"])


if __name__ == "__main__":
    main()
