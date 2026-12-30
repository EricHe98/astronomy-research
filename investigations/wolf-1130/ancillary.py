"""External data preparation. No archive or network dependencies for replay."""

import json, zipfile
import numpy as np
import pandas as pd
from obtain import C, ROOT, download, cache, tap, data, TARGET, sha256, write

IDS = [TARGET, "1355264565043431040", "3223516063958808064", "1005873614080407296"]
NAMES = ["Wolf 1130", "G 203-47", "GJ 207.1", "LHS 1817"]
PERIODS = [0.49670418, 14.909777, 0.60417356, 0.30992678]
REF = 57754.0


def gaia():
    table = (
        "select source_id,ra,dec,ruwe,radial_velocity,radial_velocity_error,rv_nb_transits,phot_g_mean_mag,parallax,parallax_error,bp_rp,ipd_frac_multi_peak from gaiadr4.gaia_source where source_id in ("
        + ",".join(IDS)
        + ")"
    )
    stars = tap(table, cache("gaia_source", table, ".csv")).set_index("source_id")
    catalogs = {}
    for t in [
        "nss_two_body_orbit",
        "nss_two_body_orbit_supp",
        "rvs_two_body_orbit",
        "nss_masses",
        "nss_multiple_orbits",
        "nss_acceleration_astro",
        "nss_non_linear_spectro",
        "rv_constrained_single_systems",
        "rv_constrained_multiple_systems",
        "rv_combined_orbital_solutions",
        "nss_masses_supp",
        "nss_acceleration_astro_supp",
        "vari_rotation_modulation",
        "vari_eclipsing_binary",
    ]:
        q = "select * from gaiadr4." + t + " where source_id in (" + ",".join(IDS) + ")"
        frame = tap(q, cache(t, q, ".csv"))
        fields = "source_id solution_type flags gof period period_error eccentricity parallax inclination inclination_error semi_amplitude_primary semi_amplitude_primary_error m1 m2_lower m2 m2_upper fluxratio best_rotation_period best_rotation_period_error num_valid_segments".split()
        catalogs[t] = json.loads(
            frame[[k for k in fields if k in frame]].to_json(
                orient="records", double_precision=14
            )
        )
    q = "select source_id,ra,dec,phot_g_mean_mag,parallax,bp_rp from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',301.249455,54.4298376,0.012))"
    field = tap(q, cache("near", q, ".csv")).set_index("source_id").drop(TARGET)
    t = stars.loc[TARGET]
    dist = 3600 * np.hypot(
        (field.ra - t.ra) * np.cos(np.deg2rad(t.dec)), field.dec - t.dec
    )
    return (
        stars,
        catalogs,
        dict(
            nearest=dist.min(),
            n=len(field),
            nearest_G=field.loc[dist.idxmin(), "phot_g_mean_mag"],
        ),
    )


def scans(stars):
    # El-Badry et al. Appendix C. Interpolate the published field correction at each
    # visit. Read only their numerical calibration table from the pinned release.
    url = "https://files.pythonhosted.org/packages/0a/3c/8d0981f528165d83f2886007ab3f988a23e7dccd530b7a92fca77434ee66/gaiamock-1.1.0-py3-none-macosx_15_0_arm64.whl"
    path = download(C / "cal.whl", url, {}, b"PK")
    assert (
        sha256(path.read_bytes()).hexdigest()
        == "a51e6110327bbccf75343010c487b2cd7242e3a867a68b4c7b3e6e8895b055c5"
    )
    with zipfile.ZipFile(path) as z:
        tab = pd.read_csv(z.open("gaiamock/dr4/data/field-template.csv"))
    tables = []
    for name in ["standard", "field", "roster", "wolf"]:
        d = pd.read_csv(
            C / (name + ".csv.gz"), dtype={"source_id": str, "transit_id": str}
        )
        d["sample"] = name
        tid = d.transit_id.astype("int64").to_numpy()
        d["fov"] = (tid >> 15) & 1
        d["correction"] = np.nan
        # Linear color coordinate in equation C2. Control sample uses the pivot.
        x = (d.source_id.map(stars.bp_rp).fillna(1.9).clip(-0.7, 4.5) - 1.9) / 2.6
        u = (4 - ((tid >> 12) & 7) + ((tid & 4095) - 1000) / 2000) / 3.5
        t = (d.mjd - 57936.375) / 365.25
        for f in [0, 1]:
            pred = np.zeros(len(d))
            for term, weight in [("offset", 1), ("slope", u)]:
                a = tab[(tab.fov == f) & (tab.term == term)]
                assert len(a) > 10
                pred += weight * (
                    np.interp(t, a.time_yr_from_2017_5, a.linear0)
                    + x * np.interp(t, a.time_yr_from_2017_5, a.linear1)
                )
            d.loc[d.fov == f, "correction"] = pred[d.fov == f]
        tables.append(d.drop(columns=["ra0", "dec0", "g", "err"]))
    write(pd.concat(tables, ignore_index=True), "scans")


def archive_rvs():
    from astropy.coordinates import SkyCoord, EarthLocation
    from astropy.time import Time
    from astropy.utils import iers

    iers.conf.auto_download = False
    out = []

    def add(name, label, mjd, vel, err):
        for t, v, e in zip(mjd, vel, err, strict=True):
            out.append(
                [name, label, (t - REF) / PERIODS[NAMES.index(name)] % 1, t, v, e]
            )

    for i, tag in [(0, "J/ApJ/854/145"), (3, "J/AJ/159/290")]:
        p = download(
            C / (tag.split("/")[-1] + ".tsv"),
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
            {"-source": tag, "-out.all": "", "-out.max": "10000"},
            b"#Table",
        )
        rows = [
            line.split("\t")
            for line in p.read_text(encoding="utf8").split("#Table")[-1].splitlines()
            if line.startswith("LHS 1817Ab" if i else "201")
        ]
        assert len(rows) == (24 if i else 40)
        dates, rv, err = np.array([r[1:4] for r in rows], float).T
        if i == 0:
            t = Time(
                dates,
                format="mjd",
                scale="utc",
                location=EarthLocation.from_geodetic(-104.02, 30.67, 2075),
            )
            pos = SkyCoord(301.249455, 54.429838, unit="deg")
            times = (t.tdb + t.light_travel_time(pos)).mjd
            add(NAMES[i], "IGRINS", times, rv, err)
        else:
            add(NAMES[i], "TRES", dates - 2400000.5, rv, err)
    # Baroch et al. 2021, Table A.1. Use the homogeneous CARMENES subset.
    from pypdf import PdfReader

    p = download(C / "baroch.pdf", "https://arxiv.org/pdf/2105.14770", {}, b"%PDF")
    txt = "\n".join(page.extract_text() for page in PdfReader(p).pages)
    a = txt.split("Table A.1. RVs of SB1s.")[-1].split("GJ 912")[0].replace("−", "-")
    b = np.array(
        [r.split()[:2] + [r.split()[3]] for r in a.splitlines() if r.endswith(" C S")],
        float,
    )
    assert b.shape == (14, 3)
    add(NAMES[2], "CARMENES", b[:, 0] - 2400000.5, b[:, 1] / 1000, b[:, 2] / 1000)
    return pd.DataFrame(out, columns="name inst phase mjd rv err".split())


def atmospheres():
    p = download(
        C / "Table_DA",
        "https://www.astro.umontreal.ca/~bergeron/CoolingModels/Tables/Table_DA",
        {},
        b"Teff",
    )
    assert p.read_text().splitlines()[1].replace("log g", "logg").split()[38] == "G3"
    a = np.loadtxt(p, skiprows=2, usecols=(0, 1, 2, 38, 42, 49))
    return a[(a[:, 0] >= 4000) & (a[:, 0] <= 8000)].tolist()


def velocities():
    # Phase-referenced velocities for replay, retain time for independent phase checks.
    r = archive_rvs()
    s = data(IDS[:3], "EPOCH_PARAMETERS_RVS_SINGLE")
    assert s.rv_validity_flag.all()
    a = pd.read_csv(ROOT / "scans.csv.gz", dtype={"transit_id": str, "source_id": str})
    cats = []
    for sid, d in s.groupby("source_id"):
        i = IDS.index(sid)
        # Already barycentric TCB. Check this convention against matched AF times.
        t = d.obs_time_rv + 55197.0
        t = t - 1.550519768e-8 * (t + 2400000.5 - 2443144.5003725) - 6.55e-5 / 86400
        lag = (
            t - d.transit_id.map(a[a.source_id == sid].set_index("transit_id").mjd)
        ) * 86400
        assert lag.count() >= len(d) - 2 and lag.dropna().between(48, 65).all()
        cats.append(
            pd.DataFrame(
                dict(
                    name=NAMES[i],
                    inst="RVS",
                    phase=((t - REF) / PERIODS[i]) % 1,
                    mjd=t,
                    rv=d.radial_velocity,
                    err=d.radial_velocity_error,
                )
            )
        )
    return pd.concat([r, *cats], ignore_index=True)


def build():
    stars, catalogs, field = gaia()
    scans(stars)
    rv = velocities()
    # Use orbital phase and velocities relative to the mean of each instrument,
    # with barycentric timing offsets. Do not redistribute raw archive tables.
    groups = rv.groupby(["name", "inst"])
    rv["dv"] = rv.rv - groups.rv.transform("mean")
    rv["day"] = np.floor(rv.mjd).astype(int)
    rv["cycle"] = [
        int(np.floor((m - REF) / PERIODS[NAMES.index(n)]))
        for m, n in zip(rv.mjd, rv.name)
    ]
    rv[["name", "inst", "day", "cycle", "phase", "dv", "err"]].to_csv(
        ROOT / "velocities.csv", index=False, float_format="%.11g", lineterminator="\n"
    )
    phot = data(IDS, "EPOCH_PHOTOMETRY")
    d = data(IDS[:3], "EPOCH_PARAMETERS_RVS_SINGLE")
    summary = {}
    for i, k in enumerate(IDS):
        g = phot.loc[(phot.source_id == k) & (phot.g_n_obs >= 3), "g_mag"].dropna()
        vb = d.loc[(d.source_id == k) & d.vbroad_validity_flag, "vbroad"].dropna()
        summary[k] = dict(
            nG=len(g),
            G5_G95=np.percentile(g, [5, 95]).tolist(),
            vbroad_n=len(vb),
            vbroad_med=float(vb.median()) if len(vb) else None,
        )
    # Store model-derived light fractions and cooling diagnostics at temperatures
    # close to the values explored by O'Brien et al., not the atmosphere grid.
    tab = np.array(atmospheres())
    from scipy.interpolate import RegularGridInterpolator

    grid = RegularGridInterpolator(
        [np.unique(tab[:, 1]), np.unique(tab[:, 0])],
        tab[:, [2, 3, 4, 5]].reshape(5, -1, 4),
    )
    models = {}
    for i, k in enumerate(IDS):
        t0, g0 = [(6100, 8.8), (5286, 8), (6100, 8), (6300, 8)][i]
        mg = stars.loc[k, "phot_g_mean_mag"] + 5 * np.log10(
            stars.loc[k, "parallax"] / 100
        )
        refnu = grid([[g0, t0]])[0, 2]
        model = []
        from scipy.optimize import brentq

        for logg in np.arange(7.5, 9.01, 0.1):
            logg = round(logg, 2)
            teq = brentq(lambda t: grid([[logg, t]])[0, 2] - refnu, 4000, 8000)
            m, ab, _, age = grid([[logg, teq]])[0]
            hot = grid([[logg, 7000]])[0, 1]
            model.append(
                [
                    logg,
                    m,
                    teq,
                    10 ** ((mg - ab) * 0.4),
                    10 ** ((mg - hot) * 0.4),
                    age / 1e9,
                ]
            )
        models[k] = np.round(model, 8).tolist()
    record = dict(
        field=field,
        gaia=json.loads(stars.to_json(orient="index")),
        catalogs=catalogs,
        summary=summary,
        models=models,
    )
    (ROOT / "constraints.json").write_text(
        json.dumps(record, indent=1, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )


if __name__ == "__main__":
    build()
