"""Optional online extraction of Gaia SSO profiles and JPL observer geometry."""

import hashlib
import io
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests


def tap(q, name=None, server="https://gea.esac.esa.int/tap-server/tap/"):
    p = C / (
        Path(name or "tap").stem
        + "-"
        + hashlib.sha256((server + q).encode()).hexdigest()[:18]
        + ".csv"
    )
    if not p.exists():
        params = {"LANG": "ADQL", "FORMAT": "csv", "REQUEST": "doQuery", "QUERY": q}
        r = requests.post(
            server + "async",
            data={**params, "PHASE": "RUN"},
            allow_redirects=False,
            timeout=40,
        )
        if "Location" not in r.headers:
            raise RuntimeError((r.status_code, r.text[-340:]))
        job = r.headers["Location"]
        for j in range(50):
            time.sleep(2)
            state = requests.get(job + "/phase", timeout=30).text.strip()
            if state == "COMPLETED":
                r = requests.get(job + "/results/result", timeout=70)
                break
            if state in ("ERROR", "ABORTED"):
                raise RuntimeError(requests.get(job + "/error", timeout=40).text[:460])
        else:
            raise RuntimeError(state[:100])
        if not r.ok or "<VOTABLE" in r.text[:200]:
            raise RuntimeError((r.status_code, r.text[:470]))
        p.write_bytes(r.content)
    return pd.read_csv(
        p, dtype={"source_id": str, "transit_id": str, "observation_id": str}
    )


cols = "source_id,transit_id,observation_id,epoch,epoch_utc,ra,dec,position_angle_scan,al_orbit_residual,ac_orbit_residual,ra_orbit_residual,dec_orbit_residual,obs_rejected_by_fit,astrometric_outcome_ccd,astrometric_outcome_transit,al_pos_info,ra_error_random,dec_error_random,ra_dec_correlation_random,g_mag,g_flux,g_flux_error,angular_size,phase_angle,x_gaia,y_gaia,z_gaia,x_gaia_geocentric,y_gaia_geocentric,z_gaia_geocentric"


def obs(ids, f):
    return tap(
        "SELECT "
        + cols
        + " FROM gaiadr4.sso_observation WHERE source_id IN ("
        + ",".join(str(-4284967296 + 10 * int(n)) for n in ids)
        + ") order by epoch",
        f,
    )


C = Path("../../data/cache")


def horizons(n, jd):
    out = []
    for j in range(0, len(jd), 50):
        dates = " ".join(f"{x:.8f}" for x in jd[j : j + 50])
        opt = {
            "format": "json",
            "COMMAND": f"'{n};'",
            "CENTER": "'500@399'",
            "EPHEM_TYPE": "'OBSERVER'",
            "QUANTITIES": "'1,20'",
            "CSV_FORMAT": "'YES'",
            "ANG_FORMAT": "'DEG'",
            "EXTRA_PREC": "'YES'",
            "CAL_FORMAT": "'JD'",
            "TLIST": "'" + dates + "'",
        }
        path = C / ("horizons_" + hashlib.sha256(repr(opt).encode()).hexdigest()[:14])
        if not path.exists():
            r = requests.get(
                "https://ssd.jpl.nasa.gov/api/horizons.api", params=opt, timeout=50
            )
            r.raise_for_status()
            s = r.json()["result"]
            if "$$SOE" not in s:
                raise ValueError(s[:390])
            path.write_text(s, encoding="utf8")
        s = path.read_text("utf8")
        tab = s.split("$$SOE")[1].split("$$EOE")[0]
        z = pd.read_csv(io.StringIO(tab), header=None).to_numpy()
        np.testing.assert_allclose(
            z[:, 0].astype(float), jd[j : j + 50], atol=0.00001, rtol=0
        )
        out.extend(z[:, [3, 4, 5]].astype(float))
    return np.array(out)


control = [28978, 20000, 55565, 307261, 145452, 202421, 84922, 55636, 26375]


def reduce(rows, n):
    # Do not remove points marked as outliers in the solar orbit fit.
    a = rows[rows.source_id == str(-4284967296 + 10 * n)].copy()
    assert len(a) > 0 and a.observation_id.is_unique
    pa = np.deg2rad(a.position_angle_scan)
    proj = a.ra_orbit_residual * np.sin(pa) + a.dec_orbit_residual * np.cos(pa)
    np.testing.assert_allclose(proj, a.al_orbit_residual, atol=1e-6)
    ok = (
        a[["ra", "dec", "epoch_utc", "al_orbit_residual", "position_angle_scan"]]
        .notna()
        .all(axis=1)
    )
    g = a.groupby("transit_id", sort=False)
    r = a[ok].groupby("transit_id", sort=False)
    x = r.median(numeric_only=True).reindex(g.size().index)
    x["n"] = r.size().reindex(x.index, fill_value=0)
    x["ntotal"] = g.size()
    x["kept"] = r.obs_rejected_by_fit.apply(lambda v: sum(~v)).reindex(
        x.index, fill_value=0
    )
    good = (
        a[ok & (a.al_pos_info == 2) & (a.astrometric_outcome_ccd == 1)]
        .groupby("transit_id")
        .al_orbit_residual
    )
    x["clean"] = good.median()
    x["nclean"] = good.count().reindex(x.index, fill_value=0)
    x["accepted"] = (
        a[ok & ~a.obs_rejected_by_fit].groupby("transit_id").al_orbit_residual.median()
    )
    x["jd"] = g.epoch_utc.median() + 2455197.5
    x["scatter"] = r.al_orbit_residual.apply(
        lambda v: 1.4826 * np.median(abs(v - v.median()))
    )
    x["mp"] = n
    if n in control:
        # Placebo design needs only the changing line of sight. Distance
        # cancels to first order. Approximate 43 au for the tidal correction.
        x["delta"] = 43.0
    else:
        geom = horizons(n, x.jd.to_numpy())
        assert np.nanmax(abs(geom[:, :2] - x[["ra", "dec"]].to_numpy())) < 0.1
        a, b = np.deg2rad(geom[:, :2].T)
        v = geom[:, 2, None] * np.column_stack(
            (np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b))
        )
        x["delta"] = np.linalg.norm(
            v
            - x[
                ["x_gaia_geocentric", "y_gaia_geocentric", "z_gaia_geocentric"]
            ].to_numpy(),
            axis=1,
        )
    return x[
        [
            "mp",
            "jd",
            "ra",
            "dec",
            "delta",
            "position_angle_scan",
            "ntotal",
            "n",
            "kept",
            "al_orbit_residual",
            "accepted",
            "clean",
            "nclean",
            "scatter",
            "g_mag",
            "phase_angle",
        ]
    ].reset_index()


def build(numbers):
    C.mkdir(parents=True, exist_ok=True)
    pool = obs(control, "ctrl.csv")
    groups = [reduce(pool, j) for j in control]
    for n in numbers:
        groups.append(
            reduce(obs([n], "orc1.csv" if n == 90482 else str(n) + ".csv"), n)
        )
    return pd.concat(groups, ignore_index=True)


def alma():
    """Reduce public band-7 maps to millijansky cutouts and beam metadata."""
    import tarfile

    from astropy.io import fits

    out = {}
    base = "https://almascience.eso.org/dataPortal/"
    for n, filename, resource, times in [
        (
            174567,
            "varda.fits",
            "member.uid___A001_X886_X253.ari_l.174567_Varda_2003_MW12_sci.spw0_1_2_3_343499MHz.12m.cont.I.pbcor.fits",
            [57963.0962],
        ),
        (
            120347,
            "sal.tar",
            "2017.1.01120.S_uid___A001_X129e_X44_001_of_001.tar",
            [58079.01, 58082.025],
        ),
    ]:
        f = C / filename
        if not f.exists():
            r = requests.get(base + resource, timeout=100)
            r.raise_for_status()
            f.write_bytes(r.content)
        if n == 120347:
            with tarfile.open(f) as arc:
                (member,) = [
                    f
                    for f in arc.getmembers()
                    if "120347_" in f.name and f.name.endswith("image.pbcor.fits")
                ]
                raw = arc.extractfile(member).read()
        else:
            raw = f.read_bytes()
        d, h = fits.getdata(io.BytesIO(raw), header=True)
        assert str(n) in h["OBJECT"] and h["BUNIT"] == "Jy/beam"
        d = d.squeeze()
        cy, cx = np.array(d.shape) // 2
        z = d[cy - 110 : cy + 111, cx - 110 : cx + 111]
        j, i = np.unravel_index(np.argmax(z), z.shape)
        y, x = cy + j - 110, cx + i - 110
        assert np.isclose(h["CDELT1"], -h["CDELT2"])
        scale = 3.6e6 * h["CDELT2"]
        k = int(np.ceil(720 / scale))
        jd = 2400000.5 + np.array(times)
        name = str(n)
        micro = np.round(1e6 * d[y - k : y + k + 1, x - k : x + k + 1])
        assert np.max(abs(micro)) < 32767
        out[name] = micro.astype(np.int16)
        out[name + "_beam"] = [scale, 3.6e6 * h["BMAJ"], 3.6e6 * h["BMIN"], h["BPA"]]
        out[name + "_epochs"] = np.c_[jd, horizons(n, jd)]
        out[name + "_file"] = hashlib.sha256(raw).hexdigest()
        print(n, x, y, out[name + "_file"])
    with np.load("sky.npz") as expected:
        for key, val in out.items():
            if key.endswith("_epochs"):
                np.testing.assert_allclose(val, expected[key], rtol=0, atol=1e-5)
            else:
                np.testing.assert_array_equal(val, expected[key])
    np.savez_compressed(C / "sky.npz", **out)


def station_positions(sites):
    from astropy import units as u
    from astropy.coordinates import EarthLocation
    from astropy.time import Time
    from astropy.utils import iers

    iers.conf.auto_download = False
    tt = Time("2018-09-10T03:34:00", scale="utc") + sites[:, 7:9].flatten() * u.s
    dms = np.array([1.0, 1 / 60, 1 / 3600])
    loc = EarthLocation.from_geodetic(
        -sites[:, :3] @ dms, sites[:, 3:6] @ dms, sites[:, 6]
    )
    return loc.repeat(2).get_gcrs_posvel(tt)[0].xyz.to_value(u.km).T


def occultation_packet():
    """Rebuild optional inputs for the 2018 limb test without changing a lock."""
    from astropy.time import Time
    from jplephem.spk import SPK

    from occultation import AU, SITES

    C.mkdir(exist_ok=True, parents=True)
    kernel = C / "de440s.bsp"
    if not kernel.exists():
        r = requests.get(
            "https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp", timeout=180
        )
        r.raise_for_status()
        kernel.write_bytes(r.content)
    assert (
        hashlib.sha256(kernel.read_bytes()).hexdigest()
        == "c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2"
    )
    eph = SPK.open(str(kernel))

    def earth(t):
        return (eph[0, 3].compute(t) + eph[3, 399].compute(t)).T / AU

    df = obs([174567], "174567.csv").sort_values("epoch")
    assert len(df) == 403 and df.observation_id.is_unique
    ts = Time(df.epoch_utc.values + 2455197.5, scale="utc", format="jd").tdb.jd
    event = Time("2018-09-10T03:34:00", scale="utc").tdb.jd
    gs = []
    for release in (3, 4):
        query = (
            "SELECT source_id,ra,dec,ref_epoch,parallax,pmra,pmdec,ruwe FROM gaiadr"
            + str(release)
            + ".gaia_source WHERE source_id=4367203805493754752"
        )
        star = tap(query, "occ-star")
        assert star.source_id.tolist() == ["4367203805493754752"]
        gs.append(
            star[
                ["ra", "dec", "ref_epoch", "parallax", "pmra", "pmdec", "ruwe"]
            ].to_numpy()[0]
        )
    jd = np.arange(2456800.0, 2459021.0, 10.0)
    out = {
        "times": ts,
        "te": event,
        "jd": jd,
        "bodies": np.stack(
            [eph[0, k].compute(jd).T / AU for k in [10, 1, 2, 3, 4, 5, 6, 7, 8]], axis=1
        ),
        "ev": earth(event),
        "contact_earth": earth(event + SITES[:, 7:9].ravel() / 86400),
        "stations": station_positions(SITES),
        "stars": np.array(gs),
        "meas": df[["ra", "dec"]].to_numpy(),
        "pa": np.deg2rad(df.position_angle_scan.to_numpy()),
        "corrections": df[["ra_orbit_residual", "dec_orbit_residual"]].to_numpy(),
        "transit": df.transit_id.to_numpy(np.int64),
        "obs": earth(ts)
        + df[
            ["x_gaia_geocentric", "y_gaia_geocentric", "z_gaia_geocentric"]
        ].to_numpy(),
        "archive_obs": df[["x_gaia", "y_gaia", "z_gaia"]].to_numpy(),
    }
    eph.close()
    np.savez_compressed(C / "occultation.npz", **out)
    with np.load("occultation.npz", allow_pickle=False) as ref:
        assert set(out) == set(ref.files)
        for k, v in out.items():
            if k == "transit":
                np.testing.assert_array_equal(v, ref[k])
            else:
                np.testing.assert_allclose(
                    v,
                    ref[k],
                    rtol=0,
                    atol=0.005 if k == "stations" else 1.0e-9,
                    err_msg=k,
                )
    print("Rebuilt Varda positions and site geometry")


def shadow_catalogue():
    """Check measured ADES vectors and denominator against PDS v4.0."""
    import csv
    import zipfile
    from datetime import datetime

    path = C / "pds.zip"
    if not path.exists():
        r = requests.get(
            "https://sbnarchive.psi.edu/pds4/non_mission/smallbodiesoccultations_V4_0.zip",
            timeout=120,
        )
        r.raise_for_status()
        path.write_bytes(r.content)
    assert (
        hashlib.sha256(path.read_bytes()).hexdigest()
        == "751e562971b7f4ba5dd90880c305eef5737c7c173bfad7d66d56d0c50bbfc169"
    )
    with zipfile.ZipFile(path) as z:

        def reader(key):
            f = next(f for f in z.namelist() if f.endswith("/" + key + "_2024Mar.psv"))
            return list(
                csv.DictReader(io.StringIO(z.read(f).decode("latin1")), delimiter="|")
            )

        full, ast = reader("Asteroid"), reader("AsteroidAstrometry")
    outer = [
        r
        for r in full
        if "2015" <= r["OBS_DATE"][:4] <= "2019"
        and 0 < float(r["AST_PARALLAX"] or 0) < 0.88
    ]
    sample = {r["SEQ_NUM"]: r for r in outer if int(r["CHORD_NUM_MAIN"] or 0) >= 3}
    assert (len(full), len(outer), len(sample)) == (9645, 51, 16)
    with open("shadows.csv", encoding="utf8") as f:
        for row in csv.DictReader(f):
            p = sample.pop(row["seq"])
            assert (
                p["AST_DESIG"],
                p["GAIA_ID"],
                p["CHORD_NUM_MAIN"],
                p["FIT_CODE_MAIN"],
            ) == (row["mp"], row["gaia_dr3"], row["n_chords"], row["fit"])
            moment = datetime.fromisoformat(row["obsTime"][:-1])
            assert (
                abs(
                    (moment - datetime.fromisoformat(p["EVENT_DATE"])).total_seconds()
                    - 3600 * float(p["EVENT_HOUR"])
                )
                < 0.01
            )
            (u,) = [
                v
                for v in ast
                if v["permID"] == row["mp"] and v["obsTime"] == row["obsTime"]
            ]
            assert (u["sys"], u["ctr"], u["astCat"]) == ("ICRF_KM", "399", "Gaia3E")
            assert float(u["deltaRA"]) == float(u["deltaDec"]) == 0
            assert all(
                u[k] == row[k]
                for k in (
                    "raStar",
                    "decStar",
                    "pos1",
                    "pos2",
                    "pos3",
                    "rmsRA",
                    "rmsDec",
                    "rmsCorr",
                )
            )
    assert not sample
    print("Rebuilt occultation roster and checked all virtual positions")


def shadow_sample():
    """Rebuild the comparison scan packets from Gaia and the Earth ephemeris."""
    from astropy.time import Time
    from jplephem.spk import SPK

    from occultation import AU

    tab = pd.read_csv("shadows.csv", dtype={"gaia_dr3": str})
    use = tab[(tab.tier != "excluded") | (tab.mp == 174567)]
    ns = sorted(set(use.mp) - {174567})
    raw = obs(ns, "shadow-comparison")
    assert raw.observation_id.is_unique
    eph = SPK.open(str(C / "de440s.bsp"))

    def earth(t):
        return (eph[0, 3].compute(t) + eph[3, 399].compute(t)).T / AU

    event = Time(use.obsTime.str.rstrip("Z").tolist(), scale="utc").tdb.jd
    out = {"events": use.seq.to_numpy(np.int64), "time": event, "earth": earth(event)}
    for mp in [*ns, 174567]:
        d = (
            obs([mp], "174567.csv")
            if mp == 174567
            else raw[raw.source_id == str(-4284967296 + 10 * mp)]
        )
        d = d.sort_values("epoch").copy()
        fields = [
            "epoch_utc",
            "ra",
            "dec",
            "ra_orbit_residual",
            "dec_orbit_residual",
            "position_angle_scan",
            "x_gaia_geocentric",
            "y_gaia_geocentric",
            "z_gaia_geocentric",
        ]
        selected = d.dropna(subset=fields)
        sel = selected[selected.groupby("transit_id").transit_id.transform("size") >= 3]
        print(
            mp,
            "total finite usable scans",
            len(d),
            len(selected),
            len(sel),
            sel.transit_id.nunique(),
            flush=True,
        )
        if mp != 174567:
            out[f"good_{mp}"] = ((sel.al_pos_info == 2) & (sel.astrometric_outcome_ccd == 1)).to_numpy()
        if mp == 174567:
            out["quality"] = np.stack(
                [
                    (sel.al_pos_info == 2) & (sel.astrometric_outcome_ccd == 1),
                    sel.astrometric_outcome_transit == 1,
                ]
            )
            continue
        times = Time(sel.epoch_utc.values + 2455197.5, scale="utc", format="jd").tdb.jd
        out[str(mp)] = np.c_[
            pd.factorize(sel.transit_id)[0],
            times,
            sel[fields[1:6]],
            earth(times) + sel[fields[6:]].to_numpy(),
        ]
    eph.close()
    np.savez_compressed(C / "comparison.npz", **out)
    with np.load("comparison.npz", allow_pickle=False) as ref:
        assert set(out) == set(ref.files)
        for k, v in out.items():
            np.testing.assert_allclose(v, ref[k], rtol=0, atol=1.0e-9, err_msg=k)
    print("Rebuilt shadow comparison packet")


if __name__ == "__main__":
    systems = [90482, 174567, 120347]
    scans = build(systems)
    scans.to_csv(
        C / "scans.csv", index=False, lineterminator="\n", float_format="%.11f"
    )
    pd.testing.assert_frame_equal(
        scans.reset_index(drop=True),
        pd.read_csv("scans.csv", dtype={"transit_id": str}),
        rtol=0,
        atol=1e-7,
        check_dtype=False,
    )
    table = np.loadtxt("relative.csv", skiprows=1, delimiter=",")
    for n in [*systems, -90482]:
        v = table[table[:, 0] == n]
        np.testing.assert_allclose(
            horizons(abs(n), v[:, 1]), v[:, 2:5], rtol=0, atol=1e-5
        )
    alma()
    occultation_packet()
    shadow_catalogue()
    shadow_sample()
    print("PASS: transit medians, observer geometry, ALMA hashes and cutouts")
