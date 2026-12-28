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
    print("PASS: transit medians, observer geometry, ALMA hashes and cutouts")
