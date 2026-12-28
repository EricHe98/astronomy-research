"""Optional online extraction of Gaia SSO profiles and JPL observer geometry."""

import hashlib
import io
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests


def tap(q, name=None, server="https://gea.esac.esa.int/tap-server/tap/"):
    p = C / (name or hashlib.sha256(q.encode()).hexdigest()[:18] + ".csv")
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
    import pandas as pd
    import requests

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
