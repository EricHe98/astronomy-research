import requests, time, io, ast
import numpy as np, pandas as pd
from archive import C
from dynamics import design


def tap(q, name, endpoint="https://gea.esac.esa.int/tap-server/tap/"):
    C.mkdir(parents=True, exist_ok=True)
    p = C / (name + ".csv")
    if not p.exists():
        f = {"LANG": "ADQL", "FORMAT": "csv", "REQUEST": "doQuery", "QUERY": q}
        r = requests.post(
            endpoint + "async",
            data={**f, "PHASE": "RUN"},
            allow_redirects=False,
            timeout=40,
        )
        if "Location" not in r.headers:
            raise ValueError((r.status_code, r.text[:160]))
        job = r.headers["Location"]
        for _ in range(35):
            time.sleep(1.7)
            st = requests.get(job + "/phase", timeout=30).text.strip()
            if st == "COMPLETED":
                r = requests.get(job + "/results/result", timeout=45)
                r.raise_for_status()
                p.write_bytes(r.content)
                break
            if st in ("ERROR", "ABORTED"):
                raise ValueError(requests.get(job + "/error").text[:500])
    return p.read_text("utf-8")


control = [
    624,
    11351,
    16974,
    588,
    659,
    884,
    911,
    1143,
    1172,
    1173,
    1208,
    1404,
    1437,
    1583,
    1647,
    1749,
    1867,
    2207,
    2223,
    2674,
    2797,
    2893,
    3317,
    3548,
    3793,
    4709,
    4833,
    5023,
    5130,
    5227,
    5254,
    5283,
    5648,
    6170,
    21900,
]


def dataset(ids, key):
    rows = ",".join(str(-4284967296 + 10 * i) for i in ids)
    meta = tap(
        "SELECT source_id,number_mp,denomination,n_observations,epoch_state_vector,h_state_vector FROM gaiadr4.sso_source WHERE source_id IN ("
        + rows
        + ")",
        key + "info",
    )
    fields = "source_id,transit_id,observation_id,epoch,epoch_utc,ra,dec,position_angle_scan,al_orbit_residual,ac_orbit_residual,ra_orbit_residual,dec_orbit_residual,obs_rejected_by_fit,astrometric_outcome_ccd,al_pos_info,ra_error_random,dec_error_random,ra_dec_correlation_random,g_mag,angular_size,phase_angle,x_gaia,y_gaia,z_gaia,x_gaia_geocentric,y_gaia_geocentric,z_gaia_geocentric"
    data = tap(
        "SELECT "
        + fields
        + " FROM gaiadr4.sso_observation WHERE source_id IN ("
        + rows
        + ") ORDER BY epoch",
        key + "obs",
    )
    return pd.read_csv(io.StringIO(meta)), pd.read_csv(
        io.StringIO(data), dtype={"transit_id": str, "observation_id": str}
    )


def transits(pair, n):
    a, b = pair
    info = a.loc[a.number_mp == n].iloc[0]
    data = b[b.source_id == info.source_id]
    assert len(data) == info.n_observations and data.observation_id.is_unique
    ok = data[
        (data.astrometric_outcome_ccd == 1)
        & (data.al_pos_info == 2)
        & data.al_orbit_residual.notna()
    ].copy()
    u = np.radians(ok.position_angle_scan)
    np.testing.assert_allclose(
        ok.al_orbit_residual,
        ok.ra_orbit_residual * np.sin(u) + ok.dec_orbit_residual * np.cos(u),
        atol=1e-6,
    )
    g = data.groupby("transit_id", sort=False)
    h = ok.groupby("transit_id", sort=False)
    z = g.median(numeric_only=True)
    z["total"] = g.size()
    z["n"] = h.size().reindex(z.index, fill_value=0)
    z["res"] = h.al_orbit_residual.median()
    z["kept"] = (
        ok.loc[~ok.obs_rejected_by_fit].groupby("transit_id").al_orbit_residual.median()
    )
    z["count_kept"] = (
        (~ok.obs_rejected_by_fit)
        .groupby(ok.transit_id)
        .sum()
        .reindex(z.index, fill_value=0)
    )
    z["mad"] = h.al_orbit_residual.apply(
        lambda r: 1.4826 * np.median(abs(r - r.median()))
    )
    z["mp"] = n
    z["jd"] = z.epoch_utc + 2455197.5
    z = z.sort_values("jd").reset_index()
    D, dist = design(
        np.array(ast.literal_eval(info.h_state_vector)),
        info.epoch_state_vector,
        z.ra.values,
        z.dec.values,
        z.epoch.values,
        z[["x_gaia", "y_gaia", "z_gaia"]].values,
    )
    z["dist"] = dist
    ang = np.deg2rad(z.position_angle_scan)
    along = np.column_stack([np.sin(ang), np.cos(ang)])
    z[["d" + str(i) for i in range(6)]] = np.einsum("ni,nij->nj", along, D)
    return z


def calibrate():
    pair = dataset([90482] + control, "comp")
    c = transits(pair, 90482)
    c = c[c.n >= 3]
    allrows = pd.concat([transits(pair, n) for n in control], ignore_index=True)

    keep = allrows[(allrows.n >= 3) & (~allrows.mp.isin([5227, 6170]))]
    keep.to_csv(C / "ctrl.csv", index=False)
    c.to_csv(C / "orcus.csv", index=False)
    return keep, c


def target():
    from geometry import relative

    z = transits(dataset([617], "pm"), 617)
    xy = relative(z.jd.values)
    u = np.radians(z.position_angle_scan.values)
    z[["east", "north"]] = xy
    z["x"] = xy[:, 0] * np.sin(u) + xy[:, 1] * np.cos(u)
    z["sep"] = np.linalg.norm(xy, axis=1)
    z.to_csv(C / "motion.csv", index=False)
    return z
