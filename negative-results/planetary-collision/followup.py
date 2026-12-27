"""Fetch public archival records for the 2019 candidate. No credentials."""

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.table import Table

C = Path("../../data/cache/vet31")
C.mkdir(parents=True, exist_ok=True)
ID = "2995576720721521280"
RA, DEC = 88.66659636138685, -14.784418179574427
POS = f"{RA:.8f} {DEC:+.8f}"
IRSA = "https://irsa.ipac.caltech.edu/"
ESA = "https://gea.esac.esa.int/"


def fetch(k, url, params=None, timeout=65):
    p = C / k
    if not p.is_file():
        r = requests.get(url, params=params, timeout=(15, timeout))
        r.raise_for_status()
        if b"STDB_ERR" in r.content[:6000] or (
            b"<html" in r.content[:100].lower() and not k.endswith("html")
        ):
            raise ValueError(r.text[:130])
        p.write_bytes(r.content)
    return p


def fetch_inputs():
    from wise import NEO

    z = "https://zenodo.org/api/records/25629309/files/"
    url = ESA + "data-server/data"
    jobs = [
        (
            "kasassn_skypatrol_v3_44599706_lc.csv",
            z + "asassn_skypatrol_v3_44599706_lc.csv/content",
        ),
        (
            "asas1.html",
            "https://www.astrouw.edu.pl/cgi-asas/asas_cgi_get_data?055440-1447.1,asas3",
        ),
        (
            "neo.tbl",
            IRSA + "cgi-bin/Gator/nph-query",
            dict(
                catalog="neowiser_p1bs_psd",
                spatial="Cone",
                objstr=POS,
                radius="6",
                radunits="arcsec",
                outfmt="1",
                selcols=NEO,
            ),
            200,
        ),
        (
            "allwise.csv",
            IRSA + "TAP/sync",
            dict(
                REQUEST="doQuery",
                LANG="ADQL",
                FORMAT="csv",
                QUERY=f"select ra,dec,designation,w1mpro,w2mpro,w3mpro,w4mpro,nb,na,cc_flags from allwise_p3as_psd where 1=contains(point('ICRS',ra,dec),circle('ICRS',{RA},{DEC},0.1))",
            ),
        ),
        (
            "rv.csv",
            url,
            dict(
                RETRIEVAL_TYPE="EPOCH_PARAMETERS_RVS_SINGLE",
                ID=ID,
                RELEASE="Gaia DR4",
                FORMAT="csv",
                DATA_STRUCTURE="DATAMODEL_GAIA",
            ),
            160,
        ),
    ]
    for name, src in [("dr4", ID), ("gnear", "2995576725018017280")]:
        jobs.append(
            (
                name + ".csv",
                url,
                dict(
                    RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",
                    ID=src,
                    RELEASE="Gaia DR4",
                    FORMAT="csv",
                    DATA_STRUCTURE="DATAMODEL_GAIA",
                    VALID_DATA="false",
                ),
                210,
            )
        )
    for j in jobs:
        fetch(*j)
    Table.read(C / "neo.tbl", format="ascii.ipac").to_pandas().to_csv(
        C / "neo.csv", index=False
    )
    return {j[0]: hashlib.sha256((C / j[0]).read_bytes()).hexdigest() for j in jobs}


def star_info():
    # Keep only the two rows and parameters used in this check.
    data = {}
    for dr in (3, 4):
        for table, fields in [
            (
                "gaia_source",
                "source_id ra dec parallax parallax_error pmra pmdec phot_g_mean_mag bp_rp ruwe ipd_frac_multi_peak radial_velocity "
                + ("teff logg" if dr == 4 else "teff_gspphot logg_gspphot"),
            ),
            (
                "astrophysical_parameters",
                "source_id mass_flame radius_flame lum_flame age_flame teff_gspspec logg_gspspec flags_gspspec ew_espels_halpha",
            ),
        ]:
            if table != "gaia_source" and dr == 4:
                continue
            if table == "gaia_source":
                q = f"SELECT * FROM gaiadr{dr}.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{RA},{DEC},0.02))"
            else:
                q = f"select * from gaiadr{dr}.{table} where source_id={ID}"
            p = fetch(
                ("g" if table == "gaia_source" else table) + str(dr) + ".csv",
                ESA + "tap-server/tap/sync",
                dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
            )
            a = pd.read_csv(p, dtype={"source_id": str, "flags_gspspec": str})
            data[table + str(dr)] = json.loads(
                a.loc[a.source_id.isin([ID, "2995576725018017280"]), fields.split()]
                .sort_values("source_id")
                .to_json(orient="records")
            )
    assert len(data["gaia_source4"]) == 2 and data["gaia_source4"][0]["source_id"] == ID
    q = "select source_id,ra,dec,pmra,pmdec,parallax,parallax_error,radial_velocity,phot_g_mean_mag,bp_rp from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',88.66660,-14.78442,1.0)) and parallax between 1.26 and 1.76 and parallax_over_error>10"
    stars = pd.read_csv(
        fetch(
            "dist4.csv",
            ESA + "tap-server/tap/sync",
            dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
            150,
        ),
        dtype={"source_id": str},
    )
    s = data["gaia_source4"][0]
    matches = stars[
        (stars.source_id != ID)
        & (np.hypot(stars.pmra - s["pmra"], stars.pmdec - s["pmdec"]) < 0.25)
        & (abs(stars.parallax - s["parallax"]) < 0.1)
    ]
    data["kinematics"] = {
        "other": len(stars) - 1,
        "near": json.loads(matches.sort_values("source_id").to_json(orient="records")),
    }
    return data


def export():
    out = {"sha256": fetch_inputs(), "star": star_info()}
    # Reduce to one visit per camera, night and quality selection. Retain
    # flagged measurements as a separate sensitivity test.
    a = pd.read_csv(C / "kasassn_skypatrol_v3_44599706_lc.csv", comment="#")
    a["mjd"] = a.bjd - 2400000.5
    a["day"] = np.floor(a.mjd).astype(int)
    out["input_rows"] = len(a)
    a = a[(a.detected == 1) & (a.mag_err > 0) & (a.mag_err < 0.05) & np.isfinite(a.mag)]
    for key, f in [("good", a[a.quality == 0]), ("inclusive", a)]:
        v = (
            f.groupby(["day", "band", "camera"])
            .agg(t=("mjd", "median"), mag=("mag", "median"), n=("mag", "size"))
            .reset_index()
        )
        out[key] = v.round(6).to_dict("records")
    older = []
    for line in (C / "asas1.html").read_text().splitlines():
        if line.startswith("#dataset="):
            field = line.split(";")[-1].strip()
        elif line.strip() and line[0] != "#":
            z = line.split()
            if z[11] in ("A", "B") and float(z[8]) < 0.1 and 8 < float(z[3]) < 20:
                older.append(
                    [field, round(float(z[0]) + 49999.5, 6), float(z[3]), float(z[8])]
                )
    out["asas3"] = older
    for k, ident in [("dr4", ID), ("gnear", "2995576725018017280"), ("rv", ID)]:
        data = pd.read_csv(C / (k + ".csv"), dtype={"source_id": str})
        assert set(data.source_id) == {ident}
        if k == "rv":
            data = data[data.rv_validity_flag][
                [
                    "obs_time_rv",
                    "radial_velocity",
                    "radial_velocity_error",
                    "emission_lines",
                ]
            ]
        else:
            data = data[["g_obs_time", "g_mag", "bp_mag", "rp_mag"]]
        out[k] = json.loads(data.to_json(orient="records", double_precision=7))
    z = pd.read_csv(C / "neo.csv")
    out["single_source"] = [int((z.nb == 1).sum()), len(z)]
    with open("optical.json.gz", "wb") as f:
        f.write(
            gzip.compress(
                json.dumps(out, separators=(",", ":"), allow_nan=False).encode(),
                mtime=0,
            )
        )


if __name__ == "__main__":
    export()
