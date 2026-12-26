"""Independent archive tests of the two ambiguous velocity sequences."""

import gzip
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace

import numpy as np
import pandas as pd
import requests
from archive import P, S, fetch, sha
from velocities import measure, read

NAMES = {3101596034218137728: "J0657", 3076962575704962176: "J0831"}
Z = P / "checks"
Z.mkdir(exist_ok=True)


def grab(f, url, params=None):
    if not f.is_file():
        r = requests.get(url, params=params, timeout=(16, 155))
        r.raise_for_status()
        assert b"<html" not in r.content[:400].lower()
        f.write_bytes(r.content)
    print(f.name, f.stat().st_size, sha(f)[:12], flush=True)


def phot(r):
    name = NAMES[r.source_id]
    for method in ("simbad", "old", "ztf") if name == "J0831" else ("simbad", "old"):
        try:
            if method == "ztf":
                grab(
                    Z / (name + "_ztf.csv"),
                    "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
                    dict(
                        POS=f"CIRCLE {r.ra} {r.dec} {2 / 3600}", FORMAT="csv", COLLECTION="ztf_dr24"
                    ),
                )
            if method == "old":
                sql = f"SELECT TOP 100 plate,mjd,fiberid,run2d,ra,dec,specobjid from SpecObjAll where ra between {r.ra - 0.002} and {r.ra + 0.002} and dec between {r.dec - 0.002} and {r.dec + 0.002}"
                grab(
                    Z / (name + "_old.csv"),
                    "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch",
                    dict(cmd=sql, format="csv"),
                )
            if method == "simbad":
                sql = f"SELECT b.main_id,b.otype,b.nbref,b.ra,b.dec FROM basic AS b WHERE 1=contains(point('ICRS',b.ra,b.dec),circle('ICRS',{r.ra},{r.dec},0.002))"
                for host in ("simbad.idia.ac.za", "simbad.harvard.edu", "simbad.cds.unistra.fr"):
                    try:
                        grab(
                            Z / (name + "_simbad.csv"),
                            "https://" + host + "/simbad/sim-tap/sync",
                            dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql),
                        )
                        break
                    except OSError:
                        if host == "simbad.cds.unistra.fr":
                            raise
        except Exception as ex:
            print(name, method, str(ex)[:120])


def extra():
    sample = pd.read_parquet(P / "sample.parquet")
    data = sample[sample.source_id.isin(NAMES)].drop_duplicates("source_id")
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(phot, data.itertuples()))
    a = []
    for mjd in (59273, 59274):
        name = f"spec-015282-{mjd}-4478236038.fits"
        print(name, fetch(name))
        q = SimpleNamespace(sdss_id=74637484, MJD=mjd, FIELD=15282, CATALOGID=4478236038)
        for row in measure(read(S / name, q)):
            a.append(dict(file=name, **row))
    pd.DataFrame(a).to_csv(Z / "extra.csv", index=False, lineterminator="\n")


def find(item):
    (sid, name), method = item
    dest = Z / (name + "_" + method + ".csv")
    if dest.exists():
        return
    try:
        if method == "gaia":
            args = dict(
                RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",
                ID=str(sid),
                RELEASE="Gaia DR4",
                DATA_STRUCTURE="DATAMODEL_GAIA",
                FORMAT="csv",
                VALID_DATA="false",
            )
            r = requests.post(
                "https://gea.esac.esa.int/data-server/data", data=args, timeout=(15, 90)
            )
        elif method == "gaia4":
            sql = f"select * from gaiadr4.gaia_source where source_id={sid}"
            r = requests.get(
                "https://gea.esac.esa.int/tap-server/tap/sync",
                params=dict(REQUEST="doQuery", QUERY=sql, LANG="ADQL", FORMAT="csv"),
                timeout=(15, 35),
            )
        r.raise_for_status()
        b = r.content
        if b[:2] == b"\x1f\x8b":
            b = gzip.decompress(b)
        if b"html" in b[:200].lower():
            raise ValueError("HTML")
        dest.write_bytes(b)
        print(dest.name, len(b), sha(dest)[:17], b[:96], flush=True)
    except Exception as e:
        print(name, method, str(e)[:116], flush=True)


def context():
    host = "https://gea.esac.esa.int/tap-server/tap/sync"
    sql = "SELECT source_id, ra, dec, phot_g_mean_mag FROM gaiadr4.gaia_source WHERE ra BETWEEN 127.779 AND 127.787 AND dec BETWEEN 0.221 AND 0.229"
    f = Z / "J0831_near.csv"
    if not f.exists():
        r = requests.post(
            host,
            data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql),
            timeout=(20, 100),
        )
        r.raise_for_status()
        assert b"3076962575704962176" in r.content
        f.write_bytes(r.content)
    grab(Z / "sin.zip", "https://zenodo.org/records/15517675/files/sin.zip?download=1")
    ids = "('Gaia DR3 3101596034218137728','Gaia DR3 3076962575704962176','GALEX J083107.8+001333')"
    sql = (
        "SELECT TOP 60 i.id, r.bibcode, r.title FROM ident AS i JOIN has_ref AS h ON h.oidref=i.oidref JOIN ref AS r ON r.oidbib=h.oidbibref WHERE i.id IN "
        + ids
    )
    for site in ["simbad.idia.ac.za", "simbad.harvard.edu", "simbad.cds.unistra.fr"]:
        try:
            grab(
                Z / "simbad0.csv",
                "https://" + site + "/simbad/sim-tap/sync",
                dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql),
            )
            break
        except OSError:
            if site == "simbad.cds.unistra.fr":
                raise
    for path, server, query in [
        (
            "objects",
            "https://irsa.ipac.caltech.edu/TAP/sync",
            "select * from ztf_objects_dr24 where 1=contains(point('ICRS',ra,dec),circle('ICRS',104.4979811,-5.08175495,0.001))",
        ),
        (
            "nearby",
            host,
            "select source_id,ra,dec,phot_g_mean_mag,parallax,phot_variable_flag from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',104.4979811,-5.08175495,0.004))",
        ),
    ]:
        grab(
            Z / (path + ".csv"),
            server,
            dict(QUERY=query, REQUEST="doQuery", LANG="ADQL", FORMAT="csv"),
        )


def get(oid):
    f = Z / (str(oid) + ".csv")
    if not f.exists():
        r = requests.get(
            "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
            params=dict(ID=str(oid), FORMAT="csv", COLLECTION="ztf_dr24"),
            timeout=(15, 85),
        )
        r.raise_for_status()
        assert r.content.startswith(b"oid,")
        f.write_bytes(r.content)
    x = pd.read_csv(f)
    assert (x.oid == oid).all()
    print(oid, len(x), flush=True)
    return x


def partial():
    q = pd.read_csv(Z / "objects.csv")
    sep = np.hypot(q.ra - 104.4979811, q.dec + 5.08175495) * 3600
    ids = q[sep < 2].sort_values("oid")
    assert len(ids) == 5
    # Freeze the four successful public light curves. OID 411204100011640
    # timed out through 300 s. Its absence is not a nondetection.
    selected = ids[ids.oid != 411204100011640]
    assert len(selected) == 4
    with ThreadPoolExecutor(2) as pool:
        data = pd.concat(pool.map(get, selected.oid))
    print(len(data), ids.nobs.sum())
    data.to_csv(Z / "J0657_ztf.csv", index=False, lineterminator="\n")


if __name__ == "__main__":
    extra()
    with ThreadPoolExecutor(2) as ex:
        list(ex.map(find, [(i, m) for m in ["gaia", "gaia4"] for i in NAMES.items()]))
    context()
    partial()
    for sid, name in NAMES.items():
        for item in ["gaia", "gaia4", "ztf"]:
            a = pd.read_csv(Z / (name + "_" + item + ".csv"))
            assert len(a)
            if item != "ztf":
                assert (a.source_id == sid).all()
