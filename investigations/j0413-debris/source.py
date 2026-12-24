"""Retrieve just this target. Public data stay in ignored cache directories."""

import gzip
import io
import time
from concurrent.futures import ThreadPoolExecutor

import pandas as pd
import requests
from astropy.io import fits
from astropy.table import Table
from gas_sample import D, sha
from gas_spx import DEC, RA, P

P.mkdir(parents=True, exist_ok=True)
SDSS = "https://dev-mirror.sdss.org/sas/dr20/spectro/boss/redux/v6_2_1/"
BOSS = D / "review" / "spec-103932-60615-63050395130112188.fits"
PLATE = P / "spField-103932-60615.fits"
POS = f"{RA},{DEC}"
IRSA = "https://irsa.ipac.caltech.edu/"
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"


def retrieve(path, url, params=None, headers=None):
    if path.exists():
        return
    path.parent.mkdir(exist_ok=True, parents=True)
    for retry in range(4):
        try:
            r = requests.get(url, params=params, headers=headers, timeout=(30, 250))
            r.raise_for_status()
            v = r.content
            if path.name.endswith((".fits", ".fits.gz")):
                # Astropy cannot infer gzip compression from an anonymous BytesIO.
                payload = gzip.decompress(v) if v[:2] == b"\x1f\x8b" else v
                with fits.open(io.BytesIO(payload)) as h:
                    assert len(h) >= 2
                    _ = h[-1].data
            if path.suffix == ".csv":
                assert (
                    v[:1] != b"<"
                    and len(pd.read_csv(io.BytesIO(v), nrows=1, comment="#").columns) >= 2
                )
            if path.suffix == ".xml":
                assert b"VOTABLE" in v[:1600]
            if len(v) < 40:
                raise ValueError(path.name)
            path.write_bytes(v)
            return
        except (ValueError, AssertionError, OSError):
            if retry == 3:
                raise
            time.sleep(2**retry)


def sql(name, query):
    retrieve(
        P / (name + ".csv"),
        "https://datalab.noirlab.edu/query/query",
        dict(sql=query, ofmt="csv", **{"async": "False"}, profile="default"),
        {"X-DL-AuthToken": "anonymous.0.0.anon_access"},
    )


def cone(name, url, columns, table, radius):
    query = f"select {columns} from {table} where 1=contains(point('ICRS',ra,dec),circle('ICRS',{POS},{radius / 3600.0}))"
    retrieve(
        P / (name + ".csv"), url, dict(REQUEST="doQuery", QUERY=query, LANG="ADQL", FORMAT="csv")
    )


def box(r):
    return f"ra between {RA - r} and {RA + r} and dec between {DEC - r} and {DEC + r}"


def catalogs():
    retrieve(BOSS, SDSS + "spectra/daily/lite/103XXX/103932/60615/" + BOSS.name)
    retrieve(PLATE, SDSS + "fields/103XXX/103932/" + PLATE.name)
    retrieve(P / BOSS.name, SDSS + "spectra/daily/full/103XXX/103932/60615/" + BOSS.name)
    cone(
        "field",
        GAIA,
        "top 12000 source_id,ra,dec,parallax,pmra,pmdec,phot_g_mean_mag,phot_rp_mean_mag,bp_rp,ruwe,ipd_frac_multi_peak",
        "gaiadr3.gaia_source",
        710,
    )
    cone("gdr3", GAIA, "top 200 *", "gaiadr3.gaia_source", 18)
    cone("allwise", IRSA + "TAP/sync", "top 100 *", "allwise_p3as_psd", 45)
    cone("catwise", IRSA + "TAP/sync", "top 100 *", "catwise_2020", 35)
    retrieve(
        P / "ps1.csv",
        "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv",
        dict(ra=RA, dec=DEC, radius=15 / 3600),
    )
    sql("gcs", f"select * from ukidss_dr11plus.gcssource where {box(0.003)} limit 100")
    sql(
        "ukfield",
        f"select sourceid,framesetid,ra,dec,epoch,kapermag3,kapermag3err,mergedclass,kppErrBits from ukidss_dr11plus.gcssource where {box(0.19)} limit 30000",
    )
    sql(
        "deep",
        f"select ls_id,ra,dec,type,flux_g,flux_r,flux_i,flux_z,flux_w1,flux_w2,maskbits,brick_primary from ls_dr10.tractor where {box(0.038)} limit 4000",
    )
    sql("ls", f"select * from ls_dr10.tractor where {box(0.003)} limit 100")
    retrieve(
        P / "ztf.csv",
        IRSA + "cgi-bin/ZTF/nph_light_curves",
        dict(POS=f"CIRCLE {RA} {DEC} {2 / 3600}", FORMAT="csv", COLLECTION="ztf_dr24"),
    )
    # Cross-check all published VizieR tables within 6 arcsec, including Madurga Favieres Table 3.
    retrieve(
        P / "vizier.cfa.harvard.edu.tsv",
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
        {"-c": f"{RA} {DEC:+}", "-c.rs": 6, "-out.max": 8, "-out.add": "_r"},
    )
    retrieve(
        P / "specall.csv",
        "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch",
        {
            "format": "csv",
            "cmd": f"SELECT TOP 25 plate,mjd,fiberid,ra,dec,run2d,survey,sciencePrimary,snMedian_r FROM SpecObjAll WHERE {box(0.002)}",
        },
    )
    for name in ["Table_DA", "Table_DB"]:
        retrieve(P / name, "https://www.astro.umontreal.ca/~bergeron/CoolingModels/Tables/" + name)
    retrieve(
        P / "dwarfs.txt",
        "https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt",
    )
    retrieve(
        P / "alpha_lyr_stis_011.fits", "https://ssb.stsci.edu/trds/calspec/alpha_lyr_stis_011.fits"
    )
    for name in ["UKIRT/UKIDSS.K", "WISE/WISE.W1", "WISE/WISE.W2"]:
        retrieve(
            P / (name.split(".")[-1] + ".xml"),
            "https://svo2.cab.inta-csic.es/theory/fps/fps.php",
            dict(ID=name),
        )


def cutouts():
    urls = []
    for name, n in [("dr1", 264), ("qr3", 118)]:
        f = P / (name + ".xml")
        retrieve(
            f, IRSA + "SIA", dict(COLLECTION="spherex_" + name, POS=f"circle {RA} {DEC} 0.0004")
        )
        t = Table.read(f, format="votable", use_names_over_ids=True)
        assert len(t) == n, "changed footprint inventory"
        urls += list(map(str, t["access_url"]))
    assert len(set(urls)) == 382
    return sorted(urls)


def images():
    def fetch(url):
        assert url.startswith(IRSA)
        retrieve(P / "spx" / url.split("/")[-1], url, dict(center=POS, size=0.055))

    def epoch(file):
        retrieve(
            P / "untimely" / file,
            "https://unwise.me/data/neo7/untimely-catalog/064/0640p075/" + file,
        )

    with ThreadPoolExecutor(3) as pool:
        list(
            pool.map(
                epoch, [f"0640p075_w{b}_e{i:03d}.cat.fits.gz" for b in [1, 2] for i in range(16)]
            )
        )
        list(pool.map(fetch, cutouts()))


def hashes():
    files = [BOSS, PLATE, P / BOSS.name] + [
        P / k
        for k in "gcs.csv ukfield.csv field.csv deep.csv ls.csv gdr3.csv ps1.csv allwise.csv catwise.csv ztf.csv specall.csv Table_DB Table_DA K.xml W1.xml W2.xml dwarfs.txt alpha_lyr_stis_011.fits".split()
    ]
    out = {("lite/" if f == BOSS else "") + f.name: sha(f) for f in files}
    # Cutout creation headers may be server dependent. Retain raw hashes for this run.
    for key, paths in [
        ("spx", [P / "spx" / u.split("/")[-1] for u in cutouts()]),
        ("untimely", sorted((P / "untimely").glob("0640p075_w?_e???.cat.fits.gz"))),
    ]:
        out[key] = {f.name: sha(f) for f in paths}
    return out


if __name__ == "__main__":
    catalogs()
    images()
    print("Complete", len(cutouts()), sha(BOSS), sha(PLATE))
